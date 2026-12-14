use super::*;
use numerics::{forward, inclination, inverse, variance};

#[test]
fn cardinals_and_polar_inverse_keep_native_zero_rules() {
    for (bearing, dip, expected) in [
        (0., 0., [0., 5., 0.]),
        (90., 0., [5., 0., 0.]),
        (180., 0., [0., -5., 0.]),
        (270., 0., [-5., 0., 0.]),
        (22., 90., [0., 0., 5.]),
        (170., -90., [0., 0., -5.]),
        (0., -30., [0., 5. * 3_f64.sqrt() / 2., -2.5]),
    ] {
        let p = Polar {
            bearing,
            length: 5.,
            dip,
        };
        let v = forward(p);
        for (got, want) in v.into_iter().zip(expected) {
            assert!((got - want).abs() < 2e-15);
        }
        let back = inverse(v);
        assert!((back.dip - dip).abs() < 1e-12);
        assert!((back.length - 5.).abs() < 1e-13);
        assert_eq!(p.reverse().reverse(), p);
    }
    assert_eq!(
        forward(Polar {
            bearing: 1e22,
            length: 1.,
            dip: 0.
        }),
        [0.; 3]
    );
    for north in [-0., 0.] {
        let zero = inverse([-0., north, 0.]);
        assert_eq!(zero.length, 9.9e-99);
        assert!(zero.bearing.is_sign_negative());
    }
    assert_eq!(inverse([-1., 0., 0.]).bearing, 270.);
    assert_eq!(inverse([0., 0., -1.]).dip, -90.);
}

#[test]
fn projection_preserves_range_and_explicit_source_dips() {
    for l in [1e-200, 1., 1e200] {
        assert!((inclination(l, l / 2., None).unwrap() - 30.).abs() < 1e-12);
        assert!((inverse([l, l, l]).length / l - 3_f64.sqrt()).abs() < 1e-14);
    }
    assert_eq!(inclination(0., 0., None).unwrap(), 0.);
    assert_eq!(inclination(0., 0., Some(-83.)).unwrap(), -83.);
    assert_eq!(inclination(1., 0.5, Some(30.)).unwrap(), 30.);
    let almost_vertical = 89.99999999;
    assert_eq!(
        inclination(1., 1., Some(almost_vertical)).unwrap(),
        almost_vertical
    );
    assert!(inclination(1., 1., Some(45.)).is_err());
}

#[test]
fn independent_variance_terms_match_the_scalar_identity() {
    let shot = Polar {
        bearing: 167.,
        length: 12.,
        dip: 30.,
    };
    for (sigma, value) in [
        ([0.5, 0., 0.], 0.25),
        ([0., 1., 0.], 108. * 1_f64.to_radians().powi(2)),
        ([0., 0., 2.], 144. * 2_f64.to_radians().powi(2)),
    ] {
        let mut slots = [0.; 3];
        variance(&mut slots, shot, sigma);
        assert!((slots.iter().sum::<f64>() - value).abs() < 1e-14);
        let saved = slots;
        variance(&mut slots, Polar::default(), sigma);
        assert_eq!(slots, saved);
    }
}

fn request(n: usize, edges: &[(usize, usize)]) -> CompassInput {
    CompassInput {
        station_ids: (0..n).map(|i| i.to_string()).collect(),
        measurements: edges
            .iter()
            .enumerate()
            .map(|(i, &(u, v))| {
                (
                    i.to_string(),
                    u,
                    v,
                    1.,
                    (i % 4) as f64 * 90.,
                    0.,
                    None,
                    1.,
                    false,
                )
            })
            .collect(),
        initial_positions: vec![[0.; 3]; n],
        controls: vec![],
        relationships: vec![],
        source_order: (0..n).rev().collect(),
        options: CompassOptions::default(),
    }
}

// A literal list of swept rows provides a separate oracle for the ready set.
fn literal_arrival(input: &CompassInput) -> (Vec<usize>, Vec<usize>, Vec<usize>) {
    let mut known = vec![false; input.station_ids.len()];
    let mut tree = Vec::new();
    let mut closing = Vec::new();
    let mut unresolved = Vec::new();
    let mut first = 0;
    let mut insert = |i: usize| {
        let (_, u, v, ..) = input.measurements[i];
        if !known.iter().any(|v| *v) {
            known[u] = true;
        }
        match (known[u], known[v]) {
            (false, false) => return false,
            (true, true) => {
                if u != v {
                    closing.push(i)
                }
            }
            _ => {
                known[u] = true;
                known[v] = true;
                tree.push(i);
            }
        }
        true
    };
    for &end in input.options.file_ends.as_ref().unwrap() {
        let mut queue: Vec<_> = (first..end)
            .filter(|&i| !input.options.excluded_indices.contains(&i) && !insert(i))
            .collect();
        while !queue.is_empty() {
            let before = queue.len();
            queue.retain(|&i| !insert(i));
            if before == queue.len() {
                unresolved.extend(queue);
                break;
            }
            queue.reverse();
        }
        first = end;
    }
    unresolved.sort_unstable();
    (tree, closing, unresolved)
}

#[test]
fn generated_arrivals_and_strict_minima_match_literal_scans() {
    let mut seed = 0x5c4820_u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        (seed >> 12) as usize
    };
    let control = SolveControl::default();
    for trial in 0..300 {
        let n = 2 + next() % 22;
        let edges: Vec<_> = (0..40).map(|_| (next() % n, next() % n)).collect();
        let mut input = request(n, &edges);
        let split = next() % 41;
        input.options.file_ends = Some(vec![split, split, 40]);
        input.options.excluded_indices = vec![next() % 40];
        input.options.ranking = [
            Ranking::Absolute,
            Ranking::Percent,
            Ranking::StandardDeviation,
        ][trial % 3];
        let expected = literal_arrival(&input);
        let p = prepare(input, &control).unwrap();
        let g = &p.forest;
        let tree: Vec<_> = g
            .nodes
            .iter()
            .filter(|n| n.parent.is_some())
            .map(|n| n.record)
            .collect();
        let closing: Vec<_> = g.closing.iter().map(|c| c.record).collect();
        let unresolved: Vec<_> = g
            .disposition
            .iter()
            .enumerate()
            .filter_map(|(i, &d)| (d == Disposition::Unresolved).then_some(i))
            .collect();
        assert_eq!((tree, closing, unresolved), expected, "trial {trial}");
        let mut order = Vec::new();
        let mut taken = vec![false; p.initial.len()];
        loop {
            let mut minimum = 9.99e299;
            let mut chosen = None;
            for (i, c) in p.initial.iter().enumerate() {
                if !taken[i] && c.score < minimum {
                    minimum = c.score;
                    chosen = Some(i);
                }
            }
            let Some(i) = chosen else {
                break;
            };
            taken[i] = true;
            order.push(i);
        }
        assert_eq!(p.order, order, "trial {trial}");
    }
}

#[test]
fn processed_closings_are_skipped_even_when_the_score_is_zero() {
    let control = SolveControl::default();
    let mut p = prepare(request(2, &[(0, 1), (1, 0), (1, 0)]), &control).unwrap();
    p.forest.statuses[1] = forest::PROCESSED | forest::PROTECTED;
    let (initial, order) = p
        .forest
        .rank(Ranking::StandardDeviation, [0.; 3], &control)
        .unwrap();
    assert_eq!(initial[0].score, 0.);
    assert_eq!(order, [1]);
}

#[test]
fn nonfinite_records_cannot_escape_into_results() {
    let control = SolveControl::default();
    let mut input = request(4, &[(0, 1), (2, 3)]);
    input.measurements[1].4 = 1e40;
    assert!(matches!(prepare(input, &control), Err(Error::Numerical(_))));
    let mut input = request(2, &[(0, 1)]);
    input.measurements[0].3 = f64::MAX;
    assert!(matches!(prepare(input, &control), Err(Error::Numerical(_))));
    let mut report = prepare(request(2, &[(0, 1), (1, 0)]), &control)
        .unwrap()
        .solve(&control)
        .unwrap();
    report.cycles[0].score = f64::NAN;
    assert!(matches!(report.to_json(), Err(Error::Numerical(_))));
}
