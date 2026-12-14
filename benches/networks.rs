use cave_closure::compass::{self, CompassInput, CompassOptions, Ranking};
use cave_closure::*;
use std::{hint::black_box, time::Instant};

fn main() {
    // Filter a single topology for external peak RSS measurement with time(1).
    let filter = std::env::var("COMPASS_BENCH_NAME").ok();
    if filter.is_none() {
        gaussian();
    }
    let mut matched = false;
    for topology in [
        Topology::Traverse,
        Topology::Ring,
        Topology::Branched,
        Topology::Complete,
        Topology::Overlap,
        Topology::Fixed,
        Topology::Suspended,
    ] {
        if filter
            .as_ref()
            .is_some_and(|s| s != &format!("{topology:?}"))
        {
            continue;
        }
        matched = true;
        let sizes = match topology {
            Topology::Complete => [64, 128, 256],
            Topology::Overlap => [1024, 2048, 4096],
            _ => [1000, 10_000, 24_000],
        };
        for size in sizes {
            benchmark_compass(topology, size);
        }
    }
    assert!(matched, "unknown COMPASS_BENCH_NAME");
}

fn gaussian() {
    for size in [1000_usize, 10_000, 24_000] {
        for ring in [false, true] {
            let stations: Vec<_> = (0..size)
                .map(|i| Station {
                    id: StationId(format!("s{i:06}").into()),
                })
                .collect();
            let mut observations = Vec::new();
            for i in 0..size - 1 {
                observations.push(Observation::Displacement {
                    id: ObservationId(format!("o{i:06}").into()),
                    from: stations[i].id.clone(),
                    to: stations[i + 1].id.clone(),
                    value: [1., 0., 0.],
                    uncertainty: Uncertainty::Isotropic { sigma_m: 1. },
                    reading_ids: vec![],
                });
            }
            if ring {
                observations.push(Observation::Displacement {
                    id: "closing".into(),
                    from: stations[size - 1].id.clone(),
                    to: stations[0].id.clone(),
                    value: [-(size as f64 - 1.) + 0.2, 0., 0.],
                    uncertainty: Uncertainty::Isotropic { sigma_m: 1. },
                    reading_ids: vec![],
                });
            }
            let p = NormalizedProblem {
                schema_version: 1,
                frame: Frame {
                    kind: FrameKind::LocalEnu,
                    length_unit: LengthUnit::Metres,
                    provenance: vec!["synthetic chain/ring".into()],
                },
                mode: LoopClosureMode::Spatial,
                stations,
                observations,
                controls: vec![],
                relationships: vec![],
                algorithm: LoopClosureAlgorithm::LseReducedPcg,
            };
            let mut preparation_times = Vec::new();
            let mut solve_times = Vec::new();
            for _ in 0..5 {
                let start = Instant::now();
                let prepared = prepare(black_box(&p), &Default::default()).unwrap();
                preparation_times.push(start.elapsed());
                let start = Instant::now();
                let result = prepared
                    .solve(
                        &Default::default(),
                        &mut Workspace::default(),
                        &Default::default(),
                    )
                    .unwrap();
                solve_times.push(start.elapsed());
                result.require_converged().unwrap();
                let expected = if ring { 0.04 / size as f64 } else { 0. };
                assert!((result.diagnostics.objective - expected).abs() < 1e-9);
                black_box(result);
            }
            preparation_times.sort();
            solve_times.sort();
            println!(
                "stations={size} topology={} repeats=5 preparation_median_ms={:.3} solve_median_ms={:.3}",
                if ring { "ring" } else { "chain" },
                preparation_times[2].as_secs_f64() * 1000.,
                solve_times[2].as_secs_f64() * 1000.
            );
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum Topology {
    Traverse,
    Ring,
    Branched,
    Complete,
    Overlap,
    Fixed,
    Suspended,
}

// Return the expected cycle count independently of the solver. Every record
// has positive length, so each closing edge can always absorb its own error.
fn network(topology: Topology, n: usize) -> (CompassInput, usize) {
    let mut input = CompassInput {
        station_ids: (0..n).map(|i| format!("s{i:06}")).collect(),
        measurements: Vec::new(),
        initial_positions: vec![[0.; 3]; n],
        controls: Vec::new(),
        relationships: Vec::new(),
        source_order: (0..n).collect(),
        options: CompassOptions::default(),
    };
    let mut shot = |u, v, length, bearing, dz| {
        let id = format!("o{:06}", input.measurements.len());
        input
            .measurements
            .push((id, u, v, length, bearing, dz, None, 1., false));
    };
    match topology {
        Topology::Suspended => {
            shot(0, 1, 1., 90., 0.);
            // The next reachable edge alternates between the far ends of the
            // pending list. Literal full sweeps would inspect quadratic rows.
            for i in (3..n - 1).step_by(2).chain((2..n - 1).step_by(2).rev()) {
                shot(i, i + 1, 1., 90., 0.);
            }
            shot(1, 2, 1., 90., 0.);
        }
        Topology::Complete => {
            // A shallow star isolates scoring and ordering costs from depth.
            for i in 0..n {
                for j in i + 1..n {
                    shot(i, j, (j - i) as f64 + 0.01, 90., 0.);
                }
            }
        }
        Topology::Branched => {
            // A synthetic sloping main passage with winding side passages and
            // occasional measured ties between adjacent branches.
            input.options.ranking = Ranking::StandardDeviation;
            let position = |i: usize| {
                let (main, side) = ((i / 8) as f64, (i % 8) as f64);
                [
                    4. * main + side.sin(),
                    3. * side + (main / 4.).sin(),
                    2. * (main / 8.).cos() - side * 0.4,
                ]
            };
            let mut survey = |i, j| {
                let [x, y, z] = position(i);
                let [e, n, u] = position(j);
                let length = (e - x).hypot(n - y).hypot(u - z);
                let bearing = (e - x).atan2(n - y).to_degrees().rem_euclid(360.);
                shot(i, j, length + 0.003, bearing, u - z);
            };
            for i in 1..n {
                survey(if i.is_multiple_of(8) { i - 8 } else { i - 1 }, i);
                if i % 24 == 23 {
                    survey(i, i - 8);
                }
            }
        }
        Topology::Traverse | Topology::Ring | Topology::Fixed | Topology::Overlap => {
            for i in 1..n {
                shot(i - 1, i, 1., 90., 0.);
            }
            if matches!(topology, Topology::Ring) {
                shot(n - 1, 0, (n - 1) as f64 + 0.2, 270., 0.);
            }
            if matches!(topology, Topology::Overlap) {
                for i in 0..n / 32 {
                    let end = n - 1 - i;
                    shot(end, i, (end - i) as f64 + 0.2, 270., 0.);
                }
            }
            if matches!(topology, Topology::Fixed) {
                for i in (0..n).step_by(4) {
                    input.controls.push((
                        format!("fix{i}"),
                        i,
                        vec![0, 1, 2],
                        vec![i as f64 * 1.01, 0., 0.],
                    ));
                }
            }
        }
    }
    let cycles = input.measurements.len() + input.controls.len().max(1) - n;
    (input, cycles)
}

fn benchmark_compass(topology: Topology, n: usize) {
    let (input, cycles) = network(topology, n);
    let control = SolveControl::default();
    let [mut preparation, mut first, mut repeated] = [[0.; 5]; 3];
    for ((prep, first), repeated) in preparation.iter_mut().zip(&mut first).zip(&mut repeated) {
        let owned = input.clone();
        let start = Instant::now();
        let prepared = compass::prepare(black_box(owned), &control).unwrap();
        *prep = start.elapsed().as_secs_f64() * 1000.;
        for sample in [first, repeated] {
            let start = Instant::now();
            let result = prepared.solve(&control).unwrap();
            *sample = start.elapsed().as_secs_f64() * 1000.;
            result.require_converged().unwrap();
            assert_eq!(result.coordinates.len(), n);
            assert_eq!(result.diagnostics.adjusted, cycles);
            black_box(result);
        }
    }
    let [prep, solve, reuse] = [preparation, first, repeated].map(|mut times| {
        times.sort_by(f64::total_cmp);
        times[2]
    });
    println!(
        "method=compass topology={topology:?} stations={n} observations={} cycles={cycles} \
         repeats=5 preparation_median_ms={prep:.3} solve_median_ms={solve:.3} \
         repeated_solve_median_ms={reuse:.3}",
        input.measurements.len()
    );
}
