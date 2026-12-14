//! Public measurement-boundary checks independent of the emulation corpus.
use cave_closure::compass::{
    self, CompassInput, CompassOptions, CompassReport, CompassStatus, Disposition, Outcome,
    Ranking, Sigmas,
};
use cave_closure::loop_closure::{LoopClosureOptions, prepare_loop_closure};
use cave_closure::{Error, LoopClosureAlgorithm, Point, SolveControl, Termination};

const FT: f64 = 0.3048;
const MODES: [Ranking; 3] = [
    Ranking::Absolute,
    Ranking::Percent,
    Ranking::StandardDeviation,
];

// Accept lengths in feet and build the metre request a consumer would supply.
fn survey(names: &str, shots: &[(usize, usize, f64, f64)]) -> CompassInput {
    let station_ids: Vec<_> = names.chars().map(|s| s.to_string()).collect();
    let n = station_ids.len();
    CompassInput {
        station_ids,
        measurements: shots
            .iter()
            .enumerate()
            .map(|(i, &(u, v, l, a))| (format!("m{i}"), u, v, l * FT, a, 0., None, 1., false))
            .collect(),
        initial_positions: vec![[0.; 3]; n],
        controls: vec![],
        relationships: vec![],
        source_order: (0..n).collect(),
        options: CompassOptions::default(),
    }
}

fn fix(input: &mut CompassInput, station: usize, xyz: Point) {
    input.controls.push((
        format!("fix{station}"),
        station,
        vec![0, 1, 2],
        xyz.map(|v| v * FT).to_vec(),
    ));
}

fn rectangle(last: f64, diagonal: bool) -> CompassInput {
    let mut rows = vec![
        (0, 1, 10., 90.),
        (1, 2, 20., 0.),
        (2, 3, 10., 270.),
        (3, 0, last, 180.),
    ];
    if diagonal {
        rows.insert(2, (2, 0, 22.360679774998, 206.565051177078));
    }
    let mut input = survey("ABCD", &rows);
    fix(&mut input, 0, [0.; 3]);
    input
}

fn solve(input: CompassInput) -> CompassReport {
    let control = SolveControl::default();
    compass::prepare(input, &control)
        .unwrap()
        .solve(&control)
        .unwrap()
}

fn point(report: &CompassReport, name: &str) -> Point {
    report
        .coordinates
        .iter()
        .find(|c| c.station.0.as_ref() == name)
        .unwrap()
        .value
}

fn near(value_m: f64, expected_ft: f64) {
    let actual = value_m / FT;
    assert!(
        (actual - expected_ft).abs() <= 1e-10,
        "{actual} != {expected_ft} ft"
    );
}

#[test]
fn closed_loop_still_locks_every_member() {
    for ranking in MODES {
        let mut input = rectangle(20., false);
        input.options.ranking = ranking;
        let report = solve(input);
        report.require_converged().unwrap();
        assert_eq!(report.diagnostics.locked, 4);
        assert!(report.sources.iter().all(|s| s.status == 1 && s.adjusted));
        for observation in &report.observations {
            for v in observation.correction {
                near(v, 0.);
            }
        }
    }
}

#[test]
fn unequal_misclosure_corrections_follow_measured_lengths() {
    for ranking in MODES {
        let mut input = rectangle(19., false);
        input.options.ranking = ranking;
        let report = solve(input);
        assert_eq!(report.status, CompassStatus::Converged);
        let step = &report.cycles[0];
        near(step.initial_residual_m[1], 1.);
        near(step.denominator_m.unwrap(), 59.);
        assert_eq!(report.observations.len(), 4);
        for (row, length) in report.observations.iter().zip([10., 20., 10., 19.]) {
            near(row.correction[0], 0.);
            near(row.correction[1], -length / 59.);
            near(row.correction[2], 0.);
        }
    }
}

#[test]
fn shared_leg_only_the_last_two_shots_absorb_the_second_error() {
    for ranking in MODES {
        let mut input = rectangle(19., true);
        input.options.ranking = ranking;
        let report = solve(input);
        assert_eq!(report.cycles.len(), 2);
        assert_eq!(report.cycles[0].selection, Some(0));
        assert_eq!(report.cycles[0].closing.0.as_ref(), "m2");
        assert_eq!(report.cycles[1].selection, Some(1));
        near(report.cycles[1].denominator_m.unwrap(), 29.);
        for (row, length) in report.observations.iter().zip([0., 0., 0., 10., 19.]) {
            near(row.correction[1], -length / 29.);
        }
        near(point(&report, "B")[0], 10.);
        near(point(&report, "B")[1], 0.);
        near(point(&report, "C")[1], 20.);
        near(point(&report, "D")[0], 0.);
        near(point(&report, "D")[1], 20. - 10. / 29.);
    }
}

#[test]
fn multiple_fixed_preserves_anchors_and_uses_both_lengths() {
    for ranking in MODES {
        let mut input = survey("ABC", &[(0, 1, 10., 90.), (1, 2, 30., 90.)]);
        fix(&mut input, 0, [0.; 3]);
        fix(&mut input, 2, [44., 0., 0.]);
        input.options.ranking = ranking;
        let report = solve(input);
        let step = &report.cycles[0];
        assert_eq!(step.ancestor_index, None);
        near(step.denominator_m.unwrap(), 40.);
        near(step.initial_residual_m[0], -4.);
        assert_eq!(point(&report, "A"), [0.; 3]);
        near(point(&report, "B")[0], 11.);
        assert_eq!(point(&report, "C"), [44. * FT, 0., 0.]);
    }
}

#[test]
fn ranking_modes_use_distinct_scores_in_public_units() {
    let mut input = survey(
        "ABC",
        &[
            (0, 1, 4., 0.),
            (1, 0, 6., 180.),
            (0, 2, 48., 0.),
            (2, 0, 52., 180.),
        ],
    );
    let sigmas = &input.options.sigmas;
    assert_eq!(sigmas.length_m, 0.03048);
    assert_eq!(sigmas.azimuth_deg, 2.);
    assert_eq!(sigmas.inclination_deg, 2.);
    let variance_ft2 = 2. * 0.1_f64.powi(2) + 2. * (16. + 36.) * 2_f64.to_radians().powi(2);
    for (mode, first, score) in [
        (Ranking::Absolute, 0, 4. * FT * FT),
        (Ranking::Percent, 1, 4. * FT / 10.),
        (Ranking::StandardDeviation, 1, 4. / variance_ft2),
    ] {
        input.options.ranking = mode;
        let report = solve(input.clone());
        assert_eq!(report.cycles[first].selection, Some(0));
        assert!((report.cycles[0].score - score).abs() < 1e-11);
    }
    input.options.ranking = Ranking::StandardDeviation;
    input.options.sigmas = Sigmas {
        length_m: 0.,
        azimuth_deg: 0.,
        inclination_deg: 0.,
    };
    let report = solve(input);
    for (i, cycle) in report.cycles.iter().enumerate() {
        assert_eq!(cycle.score, 0.);
        assert_eq!(cycle.selection, Some(i));
    }
}

#[test]
fn shared_leg_adjustment_changes_residuals_without_reranking() {
    let input = survey(
        "AB",
        &[
            (0, 1, 10., 0.),
            (1, 0, 11., 180.),
            (1, 0, 8., 180.),
            (1, 0, 12.2, 180.),
        ],
    );
    // Initial magnitudes are 1, 2 and 2.2 ft. After adjusting AB the last
    // magnitude is smaller than the second, but selection must remain static.
    let report = solve(input);
    let second = &report.cycles[1];
    let third = &report.cycles[2];
    assert_eq!(second.selection, Some(1));
    assert_eq!(third.selection, Some(2));
    near(second.denominator_m.unwrap(), 8.);
    near(third.denominator_m.unwrap(), 12.2);
    near(second.residual_before_m.unwrap()[1], 2. + 10. / 21.);
    near(third.residual_before_m.unwrap()[1], -2.2 + 10. / 21.);
    near(point(&report, "B")[1], 10. + 10. / 21.);
}

#[test]
fn zero_measured_length_uses_original_point_one_foot_percent_denominator() {
    let mut input = survey("AB", &[(0, 1, 0., 0.)]);
    fix(&mut input, 0, [0.; 3]);
    fix(&mut input, 1, [1., 2., 3.]);
    input.options.ranking = Ranking::Percent;
    let report = solve(input);
    near(report.cycles[0].score, 14. / 0.1);
    assert_eq!(report.cycles[0].outcome, Outcome::ZeroLength);
    assert_eq!(report.sources[0].status, 0x21);
    assert!(report.completed);
    assert_eq!(report.status, CompassStatus::Partial);
    assert!(report.require_converged().is_err());
}

#[test]
fn protected_closings_are_processed_without_adjustment_or_loss_of_bits() {
    for (length, protected, expected, status) in [
        (1., vec![1], Outcome::Adjusted, 0x81),
        (0., vec![1], Outcome::ZeroLength, 0xa1),
        (1., vec![0, 1], Outcome::NoEligible, 0xc1),
    ] {
        let mut input = survey("AB", &[(0, 1, length, 0.), (1, 0, 2., 180.)]);
        input.options.protected_indices = protected;
        let report = solve(input);
        let step = &report.cycles[0];
        assert_eq!(step.outcome, expected);
        assert_eq!(report.sources[1].status, status);
        assert!(!report.sources[1].adjusted);
        assert_eq!(report.observations[1].correction, [0.; 3]);
        if status == 0x81 {
            near(point(&report, "B")[1], 2.);
            assert_eq!(report.diagnostics.locked, 1);
        } else {
            assert_eq!(step.residual_before_m, None);
            assert_eq!(step.residual_after_m, None);
            assert_eq!(report.status, CompassStatus::Partial);
        }
    }
}

#[test]
fn directed_merge_uses_adjusted_tree_even_for_an_excluded_opposite_duplicate() {
    let mut input = survey(
        "AB",
        &[
            (0, 0, 0., 0.),
            (1, 0, 10., 180.),
            (1, 0, 8., 180.),
            (0, 1, 99., 45.),
        ],
    );
    input.options.merge_measurements = true;
    input.options.excluded_indices = vec![3];
    let report = solve(input);
    let rows = &report.sources;
    assert_eq!(rows[0].disposition, Disposition::SelfObservation);
    assert_eq!(rows[1].disposition, Disposition::Tree);
    assert!(rows[1].reversed);
    assert_eq!(rows[2].disposition, Disposition::Closing);
    assert_eq!(rows[3].disposition, Disposition::Excluded);
    assert!(!rows[3].adjusted);
    // A tiny negative East component rounds to 360 after normalization.
    // Reversing the internal record twice would incorrectly produce zero.
    let internal = rows[1].internal.as_ref().unwrap();
    let merged = rows[3].merged.as_ref().unwrap();
    assert_eq!(internal.bearing_deg, 360.);
    assert_eq!(merged.bearing_deg, 360.);
    assert_eq!(internal.length_m, merged.length_m);
    near(rows[3].source.length_m, 99.);
}

#[test]
fn unadjusted_lengths_preserve_the_selected_rows_exact_metres() {
    let mut input = survey(
        "ABC",
        &[
            (0, 1, 1., 0.),
            (1, 0, 2., 180.),
            (1, 0, 4., 173.),
            (1, 2, 8., 90.),
            (0, 2, 16., 33.),
        ],
    );
    // These exact metre lengths lose one bit on a round trip through feet.
    let lengths = [1., 2., 4., 8., 16.];
    for (row, length) in input.measurements.iter_mut().zip(lengths) {
        row.3 = length;
    }
    input.options.merge_measurements = true;
    input.options.protected_indices = vec![0, 1, 3];
    input.options.excluded_indices = vec![2, 4];
    let report = solve(input);
    assert_eq!(report.cycles[0].outcome, Outcome::NoEligible);
    for (i, row) in report.sources.iter().enumerate() {
        assert!(!row.adjusted);
        assert_eq!(row.source.length_m, lengths[i]);
        if let Some(internal) = row.internal {
            assert_eq!(internal.length_m, lengths[i]);
        }
        // The excluded B→A duplicate takes the protected closing. A→C
        // has no matching record and keeps its own original measurement.
        let selected = if i == 2 { 1 } else { i };
        assert_eq!(row.merged.unwrap().length_m, lengths[selected]);
    }
}

#[test]
fn replay_narrows_only_the_suspended_angles() {
    let mut input = survey(
        "ABCD",
        &[
            (0, 1, 3., 0.),
            (2, 3, 5.123456789, 33.123456789),
            (1, 2, 4., 90.),
        ],
    );
    let dip = 7.123456789_f64;
    input.measurements[1].5 = input.measurements[1].3 * dip.to_radians().sin();
    input.options.inclination_deg.insert("m1".into(), dip);
    let report = solve(input);
    let s = &report.sources[1];
    assert!(s.suspended && !s.adjusted);
    let shot = s.internal.as_ref().unwrap();
    assert_eq!(shot.bearing_deg, f64::from(33.123456789_f64 as f32));
    assert_eq!(shot.inclination_deg, f64::from(dip as f32));
    near(shot.length_m, 5.123456789);
    assert_eq!(report.observations[1].correction, [0.; 3]);
    assert_ne!(report.observations[1].residual, [0.; 3]);
}

#[test]
fn unresolved_rows_never_cross_files_even_if_later_stations_are_reachable() {
    let mut input = survey(
        "ABCD",
        &[
            (0, 1, 1., 0.),
            (2, 3, 1., 0.),
            (1, 2, 2., 0.),
            (2, 3, 3., 0.),
        ],
    );
    input.options.file_ends = Some(vec![2, 2, 4]);
    let report = solve(input);
    assert_eq!(report.sources[1].disposition, Disposition::Unresolved);
    assert_eq!(report.diagnostics.unresolved, 1);
    assert_eq!(report.status, CompassStatus::Partial);
    assert!(report.missing_stations.is_empty());
    assert!(report.cycles.is_empty());
    near(point(&report, "D")[1], 6.);
}

#[test]
fn disconnected_rows_do_not_generate_floating_anchors() {
    let mut input = survey("YXBA", &[(2, 3, 2., 0.), (0, 1, 5., 0.)]);
    input.initial_positions.fill([99.; 3]);
    let report = solve(input);
    assert_eq!(report.status, CompassStatus::Partial);
    assert_eq!(report.coordinates.len(), 2);
    assert_eq!(report.missing_stations.len(), 2);
    assert_eq!(point(&report, "B"), [0.; 3]);
    near(point(&report, "A")[1], 2.);
}

#[test]
fn split_control_axes_apply_explicit_elevations_before_depth_fallback() {
    let mut input = survey("ABC", &[(0, 1, 2., 0.), (1, 2, 2., 0.)]);
    input.controls = vec![
        ("yx".into(), 0, vec![1, 0], vec![3., 1.]),
        ("z".into(), 0, vec![2], vec![7.]),
        ("xy".into(), 2, vec![0, 1], vec![4., 5.]),
    ];
    input.options.fix_control_depths = true;
    input.initial_positions[0][2] = -15.;
    input.initial_positions[2][2] = -4.;
    input.options.file_ends = Some(vec![1, 2]);
    input.options.control_files = Some(vec![0, 0, 1]);
    let report = solve(input);
    assert_eq!(point(&report, "A"), [1., 3., 7.]);
    assert_eq!(point(&report, "C"), [4., 5., -4.]);
    assert_eq!(report.cycles.len(), 1);
}

#[test]
fn equivalences_expand_aliases_after_closure_without_losing_source_ids() {
    let mut input = survey("ABC", &[(0, 1, 2., 0.), (1, 2, 1., 180.)]);
    input
        .relationships
        .push(("loop".into(), "equivalent".into(), 0, 2, [0.; 3]));
    let report = solve(input);
    assert_eq!(point(&report, "A"), point(&report, "C"));
    assert_eq!(report.cycles.len(), 1);
    assert_eq!(report.sources[0].id.0.as_ref(), "m0");
    assert_eq!(report.sources[1].id.0.as_ref(), "m1");
    near(point(&report, "B")[1], 4. / 3.);
}

#[test]
fn forward_secondary_is_opt_in_and_quality_does_not_reweight_lengths() {
    let mut input = survey("AB", &[(0, 1, 4., 350.), (1, 0, 6., 180.)]);
    input.measurements[0].6 = Some(10.);
    input.measurements[0].7 = 1000.;
    assert!(point(&solve(input.clone()), "B")[0] < 0.);
    input.options.average_azimuths = true;
    let report = solve(input);
    near(point(&report, "B")[0], 0.);
    near(point(&report, "B")[1], 4.8);
}

#[test]
fn scaled_projection_handles_underflow_overflow_and_negative_vertical() {
    for length_m in [1e-200, 1., 1e200] {
        let mut input = survey("AB", &[(0, 1, 1., 0.)]);
        input.measurements[0].3 = length_m;
        input.measurements[0].5 = -length_m / 2.;
        let [_, n, z] = point(&solve(input), "B");
        assert!((n / length_m - 3_f64.sqrt() / 2.).abs() < 1e-14);
        assert!((z / length_m + 0.5).abs() < 1e-14);
    }
}

#[test]
fn exact_original_dip_can_disambiguate_zero_length_measurements() {
    let mut input = survey("AB", &[(0, 1, 0., 150.)]);
    let recovered = solve(input.clone());
    assert_eq!(recovered.sources[0].source.inclination_deg, 0.);
    input.options.inclination_deg.insert("m0".into(), -47.);
    let report = solve(input);
    assert_eq!(report.sources[0].source.inclination_deg, -47.);
    assert_eq!(point(&report, "B"), [0.; 3]);
}

#[test]
fn large_finite_score_beyond_original_bound_stays_unselected() {
    let report = solve(survey("AB", &[(0, 1, 1e150, 0.), (1, 0, 1., 0.)]));
    assert_eq!(report.cycles[0].outcome, Outcome::Unselected);
    assert_eq!(report.cycles[0].selection, None);
    assert_eq!(report.diagnostics.unselected, 1);
    assert_eq!(report.status, CompassStatus::Partial);
    assert!(report.sources.iter().all(|s| s.status == 0));
}

#[test]
fn generated_triangles_distribute_each_axis_in_original_source_orientation() {
    // N, reversed W and vertical up form a residual [b,a,c]. Vary lengths
    // and all nonempty eligibility masks without relying on a polar oracle.
    let mut seed = 0x5c4820_u32;
    for mask in (1..8).cycle().take(140) {
        let lengths: [f64; 3] = std::array::from_fn(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from(1 + (seed >> 24)) / 8.
        });
        let [a, b, c] = lengths;
        let mut input = survey("ABC", &[(0, 1, a, 0.), (2, 1, b, 270.), (2, 0, c, 90.)]);
        input.measurements[2].5 = c * FT;
        let eligible = |i: usize| (mask & (1 << i)) != 0;
        input.options.protected_indices = (0..3).filter(|&i| !eligible(i)).collect();
        let denominator: f64 = (0..3).filter(|&i| eligible(i)).map(|i| lengths[i]).sum();
        let report = solve(input);
        near(report.cycles[0].denominator_m.unwrap(), denominator);
        assert!(report.sources[1].reversed);
        for (i, row) in report.observations.iter().enumerate() {
            assert_eq!(report.sources[i].adjusted, eligible(i));
            let signed = if i == 1 { lengths[i] } else { -lengths[i] };
            let weight = if eligible(i) {
                signed / denominator
            } else {
                0.
            };
            for (v, error) in row.correction.into_iter().zip([b, a, c]) {
                near(v, weight * error);
            }
        }
    }
}

#[test]
fn switch_options_on_the_same_owned_spatial_survey() {
    let input = rectangle(19., false).with_options(LoopClosureOptions {
        mode: "spatial".into(),
        algorithm: LoopClosureAlgorithm::LseReducedPcg,
        weighting: "independent_cartesian".into(),
        method: "least_squares".into(),
        sigma_m: 1.,
        weight_cap: 10.,
        sigma_length_m: 0.05,
        sigma_azimuth_deg: 1.,
        average_azimuths: false,
        anchor_floating: false,
        preserve_centroids: false,
        fix_control_depths: false,
        max_iterations: 1000,
        absolute_tolerance: 1e-12,
        relative_tolerance: 1e-13,
    });
    let control = SolveControl::default();
    let gaussian = prepare_loop_closure(input.clone(), &control)
        .unwrap()
        .solve(None, &control)
        .unwrap();
    gaussian.require_converged().unwrap();
    let sequential = solve(input.with_options(CompassOptions::default()));
    sequential.require_converged().unwrap();
    near(gaussian.observations[0].correction[1], -0.25);
    near(sequential.observations[0].correction[1], -10. / 59.);
}

#[test]
fn repeated_and_concurrent_solves_share_immutable_evidence_after_cancellation() {
    let mut input = rectangle(19., true);
    input.options.merge_measurements = true;
    let cancelled = SolveControl::default();
    cancelled.cancel();
    assert!(matches!(
        compass::prepare(input.clone(), &cancelled),
        Err(Error::Incomplete(Termination::Cancelled))
    ));
    let prepared = compass::prepare(input.clone(), &SolveControl::default()).unwrap();
    let evidence = serde_json::to_string(&input).unwrap();
    input.measurements[0].3 = 0.;
    assert_eq!(serde_json::to_string(prepared.input()).unwrap(), evidence);
    let encode = || {
        prepared
            .solve(&SolveControl::default())
            .unwrap()
            .to_json()
            .unwrap()
    };
    let expected = encode();
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..6).map(|_| scope.spawn(encode)).collect();
        assert!(matches!(
            prepared.solve(&cancelled),
            Err(Error::Incomplete(Termination::Cancelled))
        ));
        for worker in workers {
            assert_eq!(worker.join().unwrap(), expected);
        }
    });
    assert_eq!(encode(), expected);
    assert_eq!(serde_json::to_string(prepared.input()).unwrap(), evidence);
}

#[test]
fn deep_forest_closes_without_recursive_walks() {
    const N: usize = 32_768;
    let mut input = CompassInput {
        station_ids: (0..N).map(|i| i.to_string()).collect(),
        initial_positions: vec![[0.; 3]; N],
        source_order: (0..N).rev().collect(),
        controls: vec![],
        relationships: vec![],
        measurements: (1..N)
            .map(|i| (i.to_string(), i - 1, i, FT, 0., 0., None, 1., false))
            .collect(),
        options: CompassOptions::default(),
    };
    input.measurements.push((
        "tie".into(),
        N - 1,
        0,
        (N - 1) as f64 * FT,
        180.,
        0.,
        None,
        1.,
        false,
    ));
    let report = solve(input);
    assert_eq!(report.coordinates.len(), N);
    assert_eq!(report.diagnostics.tree_edges, N - 1);
    assert_eq!(report.diagnostics.locked, N);
    assert_eq!(report.cycles.len(), 1);
    near(report.cycles[0].denominator_m.unwrap(), (2 * N - 2) as f64);
}

#[test]
fn invalid_constraints_and_indexed_metadata_are_rejected_during_preparation() {
    #[track_caller]
    fn rejects(change: impl FnOnce(&mut CompassInput)) {
        let mut input = rectangle(19., false);
        change(&mut input);
        assert!(matches!(
            compass::prepare(input, &SolveControl::default()),
            Err(Error::Validation(_))
        ));
    }
    rejects(|p| p.measurements[0].8 = true);
    rejects(|p| p.measurements[0].7 = f64::NAN);
    rejects(|p| p.measurements[0].3 = -1.);
    rejects(|p| p.measurements[0].5 = 4.);
    rejects(|p| p.options.sigmas.length_m = -1.);
    rejects(|p| p.options.sigmas.inclination_deg = f64::INFINITY);
    rejects(|p| p.options.sigmas.azimuth_deg = f64::NAN);
    rejects(|p| p.options.protected_indices = vec![0, 0]);
    rejects(|p| p.options.excluded_indices = vec![4]);
    rejects(|p| p.options.file_ends = Some(vec![3, 2, 4]));
    rejects(|p| p.options.file_ends = Some(vec![3]));
    rejects(|p| p.options.control_files = Some(vec![]));
    rejects(|p| p.options.control_files = Some(vec![1]));
    rejects(|p| {
        p.options.file_ends = Some(vec![1, 4]);
        p.options.control_files = Some(vec![1]);
    });
    rejects(|p| {
        p.options.inclination_deg.insert("m0".into(), 10.);
    });
    rejects(|p| {
        p.options.inclination_deg.insert("unknown".into(), 0.);
    });
    rejects(|p| {
        p.controls[0].2.pop();
        p.controls[0].3.pop();
    });
    rejects(|p| p.controls[0].2 = vec![0, 1, 1]);
    rejects(|p| {
        p.relationships
            .push(("tie".into(), "equivalent".into(), 0, 2, [0.; 3]));
        fix(p, 2, [1., 2., 3.]);
    });
    rejects(|p| {
        p.relationships
            .push(("tie".into(), "hard_offset".into(), 0, 2, [1.; 3]));
    });
}

#[test]
fn compact_configuration_rejects_backend_fields_and_unknown_modes() {
    let mut value = serde_json::to_value(rectangle(19., false)).unwrap();
    value["options"] = serde_json::json!({"method": "compass"});
    let compact: CompassInput = serde_json::from_value(value.clone()).unwrap();
    assert_eq!(compact.options.ranking, Ranking::Absolute);
    assert_eq!(compact.options.sigmas, Sigmas::default());
    for invalid in [
        serde_json::json!({"method": "compass", "max_iterations": 100}),
        serde_json::json!({"method": "compass", "mode": "horizontal"}),
        serde_json::json!({"method": "compass", "ranking": "unknown"}),
        serde_json::json!({"method": "least_squares"}),
    ] {
        value["options"] = invalid;
        assert!(serde_json::from_value::<CompassInput>(value.clone()).is_err());
    }
}

#[test]
fn equivalent_axis_controls_use_the_x_stations_initial_depth_in_either_order() {
    for reverse in [false, true] {
        let mut input = survey("AB", &[]);
        input
            .relationships
            .push(("tie".into(), "equivalent".into(), 0, 1, [0.; 3]));
        input.controls = vec![
            ("y".into(), 0, vec![1], vec![2.]),
            ("x".into(), 1, vec![0], vec![1.]),
        ];
        if reverse {
            input.controls.reverse();
        }
        input.initial_positions[0][2] = 3.;
        input.initial_positions[1][2] = 4.;
        input.options.fix_control_depths = true;
        let report = solve(input);
        assert_eq!(point(&report, "A"), [1., 2., 4.]);
        assert_eq!(point(&report, "B"), [1., 2., 4.]);
    }
}
