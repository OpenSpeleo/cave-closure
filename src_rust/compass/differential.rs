//! Saved COMP32 observations. The optional importer labels predictions supplied
//! by the Python reconstruction separately from the original driver outputs.
use super::{
    CompassInput, CompassOptions, CompassPrepared, Disposition, Error, Outcome, Point, Polar,
    Ranking, Sigmas, SolveControl, adjustment::Run, forest, numerics, prepare, prepare_decoded,
};
use serde::Deserialize;
use std::collections::{BTreeMap, BTreeSet};

const METRES_PER_FOOT: f64 = 0.3048;
// The source thresholds are absolute in each original dimension, not metres.
type Tolerance = (&'static str, f64);
const FEET: Tolerance = ("ft", 1e-10);
const SQUARE_FEET: Tolerance = ("ft²", 1e-10);
const DEGREES: Tolerance = ("deg", 1e-10);
const RATIO: Tolerance = ("ratio", 1e-10);
type Triple = [String; 3];

fn number(s: &str) -> f64 {
    s.parse().unwrap()
}

fn triple(row: &Triple) -> Point {
    row.each_ref().map(|s| number(s))
}

fn polar([bearing, length, dip]: Point) -> Polar {
    Polar {
        bearing,
        length,
        dip,
    }
}

#[derive(Deserialize)]
struct Corpus {
    schema_version: usize,
    binary_sha256: String,
    fpcw: String,
    metres_per_foot: String,
    tolerance: String,
    cases: BTreeMap<String, Case>,
    decimal_probes: Vec<[String; 2]>,
    variance_sigmas: Triple,
    variance_probes: Vec<[Triple; 2]>,
    correction_probes: Vec<Correction>,
}

#[derive(Deserialize)]
struct Correction {
    negative: bool,
    shot: Triple,
    residual: Triple,
    denominator: String,
    polar: Triple,
    enu: Triple,
}

#[derive(Deserialize)]
struct Case {
    input: Survey,
    sigmas: Triple,
    graph: Graph,
    runs: BTreeMap<String, Expected>,
    derived: Derived,
}

#[derive(Deserialize)]
struct Survey {
    shots: Vec<[String; 5]>,
    fixed: BTreeMap<String, Triple>,
    fixed_order: Vec<String>,
    control_files: Vec<usize>,
    file_ends: Vec<usize>,
    initial_status_bytes: Vec<u8>,
    excluded_indices: Vec<usize>,
}

#[derive(Deserialize)]
struct Graph {
    names: Vec<String>,
    parents: Vec<isize>,
    endpoints: Vec<[usize; 2]>,
    #[serde(flatten)]
    records: Snapshot,
}

#[derive(Deserialize)]
struct Snapshot {
    tree_shots: Vec<Triple>,
    tree_statuses: Vec<u8>,
    closing_shots: Vec<Triple>,
    closing_statuses: Vec<u8>,
}

#[derive(Deserialize)]
struct Expected {
    ancestors: Vec<isize>,
    scores: Vec<String>,
    initial_residuals: Vec<Triple>,
    order: Vec<usize>,
    denominators: Vec<String>,
    residuals_before: Vec<Option<Triple>>,
    #[serde(flatten)]
    records: Snapshot,
    tree_vectors: Vec<Triple>,
    closing_vectors: Vec<Triple>,
    stations: BTreeMap<String, Triple>,
    merge: Vec<Triple>,
    decimal_fields: Vec<[String; 3]>,
}

#[derive(Deserialize)]
struct Derived {
    tree_indices: Vec<usize>,
    closing_indices: Vec<usize>,
    reversed_indices: Vec<usize>,
    suspended_indices: Vec<usize>,
    unresolved_indices: Vec<usize>,
    same_station_indices: Vec<usize>,
    members: Vec<Vec<isize>>,
    eligible: BTreeMap<String, Vec<Vec<isize>>>,
}

impl Case {
    fn request(&self, ranking: Ranking) -> CompassInput {
        let survey = &self.input;
        let mut names: BTreeSet<_> = survey.fixed.keys().cloned().collect();
        for [a, b, ..] in &survey.shots {
            names.extend([a.clone(), b.clone()]);
        }
        // Use a station permutation independent of the expected forest.
        let station_ids: Vec<_> = names.into_iter().collect();
        let index = |name| station_ids.binary_search(name).unwrap();
        let measurements = survey
            .shots
            .iter()
            .enumerate()
            .map(|(i, [a, b, l, az, dip])| {
                let length = number(l) * METRES_PER_FOOT;
                let dz = length * number(dip).to_radians().sin();
                (
                    i.to_string(),
                    index(a),
                    index(b),
                    length,
                    number(az),
                    dz,
                    None,
                    1.,
                    false,
                )
            })
            .collect();
        assert_eq!(survey.control_files.len(), survey.fixed.len());
        assert_eq!(survey.fixed_order.len(), survey.fixed.len());
        let controls = survey
            .fixed_order
            .iter()
            .map(|name| {
                let xyz = triple(&survey.fixed[name]).map(|v| v * METRES_PER_FOOT);
                (
                    format!("fix-{name}"),
                    index(name),
                    vec![0, 1, 2],
                    xyz.to_vec(),
                )
            })
            .collect();
        assert_eq!(survey.initial_status_bytes.len(), survey.shots.len());
        let protected_indices = survey
            .initial_status_bytes
            .iter()
            .enumerate()
            .filter_map(|(i, &status)| {
                assert!(matches!(status, 0 | 0x80));
                (status == 0x80).then_some(i)
            })
            .collect();
        let [length_ft, azimuth_deg, inclination_deg] = triple(&self.sigmas);
        CompassInput {
            initial_positions: vec![[0.; 3]; station_ids.len()],
            source_order: (0..station_ids.len()).rev().collect(),
            station_ids,
            measurements,
            controls,
            relationships: vec![],
            options: CompassOptions {
                ranking,
                sigmas: Sigmas {
                    length_m: length_ft * METRES_PER_FOOT,
                    azimuth_deg,
                    inclination_deg,
                },
                protected_indices,
                excluded_indices: survey.excluded_indices.clone(),
                file_ends: Some(survey.file_ends.clone()),
                control_files: Some(survey.control_files.clone()),
                merge_measurements: true,
                ..Default::default()
            },
        }
    }

    fn decoded(&self, input: &CompassInput, control: &SolveControl) -> CompassPrepared {
        let shots = self
            .input
            .shots
            .iter()
            .map(|[_, _, l, az, dip]| polar([number(az), number(l), number(dip)]))
            .collect();
        let fixes = self
            .input
            .fixed_order
            .iter()
            .enumerate()
            .map(|(i, name)| {
                (
                    self.input.control_files[i],
                    input.controls[i].1,
                    triple(&self.input.fixed[name]),
                )
            })
            .collect();
        prepare_decoded(input.clone(), shots, fixes, triple(&self.sigmas), control).unwrap()
    }
}

// Unpadded fixed decimal fields only. Scale the integer significand exactly,
// then round the binary fraction half away from zero. Scaling the float first
// would round 2.675 to 267.5 and produce the wrong final digit.
fn decimal(x: f64) -> String {
    assert!(x.abs() < 1e16);
    let bits = x.abs().to_bits();
    let shift = (bits >> 52) as i32 - 1023 - 52;
    let scaled = u128::from((bits & ((1 << 52) - 1)) | (1 << 52)) * 100;
    let cents = if shift >= 0 {
        scaled << shift
    } else if shift <= -128 {
        0 // Includes zero and every subnormal.
    } else {
        (scaled + (1 << (-shift - 1))) >> -shift
    };
    let sign = if x < 0. && cents != 0 { "-" } else { "" };
    format!("{sign}{}.{:02}", cents / 100, cents % 100)
}

#[derive(Default)]
struct Statistics {
    context: String,
    maximum: BTreeMap<String, f64>,
    runs: usize,
    selections: usize,
    successful: usize,
    zero: usize,
    negative: usize,
    unavailable: usize,
    positions: usize,
    fields: usize,
}

impl Statistics {
    fn compare(&mut self, field: &str, (unit, tolerance): Tolerance, actual: f64, expected: f64) {
        let difference = (actual - expected).abs();
        assert!(
            difference.is_finite() && difference <= tolerance,
            "{} {field} ({unit}): {actual} != {expected}, delta {difference:e}",
            self.context
        );
        let peak = self.maximum.entry(format!("{field} ({unit})")).or_default();
        *peak = peak.max(difference);
    }

    fn point(&mut self, field: &str, value: Point, expected: &Triple) {
        for (v, target) in value.into_iter().zip(triple(expected)) {
            self.compare(field, FEET, v, target);
        }
    }

    fn shot(&mut self, field: &str, shot: Polar, expected: &Triple, internal: bool) {
        let [az, length, dip] = triple(expected);
        let bearing = if internal {
            shot.bearing - ((shot.bearing - az) / 360.).round() * 360.
        } else {
            shot.bearing
        };
        self.compare(&format!("{field} bearing"), DEGREES, bearing, az);
        self.compare(&format!("{field} length"), FEET, shot.length, length);
        self.compare(&format!("{field} dip"), DEGREES, shot.dip, dip);
    }

    fn probes(&mut self, corpus: &Corpus) {
        self.context = "direct probes".into();
        assert_eq!(corpus.decimal_probes.len(), 54);
        for [value, expected] in &corpus.decimal_probes {
            assert_eq!(decimal(number(value)), *expected, "{value}");
        }
        assert_eq!(corpus.variance_probes.len(), 4);
        for [shot, expected] in &corpus.variance_probes {
            let mut slots = [0.; 3];
            numerics::variance(
                &mut slots,
                polar(triple(shot)),
                triple(&corpus.variance_sigmas),
            );
            for (slot, target) in slots.into_iter().rev().zip(triple(expected)) {
                self.compare("variance slot", SQUARE_FEET, slot, target);
            }
        }
        assert_eq!(corpus.correction_probes.len(), 2);
        for probe in &corpus.correction_probes {
            let shot = numerics::correct(
                polar(triple(&probe.shot)),
                triple(&probe.residual),
                number(&probe.denominator),
                if probe.negative { 1. } else { -1. },
            );
            self.shot("direct correction", shot, &probe.polar, true);
            self.point("direct ENU", numerics::forward(shot), &probe.enu);
        }
    }

    fn graph(&mut self, forest: &forest::Forest, input: &CompassInput, case: &Case) {
        let graph = &case.graph;
        let derived = &case.derived;
        let n = input.measurements.len();
        let v = forest.nodes.len();
        let c = forest.closing.len();
        assert_eq!(graph.names.len(), v);
        assert_eq!(graph.parents.len(), v);
        assert_eq!(graph.endpoints.len(), c);
        assert_eq!(graph.records.tree_statuses.len(), v);
        assert_eq!(graph.records.tree_shots.len(), v);
        assert_eq!(graph.records.closing_statuses.len(), c);
        assert_eq!(graph.records.closing_shots.len(), c);
        assert_eq!(derived.members.len(), c);
        assert_eq!(derived.closing_indices.len(), c);
        assert_eq!(forest.disposition.len(), n);
        assert_eq!(forest.suspended.len(), n);
        assert_eq!(forest.reversed.len(), n);
        let mut tree = Vec::new();
        for (i, node) in forest.nodes.iter().enumerate() {
            assert_eq!(
                input.station_ids[node.station], graph.names[i],
                "{}",
                self.context
            );
            let parent = match node.parent {
                Some(p) => p as isize,
                None if node.fix.is_some() => -2,
                None => -1,
            };
            assert_eq!(parent, graph.parents[i], "{}", self.context);
            if node.record < n {
                tree.push(node.record);
                assert_eq!(forest.disposition[node.record], Disposition::Tree);
            }
            assert_eq!(forest.statuses[node.record], graph.records.tree_statuses[i]);
            self.shot(
                "initial tree",
                forest.records[node.record],
                &graph.records.tree_shots[i],
                true,
            );
        }
        assert_eq!(tree, derived.tree_indices, "{}", self.context);
        for (i, edge) in forest.closing.iter().enumerate() {
            assert_eq!([edge.from, edge.to], graph.endpoints[i], "{}", self.context);
            assert_eq!(edge.record, derived.closing_indices[i], "{}", self.context);
            assert_eq!(forest.disposition[edge.record], Disposition::Closing);
            assert_eq!(
                forest.statuses[edge.record],
                graph.records.closing_statuses[i]
            );
            self.shot(
                "initial closing",
                forest.records[edge.record],
                &graph.records.closing_shots[i],
                true,
            );
            let members: Vec<_> = forest
                .members(i)
                .map(|(record, sign)| {
                    assert!(sign == -1. || sign == 1.);
                    (record as isize + 1) * sign as isize
                })
                .collect();
            assert_eq!(members, derived.members[i], "{}", self.context);
        }
        for i in 0..n {
            assert_eq!(forest.statuses[i], case.input.initial_status_bytes[i]);
            assert_eq!(forest.suspended[i], derived.suspended_indices.contains(&i));
            assert_eq!(forest.reversed[i], derived.reversed_indices.contains(&i));
            for (disposition, indices) in [
                (Disposition::Excluded, &case.input.excluded_indices),
                (Disposition::Unresolved, &derived.unresolved_indices),
                (Disposition::SelfObservation, &derived.same_station_indices),
            ] {
                assert_eq!(forest.disposition[i] == disposition, indices.contains(&i));
            }
        }
    }

    fn check(&mut self, prepared: &CompassPrepared, input: &CompassInput, case: &Case, mode: &str) {
        let forest = &prepared.forest;
        self.graph(forest, input, case);
        let expected = &case.runs[mode];
        let eligible = &case.derived.eligible[mode];
        let c = forest.closing.len();
        assert_eq!(prepared.initial.len(), c);
        assert_eq!(expected.ancestors.len(), c);
        assert_eq!(expected.initial_residuals.len(), c);
        assert_eq!(expected.scores.len(), c);
        assert_eq!(prepared.order, expected.order, "{}", self.context);
        let unit = match mode {
            "absolute" => SQUARE_FEET,
            "percent" => FEET,
            "standard_deviation" => RATIO,
            _ => unreachable!(),
        };
        for (i, initial) in prepared.initial.iter().enumerate() {
            let ancestor = forest.closing[i].ancestor.map_or(-2, |a| a as isize);
            assert_eq!(ancestor, expected.ancestors[i], "{}", self.context);
            self.compare(mode, unit, initial.score, number(&expected.scores[i]));
            self.point(
                "initial residual",
                initial.residual,
                &expected.initial_residuals[i],
            );
        }

        let run = prepared.run(&SolveControl::default()).unwrap();
        self.decisions(forest, &run, expected, eligible);
        self.results(prepared, &run, expected, case);
        self.runs += 1;
        self.selections += run.steps.len();
        self.positions += run.positions.len();
    }

    fn public_report(&mut self, p: &CompassPrepared, expected: &Expected) {
        let report = p.solve(&SolveControl::default()).unwrap();
        assert_eq!(report.coordinates.len(), expected.stations.len());
        for (position, (name, xyz)) in report.coordinates.iter().zip(&expected.stations) {
            assert_eq!(position.station.0.as_ref(), name);
            self.point(
                "reported station",
                position.value.map(|x| x / METRES_PER_FOOT),
                xyz,
            );
        }
        let (unit, scale) = match report.diagnostics.ranking {
            Ranking::Absolute => (SQUARE_FEET, METRES_PER_FOOT * METRES_PER_FOOT),
            Ranking::Percent => (FEET, METRES_PER_FOOT),
            Ranking::StandardDeviation => (RATIO, 1.0),
        };
        assert_eq!(report.cycles.len(), expected.order.len());
        for (selection, &i) in expected.order.iter().enumerate() {
            let cycle = &report.cycles[i];
            assert_eq!(cycle.selection, Some(selection));
            self.compare(
                "reported score",
                unit,
                cycle.score / scale,
                number(&expected.scores[i]),
            );
            let denominator = number(&expected.denominators[selection]);
            let outcome = if denominator < 0. {
                Outcome::NoEligible
            } else if denominator == 0. {
                Outcome::ZeroLength
            } else {
                Outcome::Adjusted
            };
            assert_eq!(cycle.outcome, outcome);
        }
        assert_eq!(report.sources.len(), expected.merge.len());
        for (source, want) in report.sources.iter().zip(&expected.merge) {
            let m = source.merged.unwrap();
            self.shot(
                "reported merge",
                Polar {
                    bearing: m.bearing_deg,
                    length: m.length_m / METRES_PER_FOOT,
                    dip: m.inclination_deg,
                },
                want,
                false,
            );
        }
    }

    fn decisions(
        &mut self,
        forest: &forest::Forest,
        run: &Run,
        expected: &Expected,
        eligible: &[Vec<isize>],
    ) {
        assert_eq!(run.steps.len(), expected.order.len());
        assert_eq!(run.steps.len(), expected.denominators.len());
        assert_eq!(run.steps.len(), expected.residuals_before.len());
        assert_eq!(run.steps.len(), eligible.len());
        let mut flags = forest.statuses.clone();
        let mut adjusted = vec![false; forest.disposition.len()];
        for (i, step) in run.steps.iter().enumerate() {
            let indices: Vec<_> = eligible[i].iter().map(|j| j.unsigned_abs() - 1).collect();
            assert_eq!(step.eligible, indices, "{} step {i}", self.context);
            let denominator = number(&expected.denominators[i]);
            if indices.is_empty() {
                assert_eq!(step.denominator, -1.);
                assert_eq!(denominator, -1.);
                assert_eq!(step.outcome, Outcome::NoEligible);
                self.unavailable += 1;
            } else {
                self.compare("eligible denominator", FEET, step.denominator, denominator);
                assert_eq!(
                    step.denominator.partial_cmp(&0.),
                    denominator.partial_cmp(&0.)
                );
                if denominator == 0. {
                    assert_eq!(step.outcome, Outcome::ZeroLength);
                    self.zero += 1;
                } else if denominator < 0. {
                    assert_eq!(step.outcome, Outcome::NegativeDenominator);
                    self.negative += 1;
                } else {
                    assert_eq!(step.outcome, Outcome::Adjusted);
                }
            }
            let closing = forest.closing[expected.order[i]].record;
            assert_eq!(step.after.is_some(), denominator > 0.);
            match (step.before, &expected.residuals_before[i]) {
                (Some(actual), Some(target)) => {
                    assert!(denominator > 0.);
                    self.point("current residual", actual, target);
                    for j in indices {
                        assert_eq!(flags[j], 0);
                        flags[j] |= 1;
                        adjusted[j] = true;
                    }
                    flags[closing] |= 1;
                    self.successful += 1;
                }
                (None, None) => {
                    assert!(denominator <= 0.);
                    flags[closing] |= if denominator < 0. { 0x41 } else { 0x21 };
                }
                _ => panic!("{} wrong failure position at {i}", self.context),
            }
        }
        assert_eq!(run.statuses, flags, "{}", self.context);
        assert_eq!(run.adjusted, adjusted, "{}", self.context);
    }

    fn results(&mut self, p: &CompassPrepared, run: &Run, expected: &Expected, case: &Case) {
        let forest = &p.forest;
        let v = forest.nodes.len();
        let c = forest.closing.len();
        let records = &expected.records;
        assert_eq!(expected.stations.len(), v);
        assert_eq!(run.positions.len(), v);
        assert_eq!(records.tree_statuses.len(), v);
        assert_eq!(records.tree_shots.len(), v);
        assert_eq!(expected.tree_vectors.len(), v);
        assert_eq!(records.closing_statuses.len(), c);
        assert_eq!(records.closing_shots.len(), c);
        assert_eq!(expected.closing_vectors.len(), c);
        for (i, node) in forest.nodes.iter().enumerate() {
            let shot = run.records[node.record];
            assert_eq!(run.statuses[node.record], records.tree_statuses[i]);
            self.shot("final tree", shot, &records.tree_shots[i], true);
            self.point(
                "tree ENU",
                numerics::forward(shot),
                &expected.tree_vectors[i],
            );
            self.point(
                "station",
                run.positions[i],
                &expected.stations[&case.graph.names[i]],
            );
        }
        for (i, edge) in forest.closing.iter().enumerate() {
            let shot = run.records[edge.record];
            assert_eq!(run.statuses[edge.record], records.closing_statuses[i]);
            self.shot("final closing", shot, &records.closing_shots[i], true);
            self.point(
                "closing ENU",
                numerics::forward(shot),
                &expected.closing_vectors[i],
            );
        }
        let merged = run.merged.as_ref().unwrap();
        assert_eq!(merged.len(), case.input.shots.len());
        assert_eq!(merged.len(), expected.merge.len());
        assert_eq!(merged.len(), expected.decimal_fields.len());
        for (i, &projection) in merged.iter().enumerate() {
            let (_, shot) = projection.resolve(p, run);
            self.shot("merged", shot, &expected.merge[i], false);
            let fields = [shot.bearing, shot.length, shot.dip].map(decimal);
            assert_eq!(
                fields, expected.decimal_fields[i],
                "{} row {i}",
                self.context
            );
            self.fields += 3;
        }
    }

    fn report(&self, label: &str) {
        println!(
            "{label}: {} runs, {} selections ({} adjusted, {} zero, {} negative, {} unavailable), {} positions, {} fields",
            self.runs,
            self.selections,
            self.successful,
            self.zero,
            self.negative,
            self.unavailable,
            self.positions,
            self.fields
        );
        for (field, delta) in &self.maximum {
            println!("  {field}: {delta:e}");
        }
    }
}

#[test]
fn driver_parity() {
    let corpus: Corpus =
        serde_json::from_str(include_str!("../../tests/fixtures/compass.reference.json")).unwrap();
    assert_eq!(corpus.schema_version, 1);
    assert_eq!(
        corpus.binary_sha256,
        "c278385376cad979abff600ef37a29980c28b4b5017e5b054818859111f1a8b5"
    );
    assert_eq!(corpus.fpcw, "0x37f");
    assert_eq!(number(&corpus.metres_per_foot), METRES_PER_FOOT);
    assert_eq!(number(&corpus.tolerance), 1e-10);
    assert_eq!(corpus.cases.len(), 50);
    let mut decoded = Statistics::default();
    let mut adapted = Statistics::default();
    let mut rejected = 0;
    let control = SolveControl::default();
    decoded.probes(&corpus);
    for (name, case) in &corpus.cases {
        assert_eq!(case.runs.len(), 3);
        for (mode, ranking) in [
            ("absolute", Ranking::Absolute),
            ("percent", Ranking::Percent),
            ("standard_deviation", Ranking::StandardDeviation),
        ] {
            let input = case.request(ranking);
            decoded.context = format!("decoded {name}/{mode}");
            decoded.check(&case.decoded(&input, &control), &input, case, mode);
            let public = prepare(input.clone(), &control);
            if name == "negative" {
                assert!(matches!(public, Err(Error::Validation(_))));
                rejected += 1;
            } else {
                adapted.context = format!("adapted {name}/{mode}");
                let prepared = public.unwrap();
                adapted.check(&prepared, &input, case, mode);
                adapted.public_report(&prepared, &case.runs[mode]);
            }
        }
    }
    assert_eq!(decoded.runs, 150);
    assert_eq!(decoded.selections, 447);
    assert_eq!(decoded.successful, 407);
    assert_eq!(
        (decoded.zero, decoded.negative, decoded.unavailable),
        (9, 3, 28)
    );
    assert_eq!(decoded.positions, 735);
    assert_eq!(decoded.fields, 3114);
    assert_eq!(adapted.runs, 147);
    assert_eq!(adapted.selections, 444);
    assert_eq!(adapted.positions, 729);
    assert_eq!(adapted.fields, 3096);
    assert_eq!(rejected, 3);
    decoded.report("Decoded ft, including negative lengths and direct probes");
    adapted.report("Measurement rows in m, compared in original units");
}
