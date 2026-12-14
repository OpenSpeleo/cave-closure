//! Source identity and historical endpoint merging are independent projections.
use super::{
    CompassPrepared, Method, Polar, Ranking, Sigmas,
    adjustment::Run,
    numerics::{METRES_PER_FOOT, forward},
};
use crate::{
    Coordinate, Error, Frame, FrameKind, LengthUnit, ObservationId, ObservationResult, Point,
    SolveControl, StationId, finite,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Completion of requested survey coverage and adjustment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum CompassStatus {
    /// All requested stations reached and all discovered cycles adjusted.
    Converged,
    /// The procedure finished with missing stations, rows or loop adjustments.
    Partial,
}

/// Role of an original observation in the arrival forest.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Disposition {
    /// Introduced one station.
    Tree,
    /// Established one fundamental cycle.
    Closing,
    /// Omitted by the caller's exclusion flag.
    Excluded,
    /// Both endpoints denote the same known station.
    SelfObservation,
    /// Still unreachable at the end of the source file.
    Unresolved,
}

/// Outcome of a discovered cycle, independent of later cycles.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Outcome {
    /// Applied the frozen residual to all eligible records.
    Adjusted,
    /// All members were locked or protected.
    NoEligible,
    /// Eligible records had zero total length.
    ZeroLength,
    /// The decoded driver encountered a negative eligible total.
    NegativeDenominator,
    /// Outside the strict selection bound or previously processed.
    Unselected,
}

/// Polar measurement in the public metre and degree units.
#[derive(Clone, Copy, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Measurement {
    /// Clockwise from North.
    pub bearing_deg: f64,
    /// Slope length.
    pub length_m: f64,
    /// Positive upward from horizontal.
    pub inclination_deg: f64,
}
impl Measurement {
    fn finite(self) -> bool {
        finite([self.bearing_deg, self.length_m, self.inclination_deg])
    }
}

/// Per-source evidence in original row order.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Source {
    /// Original observation identity.
    pub id: ObservationId,
    /// Insertion outcome.
    pub disposition: Disposition,
    /// Internal tree direction opposes the input direction.
    pub reversed: bool,
    /// The original insertion narrowed angles and deferred this row.
    pub suspended: bool,
    /// Final COMP32 status byte.
    pub status: u8,
    /// Received an adjustment, including a zero correction.
    pub adjusted: bool,
    /// Final internal polar record for a tree or closing observation.
    pub internal: Option<Measurement>,
    /// Identity-preserving result in source orientation.
    pub source: Measurement,
    /// Optional endpoint-based writer projection before decimal formatting.
    pub merged: Option<Measurement>,
}

/// One loop in discovery order. Failed steps have no adjustment residuals.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Cycle {
    /// Source observation that closed this cycle.
    pub closing: ObservationId,
    /// Canonical input station index, absent between distinct fixed roots.
    pub ancestor_index: Option<usize>,
    /// Initial score in square metres, metres or dimensionless units respectively.
    pub score: f64,
    /// Residual before any loop was processed.
    pub initial_residual_m: Point,
    /// Zero-based processing order, absent for skipped loops.
    pub selection: Option<usize>,
    /// Total eligible length, absent if no eligible set was measured.
    pub denominator_m: Option<f64>,
    /// Current residual frozen for the adjustment.
    pub residual_before_m: Option<Point>,
    /// Residual immediately after this adjustment.
    pub residual_after_m: Option<Point>,
    /// Result of this loop's processing.
    pub outcome: Outcome,
}

/// Counts and effective ranking parameters for a completed pass.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompassDiagnostics {
    /// Selected ordering rule.
    pub ranking: Ranking,
    /// Effective uncertainties.
    pub sigmas: Sigmas,
    /// Requested station identities including aliases.
    pub stations: usize,
    /// Input measurement count.
    pub observations: usize,
    /// Measured parent edges.
    pub tree_edges: usize,
    /// Fundamental cycles.
    pub discovered: usize,
    /// Selected cycles, including failures.
    pub processed: usize,
    /// Successfully adjusted cycles.
    pub adjusted: usize,
    /// Source measurements carrying protection.
    pub protected: usize,
    /// Explicitly excluded source rows.
    pub excluded: usize,
    /// Measurements adjusted and locked by this solve.
    pub locked: usize,
    /// Selected cycles with zero denominator.
    pub zero_length: usize,
    /// Selected cycles with no eligible records or negative denominator.
    pub unadjustable: usize,
    /// Rows unresolved at the end of their file.
    pub unresolved: usize,
    /// Discovered cycles skipped by selection.
    pub unselected: usize,
    /// Adaptations and coverage limitations.
    pub warnings: Vec<String>,
}

/// Complete COMPASS result, separately versioned from Gaussian interchange.
#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompassReport {
    /// Serialized result family.
    pub method: Method,
    /// Version within this result family.
    #[schemars(range(min = 1, max = 1))]
    pub schema_version: u32,
    /// True once all selectable cycles have been processed.
    pub completed: bool,
    /// Coverage and adjustment outcome.
    pub status: CompassStatus,
    /// Local ENU frame.
    pub frame: Frame,
    /// Resolved coordinates sorted by original identity.
    pub coordinates: Vec<Coordinate>,
    /// Station residual and actual applied change for each participating row.
    pub observations: Vec<ObservationResult>,
    /// Requested identities without positions.
    pub missing_stations: Vec<StationId>,
    /// Dispositions of every original measurement.
    pub sources: Vec<Source>,
    /// Summary of every discovered cycle.
    pub cycles: Vec<Cycle>,
    /// Counts and effective options.
    pub diagnostics: CompassDiagnostics,
}

impl CompassReport {
    /// Require full coverage and successful adjustment of every cycle.
    pub fn require_converged(&self) -> Result<&Self, CompassStatus> {
        if self.completed && self.status == CompassStatus::Converged {
            Ok(self)
        } else {
            Err(CompassStatus::Partial)
        }
    }

    fn check_finite(&self) -> Result<(), Error> {
        let s = self.diagnostics.sigmas;
        if !finite([s.length_m, s.azimuth_deg, s.inclination_deg])
            || self.coordinates.iter().any(|v| !finite(v.value))
            || self
                .observations
                .iter()
                .any(|v| !finite(v.correction) || !finite(v.residual))
            || self.sources.iter().any(|s| {
                !s.source.finite()
                    || !s.internal.is_none_or(Measurement::finite)
                    || !s.merged.is_none_or(Measurement::finite)
            })
            || self.cycles.iter().any(|c| {
                !c.score.is_finite()
                    || !finite(c.initial_residual_m)
                    || !c.denominator_m.is_none_or(f64::is_finite)
                    || !c.residual_before_m.is_none_or(finite)
                    || !c.residual_after_m.is_none_or(finite)
            })
        {
            return Err(Error::Numerical("nonfinite COMPASS result".into()));
        }
        Ok(())
    }

    /// Serialize the complete method-specific report with finite numbers.
    pub fn to_json(&self) -> Result<String, Error> {
        self.check_finite()?;
        Ok(serde_json::to_string(self)?)
    }
}

fn metres(point: Point) -> Point {
    point.map(|f| f * METRES_PER_FOOT)
}

// A writer replacement can select a different source row. Keep its identity
// through orientation changes so untouched metre lengths remain exact.
#[derive(Clone, Copy)]
pub(super) enum Projection {
    Original(usize),
    Forward(usize),
    Reversed(usize),
}

impl Projection {
    pub(super) fn resolve(self, prepared: &CompassPrepared, run: &Run) -> (usize, Polar) {
        match self {
            Self::Original(i) => (i, prepared.original[i]),
            Self::Forward(i) => (i, run.records[i]),
            Self::Reversed(i) => (i, run.records[i].reverse()),
        }
    }
}

impl CompassPrepared {
    pub(super) fn merged_rows(
        &self,
        run: &Run,
        control: &SolveControl,
    ) -> Result<Vec<Projection>, Error> {
        let g = &self.forest;
        let mut replacements = BTreeMap::new();
        for c in &g.closing {
            control.check_cancelled()?;
            replacements
                .entry((c.from, c.to))
                .or_insert(Projection::Forward(c.record));
        }
        // Orient directly from the internal tree, even for reversed input.
        // Two reversals can incorrectly turn an observable 360 into zero.
        for (i, node) in g.nodes.iter().enumerate() {
            control.check_cancelled()?;
            if let Some(p) = node.parent
                && run.adjusted[node.record]
            {
                replacements.insert((p, i), Projection::Forward(node.record));
                replacements.insert((i, p), Projection::Reversed(node.record));
            }
        }
        let mut merged = Vec::with_capacity(self.original.len());
        for (i, row) in self.input.measurements.iter().enumerate() {
            control.check_cancelled()?;
            let pair = g.lookup[row.1].zip(g.lookup[row.2]);
            merged.push(
                pair.and_then(|key| replacements.get(&key).copied())
                    .unwrap_or(Projection::Original(i)),
            );
        }
        Ok(merged)
    }

    pub(super) fn report(&self, run: Run, control: &SolveControl) -> Result<CompassReport, Error> {
        let input = &self.input;
        let options = &input.options;
        let g = &self.forest;
        let station_id = |i: usize| StationId::from(input.station_ids[i].as_str());
        let position = |i: usize| {
            g.nodes[i]
                .fix
                .map_or_else(|| metres(run.positions[i]), |f| self.fixes[f].metres)
        };
        let mut coordinates = Vec::with_capacity(input.station_ids.len());
        let mut missing_stations = Vec::new();
        for &i in &self.identities.stations {
            let node = g.lookup[i];
            control.check_cancelled()?;
            let station = station_id(i);
            if let Some(n) = node {
                coordinates.push(Coordinate {
                    station,
                    value: position(n),
                });
            } else {
                missing_stations.push(station);
            }
        }

        let measurement = |projection: Projection| {
            let (i, shot) = projection.resolve(self, &run);
            Measurement {
                bearing_deg: shot.bearing,
                length_m: if run.adjusted[i] {
                    shot.length * METRES_PER_FOOT
                } else {
                    input.measurements[i].3
                },
                inclination_deg: shot.dip,
            }
        };
        let mut sources = Vec::with_capacity(self.original.len());
        let mut locked = 0;
        let mut unresolved = 0;
        let mut tree_edges = 0;
        for (i, row) in input.measurements.iter().enumerate() {
            control.check_cancelled()?;
            let id = ObservationId::from(row.0.as_str());
            let disposition = g.disposition[i];
            unresolved += usize::from(disposition == Disposition::Unresolved);
            tree_edges += usize::from(disposition == Disposition::Tree);
            let participating = matches!(disposition, Disposition::Tree | Disposition::Closing);
            let reversed = g.reversed[i];
            let adjusted = run.adjusted[i];
            let source = if adjusted && reversed {
                Projection::Reversed(i)
            } else if adjusted || disposition == Disposition::Closing {
                Projection::Forward(i)
            } else {
                Projection::Original(i)
            };
            locked += usize::from(adjusted);
            sources.push(Source {
                id,
                disposition,
                reversed,
                suspended: g.suspended[i],
                status: run.statuses[i],
                adjusted,
                internal: participating.then(|| measurement(Projection::Forward(i))),
                source: measurement(source),
                merged: run.merged.as_ref().map(|v| measurement(v[i])),
            });
        }
        let mut observations = Vec::with_capacity(tree_edges + g.closing.len());
        for &i in &self.identities.measurements {
            control.check_cancelled()?;
            let item = &sources[i];
            if item.internal.is_none() {
                continue;
            }
            let row = &input.measurements[i];
            let id = item.id.clone();

            let from = position(g.lookup[row.1].unwrap());
            let to = position(g.lookup[row.2].unwrap());
            let measured = metres(forward(self.original[i]));
            let residual = std::array::from_fn(|a| to[a] - from[a] - measured[a]);
            let correction = if item.adjusted {
                let (before, after) = (forward(g.records[i]), forward(run.records[i]));
                let sign = if item.reversed { -1.0 } else { 1.0 };
                metres(std::array::from_fn(|a| sign * (after[a] - before[a])))
            } else {
                [0.0; 3]
            };
            observations.push(ObservationResult {
                id,
                correction,
                residual,
            });
        }
        let mut selection = vec![None; g.closing.len()];
        for (i, &index) in self.order.iter().enumerate() {
            control.check_cancelled()?;
            selection[index] = Some(i);
        }
        let mut cycles = Vec::with_capacity(g.closing.len());
        let mut adjusted = 0;
        let mut zero_length = 0;
        for (i, c) in g.closing.iter().enumerate() {
            control.check_cancelled()?;
            let initial = &self.initial[i];
            let score = match options.ranking {
                Ranking::Absolute => initial.score * METRES_PER_FOOT * METRES_PER_FOOT,
                Ranking::Percent => initial.score * METRES_PER_FOOT,
                Ranking::StandardDeviation => initial.score,
            };
            let step = selection[i].map(|j| &run.steps[j]);
            let outcome = step.map_or(Outcome::Unselected, |s| s.outcome);
            adjusted += usize::from(outcome == Outcome::Adjusted);
            zero_length += usize::from(outcome == Outcome::ZeroLength);
            cycles.push(Cycle {
                closing: sources[c.record].id.clone(),
                ancestor_index: c.ancestor.map(|n| g.nodes[n].station),
                score,
                initial_residual_m: metres(initial.residual),
                selection: selection[i],
                denominator_m: step
                    .filter(|s| s.outcome != Outcome::NoEligible)
                    .map(|s| s.denominator * METRES_PER_FOOT),
                residual_before_m: step.and_then(|s| s.before).map(metres),
                residual_after_m: step.and_then(|s| s.after).map(metres),
                outcome,
            });
        }
        let status = if adjusted == cycles.len() && unresolved == 0 && missing_stations.is_empty() {
            CompassStatus::Converged
        } else {
            CompassStatus::Partial
        };
        let mut warnings = Vec::new();
        if !input.relationships.is_empty() {
            warnings.push("Explicit station equivalences were contracted before discovery".into());
        }
        if status == CompassStatus::Partial {
            warnings.push("COMPASS finished with incomplete coverage or failed cycles".into());
        }
        let diagnostics = CompassDiagnostics {
            ranking: options.ranking,
            sigmas: options.sigmas,
            stations: input.station_ids.len(),
            observations: sources.len(),
            tree_edges,
            discovered: cycles.len(),
            processed: run.steps.len(),
            adjusted,
            protected: options.protected_indices.len(),
            excluded: options.excluded_indices.len(),
            locked,
            zero_length,
            unadjustable: run.steps.len() - adjusted - zero_length,
            unresolved,
            unselected: cycles.len() - run.steps.len(),
            warnings,
        };
        let report = CompassReport {
            method: Method::Compass,
            schema_version: 1,
            completed: true,
            status,
            frame: Frame {
                kind: FrameKind::LocalEnu,
                length_unit: LengthUnit::Metres,
                provenance: vec!["COMP32 sequential adjustment of interpreted measurements".into()],
            },
            coordinates,
            observations,
            missing_stations,
            sources,
            cycles,
            diagnostics,
        };
        report.check_finite()?;
        control.check_cancelled()?;
        Ok(report)
    }
}
