//! COMP32 sequential closure for interpreted spatial survey measurements.
//!
//! The measurement sequence determines discovery and therefore adjustment
//! order. Supply exact fixes in local ENU metres. Missing connectivity and
//! failed loops are explicit outcomes in [CompassReport].
//!
//! ```
//! use cave_closure::{compass::{self, CompassInput}, SolveControl};
//! let control = SolveControl::default();
//! let input = CompassInput {
//!     station_ids: vec!["A".into(), "B".into()],
//!     measurements: vec![("ab".into(), 0, 1, 3., 0., 0., None, 1., false)],
//!     initial_positions: vec![[0.; 3]; 2], source_order: vec![0, 1],
//!     relationships: vec![], controls: vec![], options: Default::default(),
//! };
//! let prepared = compass::prepare(input, &control)?;
//! let report = prepared.solve(&control)?;
//! assert!(report.require_converged().is_ok());
//! # Ok::<(), cave_closure::Error>(())
//! ```
mod adjustment;
#[cfg(test)]
mod differential;
mod forest;
mod numerics;
mod report;
#[cfg(test)]
mod tests;

use crate::{
    Error, Point, SolveControl, finite, invalid,
    loop_closure::{self, MeasurementInput},
};
use adjustment::Initial;
use forest::Forest;
use numerics::{METRES_PER_FOOT, Polar};
pub use report::*;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// Survey data in the same row format as [loop_closure::LoopClosureInput].
pub type CompassInput = MeasurementInput<CompassOptions>;

/// Discriminator for serialized COMPASS requests and results.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    /// Sequential COMP32 adjustment.
    #[default]
    Compass,
}

/// Ranking of unadjusted loops. Every score is computed exactly once.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Ranking {
    /// Squared ENU misclosure.
    #[default]
    Absolute,
    /// Squared misclosure divided by ordinary loop length.
    Percent,
    /// Squared misclosure divided by accumulated variance.
    StandardDeviation,
}

/// Independent measurement uncertainties for standard-deviation ranking.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Sigmas {
    /// Length uncertainty in metres.
    #[schemars(range(min = 0))]
    pub length_m: f64,
    /// Bearing uncertainty in degrees.
    #[schemars(range(min = 0))]
    pub azimuth_deg: f64,
    /// Inclination uncertainty in degrees.
    #[schemars(range(min = 0))]
    pub inclination_deg: f64,
}
impl Default for Sigmas {
    fn default() -> Self {
        Self {
            length_m: 0.03048,
            azimuth_deg: 2.0,
            inclination_deg: 2.0,
        }
    }
}

/// Complete method-specific configuration. Row and file indices are zero-based.
#[derive(Default, Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompassOptions {
    /// Required method discriminator on the wire.
    pub method: Method,
    /// Static ordering criterion.
    #[serde(default)]
    pub ranking: Ranking,
    /// Effective length, azimuth and inclination uncertainties.
    #[serde(default)]
    pub sigmas: Sigmas,
    /// Average forward-oriented primary and secondary bearings.
    #[serde(default)]
    pub average_azimuths: bool,
    /// Complete an XY fix using that station's initial Z.
    #[serde(default)]
    pub fix_control_depths: bool,
    /// Source rows that enter residuals but cannot receive corrections.
    #[serde(default)]
    pub protected_indices: Vec<usize>,
    /// Source rows omitted from discovery and retained in the output.
    #[serde(default)]
    pub excluded_indices: Vec<usize>,
    /// Nondecreasing exclusive source offsets ending at the row count.
    #[serde(default)]
    pub file_ends: Option<Vec<usize>>,
    /// File of insertion per original control row. Defaults to the first file.
    #[serde(default)]
    pub control_files: Option<Vec<usize>>,
    /// Authoritative dips by observation ID, consistent with vertical displacement.
    #[serde(default)]
    pub inclination_deg: BTreeMap<String, f64>,
    /// Include the historical endpoint-based write-back projection.
    #[serde(default)]
    pub merge_measurements: bool,
}

/// Validated immutable evidence, arrival forest and initial loop selection.
/// Each solve allocates independent working records and status bytes.
pub struct CompassPrepared {
    input: CompassInput,
    original: Vec<Polar>,
    identities: loop_closure::IdentityOrder,
    forest: Forest,
    fixes: Vec<Fix>,
    initial: Vec<Initial>,
    order: Vec<usize>,
}

impl CompassPrepared {
    /// Inspect the owned request, including original identities and explicit options.
    pub fn input(&self) -> &CompassInput {
        &self.input
    }

    /// Process all selectable loops once. Check [CompassReport::require_converged]
    /// when unresolved sources or unadjustable loops should fail the operation.
    pub fn solve(&self, control: &SolveControl) -> Result<CompassReport, Error> {
        let run = self.run(control)?;
        self.report(run, control)
    }
}

struct Fix {
    file: usize,
    station: usize,
    metres: Point,
    feet: Point,
}

fn controls(
    input: &CompassInput,
    roots: &[usize],
    control: &SolveControl,
) -> Result<Vec<Fix>, Error> {
    struct PartialFix {
        x_station: usize,
        file: usize,
        values: [Option<f64>; 3],
    }
    let options = &input.options;
    let files = options.file_ends.as_ref().map_or(1, Vec::len);
    let mut stations = BTreeMap::new();
    let mut ordered = Vec::new();
    for (i, (_, station, axes, values)) in input.controls.iter().enumerate() {
        control.check_cancelled()?;
        let file = options.control_files.as_ref().map_or(0, |f| f[i]);
        if file >= files {
            return Err(invalid("COMPASS control file index out of range"));
        }
        let canonical = roots[*station];
        let partial = stations.entry(canonical).or_insert_with(|| {
            ordered.push(canonical);
            PartialFix {
                x_station: *station,
                file,
                values: [None; 3],
            }
        });
        if partial.file != file {
            return Err(invalid("COMPASS cannot split a station fix across files"));
        }
        for (&axis, &value) in axes.iter().zip(values) {
            if axis == 0 {
                partial.x_station = *station;
            }
            if partial.values[axis].replace(value).is_some() {
                return Err(invalid("repeated or conflicting COMPASS control axis"));
            }
        }
    }
    let mut fixes = Vec::with_capacity(ordered.len());
    for station in ordered {
        control.check_cancelled()?;
        let partial = &stations[&station];
        let [x, y, mut z] = partial.values;
        if options.fix_control_depths && z.is_none() {
            z = Some(input.initial_positions[partial.x_station][2]);
        }
        let (Some(x), Some(y), Some(z)) = (x, y, z) else {
            return Err(invalid(
                "COMPASS requires complete XYZ fixes or XY with fix_control_depths",
            ));
        };
        let metres = [x, y, z];
        let feet = metres.map(|m| m / METRES_PER_FOOT);
        if !finite(feet) {
            return Err(invalid("COMPASS control outside feet range"));
        }
        fixes.push(Fix {
            file: partial.file,
            station,
            metres,
            feet,
        });
    }
    fixes.sort_by_key(|f| f.file);
    Ok(fixes)
}

fn validate_metadata(input: &CompassInput, control: &SolveControl) -> Result<(), Error> {
    let n = input.measurements.len();
    let options = &input.options;
    if input.controls.len() > loop_closure::MAX_ROWS
        || input.relationships.len() > loop_closure::MAX_ROWS
        || options.protected_indices.len() > n
        || options.excluded_indices.len() > n
        || options.inclination_deg.len() > n
        || options
            .file_ends
            .as_ref()
            .is_some_and(|v| v.len() > loop_closure::MAX_ROWS)
    {
        return Err(invalid("COMPASS metadata exceeds input resource limits"));
    }
    if let Some(ends) = &options.file_ends
        && (ends.last() != Some(&n) || !ends.is_sorted())
    {
        return Err(invalid(
            "COMPASS file ends must be nondecreasing and cover every row",
        ));
    }
    if options
        .control_files
        .as_ref()
        .is_some_and(|f| f.len() != input.controls.len())
    {
        return Err(invalid("COMPASS expects one file index per control row"));
    }
    let mut ids = BTreeSet::new();
    for (id, _, axes, _) in &input.controls {
        control.check_cancelled()?;
        if id.is_empty() || !ids.insert(id) || axes.len() > 3 {
            return Err(invalid("invalid COMPASS control identity or axes"));
        }
    }
    ids.clear();
    for (id, kind, _, _, value) in &input.relationships {
        control.check_cancelled()?;
        if id.is_empty() || !ids.insert(id) || kind != "equivalent" || *value != [0.; 3] {
            return Err(invalid(
                "COMPASS only supports uniquely identified station equivalences with zero displacement, not hard offsets",
            ));
        }
    }
    Ok(())
}

/// Prepare a spatial survey using the original row order. Ordinary roots start
/// at the local origin. Only explicit controls create fixed roots.
pub fn prepare(input: CompassInput, control: &SolveControl) -> Result<CompassPrepared, Error> {
    control.check_cancelled()?;
    validate_metadata(&input, control)?;
    let identities = loop_closure::validate_survey(&input, true, control)?;
    let roots =
        loop_closure::equivalent_roots(input.station_ids.len(), &input.relationships, control)?;
    let fixes = controls(&input, &roots, control)?;
    let opt = &input.options;
    let s = opt.sigmas;
    let sigmas = [
        s.length_m / METRES_PER_FOOT,
        s.azimuth_deg,
        s.inclination_deg,
    ];
    if !finite(sigmas) || sigmas.iter().any(|&v| v < 0.0) {
        return Err(invalid("COMPASS sigmas must be finite and nonnegative"));
    }
    let mut original = Vec::with_capacity(input.measurements.len());
    let mut supplied = 0;
    for (id, _, _, length, bearing, up, secondary, quality, offset) in &input.measurements {
        control.check_cancelled()?;
        if *offset {
            return Err(invalid(
                "COMPASS does not support hard offsets. Use a measured row or a station equivalence",
            ));
        }
        if !quality.is_finite() {
            return Err(invalid("COMPASS measurement quality must be finite"));
        }
        let inclination = opt.inclination_deg.get(id).copied();
        supplied += usize::from(inclination.is_some());
        let dip = numerics::inclination(*length, *up, inclination)?;
        let bearing = loop_closure::interpreted_bearing(*bearing, *secondary, opt.average_azimuths);
        original.push(
            Polar {
                bearing,
                length: length / METRES_PER_FOOT,
                dip,
            }
            .checked()?,
        );
    }
    if supplied != opt.inclination_deg.len() {
        return Err(invalid("unknown COMPASS inclination measurement ID"));
    }
    build(input, original, fixes, roots, sigmas, identities, control)
}

fn build(
    input: CompassInput,
    original: Vec<Polar>,
    fixes: Vec<Fix>,
    roots: Vec<usize>,
    sigmas: [f64; 3],
    identities: loop_closure::IdentityOrder,
    control: &SolveControl,
) -> Result<CompassPrepared, Error> {
    let forest = Forest::discover(&input, &original, &fixes, &roots, control)?;
    let (initial, order) = forest.rank(input.options.ranking, sigmas, control)?;
    control.check_cancelled()?;
    Ok(CompassPrepared {
        input,
        original,
        forest,
        fixes,
        initial,
        order,
        identities,
    })
}

// Only the independent oracle may bypass public row conversion and validation.
#[cfg(test)]
fn prepare_decoded(
    input: CompassInput,
    shots: Vec<Polar>,
    fixes: Vec<(usize, usize, Point)>,
    sigmas: [f64; 3],
    control: &SolveControl,
) -> Result<CompassPrepared, Error> {
    let roots = (0..input.station_ids.len()).collect();
    let fixes = fixes
        .into_iter()
        .map(|(file, station, feet)| Fix {
            file,
            station,
            feet,
            metres: feet.map(|f| f * METRES_PER_FOOT),
        })
        .collect();
    let identities = loop_closure::identity_order(&input, control)?;
    build(input, shots, fixes, roots, sigmas, identities, control)
}
