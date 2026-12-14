use crate::*;
use pyo3::{
    exceptions::{PyRuntimeError, PyValueError},
    prelude::*,
    types::{PyBool, PyDict, PyMapping, PyString},
};
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pyfunction, gen_stub_pymethods};
use std::{
    sync::{Arc, mpsc},
    time::Duration,
};

pyo3_stub_gen::create_exception!(cave_closure._native, ValidationError, PyValueError);
pyo3_stub_gen::create_exception!(cave_closure._native, SolveError, PyRuntimeError);
pyo3_stub_gen::create_exception!(cave_closure._native, IncompleteResultError, SolveError);

fn error(e: Error) -> PyErr {
    match e {
        Error::Validation(_) | Error::Json(_) => ValidationError::new_err(e.to_string()),
        Error::Incomplete(_) => IncompleteResultError::new_err(e.to_string()),
        _ => SolveError::new_err(e.to_string()),
    }
}
#[gen_stub_pymethods]
#[pymethods]
impl LoopClosureAlgorithm {
    #[staticmethod]
    fn variants() -> Vec<Self> {
        Self::ALL.to_vec()
    }

    #[getter]
    fn name(&self) -> &'static str {
        self.as_str()
    }
}

#[gen_stub_pyclass]
#[pyclass(frozen, module = "cave_closure._native")]
struct CancellationToken {
    inner: SolveControl,
}
#[gen_stub_pymethods]
#[pymethods]
impl CancellationToken {
    #[new]
    fn new() -> Self {
        Self {
            inner: SolveControl::default(),
        }
    }
    fn cancel(&self) {
        self.inner.cancel();
    }
    #[getter]
    fn cancelled(&self) -> bool {
        self.inner.is_cancelled()
    }
}

fn check_compass_iterations(limit: Option<usize>) -> Result<(), Error> {
    if limit.is_some() {
        return Err(invalid("COMPASS does not accept max_iterations"));
    }
    Ok(())
}

enum PreparedInner {
    Standard(Box<PreparedProblem>),
    L1(Box<l1::L1Prepared>),
    LoopClosurePreparation(loop_closure::LoopClosurePreparation),
    Compass(Box<compass::CompassPrepared>),
}
impl PreparedInner {
    fn solve(
        &self,
        max_iterations: Option<usize>,
        control: &SolveControl,
    ) -> Result<ReportInner, Error> {
        let report = match self {
            Self::Standard(p) => p.solve(
                &SolveConfig {
                    max_iterations: max_iterations.unwrap_or(10000),
                    ..Default::default()
                },
                &mut Workspace::default(),
                control,
            ),
            Self::LoopClosurePreparation(p) => p.solve(max_iterations, control),
            Self::L1(p) => p.solve(max_iterations, control),
            Self::Compass(p) => {
                check_compass_iterations(max_iterations)?;
                return p.solve(control).map(ReportInner::Compass);
            }
        }?;
        Ok(ReportInner::Standard(report))
    }
}
#[gen_stub_pyclass]
#[pyclass(frozen, module = "cave_closure._native")]
struct Prepared {
    inner: Arc<PreparedInner>,
}
#[gen_stub_pymethods]
#[pymethods]
impl Prepared {
    /// Inspect owned inputs, including ordered COMPASS measurements and options.
    /// Independent instrument axes each have their own entry.
    fn normalized_json(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        let sources: Vec<&NormalizedProblem> = match self.inner.as_ref() {
            PreparedInner::Standard(p) => vec![p.normalized_problem()],
            PreparedInner::L1(p) => return p.input_json().map(|s| vec![s]).map_err(error),
            PreparedInner::Compass(p) => {
                return py
                    .detach(|| serde_json::to_string(p.input()))
                    .map(|s| vec![s])
                    .map_err(|e| error(e.into()));
            }
            PreparedInner::LoopClosurePreparation(
                loop_closure::LoopClosurePreparation::Standard(p),
            ) => {
                vec![p.normalized_problem()]
            }
            PreparedInner::LoopClosurePreparation(loop_closure::LoopClosurePreparation::Axes {
                axes,
                ..
            }) => axes.iter().map(|p| p.normalized_problem()).collect(),
            PreparedInner::LoopClosurePreparation(loop_closure::LoopClosurePreparation::Graph(
                graph,
            )) => {
                let source = graph.normalized_problem().map_err(error)?;
                return serde_json::to_string(&source)
                    .map(|s| vec![s])
                    .map_err(|e| error(e.into()));
            }
        };
        sources
            .into_iter()
            .map(|p| serde_json::to_string(p).map_err(|e| error(e.into())))
            .collect()
    }
    #[pyo3(signature=(*, max_iterations=None, cancellation=None))]
    fn solve(
        &self,
        py: Python<'_>,
        max_iterations: Option<usize>,
        cancellation: Option<&CancellationToken>,
    ) -> PyResult<Report> {
        let prepared = Arc::clone(&self.inner);
        run_worker(py, cancellation, move |control| {
            prepared.solve(max_iterations, &control)
        })
        .map(|inner| Report { inner })
    }
}
fn run_worker<T: Send + 'static>(
    py: Python<'_>,
    cancellation: Option<&CancellationToken>,
    operation: impl FnOnce(SolveControl) -> Result<T, Error> + Send + 'static,
) -> PyResult<T> {
    let control = cancellation.map_or_else(SolveControl::default, |c| c.inner.clone());
    let worker_control = control.clone();
    let (sender, mut receiver) = mpsc::sync_channel(1);
    let worker = std::thread::Builder::new()
        .spawn(move || {
            let _ = sender.send(operation(worker_control));
        })
        .map_err(|e| PyRuntimeError::new_err(format!("could not start solver worker: {e}")))?;
    let result = loop {
        let (returned, event) = py.detach(move || {
            let event = receiver.recv_timeout(Duration::from_millis(20));
            (receiver, event)
        });
        receiver = returned;
        match event {
            Ok(result) => break result,
            Err(mpsc::RecvTimeoutError::Timeout) => {
                if let Err(signal) = py.check_signals() {
                    control.cancel();
                    py.detach(|| {
                        let _ = worker.join();
                    });
                    return Err(signal);
                }
            }
            Err(mpsc::RecvTimeoutError::Disconnected) => {
                return Err(PyRuntimeError::new_err("solver worker failed"));
            }
        }
    };
    py.detach(|| worker.join())
        .map_err(|_| PyRuntimeError::new_err("solver worker panicked"))?;
    py.check_signals()?;
    result.map_err(error)
}

fn required<'py>(map: &Bound<'py, PyDict>, name: &str) -> PyResult<Bound<'py, PyAny>> {
    map.get_item(name)?
        .ok_or_else(|| ValidationError::new_err(format!("missing {name}")))
}

macro_rules! field {
    ($map:expr,$name:literal) => {
        required($map, $name)?.extract()?
    };
}

enum MeasurementRequest {
    Linear(loop_closure::LoopClosureInput),
    Compass(compass::CompassInput),
}
impl MeasurementRequest {
    fn prepare(self, control: &SolveControl) -> Result<PreparedInner, Error> {
        match self {
            Self::Linear(input) => loop_closure::prepare_loop_closure(input, control)
                .map(PreparedInner::LoopClosurePreparation),
            Self::Compass(input) => compass::prepare(input, control)
                .map(Box::new)
                .map(PreparedInner::Compass),
        }
    }
}

// PyO3's generic Vec extraction reserves the reported length before checking
// a single item. Bound both the reservation and the iterator, including for
// indexable Python objects without a length (or with a misleading length).
fn bounded_sequence<'py, T>(
    value: &Bound<'py, PyAny>,
    limit: usize,
    convert: impl Fn(&Bound<'py, PyAny>) -> PyResult<T>,
) -> PyResult<Vec<T>> {
    if value.is_instance_of::<PyString>()
        || value.is_instance_of::<PyMapping>()
        || !value.hasattr("__getitem__")?
    {
        return Err(ValidationError::new_err("expected a survey sequence"));
    }
    let count = value.hasattr("__len__")?.then(|| value.len()).transpose()?;
    if count.is_some_and(|n| n > limit) {
        return Err(ValidationError::new_err(
            "survey sequence row limit exceeded",
        ));
    }
    let mut rows = Vec::with_capacity(count.unwrap_or_default());
    for item in value.try_iter()? {
        let item = item?;
        if Some(rows.len()) == count {
            return Err(ValidationError::new_err("survey sequence changed length"));
        }
        if rows.len() == limit {
            return Err(ValidationError::new_err(
                "survey sequence row limit exceeded",
            ));
        }
        rows.push(convert(&item)?);
    }
    if count.is_some_and(|n| rows.len() != n) {
        return Err(ValidationError::new_err("survey sequence changed length"));
    }
    Ok(rows)
}

fn measurement_input<O>(
    input: &Bound<'_, PyDict>,
    options: O,
    axis_limit: usize,
) -> PyResult<loop_closure::MeasurementInput<O>> {
    use loop_closure::{MAX_ROWS, MAX_STATIONS};
    let get = |name| required(input, name);
    Ok(loop_closure::MeasurementInput {
        station_ids: bounded_sequence(&get("station_ids")?, MAX_STATIONS, |v| v.extract())?,
        measurements: bounded_sequence(&get("measurements")?, MAX_ROWS, |v| v.extract())?,
        initial_positions: bounded_sequence(&get("initial_positions")?, MAX_STATIONS, |v| {
            v.extract()
        })?,
        controls: bounded_sequence(&get("controls")?, MAX_ROWS, |row| {
            let (id, station, axes, values): (String, usize, Bound<'_, PyAny>, Bound<'_, PyAny>) =
                row.extract()?;
            let axes = bounded_sequence(&axes, axis_limit, |v| v.extract())?;
            let values = bounded_sequence(&values, axis_limit, |v| v.extract())?;
            Ok((id, station, axes, values))
        })?,
        relationships: bounded_sequence(&get("relationships")?, MAX_ROWS, |v| v.extract())?,
        source_order: bounded_sequence(&get("source_order")?, MAX_STATIONS, |v| v.extract())?,
        options,
    })
}

fn compass_indices(value: &Bound<'_, PyAny>) -> PyResult<Vec<usize>> {
    bounded_sequence(value, loop_closure::MAX_ROWS, compass_number)
}

// Python bool is an int subclass. Accept numeric protocols, but never silently
// turn flags into indices, uncertainties or angles.
fn compass_number<'py, T: FromPyObjectOwned<'py>>(value: &Bound<'py, PyAny>) -> PyResult<T> {
    if value.is_instance_of::<PyBool>() {
        return Err(ValidationError::new_err(
            "expected a numeric COMPASS option, got a boolean",
        ));
    }
    value.extract().map_err(Into::into)
}

fn compass_options(options: &Bound<'_, PyDict>) -> PyResult<compass::CompassOptions> {
    let mut config = compass::CompassOptions::default();
    // Extraction can run Python code. Iterate a shallow snapshot so even a
    // reentrant change to the caller's keys cannot invalidate the iterator.
    for (key, value) in options.copy()?.iter() {
        let key: String = key.extract()?;
        match key.as_str() {
            "method" => {} // Already selected by loop_closure_input.
            "ranking" => {
                let ranking: String = value.extract()?;
                config.ranking = serde_json::from_value(ranking.into())
                    .map_err(|e| ValidationError::new_err(e.to_string()))?;
            }
            "sigmas" => {
                let sigmas = value.cast::<PyDict>()?.copy()?;
                if sigmas.len() != 3 {
                    return Err(ValidationError::new_err(
                        "COMPASS sigmas require length_m, azimuth_deg and inclination_deg",
                    ));
                }
                config.sigmas = compass::Sigmas {
                    length_m: compass_number(&required(&sigmas, "length_m")?)?,
                    azimuth_deg: compass_number(&required(&sigmas, "azimuth_deg")?)?,
                    inclination_deg: compass_number(&required(&sigmas, "inclination_deg")?)?,
                };
            }
            "average_azimuths" => config.average_azimuths = value.extract()?,
            "fix_control_depths" => config.fix_control_depths = value.extract()?,
            "merge_measurements" => config.merge_measurements = value.extract()?,
            "protected_indices" => config.protected_indices = compass_indices(&value)?,
            "excluded_indices" => config.excluded_indices = compass_indices(&value)?,
            "file_ends" | "control_files" if value.is_none() => {}
            "file_ends" => config.file_ends = Some(compass_indices(&value)?),
            "control_files" => config.control_files = Some(compass_indices(&value)?),
            "inclination_deg" => {
                let dips = value.cast::<PyDict>()?;
                if dips.len() > loop_closure::MAX_ROWS {
                    return Err(ValidationError::new_err(
                        "COMPASS inclination limit exceeded",
                    ));
                }
                for (id, dip) in dips.copy()?.iter() {
                    config
                        .inclination_deg
                        .insert(id.extract()?, compass_number(&dip)?);
                }
            }
            _ => {
                return Err(ValidationError::new_err(format!(
                    "unexpected COMPASS option {key:?}"
                )));
            }
        }
    }
    Ok(config)
}

fn loop_closure_input(
    input: &Bound<'_, PyDict>,
    max_iterations: Option<usize>,
) -> PyResult<MeasurementRequest> {
    let options = &required(input, "options")?.cast_into::<PyDict>()?;
    let method: String = field!(options, "method");
    if input.len() != 7 || (method != "compass" && options.len() != 15) {
        return Err(ValidationError::new_err(
            "unexpected loop-closure request fields",
        ));
    }
    if method == "compass" {
        check_compass_iterations(max_iterations).map_err(error)?;
        return measurement_input(input, compass_options(options)?, 3)
            .map(MeasurementRequest::Compass);
    }
    let algorithm: String = field!(options, "algorithm");
    let algorithm = serde_json::from_value(serde_json::Value::String(algorithm))
        .map_err(|e| ValidationError::new_err(e.to_string()))?;
    measurement_input(
        input,
        loop_closure::LoopClosureOptions {
            mode: field!(options, "mode"),
            algorithm,
            weighting: field!(options, "weighting"),
            method,
            sigma_m: field!(options, "sigma_m"),
            weight_cap: field!(options, "weight_cap"),
            sigma_length_m: field!(options, "sigma_length_m"),
            sigma_azimuth_deg: field!(options, "sigma_azimuth_deg"),
            average_azimuths: field!(options, "average_azimuths"),
            anchor_floating: field!(options, "anchor_floating"),
            preserve_centroids: field!(options, "preserve_centroids"),
            fix_control_depths: field!(options, "fix_control_depths"),
            max_iterations: field!(options, "max_iterations"),
            absolute_tolerance: field!(options, "absolute_tolerance"),
            relative_tolerance: field!(options, "relative_tolerance"),
        },
        loop_closure::MAX_ROWS,
    )
    .map(MeasurementRequest::Linear)
}
fn l1_input(input: &Bound<'_, PyDict>) -> PyResult<l1::L1Input> {
    let options = &required(input, "options")?.cast_into::<PyDict>()?;
    if input.len() != 5 || options.len() != 5 {
        return Err(ValidationError::new_err("unexpected L1 request fields"));
    }
    Ok(l1::L1Input {
        station_ids: field!(input, "station_ids"),
        observations: field!(input, "observations"),
        initial_positions: field!(input, "initial_positions"),
        anchor_indices: field!(input, "anchor_indices"),
        options: l1::L1Options {
            mode: field!(options, "mode"),
            length_floor_m: field!(options, "length_floor_m"),
            minimum_anchor_count: field!(options, "minimum_anchor_count"),
            deduplicate_edges: field!(options, "deduplicate_edges"),
            max_iterations: field!(options, "max_iterations"),
        },
    })
}

/// Copy and validate an owned inverse-length L1 graph.
#[gen_stub_pyfunction(module = "cave_closure._native")]
#[pyfunction]
fn prepare_l1_loop_closure(
    py: Python<'_>,
    input: &Bound<'_, pyo3::types::PyDict>,
) -> PyResult<Prepared> {
    let input = l1_input(input)?;
    let prepared = py
        .detach(move || l1::prepare_l1_loop_closure(input))
        .map_err(error)?;
    Ok(Prepared {
        inner: Arc::new(PreparedInner::L1(Box::new(prepared))),
    })
}
/// One crossing for validation, LP assembly, HiGHS solves and complete output.
#[gen_stub_pyfunction(module = "cave_closure._native")]
#[pyfunction]
#[pyo3(signature=(input,*,max_iterations=None,cancellation=None))]
fn solve_l1_loop_closure_json(
    py: Python<'_>,
    input: &Bound<'_, pyo3::types::PyDict>,
    max_iterations: Option<usize>,
    cancellation: Option<&CancellationToken>,
) -> PyResult<String> {
    let input = l1_input(input)?;
    let report = run_worker(py, cancellation, move |control| {
        l1::prepare_l1_loop_closure(input)?.solve(max_iterations, &control)
    })?;
    py.detach(move || report.to_json()).map_err(error)
}

/// Copy a measurement request and prepare it on a cancellable Rust worker.
/// For spatial COMPASS closure replace options with {"method": "compass"}.
#[gen_stub_pyfunction(module = "cave_closure._native")]
#[pyfunction]
#[pyo3(signature=(input, *, cancellation=None))]
fn prepare_loop_closure(
    py: Python<'_>,
    input: &Bound<'_, pyo3::types::PyDict>,
    cancellation: Option<&CancellationToken>,
) -> PyResult<Prepared> {
    let input = loop_closure_input(input, None)?;
    let prepared = run_worker(py, cancellation, move |control| {
        let prepared = input.prepare(&control)?;
        control.check_cancelled()?;
        Ok(prepared)
    })?;
    Ok(Prepared {
        inner: Arc::new(prepared),
    })
}
/// Copy, prepare, solve and export the complete result in Rust.
/// COMPASS accepts no iteration limit and reports partial closure explicitly.
#[gen_stub_pyfunction(module = "cave_closure._native")]
#[pyfunction]
#[pyo3(signature=(input, *, max_iterations=None, cancellation=None))]
fn solve_loop_closure_json(
    py: Python<'_>,
    input: &Bound<'_, pyo3::types::PyDict>,
    max_iterations: Option<usize>,
    cancellation: Option<&CancellationToken>,
) -> PyResult<String> {
    let input = loop_closure_input(input, max_iterations)?;
    run_worker(py, cancellation, move |control| {
        let report = input.prepare(&control)?.solve(max_iterations, &control)?;
        let json = report.to_json()?;
        // Preserve the existing linear solver's explicit cancellation report.
        if !matches!(&report, ReportInner::Standard(r) if r.status == Termination::Cancelled) {
            control.check_cancelled()?;
        }
        Ok(json)
    })
}

enum ReportInner {
    Standard(SolveReport),
    Compass(compass::CompassReport),
}
impl ReportInner {
    fn to_json(&self) -> Result<String, Error> {
        match self {
            Self::Standard(report) => report.to_json(),
            Self::Compass(report) => report.to_json(),
        }
    }
}

#[gen_stub_pyclass]
#[pyclass(frozen, module = "cave_closure._native")]
struct Report {
    inner: ReportInner,
}
#[gen_stub_pymethods]
#[pymethods]
impl Report {
    #[getter]
    fn status(&self) -> String {
        match &self.inner {
            ReportInner::Standard(report) => format!("{:?}", report.status),
            ReportInner::Compass(report) => format!("{:?}", report.status),
        }
    }
    #[getter]
    fn coordinates(&self) -> Vec<(String, [f64; 3])> {
        let coordinates = match &self.inner {
            ReportInner::Standard(report) => &report.coordinates,
            ReportInner::Compass(report) => &report.coordinates,
        };
        coordinates
            .iter()
            .map(|c| (c.station.0.to_string(), c.value))
            .collect()
    }
    #[getter]
    fn observations(&self) -> Vec<(String, [f64; 3])> {
        let observations = match &self.inner {
            ReportInner::Standard(report) => &report.observations,
            ReportInner::Compass(report) => &report.observations,
        };
        observations
            .iter()
            .map(|o| (o.id.0.to_string(), o.residual))
            .collect()
    }
    fn require_converged(&self) -> PyResult<()> {
        match &self.inner {
            ReportInner::Standard(report) => report.require_converged().map(|_| ()).map_err(error),
            ReportInner::Compass(report) => {
                report.require_converged().map(|_| ()).map_err(|status| {
                    IncompleteResultError::new_err(format!("incomplete solve: {status:?}"))
                })
            }
        }
    }
    fn to_json(&self, py: Python<'_>) -> PyResult<String> {
        py.detach(|| self.inner.to_json()).map_err(error)
    }
}
#[gen_stub_pyfunction(module = "cave_closure._native")]
#[pyfunction]
#[pyo3(signature=(input, *, algorithm=None, require_control=false, allow_shared_reading_approximation=false, max_stations=1000000, max_observations=4000000))]
fn prepare_json(
    input: &str,
    algorithm: Option<LoopClosureAlgorithm>,
    require_control: bool,
    allow_shared_reading_approximation: bool,
    max_stations: usize,
    max_observations: usize,
) -> PyResult<Prepared> {
    let mut p = json::from_json(input).map_err(error)?;
    if let Some(algorithm) = algorithm {
        p.algorithm = algorithm;
    }
    prepare(
        &p,
        &PrepareOptions {
            require_control,
            allow_shared_reading_approximation,
            max_stations,
            max_observations,
        },
    )
    .map(|inner| Prepared {
        inner: Arc::new(PreparedInner::Standard(Box::new(inner))),
    })
    .map_err(error)
}
type ControlRow = (String, usize, Vec<usize>, Vec<f64>, Option<Vec<Vec<f64>>>);
type RelationshipRow = (String, String, usize, usize, [f64; 3]);
#[gen_stub_pyfunction(module = "cave_closure._native")]
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature=(station_ids, observation_ids, endpoints, displacements, covariances, *, mode, algorithm=LoopClosureAlgorithm::LseReducedPcg, preserved_z=None, controls=vec![], relationships=vec![], reading_ids=None, provenance=vec![], require_control=false, allow_shared_reading_approximation=false))]
fn prepare_arrays(
    station_ids: Vec<String>,
    observation_ids: Vec<String>,
    endpoints: Vec<[usize; 2]>,
    displacements: Vec<[f64; 3]>,
    covariances: Vec<[[f64; 3]; 3]>,
    mode: &str,
    algorithm: LoopClosureAlgorithm,
    preserved_z: Option<Vec<f64>>,
    controls: Vec<ControlRow>,
    relationships: Vec<RelationshipRow>,
    reading_ids: Option<Vec<Vec<String>>>,
    provenance: Vec<String>,
    require_control: bool,
    allow_shared_reading_approximation: bool,
) -> PyResult<Prepared> {
    let n = station_ids.len();
    let m = observation_ids.len();
    if n > loop_closure::MAX_STATIONS
        || m > loop_closure::MAX_ROWS
        || endpoints.len() != m
        || displacements.len() != m
        || covariances.len() != m
        || reading_ids.as_ref().is_some_and(|r| r.len() != m)
    {
        return Err(ValidationError::new_err(
            "inconsistent array lengths or configured input resource limit exceeded",
        ));
    }
    let ids: Vec<StationId> = station_ids
        .iter()
        .map(|s| StationId(s.clone().into()))
        .collect();
    let station = |i: usize| {
        ids.get(i)
            .cloned()
            .ok_or_else(|| ValidationError::new_err("station index out of bounds"))
    };
    let mode = match (mode, preserved_z) {
        ("spatial", None) => LoopClosureMode::Spatial,
        ("horizontal", Some(z)) if z.len() == n => LoopClosureMode::Horizontal {
            preserved_z: ids.iter().cloned().zip(z).collect(),
        },
        _ => {
            return Err(ValidationError::new_err(
                "mode must be spatial or horizontal with a complete preserved_z array",
            ));
        }
    };
    let observations = (0..m)
        .map(|i| {
            Ok(Observation::Displacement {
                id: ObservationId(observation_ids[i].clone().into()),
                from: station(endpoints[i][0])?,
                to: station(endpoints[i][1])?,
                value: displacements[i],
                uncertainty: Uncertainty::Covariance {
                    matrix: covariances[i],
                },
                reading_ids: reading_ids.as_ref().map_or_else(Vec::new, |r| {
                    r[i].iter().map(|s| ReadingId(s.clone().into())).collect()
                }),
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let controls = controls
        .into_iter()
        .map(|(id, i, axes, value, covariance)| {
            let axes = axes
                .into_iter()
                .map(|a| {
                    [Axis::X, Axis::Y, Axis::Z]
                        .get(a)
                        .copied()
                        .ok_or_else(|| ValidationError::new_err("invalid axis"))
                })
                .collect::<PyResult<Vec<_>>>()?;
            Ok(match covariance {
                Some(covariance) => Control::Soft {
                    id,
                    station: station(i)?,
                    axes,
                    value,
                    covariance,
                },
                None => Control::Hard {
                    id,
                    station: station(i)?,
                    axes,
                    value,
                },
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let relationships = relationships
        .into_iter()
        .map(|(id, kind, u, v, value)| {
            let (id, from, to) = (RelationshipId(id.into()), station(u)?, station(v)?);
            Ok(match kind.as_str() {
                "equivalent" => Relationship::Equivalent { id, from, to },
                "hard_offset" => Relationship::HardOffset {
                    id,
                    from,
                    to,
                    value,
                },
                "recorded" => Relationship::Recorded {
                    id,
                    from,
                    to,
                    source: "adapter".into(),
                },
                _ => return Err(ValidationError::new_err("unknown relationship kind")),
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let p = NormalizedProblem {
        schema_version: 1,
        frame: Frame {
            kind: FrameKind::LocalEnu,
            length_unit: LengthUnit::Metres,
            provenance,
        },
        mode,
        stations: ids.into_iter().map(|id| Station { id }).collect(),
        observations,
        controls,
        relationships,
        algorithm,
    };
    prepare(
        &p,
        &PrepareOptions {
            require_control,
            allow_shared_reading_approximation,
            ..Default::default()
        },
    )
    .map(|inner| Prepared {
        inner: Arc::new(PreparedInner::Standard(Box::new(inner))),
    })
    .map_err(error)
}
#[pymodule(gil_used = false)]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("ValidationError", m.py().get_type::<ValidationError>())?;
    m.add("SolveError", m.py().get_type::<SolveError>())?;
    m.add(
        "IncompleteResultError",
        m.py().get_type::<IncompleteResultError>(),
    )?;
    m.add_class::<LoopClosureAlgorithm>()?;
    m.add_class::<Prepared>()?;
    m.add_class::<Report>()?;
    m.add_class::<CancellationToken>()?;
    m.add_function(wrap_pyfunction!(prepare_json, m)?)?;
    m.add_function(wrap_pyfunction!(prepare_arrays, m)?)?;
    m.add_function(wrap_pyfunction!(prepare_loop_closure, m)?)?;
    m.add_function(wrap_pyfunction!(solve_loop_closure_json, m)?)?;
    m.add_function(wrap_pyfunction!(prepare_l1_loop_closure, m)?)?;
    m.add_function(wrap_pyfunction!(solve_l1_loop_closure_json, m)?)?;
    Ok(())
}

/// Gather native API metadata using the package manifest.
#[cfg(feature = "generate-stubs")]
pub fn stub_info() -> pyo3_stub_gen::Result<pyo3_stub_gen::StubInfo> {
    let mut info = pyo3_stub_gen::StubInfo::from_pyproject_toml(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("pyproject.toml"),
    )?;
    // stub-gen treats custom exception bases as builtins. This base belongs to
    // our native module, so retain the actual runtime exception hierarchy.
    let module = info.modules.get_mut("cave_closure._native").unwrap();
    let exception = module
        .class
        .get_mut(&std::any::TypeId::of::<IncompleteResultError>())
        .unwrap();
    exception.bases = vec![pyo3_stub_gen::TypeInfo::locally_defined(
        "SolveError",
        "cave_closure._native".into(),
    )];
    Ok(info)
}
