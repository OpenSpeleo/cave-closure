# COMPASS sequential loop closure

This method reconstructs COMP32's one-pass adjustment of an ordered, oriented
survey multigraph. It is useful when historical loop selection and shared-leg
locking are part of the required result. A change in observation arrival order
can change the forest, the cycles and the final positions.

## Getting started

Python callers keep the same six survey fields and replace the complete options
mapping. Existing least-squares, CG and L1 entry points retain their contracts.

```python
import json
from cave_closure import prepare_loop_closure, solve_loop_closure_json

ft = 0.3048
request = {
    "station_ids": ["A", "B", "C"],
    "measurements": [
        ("ab", 0, 1, 10 * ft, 90, 0, None, 1, False),
        ("bc", 1, 2, 30 * ft, 90, 0, None, 1, False),
    ],
    "initial_positions": [[0, 0, 0]] * 3,
    "controls": [
        ("start", 0, [0, 1, 2], [0, 0, 0]),
        ("end", 2, [0, 1, 2], [44 * ft, 0, 0]),
    ],
    "relationships": [],
    "source_order": [0, 1, 2],
    "options": {"method": "compass"},
}
prepared = prepare_loop_closure(request)
result = prepared.solve()
result.require_converged()
print(dict(result.coordinates)["B"])  # East is 11 ft expressed in metres
owned = json.loads(prepared.normalized_json()[0])

request["options"] = {"method": "compass", "ranking": "percent"}
another = json.loads(solve_loop_closure_json(request))
```

The two fixes create a constrained path. Its 40 ft of measured legs must span 44
ft. The first leg gains 1 ft and the second gains 3 ft. Both exact endpoints
survive reconstruction. In an ordinary four-leg traverse going east 10, north
20, west 10 and south 19 ft, the north residual is 1 ft. The four north
corrections are respectively −10/59, −20/59, −10/59 and −19/59 ft.

Rust callers can transfer ownership from a compatible measurement request. The
typed preparation returns the method's own report. Existing Gaussian backend
enumeration and exhaustive matches remain valid.

```rust
use cave_closure::{Error, SolveControl, compass, loop_closure::LoopClosureInput};

fn close(input: LoopClosureInput, control: &SolveControl)
    -> Result<compass::CompassReport, Error>
{
    let options = compass::CompassOptions {
        ranking: compass::Ranking::StandardDeviation,
        ..Default::default()
    };
    let prepared = compass::prepare(input.with_options(options), control)?;
    prepared.solve(control)
}
```

## Options and compatibility

Only the method discriminator is required. Unknown keys are rejected. Remove all
legacy options including mode, algorithm, weighting, stopping tolerances, gauge
policies and iteration limits. COMPASS is spatial. Existing horizontal, ordered
horizontal, reference CG, traverse-quality CG, covariance-weighted least squares
and inverse-length L1 each retain their own measurement model.

| Option             | Meaning                                                                                                                    |
| ------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| ranking            | `absolute` by default, `percent` or `standard_deviation`                                                                   |
| sigmas             | Object with `length_m`, `azimuth_deg`, `inclination_deg`. Defaults are 0.03048 m, 2° and 2°. Zero is permitted for each    |
| average_azimuths   | Default false. Average primary and already forward-oriented secondary bearings on the shortest arc                         |
| fix_control_depths | Default false. Complete missing Z on an XY fix from the initial position of the station supplying X                        |
| protected_indices  | Zero-based source rows contributing to residuals without receiving corrections                                             |
| excluded_indices   | Zero-based rows skipped during insertion, still available for source reporting and merging                                 |
| file_ends          | Nondecreasing exclusive row offsets ending at the measurement count. Repeated ends represent empty files. Default one file |
| control_files      | Zero-based file number per original control row, default first file                                                        |
| inclination_deg    | Map from measurement ID to original dip in degrees, useful at zero length or near vertical                                 |
| merge_measurements | Default false. Include endpoint-based writer projections in the per-source results                                         |

Supply integer indices for protection, exclusion and file boundaries. The Python
interface rejects Boolean masks and Boolean values for uncertainties or
inclinations. It checks sequence sizes before allocating space for survey rows
and accepts at most three axes and values per control.

The ordinary nine-field [measurement contract](loop-closure.md) applies.
Measurements must already include the intended declination, convergence and
instrument corrections. Never supply a raw reciprocal backsight as the secondary
bearing. Finite quality is retained without scaling uncertainties. Public
lengths are nonnegative and must cover the absolute vertical offset. Station IDs
are opaque. The station permutation is validated independently of measurement
order.

| Classification           | Capabilities and limits                                                                                                                                                                                                   |
| ------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Decoded driver behavior  | Spatial correction, ordinary and multiple fixed roots, protected and excluded rows, parallel edges, deferred rows, zero length, three rankings and endpoint merging                                                       |
| Library adaptations      | Metres, interpreted secondary bearings, partial rows combining into a full fix, optional depth completion, exact equivalences, cancellation and coverage diagnostics                                                      |
| Unsupported combinations | Hard offsets in either representation, partial fixes without completion, duplicate axes, repeated or late fixes, mixed ordinary and fixed roots, automatic gauges, horizontal or preserved-Z closure, iteration overrides |
| Outside the evidence     | Complete Windows execution, raw file decoding, project purge/reset policies, absolute geographic transformations and byte-for-byte file export                                                                            |

Equivalences must carry zero displacement. Resolve them before discovery,
combine complementary controls on the canonical station within a single file and
expand all station IDs on output. A collapsed self-observation follows the
ordinary self rule. The first appearance of each fix within its file controls
root order. New fixed roots may be inserted at later file boundaries before
their first discovery. Disconnected rows remain unresolved even when a later
file happens to introduce their endpoints.

## From measurements to cycles

```mermaid
flowchart TD
    M[Owned measurement rows] --> D{Adjustment method}
    D -->|Existing methods| G[Existing numerical preparations]
    D -->|COMPASS| V[Validate identities and resolve equivalences]
    V --> F[Insert file fixes and ordered shots]
    F --> R[Replay pending rows for this file]
    R -->|Another file| F
    R -->|Last file| S[Cache forest, ancestors and initial scores]
    S --> W[Independent mutable records for each solve]
    W --> L[Adjust and lock in cached order]
    L --> P[Reconstruct stations and project sources]
```

With no fixes, the first nonexcluded From station establishes an ordinary
origin, even for a self-observation. With exactly one known endpoint, attach the
unknown station as a child. When the To station is known, reverse the bearing by
adding 180° below 180° or subtracting 180° otherwise, and negate the
inclination. Two distinct known endpoints create a closing edge. An already
known self-observation is ignored.

Two unknown endpoints suspend a shot. Store its angles through binary32 and
retain binary64 slope length. Replay at file end, alternating forward and
reverse sweeps with immediate availability of new stations. An ordered set
tracks reachable row indices. A new index behind the cursor waits until the next
sweep. An empty set leaves the remaining rows unresolved.

```mermaid
flowchart LR
    O[Fixed root A] -->|tree 1| B
    B -->|tree 2| C
    B -->|tree 3| D
    C -. closing 4 .-> D
    C -. closing 5 .-> O
```

For closure 4 the common ancestor is B. Its signed members are +4, +2, −3. Tree
1 is outside that cycle. Closure 5 uses +5, +2, +1. If 4 is selected first it
locks 2, so 5 includes the new vector of 2 in its residual while distributing
its correction over 5 and 1 only. The independent shared-leg fixture leaves 29
ft eligible in the second loop.

Parent depths locate the common ancestor iteratively. Accumulate the closing
edge first, then the positive From branch upward, then the negative To branch
upward. Distinct fixed roots meet at a synthetic ancestor. Their incoming
absolute polar vectors participate in residual and variance calculations, remain
protected and contribute no measured length.

## Numerical behavior

Use feet internally and local east, north, up metres at the boundary. One foot
equals 0.3048 m. For slope L and vertical difference U recover inclination with
atan2 of U and the square root of (L − |U|)(L + |U|). Use scaled arguments when
the product leaves the normal range. Unspecified zero-length inclination is
zero. Explicit dips must be in [−90°, 90°]. Their projected vertical must agree
in metre-first or feet-first arithmetic, allowing an adjacent binary64 value for
rounding of a nonzero projection. Feet candidates must map back to the same
metre length. This input rule never changes geometric decisions or ranking.

With azimuth A and inclination I converted to radians, the vector is

```text
H = L cos I
d = (H sin A, H cos A, L sin I)
e = sum of signed vectors in cycle order
Q = e.E² + e.N² + e.U²
```

COMP32 stores intermediate values through binary64 and also uses x87 extended
temporaries. The Rust core uses ordinary ordered binary64 additions, explicit
squares and square roots, and a scaled radius fallback outside normal range. For
bearings beyond the x87 trigonometric range both horizontal direction components
become zero. The inverse substitutes 9.9e-99 ft for exactly zero North, computes
horizontal radius and atan2(East, North), adds 360° to a negative result, then
computes slope radius and atan2(Up, horizontal). An exactly zero horizontal
radius takes the recorded +90° branch. A computed 360° survives. Cross-platform
last-bit identity is unverified.

| Ranking            | Frozen score in native units                         | Report units  |
| ------------------ | ---------------------------------------------------- | ------------- |
| Absolute           | Q                                                    | m²            |
| Percent            | Q / measured length, substituting 0.1 ft at zero     | m             |
| Standard deviation | Q / accumulated variance, zero when variance is zero | Dimensionless |

For nonzero lengths the scalar variance contribution equals σL² + (H σA)² + (L
σI)² with angular sigmas in radians. Preserve the three separate recorded
variance accumulators and their addition order. Only scores strictly below
9.99e299 in native units qualify. Equal scores use discovery order. Each closing
record occurs in one cycle, so consuming a heap of frozen scores makes the same
choices as repeated strict scans.

For each selected cycle sum the current lengths of records whose entire status
byte is zero. If the sum D is positive, recompute and freeze e. For sign s
update each eligible vector to d − s (L / D) e and convert it back to polar.
Lock even a zero correction. Protected observations can affect any number of
residuals. Adjusted observations can never move again.

| Bits | Meaning                                             |
| ---- | --------------------------------------------------- |
| 0x01 | Processed closing or adjusted observation           |
| 0x10 | Fixed-root protection                               |
| 0x20 | Zero eligible total                                 |
| 0x40 | No eligible observations or negative eligible total |
| 0x80 | Protected measurement                               |

Failure sets the applicable bit and the processed bit on the closing record
while preserving protection. A protected closing can therefore finish with 0x81,
0xA1 or 0xC1. Negative lengths only enter the private reference test. No
adjustment residual is computed for failed steps.

## Reading a result

Use the [result schema](../schemas/compass-result.json) for the complete
serialized contract. A completed pass returns status `converged` when every
requested station is reachable, every required row resolves and every loop is
adjusted. This is a coverage decision independent of residual tolerance.
Otherwise the result is `partial` and its evidence remains inspectable. Python
getters use `Converged` and `Partial`. Strict access raises
`IncompleteResultError` for a partial result.

- Coordinates are sorted by original ID. Missing stations appear separately.
  Parent vectors are unrounded. Supplied Cartesian fixes are returned exactly.
- Observations cover tree and closing rows. Residual is the endpoint difference
  minus the interpreted original displacement. Correction is the actual change
  from the internal pre-adjustment vector, reoriented to the input direction. A
  narrowed suspended shot can have a residual with zero applied correction.
- Sources retain input order, final status, orientation and a separate adjusted
  flag. Unadjusted tree rows retain the original interpreted source value.
  Closing rows expose their internal polar value. Unadjusted lengths retain the
  selected row's exact metre value, including in merged measurements. The
  original input remains available on the preparation.
- Cycles retain discovery order. Selection and ancestor index refer to
  zero-based processing order and the original canonical station index. Between
  fixed roots the ancestor index is null. An absent eligible set has a null
  denominator. Count failed and unselected loops separately.
- Optional merging looks up an adjusted tree record in either orientation, then
  the first directed closing, then the original interpreted source. The tree
  record is reversed at most once. Duplicate or excluded rows can receive
  another row's merged values. Merging never feeds reconstruction.

## Performance and reproduction

For V stations, E measurements, C closures and P total cycle memberships,
storage is O(V + E + C) plus input strings, controls and file metadata. Identity
validation and ordering cost O((V + E) log(V + E)). Direct insertion is linear
with indexed lookup. Replay costs O(E log E). Ancestor discovery, scoring and
adjustment cost O(P) across branch walks, with O(H) per walk at maximum depth H.
Initial selection costs O(C log C). Repeated solves reuse the cached forest,
order and identity indexes. Reconstruction and reporting are linear, with
optional merging in O(E log E). Substantial overlap can make P quadratic. No
recursive walk or dense matrix is used.

Prepared inputs are immutable. Each solve owns its records and locks. Supply a
Rust SolveControl or Python CancellationToken for preparation or solve. Worker
execution releases the interpreter and checks Python signals. Cancel one solve
and reuse the preparation with a fresh token.

See [fixture provenance](fixtures.md) for the driver replay, qualification scope
and error units. Run `cargo bench --locked --bench networks` for five-sample
medians. Set COMPASS_BENCH_NAME to a topology name to isolate one workload for a
process memory measurement. The benchmark excludes cloning the original request
from preparation time.
