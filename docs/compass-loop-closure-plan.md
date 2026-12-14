# Design and implementation sequence for COMPASS closure

## Decision and evidence

Implement the COMP32 sequential method for decoded spatial measurements in the
independent Rust library. Reuse the seven-field measurement request, owned
preparation and Python entry points. Selecting COMPASS replaces the entire
options mapping. Keep existing Rust aliases, Gaussian schemas, backend
enumeration and solver behavior stable. No additional runtime dependencies or
feature gates are necessary.

The December audit in compass-survey's docs/loop-closure-parity.md supersedes
earlier limitations for the cases it measures. Preserve the executable digest,
source paths, recorded machine-code observations, ordered inputs and fixture
uncertainties in the portable corpus. Static instruction evidence governs branch
order, variance accumulation and writer orientation. Emulated routines with
synthetic inputs do not establish full application behavior. Distinguish
independent mathematical checks and derived traces from recorded values. Leave
survey decoding, file writers, corrections and georeferencing to callers.

## Architecture and risks

The existing measurement dispatcher routes non-Gaussian methods to graph CG.
Dispatch COMPASS separately before any sorting, substitution of displacement
offsets, deduplication, gauge creation or numerical weighting. These operations
can change the cycle basis. Keep normalization, Gaussian preparation, PCG,
sparse factorizations, graph CG, ordered horizontal and L1 kernels independent.
Reuse station and observation IDs, ENU points, validation, interpreted bearing
averaging, station equivalence grouping, cancellation and Python worker logic.

A Gaussian report requires statistical and iterative fields that have no COMPASS
meaning. Give the method its own schema and completion semantics while sharing
coordinate and observation projections. Report missing stations and every source
disposition. Distinguish measured station residuals, applied corrections,
internal oriented records and optional endpoint-merged values. Successful
completion requires all stations reachable, no unresolved rows and every loop
adjusted. Cancellation returns an error and leaves the preparation valid.

## Numerical contract

Accept metres and degrees. Recover inclination with atan2 of vertical
displacement and the factored horizontal projection. Support preserved original
inclinations when projection loses information. Convert lengths to feet using
0.3048 metres per foot. Retain binary64 storage except suspended angles narrowed
through binary32. Use the recorded inverse North substitution of 9.9e-99 feet.
Handle finite range extremes explicitly and reject nonfinite results.

Build the oriented arrival forest in measurement order with distinct ordinary
and fixed roots. Replay file-local pending rows in alternating sweeps with
immediate discovery. Walk each fundamental cycle from the positive closing
record up the positive From branch and negative To branch, excluding the common
ancestor. Include protected fixed vectors in residuals and variance, excluding
them from measured length. Rank once by squared misclosure, its ratio to length
(0.1 feet for zero), or its ratio to three accumulated variance slots (zero
score for zero variance). Preserve exact ties by discovery index and the strict
9.99e299 selection bound.

For each selected loop sum current lengths of exactly zero-status records.
Preserve failure bits for unavailable, negative and zero denominators. Freeze
the current residual, subtract signed length fractions of it from eligible
vectors, convert back to polar and lock each adjusted record. Reconstruct
coordinates in insertion order with exact supplied fixes. Keep optional writer
merging downstream of station reconstruction.

## Compatibility and scale

Support full XYZ controls, complementary axes and explicit initial-depth
completion. Contract explicit zero-displacement equivalences before insertion
and expand all original identities on output. Reject hard offsets, incomplete or
conflicting fixes, mixed root policies, horizontal or preserved-depth requests,
automatic gauges, iteration limits and unrelated settings. Secondary bearings
are already forward oriented. Finite quality is retained without weighting.
Preserve parallel, protected, excluded, self and unresolved rows.

Own the forest, initial records and selection order once. Each solve owns
mutable records, status bytes and output. Poll cancellation in long scans,
station activation, branch walks, ranking, adjustment and reconstruction. Use
indexed parent chains, depth-aware ancestors and a cursor-ordered set of ready
suspended records. With V stations, E rows, C closures, maximum depth H and P
total signed memberships, target linear storage, ordered validation in O((V+E)
log(V+E)), replay in O(E log E), selection in O(C log C) and branch work in
O(P), bounded by O(C(H+1)). Avoid storing full cycle lists in production.
Include controls, relationships and file boundaries in resource accounting.

## Implementation sequence and file inventory

1. Preserve the independent oracle with scripts/import_compass_reference.py and
   tests/fixtures/compass.reference.json. Extend Cargo.toml and
   tests/inspect_artifacts.py so packaged tests remain self-contained.
2. Share owned requests and measurement helpers in src_rust/loop_closure.rs,
   expose the module in lib.rs and factor cancellation in solve.rs and
   horizontal/. Preserve existing public signatures and rounding.
3. In src_rust/compass/ use mod.rs for options and preparation, numerics.rs for
   polar arithmetic, forest.rs for discovery, adjustment.rs for static selection
   and locking, and report.rs for results and merging.
4. Extend src_rust/python.rs for strict method parsing, reusable preparations,
   signal-aware execution and result access. Generate the native stub through
   scripts/generate_stubs.py. Extend examples/schema.rs to generate separate
   COMPASS input and result schemas under schemas/.
5. Cover private behavior in compass/tests.rs and public behavior in
   tests/compass.rs and tests/test_compass.py. Extend benches/networks.rs for
   depth, density, overlap, fixed and suspended networks. Document the API,
   reproduction and measured limits in README.md and docs covering loop closure,
   COMPASS, numerics, fixtures, interchange and artifacts.
6. Independently review implementation and corrections before validation. Verify
   generated outputs, Rust-only and feature builds, Python against a freshly
   compiled extension, regression suites, benchmarks, distribution artifacts and
   repository hooks. Preserve existing goldens and staging.

## Acceptance

Compare all 50 graphs, 150 runs, 447 selections, 735 station positions and 3,114
unpadded decimal fields against saved observations. Require exact discrete
decisions and separate maxima within 1e-10 in original units. Exercise all
decoded runs privately and 147 representable runs publicly. Reject three
negative-length requests at the measurement boundary. Compare optimized replay
and selection against literal algorithms, test analytical fixtures, repeated and
concurrent solves, cancellation and partial results. Record measured preparation
and solve costs without timing gates.
