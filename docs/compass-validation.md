# COMPASS numerical qualification

## Scope and result

The pure Rust sequential solver matched every recorded discrete decision in the
decoded COMP32 corpus. It matched the numerical observations within the original
absolute tolerance in each unit. The maximum station component difference was
8.882e-15 ft. A fresh run of the original x86 routines under Unicorn reproduced
the saved graph and driver case arrays exactly. The independent reference suite
passed all 50 Python tests.

The source observations cover decoded, corrected shots and supplied file
boundaries. The harness supplies Delphi services, station storage, anchors and
the floating-point control word. It bypasses application startup and selected
I/O paths. The comparison establishes neither full Windows application parity
nor byte-identical CLP export. See [fixture provenance](fixtures.md) and
[the implementation design](compass-loop-closure-plan.md).

## Driver parity

The table counts a graph once per network, a cycle once per ranking run and a
station once per reported position. Tree records include roots. The two residual
observations are initial and current-before-adjustment, with the latter present
only on success. Numeric maxima are rounded for presentation.

| Category              | Reference cases | Passed | Failed | Maximum discrepancy                                  | Status                                         |
| --------------------- | --------------: | -----: | -----: | ---------------------------------------------------- | ---------------------------------------------- |
| Forest construction   |              50 |     50 |      0 | 0 discrete, 3.553e-15 ft, 7.106e-15°                 | Exact topology, initial polar within tolerance |
| Common ancestors      |             447 |    447 |      0 | 0                                                    | Exact                                          |
| Ranking scores        |             447 |    447 |      0 | 3.411e-13 ft², 2.843e-14 ft, 4.548e-13 dimensionless | Within tolerance                               |
| Selection order       |             447 |    447 |      0 | 0                                                    | Exact                                          |
| Eligibility           |             447 |    447 |      0 | 0                                                    | Exact against derived lists                    |
| Denominators          |             447 |    447 |      0 | 0 ft                                                 | Exact, including no-eligible sentinel          |
| Residuals             |             854 |    854 |      0 | 1.155e-14 ft                                         | Within tolerance                               |
| Status transitions    |             447 |    447 |      0 | 0                                                    | Replayed transitions and exact final bytes     |
| Adjusted measurements |           1,182 |  1,182 |      0 | 7.106e-15 ft, 1.848e-13°                             | All final polar records within tolerance       |
| Adjusted ENU vectors  |           1,182 |  1,182 |      0 | 1.688e-14 ft                                         | Within tolerance                               |
| Station coordinates   |             735 |    735 |      0 | 8.882e-15 ft                                         | Within tolerance                               |
| Merged measurements   |           1,038 |  1,038 |      0 | 7.106e-15 ft, 1.848e-13°                             | Within tolerance                               |
| Decimal formatting    |           3,114 |  3,114 |      0 | 0                                                    | Exact unpadded test projection                 |

Of 447 selections, 407 adjusted, nine had zero eligible length, 28 had no
eligible members and three had negative measured totals. The exceptional
outcomes match the observations. Eighteen networks change order across ranking
modes. The driver saves final status arrays, denominators, selection order and
the positions of failed steps. Signed membership and per-step eligibility are
separately derived from the Python reconstruction. Tests replay every transition
and compare all final tree and closing bytes.

### Numerical differences by representation

The second path converts decoded measurements to metre-based rows and
reconstructs dips from vertical displacement. It accepts 147 runs, checks 444
selections, 729 positions and 3,096 decimal fields. The public Rust and Python
interfaces both reject the three negative-length requests. The decoded test
adapter alone can ingest their original polar values.

| Maximum absolute error            |          Decoded feet | Metre rows converted back to native units |
| --------------------------------- | --------------------: | ----------------------------------------: |
| Initial tree length (ft)          |             3.553e-15 |                                 3.553e-15 |
| Initial tree bearing / dip (°)    | 7.106e-15 / 7.106e-15 |                     7.106e-15 / 2.132e-14 |
| Initial closing length (ft)       |                     0 |                                 1.777e-15 |
| Initial closing bearing / dip (°) |                 0 / 0 |                             0 / 1.422e-14 |
| Initial residual (ft)             |             1.155e-14 |                                 1.244e-14 |
| Absolute score (ft²)              |             3.411e-13 |                                 3.411e-13 |
| Percent score (ft)                |             2.843e-14 |                                 2.843e-14 |
| Standard deviation score          |             4.548e-13 |                                 6.822e-13 |
| Eligible denominator (ft)         |                     0 |                                 7.106e-15 |
| Current residual (ft)             |             1.155e-14 |                                 1.422e-14 |
| Tree length (ft)                  |             7.106e-15 |                                 5.330e-15 |
| Tree bearing / dip (°)            | 1.137e-13 / 2.843e-14 |                     1.137e-13 / 4.264e-14 |
| Closing length (ft)               |             7.106e-15 |                                 1.066e-14 |
| Closing bearing / dip (°)         | 1.848e-13 / 5.685e-14 |                     1.706e-13 / 8.882e-14 |
| Tree ENU (ft)                     |             1.066e-14 |                                 7.994e-15 |
| Closing ENU (ft)                  |             1.688e-14 |                                 2.399e-14 |
| Internal station ENU (ft)         |             8.882e-15 |                                 7.994e-15 |
| Merged length (ft)                |             7.106e-15 |                                 1.066e-14 |
| Merged bearing / dip (°)          | 1.848e-13 / 5.685e-14 |                     1.706e-13 / 8.882e-14 |

Output conversion adds one more rounding boundary. The public report converted
back to feet had station error at most 8.882e-15 ft and absolute score error at
most 4.548e-13 ft². The recorded direct correction probes agreed exactly in ENU
with dip differences up to 3.553e-15°. Variance slots differed by at most
1.388e-17 ft². All 54 separate decimal probes matched exactly.

The input comparison isolates the metre round trip and inclination recovery.
Decoded closing inputs are exact. Fixed-root polar conversion, trigonometric
evaluation and sequential inverse conversion retain small differences from the
emulated x87 path. Those differences also affect squared and normalized scores.
Denominators are exact in the decoded path. No score discrepancy changed a
discrete decision. The test threshold remains 1e-10 per original unit. Test
output prints full-precision maxima.

## Additional field-survey check

A separate local check used the public Fulford Cave DAT example from
openspeleo_lib's test artifacts. On a temporary ASCII copy, restore the form
feed before each subsequent cave-title header and remove the DOS EOF marker.
Load that single file with the reference survey reader. Supply its corrected
rows, default COMPASS sigmas and no additional controls to both the emulated
driver and the installed Python wheel. This input has 262 rows, 247 stations and
14 closures. All 42 selections and final tree and closing bytes matched over the
three rankings. The largest station difference was 1.706e-13 ft. The maximum
merged errors were 4.548e-13° bearing, 2.132e-14 ft length and 4.264e-14° dip.
This optional check is outside the portable corpus. It does not test general DAT
parsing or require a sibling project at runtime.

## Performance

Measurements on macOS arm64 with an Apple M4 Pro used the pinned toolchain and
an optimized Rust build. Times are five-run medians in milliseconds. Preparation
excludes cloning the owned request. First and repeat solves include
reconstruction and report allocation, excluding JSON serialization. Peak
resident memory comes from a separate process per topology across all three
sizes. It includes process overhead, original input and the preparation. There
is no allocator instrumentation or machine-specific pass threshold.

| Topology  | Stations | Measurements | Cycles | Prepare ms | Solve ms | Repeat ms | Peak RSS MiB |
| --------- | -------: | -----------: | -----: | ---------: | -------: | --------: | -----------: |
| Traverse  |   24,000 |       23,999 |      0 |      5.727 |    1.043 |     1.044 |         27.3 |
| Ring      |   24,000 |       24,000 |      1 |      5.912 |    1.987 |     1.964 |         27.3 |
| Branched  |   24,000 |       24,999 |  1,000 |      6.327 |    2.164 |     2.164 |         28.2 |
| Complete  |      256 |       32,640 | 32,385 |      7.087 |    4.201 |     4.178 |         35.9 |
| Overlap   |    4,096 |        4,223 |    128 |      4.871 |    7.630 |     7.632 |         12.0 |
| Fixed     |   24,000 |       23,999 |  5,999 |      7.468 |    2.321 |     2.286 |         33.6 |
| Suspended |   24,000 |       23,999 |      0 |      7.665 |    1.074 |     1.075 |         32.7 |

The overlap workload doubles both path length and cycle count as the number of
stations doubles. First solve medians were 0.520, 1.977 and 7.630 ms for 1,024,
2,048 and 4,096 stations. This is the expected cost of repeatedly walking shared
legs. By contrast the suspended traversal took 0.275, 3.044 and 7.665 ms to
prepare at 1,000, 10,000 and 24,000 stations.

A separate Python wheel benchmark replicated the decoded field survey 100 times,
namespacing each copy except for the common first station. Under
standard-deviation ranking the 24,601 stations, 26,200 rows and 1,400 loops took
medians of 9.092 ms to prepare, 2.766 ms to solve and 2.788 ms to solve again
over five trials. These times include the Python call boundary.

## Reproduction and acceptance

Use [the reference instructions](fixtures.md) for the independent importer and
[the solver guide](compass-loop-closure.md) for the public API and input
limitations. The acceptance checks include the following commands.

```sh
uv sync --all-extras --frozen
cargo fmt --all -- --check
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
cargo check --locked --workspace --all-targets --all-features
cargo build --locked --all-targets --all-features
cargo test --locked
cargo test --locked --all-features
cargo test --locked --lib compass::differential::driver_parity -- --nocapture
uv run --frozen python scripts/generate_stubs.py --check
uv run pytest
cargo bench --locked --bench networks
uv run maturin build --locked --release \
  --features abi3,sparse-direct,l1,pyo3/extension-module --out dist
cargo package --locked --allow-dirty -p cave-closure
uv run maturin sdist --out dist
prek run -a
```

The local regression run passed 174 Rust tests including doctests in the default
configuration and 194 with all features, plus 503 Python tests. A separate
installation of the stable ABI wheel passed the 213 COMPASS Python cases. The
default core requires no optional features. Separate Python, sparse-direct and
L1 checks, warnings-as-errors Rustdoc, both Clippy configurations and the
repository hooks passed. The lockfile resolves the serde_json advisories
identified by the dependency hook. See the repository manifests and lockfiles
for exact dependency and toolchain versions.

The suite covers cancellations and Python signals, immutable input ownership,
concurrent reuse, analytical networks, malformed settings and generated arrival
and selection comparisons. Cross-platform qualification remains the
responsibility of the published CI matrix.
