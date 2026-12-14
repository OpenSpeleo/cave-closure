"""Exercise the public metre-based COMPASS boundary against decoded x86 cases."""

import copy
import json
import math
import os
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import MappingProxyType

import jsonschema
import pytest
from cave_closure import (
    CancellationToken,
    IncompleteResultError,
    LoopClosureAlgorithm,
    ValidationError,
    coordinate_buffer,
    coordinates,
    prepare_loop_closure,
    solve_loop_closure_json,
)

HERE = Path(__file__).parent
CASES = json.loads((HERE / "fixtures/compass.reference.json").read_text())["cases"]
FT = 0.3048
TOL = 1e-10
SCORE_SCALE = {"absolute": FT**2, "percent": FT, "standard_deviation": 1.0}


def metres(point):
    return [float(value) * FT for value in point]


def survey(case_name="shared_leg", ranking="absolute"):
    case = CASES[case_name]
    data = case["input"]
    stations = sorted(
        set(data["fixed"]) | {name for row in data["shots"] for name in row[:2]}
    )
    index = {name: i for i, name in enumerate(stations)}
    rows = []
    for i, (a, b, length, az, dip) in enumerate(data["shots"]):
        distance = float(length) * FT
        up = distance * math.sin(math.radians(float(dip)))
        rows.append(
            (str(i), index[a], index[b], distance, float(az), up, None, 1, False)
        )
    length, az, dip = map(float, case["sigmas"])
    return {
        "station_ids": stations,
        "measurements": rows,
        "initial_positions": [[0, 0, 0] for _ in stations],
        "controls": [
            (name, index[name], [0, 1, 2], metres(data["fixed"][name]))
            for name in data["fixed_order"]
        ],
        "relationships": [],
        # Deliberately unrelated to measurement arrival order.
        "source_order": list(reversed(range(len(stations)))),
        "options": {
            "method": "compass",
            "ranking": ranking,
            "average_azimuths": False,
            "fix_control_depths": False,
            "inclination_deg": {},
            "sigmas": {
                "length_m": length * FT,
                "azimuth_deg": az,
                "inclination_deg": dip,
            },
            "protected_indices": [
                i for i, flag in enumerate(data["initial_status_bytes"]) if flag == 128
            ],
            "excluded_indices": list(data["excluded_indices"]),
            "file_ends": list(data["file_ends"]),
            "control_files": list(data["control_files"]),
            "merge_measurements": True,
        },
    }


def check_cycles(cycles, case, ranking, station_ids):
    expected = case["runs"][ranking]
    names = case["graph"]["names"]
    scale = SCORE_SCALE[ranking]
    assert [c["closing"] for c in cycles] == [
        str(i) for i in case["derived"]["closing_indices"]
    ]
    assert [c["ancestor_index"] for c in cycles] == [
        station_ids.index(names[i]) if i >= 0 else None for i in expected["ancestors"]
    ]
    for i, cycle in enumerate(cycles):
        assert cycle["score"] == pytest.approx(
            float(expected["scores"][i]) * scale, abs=TOL * scale, rel=0
        )
        assert cycle["initial_residual_m"] == pytest.approx(
            metres(expected["initial_residuals"][i]), abs=TOL * FT, rel=0
        )
    assert len(cycles) == len(expected["order"])
    for selection, i in enumerate(expected["order"]):
        cycle = cycles[i]
        assert cycle["selection"] == selection
        denominator = float(expected["denominators"][selection])
        if denominator < 0:
            # The only negative denominators at this public boundary are
            # the driver's sentinel for a fully locked or protected cycle.
            assert cycle["outcome"] == "no_eligible"
            assert cycle.get("denominator_m") is None
        else:
            assert cycle["denominator_m"] == pytest.approx(
                denominator * FT, abs=TOL * FT, rel=0
            )
            assert cycle["outcome"] == ("adjusted" if denominator else "zero_length")
        before = expected["residuals_before"][selection]
        if before is None:
            assert cycle.get("residual_before_m") is None
            assert cycle.get("residual_after_m") is None
        else:
            assert cycle["residual_before_m"] == pytest.approx(
                metres(before), abs=TOL * FT, rel=0
            )


def check_sources(sources, case, ranking):
    expected = case["runs"][ranking]
    derived = case["derived"]
    assert [s["id"] for s in sources] == [str(i) for i in range(len(expected["merge"]))]
    for key in ("suspended", "reversed"):
        assert [i for i, s in enumerate(sources) if s[key]] == derived[f"{key}_indices"]
    for kind, key in (("tree", "tree_indices"), ("closing", "closing_indices")):
        statuses = expected[f"{kind}_statuses"]
        if kind == "tree":
            statuses = [
                status
                for parent, status in zip(
                    case["graph"]["parents"], statuses, strict=True
                )
                if parent >= 0
            ]
        for index, status in zip(derived[key], statuses, strict=True):
            assert sources[index]["disposition"] == kind
            assert sources[index]["status"] == status
    for source, values in zip(sources, expected["merge"], strict=True):
        merged = source["merged"]
        bearing, length, dip = map(float, values)
        assert merged["length_m"] == pytest.approx(length * FT, abs=TOL * FT, rel=0)
        assert merged["bearing_deg"] == pytest.approx(bearing, abs=TOL, rel=0)
        assert merged["inclination_deg"] == pytest.approx(dip, abs=TOL, rel=0)


@pytest.mark.parametrize("ranking", tuple(SCORE_SCALE))
@pytest.mark.parametrize("case_name", tuple(CASES))
def test_public_corpus(case_name, ranking):
    request = survey(case_name, ranking)
    if case_name == "negative":
        # The decoded kernel exercises this case separately. Survey lengths
        # remain nonnegative throughout the public measurement API.
        with pytest.raises(ValidationError):
            solve_loop_closure_json(request)
        return
    case = CASES[case_name]
    expected = case["runs"][ranking]
    result = json.loads(solve_loop_closure_json(request))
    assert result["method"] == "compass"
    assert result["completed"] is True
    assert result["diagnostics"]["ranking"] == ranking
    assert result["diagnostics"]["processed"] == len(expected["order"])
    assert result["diagnostics"]["sigmas"] == request["options"]["sigmas"]
    points = {p["station"]: p["value"] for p in result["coordinates"]}
    assert len(points) == len(result["coordinates"])
    assert points.keys() == expected["stations"].keys()
    assert (
        set(result["missing_stations"]) == set(request["station_ids"]) - points.keys()
    )
    for name, xyz in expected["stations"].items():
        assert points[name] == pytest.approx(metres(xyz), abs=TOL * FT, rel=0)
    for name, xyz in case["input"]["fixed"].items():
        assert points[name] == metres(xyz)
    check_cycles(result["cycles"], case, ranking, request["station_ids"])
    check_sources(result["sources"], case, ranking)


def test_owned_concurrent_reuse_and_complete_serialization():
    request = survey()
    original = copy.deepcopy(request)
    direct = solve_loop_closure_json(request)
    prepared = prepare_loop_closure(request)
    assert request == original
    request["measurements"].clear()
    request["options"]["protected_indices"].append(0)
    request["controls"][0][3][2] = 9000
    evidence = json.loads(prepared.normalized_json()[0])
    assert evidence == json.loads(json.dumps(original))
    with ThreadPoolExecutor(max_workers=4) as pool:
        outputs = list(pool.map(lambda _: prepared.solve().to_json(), range(8)))
    assert outputs == [direct] * 8
    report = prepared.solve()
    report.require_converged()
    assert report.status == "Converged"
    data = json.loads(direct)
    assert data["status"] == "converged"
    assert report.observations == [
        (o["id"], o["residual"]) for o in data["observations"]
    ]
    assert list(coordinate_buffer(report)) == [
        x for p in data["coordinates"] for x in p["value"]
    ]
    for name, obj in (("input", evidence), ("result", data)):
        path = HERE.parent / "schemas" / f"compass-{name}.json"
        schema = json.loads(path.read_text())
        jsonschema.validate(obj, schema)
        with pytest.raises(jsonschema.ValidationError):
            jsonschema.validate(dict(obj, typo=True), schema)


def test_switch_replaces_options_only():
    request = survey("multiple_fixed")
    request["options"] = {
        "mode": "spatial",
        "algorithm": LoopClosureAlgorithm.LSE_REDUCED_PCG.name,
        "weighting": "independent_cartesian",
        "method": "least_squares",
        "sigma_m": 1,
        "weight_cap": 10,
        "sigma_length_m": 0.05,
        "sigma_azimuth_deg": 1,
        "average_azimuths": False,
        "anchor_floating": False,
        "preserve_centroids": False,
        "fix_control_depths": False,
        "max_iterations": 1000,
        "absolute_tolerance": 1e-8,
        "relative_tolerance": 1e-5,
    }
    token = CancellationToken()
    token.cancel()
    with pytest.raises(IncompleteResultError, match="Cancelled"):
        prepare_loop_closure(request, cancellation=token)
    gaussian = prepare_loop_closure(request).solve()
    assert gaussian.to_json() == solve_loop_closure_json(request)
    assert coordinates(gaussian)["B"][0] == pytest.approx(12 * FT)
    request["options"]["method"] = "compass"
    with pytest.raises(ValidationError, match="unexpected COMPASS option"):
        prepare_loop_closure(request)
    request["options"] = {"method": "compass"}
    result = json.loads(solve_loop_closure_json(request))
    assert result["coordinates"][1]["value"][0] == pytest.approx(11 * FT)
    assert result["diagnostics"]["ranking"] == "absolute"
    assert result["diagnostics"]["sigmas"] == {
        "length_m": 0.03048,
        "azimuth_deg": 2,
        "inclination_deg": 2,
    }
    assert all(s.get("merged") is None for s in result["sources"])


@pytest.mark.parametrize(
    "case_name", ["protected", "zero", "deferred", "file_boundary"]
)
def test_partial_result_is_inspectable_but_fails_strict_check(case_name):
    report = prepare_loop_closure(survey(case_name)).solve()
    assert report.status == "Partial"
    with pytest.raises(IncompleteResultError, match="Partial"):
        report.require_converged()
    result = json.loads(report.to_json())
    assert result["status"] == "partial"
    assert result["completed"]
    assert len(result["sources"]) == len(CASES[case_name]["input"]["shots"])


@pytest.mark.parametrize(
    "options",
    [
        {"ranking": "relative"},
        {"mode": "horizontal"},
        {"weighting": "inverse_length"},
        {"sigmas": {"length_m": 1}},
        {"sigmas": {"length_m": 1, "azimuth_deg": 1, "inclination_deg": -1}},
        {"max_iterations": 42},
        {"anchor_floating": True},
        {"file_ends": [1]},
        {"protected_indices": [99]},
        {"protected_indices": MappingProxyType({0: False, 1: False})},
        {"inclination_deg": {"0": 45}},
    ],
)
def test_invalid_options(options):
    request = survey()
    request["options"].update(options)
    with pytest.raises(ValidationError):
        prepare_loop_closure(request)


@pytest.mark.parametrize(
    "key", ["protected_indices", "excluded_indices", "file_ends", "control_files"]
)
def test_index_options_reject_boolean_masks(key):
    request = survey("multiple_fixed")
    request["options"][key] = [False, True]
    with pytest.raises(ValidationError, match="boolean"):
        prepare_loop_closure(request)


@pytest.mark.parametrize("entry", [prepare_loop_closure, solve_loop_closure_json])
@pytest.mark.parametrize(
    "key",
    [
        "station_ids",
        "measurements",
        "initial_positions",
        "controls",
        "relationships",
        "source_order",
        "protected_indices",
    ],
)
def test_sequence_limits_precede_allocation(entry, key):
    request = survey()
    target = request if key in request else request["options"]
    target[key] = range(sys.maxsize)
    with pytest.raises(ValidationError, match="limit"):
        entry(request)


@pytest.mark.parametrize("entry", [prepare_loop_closure, solve_loop_closure_json])
@pytest.mark.parametrize("index", [2, 3], ids=["axes", "values"])
@pytest.mark.parametrize("count", [4, sys.maxsize])
def test_control_sequences_are_bounded_to_three_axes(entry, index, count):
    request = survey("multiple_fixed")
    row = list(request["controls"][0])
    row[index] = range(count)
    request["controls"][0] = tuple(row)
    with pytest.raises(ValidationError, match="limit"):
        entry(request)


@pytest.mark.parametrize("entry", [prepare_loop_closure, solve_loop_closure_json])
@pytest.mark.parametrize("field", ["measurements", "protected_indices"])
def test_reject_first_item_beyond_declared_length(entry, field):
    class ExtraItem(list):
        def __iter__(self):
            yield from super().__iter__()
            yield object()
            pytest.fail("iteration continued past the first extra item")

    request = survey("zero_fixed")
    if field == "measurements":
        request[field] = ExtraItem(request[field])
    else:
        request["options"][field] = ExtraItem([0])
    with pytest.raises(ValidationError, match="changed length"):
        entry(request)


@pytest.mark.parametrize("entry", [prepare_loop_closure, solve_loop_closure_json])
@pytest.mark.parametrize(
    "group,key",
    [
        ("sigmas", "length_m"),
        ("sigmas", "azimuth_deg"),
        ("sigmas", "inclination_deg"),
        ("inclination_deg", "0"),
    ],
)
def test_numeric_options_accept_integer_zero_and_reject_false(entry, group, key):
    request = survey("mode_split", "standard_deviation")
    request["options"][group][key] = 0
    entry(request)
    request["options"][group][key] = False
    with pytest.raises(ValidationError, match="boolean"):
        entry(request)


def test_index_options_accept_sequences_and_optional_file_fields():
    # NumPy-style indexables need not register with collections.abc.Sequence.
    class Indexed:
        def __init__(self, values):
            self.values = values

        def __len__(self):
            return len(self.values)

        def __getitem__(self, index):
            return self.values[index]

    request = survey("multiple_fixed")
    request["source_order"] = Indexed(request["source_order"])
    request["options"].update(
        protected_indices=range(1),
        excluded_indices=Indexed((1,)),
        file_ends=None,
        control_files=None,
    )
    options = json.loads(prepare_loop_closure(request).normalized_json()[0])["options"]
    assert options["protected_indices"] == [0]
    assert options["excluded_indices"] == [1]
    assert options["file_ends"] is None
    assert options["control_files"] is None


def test_reentrant_numeric_conversion_uses_nested_mapping_snapshots():
    class ClearOnFloat:
        def __init__(self, mapping):
            self.mapping = mapping

        def __float__(self):
            self.mapping.clear()
            return 0.0

    request = survey("multiple_fixed")
    options = request["options"]
    dips = options["inclination_deg"]
    dips["0"] = ClearOnFloat(dips)
    sigmas = options["sigmas"]
    sigmas["length_m"] = ClearOnFloat(sigmas)
    owned = json.loads(prepare_loop_closure(request).normalized_json()[0])["options"]
    assert not dips and not sigmas
    assert owned["inclination_deg"] == {"0": 0.0}
    assert owned["sigmas"] == {"length_m": 0.0, "azimuth_deg": 1, "inclination_deg": 1}


def test_preserved_inclination_and_adjustment_options_are_consumed():
    request = survey("multiple_fixed")
    request["measurements"] = [
        ("up", 0, 1, 1, 350, 1, 10, 3, False),
        ("zero", 1, 2, 0, 0, 0, None, 1, False),
    ]
    request["controls"] = [("xy", 0, [0, 1], [2, 3])]
    request["initial_positions"][0][2] = 5
    request["options"] = {
        "method": "compass",
        "average_azimuths": True,
        "fix_control_depths": True,
        "inclination_deg": {"up": 90, "zero": -47},
    }
    report = prepare_loop_closure(request).solve()
    report.require_converged()
    assert coordinates(report)["C"] == pytest.approx((2, 3, 6))
    first, second = json.loads(report.to_json())["sources"]
    assert first["internal"]["bearing_deg"] == 0
    assert second["internal"]["inclination_deg"] == -47


def test_nonfinite_fields_rejected_instead_of_serializing_nulls():
    request = survey()
    row = request["measurements"][0]
    request["measurements"][0] = (*row[:7], float("nan"), False)
    with pytest.raises(ValidationError, match="quality"):
        solve_loop_closure_json(request)


def test_no_iteration_override():
    request = survey()
    with pytest.raises(ValidationError, match="max_iterations"):
        solve_loop_closure_json(request, max_iterations=0)
    with pytest.raises(ValidationError, match="max_iterations"):
        prepare_loop_closure(request).solve(max_iterations=5)
    # Reject the override before even starting graph preparation.
    request["source_order"] = []
    with pytest.raises(ValidationError, match="max_iterations"):
        solve_loop_closure_json(request, max_iterations=5)


def test_cancelled_calls_leave_preparation_intact():
    request = survey()
    token = CancellationToken()
    token.cancel()
    prepared = prepare_loop_closure(request)
    with pytest.raises(IncompleteResultError, match="Cancelled"):
        prepare_loop_closure(request, cancellation=token)
    with pytest.raises(IncompleteResultError, match="Cancelled"):
        solve_loop_closure_json(request, cancellation=token)
    with pytest.raises(IncompleteResultError, match="Cancelled"):
        prepared.solve(cancellation=token)
    prepared.solve().require_converged()


def overlapping_network():
    # Many long cycles keep the worker busy without a large input allocation.
    n = 12000
    return {
        "station_ids": list(map(str, range(n))),
        "measurements": [
            (str(i), i, i + 1, 1, 0, 0, None, 1, False) for i in range(n - 1)
        ]
        + [(f"c{i}", n - 1, 0, n, 180, 0, None, 1, False) for i in range(n)],
        "initial_positions": [(0, 0, 0)] * n,
        "controls": [],
        "relationships": [],
        "source_order": list(range(n)),
        "options": {"method": "compass"},
    }


def test_cancellation_during_preparation():
    request = overlapping_network()
    token = CancellationToken()
    with ThreadPoolExecutor(max_workers=1) as pool:
        future = pool.submit(prepare_loop_closure, request, cancellation=token)
        time.sleep(0.05)
        token.cancel()
        with pytest.raises(IncompleteResultError, match="Cancelled"):
            future.result(timeout=30)


@pytest.mark.skipif(os.name == "nt", reason="POSIX SIGINT qualification")
def test_sigint_during_preparation_preserves_keyboard_interrupt():
    script = """
import sys
sys.path.insert(0, sys.argv[1])
from test_compass import overlapping_network, prepare_loop_closure
request = overlapping_network()
try:
    print('ready', flush=True)
    prepare_loop_closure(request)
except KeyboardInterrupt:
    raise SystemExit(0)
raise SystemExit(2)
"""
    with subprocess.Popen(
        [sys.executable, "-c", script, str(HERE)],
        stdout=subprocess.PIPE,
        text=True,
    ) as process:
        try:
            assert process.stdout.readline().strip() == "ready"
            time.sleep(0.05)
            process.send_signal(signal.SIGINT)
            assert process.wait(timeout=30) == 0
        finally:
            if process.poll() is None:
                process.kill()
