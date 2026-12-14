"""Import COMP32 observations and their decoded inputs from a trusted checkout.

Pass the root of compass-survey. This developer tool imports its Python fixture
generator and reconstruction. It neither executes the PE nor calls cave-closure.
The Rust and Python regression suites use only the resulting JSON.
"""

import argparse
import hashlib
import json
import sys
from pathlib import Path

TARGET = Path(__file__).resolve().parents[1] / "tests/fixtures/compass.reference.json"
SHA256 = "c278385376cad979abff600ef37a29980c28b4b5017e5b054818859111f1a8b5"


def decimals(values):
    """Retain binary64 round trips even with a non-roundtrip JSON number parser."""
    if isinstance(values, list):
        return [decimals(v) for v in values]
    if isinstance(values, dict):
        return {k: decimals(v) for k, v in values.items()}
    return None if values is None else repr(float(values))


def decoded(survey):
    shots = survey["shots"]
    fixed = survey.get("fixed", {})
    groups = survey.get("file_fixed", [fixed])
    return {
        "shots": [[a, b, *decimals(values)] for a, b, *values in shots],
        "fixed": decimals(fixed),
        "fixed_order": [name for group in groups for name in group],
        "control_files": [i for i, group in enumerate(groups) for _ in group],
        "file_ends": survey.get("file_ends", [len(shots)]),
        "initial_status_bytes": survey.get("initial_status_bytes", [0] * len(shots)),
        "excluded_indices": survey.get("excluded_indices", []),
    }


def observations(data):
    discrete = {
        "names",
        "parents",
        "endpoints",
        "tree_statuses",
        "closing_statuses",
        "ancestors",
        "order",
        "decimal_fields",
    }
    return {k: v if k in discrete else decimals(v) for k, v in data.items()}


def build(root):
    directory = root.resolve() / "docs/loop-closure"
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(directory))
    from closure import MODES, run_survey
    from parity import examples

    sources = {}

    def read(stem):
        path = directory / "results" / f"{stem}.json"
        payload = path.read_bytes()
        sources[f"docs/loop-closure/results/{path.name}"] = hashlib.sha256(
            payload
        ).hexdigest()
        data = json.loads(payload)
        if data.get("binary_sha256", data.get("sha256")) != SHA256:
            raise ValueError(f"Unexpected executable in {path.name}")
        if not data.get("passed", data.get("all_within_tolerance")):
            raise ValueError(f"Failed source report {path.name}")
        return data

    driver = read("driver-parity")
    text = read("text-parity")
    variance = read("variance-emulation")
    core = read("core-emulation")
    if driver["fpcw"] != "0x37f" or driver["tolerance"] != 1e-10:
        raise ValueError("Unexpected emulation settings")

    cases = {}
    for name, survey in examples():
        original = driver["cases"][name]
        sigmas = (0.3, 1.2, 0.8) if name.startswith("seeded_") else (1, 1, 1)
        # The x86 driver did not record source indices or eligibility lists.
        # Keep these supplemental predictions separate from its observations.
        derived = {}
        eligible = {}
        for mode in MODES:
            predicted = run_survey(survey, mode, sigmas=sigmas)
            if not derived:
                derived = {
                    key: predicted[key]
                    for key in (
                        "tree_indices",
                        "closing_indices",
                        "reversed_indices",
                        "suspended_indices",
                        "unresolved_indices",
                        "same_station_indices",
                        "members",
                    )
                }
            eligible[mode] = [step["eligible"] for step in predicted["steps"]]
        cases[name] = {
            "input": decoded(survey),
            "sigmas": decimals(list(sigmas)),
            "graph": observations(original["graph"]),
            "runs": {k: observations(v) for k, v in original["runs"].items()},
            "derived": {**derived, "eligible": eligible},
        }
    if cases.keys() != driver["cases"].keys():
        raise ValueError("Decoded surveys do not match the saved cases")
    return {
        "schema_version": 1,
        "binary_sha256": SHA256,
        "fpcw": driver["fpcw"],
        "sources_sha256": sources,
        "provenance": {
            "source": "compass-survey/docs/loop-closure-parity.md",
            "input": "parity.py examples() in source order and measure() sigmas",
            "graph_and_runs": "COMP32 x86 routines emulated under Unicorn with synthetic services and supplied station anchors",
            "decimal_fields": "Unpadded writer fields with period separator",
            "derived": "closure.py run_survey() Python reconstruction",
            "indices": "Zero-based except signed one-based members and eligibility in internal orientation, roots appended after source rows",
            "numbers": "Binary64 inputs and measurements as round-trip decimal strings",
            "units": "Feet, degrees, absolute scores in ft^2, percent in ft, standard deviation dimensionless",
        },
        "metres_per_foot": "0.3048",
        "tolerance": decimals(driver["tolerance"]),
        "cases": cases,
        "decimal_probes": [
            [decimals(row["value"]), row["x86"]] for row in text["fields"]
        ],
        "variance_sigmas": decimals(
            variance["settings_sigma_length_azimuth_inclination"]
        ),
        "variance_probes": [
            decimals(
                [
                    row["input_bearing_length_dip"],
                    row["original_emulated_variance_slots_minus24_minus16_minus8"],
                ]
            )
            for row in variance["cases"]
        ],
        "correction_probes": [
            {
                "negative": row["negative_correction"],
                "shot": decimals(row["input_bearing_length_dip"]),
                "residual": decimals(row["input_error_xyz_feet"]),
                "denominator": decimals(row["input_denominator_feet"]),
                "polar": decimals(row["original_emulated_adjusted_bearing_length_dip"]),
                "enu": decimals(row["original_emulated_adjusted_xyz"]),
            }
            for row in core["direct_kernel_cases"]
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Trusted compass-survey checkout")
    parser.add_argument("--check", action="store_true", help="Check without writing")
    args = parser.parse_args()
    corpus = build(args.reference)
    if args.check:
        if json.loads(TARGET.read_text(encoding="utf-8")) != corpus:
            raise SystemExit(f"{TARGET.name} differs from the source observations")
    else:
        TARGET.write_text(json.dumps(corpus, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
