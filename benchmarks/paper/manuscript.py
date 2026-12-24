"""Describe the paper's Fig. 2 benchmark layout in manuscript notation.

The benchmark Hamiltonian uses ``U (n_b - n_c)^2`` (``U >= 0``). Row 0 is the
interaction scan (``Delta = 0``, panels a-d); row 1 is the pairing scan
(``U = 1``, panels e-h).
"""
from __future__ import annotations

import copy


MODELS = ("number_conserving", "pairing")
BENCHMARKS = {
    ("number_conserving", 0): {
        "benchmark": "interaction_u", "section": "main",
        "figure": "benchmark_combined", "figure_label": "fig:benchmark",
        "figure_row": 0, "panels": "a-d",
        "scan_parameter": "U", "solver_parameter": "U",
        "fixed_parameters": {},
    },
    ("pairing", 0): {
        "benchmark": "pairing_delta", "section": "main",
        "figure": "benchmark_combined", "figure_label": "fig:benchmark",
        "figure_row": 1, "panels": "e-h",
        "scan_parameter": "Delta", "solver_parameter": "Delta",
        "fixed_parameters": {"U": 1.0},
    },
}


def describe_case(case):
    """Return the canonical manuscript notation for one benchmark case."""
    key = (case["model"], case["row"])
    if key not in BENCHMARKS:
        raise ValueError(f"unknown manuscript benchmark: {key}")
    description = dict(BENCHMARKS[key])
    params = case["parameters"]
    fixed_parameters = description.pop("fixed_parameters")
    for name, expected in fixed_parameters.items():
        if params[name] != expected:
            raise ValueError(f"{case['id']} has {name}={params[name]}, expected {expected}")
    if case["x"] != params[description["solver_parameter"]]:
        raise ValueError(f"scan coordinate differs from parameter: {case['id']}")
    return description


def select_index(index, *, models=MODELS):
    """Select benchmark groups without modifying manifests or seed ordering."""
    selected = []
    for original in index["cases"]:
        if original["model"] not in models:
            continue
        description = describe_case(original)
        case = copy.deepcopy(original)
        case["manuscript"] = description
        selected.append(case)
    if not selected:
        raise ValueError(f"no benchmark points for models={','.join(models)}")
    return {**index, "cases": selected}


def output_stem(cases, figure):
    """Name individual Fig. 2 rows when one solver is selected."""
    models = {c["model"] for c in cases if c["manuscript"]["figure"] == figure}
    if figure == "benchmark_combined" and len(models) == 1:
        return figure + "_" + next(iter(models))
    return figure


def selection_summary(cases):
    """Human-readable counts in manuscript reading order."""
    lines = []
    for description in BENCHMARKS.values():
        count = sum(c["manuscript"]["benchmark"] == description["benchmark"] for c in cases)
        if count:
            lines.append(
                f"  {description['scan_parameter']} scan: "
                f"{count} points -> {output_stem(cases, description['figure'])}.pdf ({description['panels']})"
            )
    return "\n".join(lines)
