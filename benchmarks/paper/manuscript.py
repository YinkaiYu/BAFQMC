"""Describe the current manuscript benchmarks and archived provenance.

In the revised manuscript (arXiv:2610.31541), Theorem 1 establishes that
finite bosonic traces across all auxiliary-field configurations require
positive squared-channel couplings (g_gamma > 0). The current main-text
benchmark (Fig. 2, 15 points) therefore uses only the repulsive U(n_b - n_c)^2
interaction (solver input U1 = U >= 0, U2 = 0) across an interaction scan
(Delta = 0) and a pairing scan (U = 1, varying Delta).

Seven attractive-U2 points from arXiv v1 are retained solely under the opt-in
``historical`` scope for archival provenance; by Theorem 1, U2 < 0 violates
trace convergence and is excluded from the current manuscript.
"""
from __future__ import annotations

import copy


MODELS = ("number_conserving", "pairing")
SCOPES = ("main", "historical", "all")
BENCHMARKS = {
    ("number_conserving", 0): {
        "benchmark": "repulsive_u", "section": "main",
        "figure": "benchmark_combined", "figure_label": "fig:benchmark",
        "figure_row": 0, "panels": "a-d",
        "scan_parameter": "U", "solver_parameter": "U1",
        "fixed_parameters": {"U2": 0.0},
    },
    ("pairing", 0): {
        "benchmark": "pairing_delta", "section": "main",
        "figure": "benchmark_combined", "figure_label": "fig:benchmark",
        "figure_row": 1, "panels": "e-h",
        "scan_parameter": "Delta", "solver_parameter": "Delta",
        "fixed_parameters": {"U1": 1.0, "U2": 0.0},
    },
    ("number_conserving", 1): {
        "benchmark": "historical_u2", "section": "historical",
        "figure": "benchmark_historical_u2", "figure_label": "fig:benchmark_historical_u2",
        "figure_row": 0, "panels": "a-d",
        "scan_parameter": "U2", "solver_parameter": "U2",
        "fixed_parameters": {"U1": 1.0},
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


def select_index(index, *, models=MODELS, scope="main"):
    """Select benchmark groups without modifying manifests or seed ordering."""
    if scope not in SCOPES:
        raise ValueError(f"unknown benchmark scope: {scope}")
    selected = []
    for original in index["cases"]:
        if original["model"] not in models:
            continue
        description = describe_case(original)
        if scope != "all" and description["section"] != scope:
            continue
        case = copy.deepcopy(original)
        case["manuscript"] = description
        selected.append(case)
    if not selected:
        raise ValueError(f"no benchmark points for scope={scope}, models={','.join(models)}")
    return {**index, "cases": selected}


def output_stem(cases, figure):
    """Name individual main-text figure rows when one solver is selected."""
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
            section = (
                "historical (arXiv v1 provenance, excluded from current paper)"
                if description["section"] == "historical"
                else "main"
            )
            lines.append(
                f"  {section}: {description['scan_parameter']} scan, "
                f"{count} points -> {output_stem(cases, description['figure'])}.pdf ({description['panels']})"
            )
    return "\n".join(lines)
