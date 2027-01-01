#!/usr/bin/env python3
"""Regenerate EPIC STAR validation metrics JSON and documentation figures.

The plots are deliberately limited to evidence that is available locally:
* numerical residual bounds from the self-contained validators;
* status of EPIC STAR features across local implementation/validation/
  external-comparison stages;
* what optional external executables/packages were actually detected.
No unavailable software result is fabricated.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import analytical_transport as AT  # noqa: E402
import validate_analytical_transport as VA  # noqa: E402
import cross_code_benchmark as CCB  # noqa: E402

FIG = ROOT / "docs" / "figures"
METRICS = ROOT / "docs" / "validation_metrics.json"


def collect_metrics():
    residuals = [
        ("constant-tau Drude", VA.check_constant_tau()),
        ("Fröhlich POP quadrature", VA.check_pop()),
        ("Brooks-Herring IMP quadrature", VA.check_imp()),
        ("piezoelectric PIE quadrature", VA.check_piezo()),
    ]
    out = subprocess.run(
        [sys.executable, str(HERE / "validate_iterative_bte.py")],
        cwd=str(HERE), capture_output=True, text=True, check=True,
    ).stdout
    m = re.search(r"random dense reference:\s*max rel\.\s*diff\s*=\s*([0-9.eE+-]+)", out)
    if not m:
        raise RuntimeError("could not parse iterative BTE dense residual")
    residuals.append(("iterative BTE dense solve", float(m.group(1))))
    return residuals, out


def probe(tool_dirs):
    return CCB.probe_tools(tool_dirs)


def coverage_table():
    rows = [
        "DFPT EPA + Gaussian",
        "Direct Onsager spectra",
        "Tetrahedron (linear)",
        "Tetrahedron (optimized)",
        "q-dir LO-TO / Fröhlich",
        "SOC / spinor path",
        "Alloy tables / constant U",
        "IMP + neutral + PIE",
        "Iterative BTE / MRTA companion",
        "Analytical high-throughput",
        "GPU / MPI / I/O hardening",
    ]
    cols = ["Implemented", "Local validation", "External cross-code"]
    status = [
        ["Yes", "Yes", "Pending"],
        ["Yes", "Yes", "BoltzTraP compare"],
        ["Yes", "Yes", "Pending"],
        ["Yes", "Yes", "k-mesh check pending"],
        ["Yes", "Yes", "Polar material pending"],
        ["Yes", "Yes", "meta-GGA/SOC pending"],
        ["Yes", "Yes", "Other alloys pending"],
        ["Yes", "Yes", "AMSET/Phoebe pending"],
        ["Yes", "Yes", "k-resolved kernel pending"],
        ["Yes", "Yes", "External codes missing"],
        ["Partial", "Yes", "L40S / MPI-IO pending"],
    ]
    return rows, cols, status


def plot_residuals(residuals, path):
    labels = [r[0] for r in residuals]
    vals = [r[1] for r in residuals]
    y = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(9.2, 4.2))
    colors = ["#3b82f6", "#10b981", "#8b5cf6", "#f59e0b", "#ef4444"][:len(labels)]
    ax.barh(y, vals, color=colors, alpha=0.88)
    ax.set_yticks(y, labels)
    ax.set_xscale("log")
    ax.set_xlabel("maximum relative error / residual (log scale)")
    ax.set_title("EPIC STAR local validation residuals (lower is better)")
    ax.grid(axis="x", which="both", linestyle=":", alpha=0.45)
    lo = min(vals) / 3.0
    hi = max(vals) * 4.0
    ax.set_xlim(lo, hi)
    for yi, val in zip(y, vals):
        ax.text(val * 1.25, yi, f"{val:.2e}", va="center", fontsize=9)
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_coverage(rows, cols, status, path):
    # 0 = not available/pending, 1 = partial, 2 = yes
    def score(s):
        s_l = s.lower()
        if s_l.startswith("yes"):
            return 2
        if s_l.startswith("partial"):
            return 1
        return 0

    mat = np.array([[score(x) for x in row] for row in status])
    fig, ax = plt.subplots(figsize=(10.2, 6.4))
    cmap = matplotlib.colors.ListedColormap(["#e5e7eb", "#fbbf24", "#34d399"])
    ax.imshow(mat, cmap=cmap, vmin=0, vmax=2, aspect="auto")
    ax.set_xticks(np.arange(len(cols)), cols, fontsize=10)
    ax.set_yticks(np.arange(len(rows)), rows, fontsize=10)
    ax.set_title("EPIC STAR validation and comparison status (local evidence)")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            txt = status[i][j]
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.2,
                    color="#111827")
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", bottom=False, left=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_probe(probe_result, path):
    names = []
    state = []
    for exe in ("epic.x", "tau.epic.x", "frohlich.x", "pw.x", "ph.x", "epw.x",
                "perturbo", "phoebe", "amset"):
        names.append(exe)
        state.append("Found" if probe_result["executables"].get(exe) else "Missing")
    for mod in ("amset", "phoebe", "perturbo", "numpy"):
        names.append(f"{mod} (python)")
        state.append("Found" if probe_result["python_modules"].get(mod) else "Missing")
    y = np.arange(len(names))
    vals = [1 if s == "Found" else 0 for s in state]
    colors = ["#34d399" if v else "#ef4444" for v in vals]
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    ax.barh(y, vals, color=colors, alpha=0.9)
    ax.set_yticks(y, names)
    ax.set_xlim(0, 1.15)
    ax.set_xticks([0, 1], ["Missing", "Found"])
    ax.set_title("Local optional-code probe (no remote jobs)")
    for yi, s, v in zip(y, state, vals):
        ax.text(v + 0.03, yi, s, va="center", fontsize=9)
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tool-dir", action="append", default=[])
    args = ap.parse_args(argv)
    residuals, iterative_out = collect_metrics()
    probe_result = probe(args.tool_dir)
    rows, cols, status = coverage_table()
    FIG.mkdir(parents=True, exist_ok=True)
    plot_residuals(residuals, FIG / "validation_residuals.png")
    plot_coverage(rows, cols, status, FIG / "validation_coverage.png")
    plot_probe(probe_result, FIG / "external_tool_probe.png")
    metrics = {
        "schema": "EPICSTAR_VALIDATION_METRICS_V1",
        "residuals": [{"check": k, "max_relative_error": v} for k, v in residuals],
        "iterative_bte_stdout": iterative_out.strip().splitlines(),
        "probe": probe_result,
        "coverage": {"rows": rows, "columns": cols, "status": status},
        "figures": [
            "docs/figures/validation_residuals.png",
            "docs/figures/validation_coverage.png",
            "docs/figures/external_tool_probe.png",
        ],
    }
    METRICS.write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics["residuals"], indent=2))
    print(f"wrote {METRICS}")
    print(f"wrote figures to {FIG}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
