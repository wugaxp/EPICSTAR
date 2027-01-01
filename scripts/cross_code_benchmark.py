#!/usr/bin/env python3
"""Cross-code benchmark comparison and external-tool probe for EPIC STAR.

This tool does not pretend that unavailable external codes have run.  It
compares explicit reference values (EPW, Perturbo, Phoebe, AMSET, experiment,
etc.) with EPIC STAR results from numeric values, JSON files, or
``*.mobility.dat``/``*.sigma.dat`` files, and reports pass/fail/skip with
clear reasons.  External-code availability is probed independently.

Manifest schema: ``EPICSTAR_CROSS_CODE_V1``.  All values are normalised to
cm^2/Vs; a case may set ``requires_code`` and will be marked ``skipped`` when
that executable/Python package is unavailable.  See
``docs/WORKFLOW.md`` section 12 for an example.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SCHEMA = "EPICSTAR_CROSS_CODE_V1"
E_CHARGE = 1.602176634e-19
DEFAULT_REL_TOL = 0.10


def _resolve(path, base):
    p = Path(path)
    return p if p.is_absolute() else (Path(base) / p)


def _dotted(obj, key):
    cur = obj
    for token in str(key).split("."):
        if isinstance(cur, list):
            cur = cur[int(token)]
        elif isinstance(cur, dict):
            if token not in cur:
                raise KeyError(f"missing key '{token}' in JSON source")
            cur = cur[token]
        else:
            raise KeyError(f"cannot descend into {type(cur).__name__} at '{token}'")
    return cur


def _value_with_unit(value, unit, source_desc):
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{source_desc}: non-numeric value {value!r}")
    if not math.isfinite(x):
        raise ValueError(f"{source_desc}: non-finite value {x}")
    u = (unit or "cm2/Vs").replace(" ", "").replace("^", "")
    if u in ("cm2/Vs", "cm2V-1s-1", "cm2/Vs"):
        return x
    if u in ("m2/Vs", "m2V-1s-1"):
        return x * 1.0e4
    raise ValueError(f"{source_desc}: unsupported mobility unit {unit!r}")


def _read_dat_rows(path):
    header = []
    rows = []
    with Path(path).open() as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                header.append(s.lstrip("#").strip())
                continue
            try:
                rows.append([float(x.replace("D", "E").replace("d", "e")) for x in s.split()])
            except ValueError:
                continue
    if not rows:
        raise ValueError(f"{path}: no numeric rows")
    return header, rows


def _select_row(rows, selector, path):
    if selector is None:
        idx = 0
    elif isinstance(selector, int):
        idx = selector
    elif isinstance(selector, dict):
        if "row" in selector:
            idx = int(selector["row"])
        elif "mu_eV" in selector:
            target = float(selector["mu_eV"])
            idx = min(range(len(rows)), key=lambda i: abs(rows[i][0] - target))
        elif "carrier_density_m3" in selector:
            target = abs(float(selector["carrier_density_m3"]))
            idx = min(range(len(rows)), key=lambda i: abs(abs(rows[i][1]) - target))
        else:
            raise ValueError(f"{path}: unsupported selector {selector!r}")
    else:
        raise ValueError(f"{path}: unsupported selector {selector!r}")
    if idx < 0 or idx >= len(rows):
        raise ValueError(f"{path}: row selector {selector!r} out of range")
    return idx, rows[idx]


def _component_index(component):
    comps = ["xx", "xy", "xz", "yy", "yz", "zz"]
    c = str(component or "xx").lower()
    if c not in comps:
        raise ValueError(f"unsupported tensor component {component!r}")
    return 2 + comps.index(c), c


def _read_mobility_dat(path, selector=None, component="xx"):
    _, rows = _read_dat_rows(path)
    idx, row = _select_row(rows, selector, path)
    ci, c = _component_index(component)
    if len(row) <= ci:
        raise ValueError(f"{path}: missing component {c} in row {idx}")
    # mobility.dat is already in m^2/Vs
    return row[ci] * 1.0e4, {
        "format": "mobility_dat", "row": idx, "component": c,
        "mu_eV": row[0], "n_tot_m3": row[1],
    }


def _read_sigma_dat(path, selector=None, component="xx"):
    _, rows = _read_dat_rows(path)
    idx, row = _select_row(rows, selector, path)
    ci, c = _component_index(component)
    if len(row) <= ci:
        raise ValueError(f"{path}: missing component {c} in row {idx}")
    n = abs(row[1])
    if n <= 0.0:
        raise ValueError(f"{path}: cannot convert sigma to mobility at zero density row {idx}")
    # sigma.dat is in S/m; mu = sigma / (e n) in m^2/Vs
    return (row[ci] / (E_CHARGE * n)) * 1.0e4, {
        "format": "sigma_dat", "row": idx, "component": c,
        "mu_eV": row[0], "n_tot_m3": row[1],
    }


def read_source(spec, base_dir):
    """Read a numeric mobility source from a manifest side."""
    if spec is None:
        raise ValueError("missing source spec")
    desc = spec.get("label", "source")
    if "value" in spec:
        return _value_with_unit(spec["value"], spec.get("unit"), desc), {"format": "value"}
    if "json" in spec:
        p = _resolve(spec["json"], base_dir)
        data = json.loads(p.read_text())
        val = _dotted(data, spec.get("key", "mobility_cm2_Vs"))
        return _value_with_unit(val, spec.get("unit"), str(p)), {
            "format": "json", "path": str(p), "key": spec.get("key", "mobility_cm2_Vs"),
        }
    if "mobility_dat" in spec:
        p = _resolve(spec["mobility_dat"], base_dir)
        return _read_mobility_dat(p, spec.get("selector"), spec.get("component", "xx"))
    if "sigma_dat" in spec:
        p = _resolve(spec["sigma_dat"], base_dir)
        return _read_sigma_dat(p, spec.get("selector"), spec.get("component", "xx"))
    raise ValueError(f"{desc}: source needs value/json/mobility_dat/sigma_dat")


def probe_tools(tool_dirs=None, python_modules=("amset", "phoebe", "perturbo", "numpy")):
    """Report executable and Python-package availability without running codes."""
    dirs = []
    env_bin = os.environ.get("QE_BIN")
    if env_bin:
        dirs.append(env_bin)
    if tool_dirs:
        if isinstance(tool_dirs, str):
            dirs.append(tool_dirs)
        else:
            dirs.extend(tool_dirs)
    executables = ["epic.x", "tau.epic.x", "frohlich.x", "pw.x", "ph.x",
                   "epw.x", "perturbo", "phoebe", "amset"]
    found = {}
    for exe in executables:
        p = shutil.which(exe)
        if p is None:
            for d in dirs:
                cand = Path(d) / exe
                if cand.is_file() and os.access(cand, os.X_OK):
                    p = str(cand)
                    break
        found[exe] = p
    mods = {}
    for mod in python_modules:
        mods[mod] = importlib.util.find_spec(mod) is not None
    return {"executables": found, "python_modules": mods}


def _tool_available(tool, probe):
    if not tool:
        return True
    return bool(probe["executables"].get(tool) or probe["python_modules"].get(tool))


def compare_case(case, base_dir, probe):
    name = str(case.get("name", "unnamed"))
    req = case.get("requires_code")
    if req and not _tool_available(req, probe):
        return {"name": name, "status": "skipped",
                "reason": f"required tool/code '{req}' not available",
                "requires_code": req}
    if "epicstar" not in case or "reference" not in case:
        return {"name": name, "status": "error", "reason": "missing epicstar/reference source"}
    try:
        val_e, meta_e = read_source(case["epicstar"], base_dir)
        val_r, meta_r = read_source(case["reference"], base_dir)
    except Exception as exc:
        return {"name": name, "status": "error", "reason": str(exc)}
    rel_tol = float(case.get("relative_tolerance", DEFAULT_REL_TOL))
    abs_tol = float(case.get("absolute_tolerance", 0.0))
    diff = abs(val_e - val_r)
    allowed = abs_tol + rel_tol * max(abs(val_r), 1.0e-30)
    rel_diff = diff / max(abs(val_r), 1.0e-30)
    ok = diff <= allowed
    out = {
        "name": name,
        "status": "pass" if ok else "fail",
        "epicstar_cm2_Vs": val_e,
        "reference_cm2_Vs": val_r,
        "absolute_difference_cm2_Vs": diff,
        "relative_difference": rel_diff,
        "relative_tolerance": rel_tol,
        "absolute_tolerance": abs_tol,
        "allowed_difference_cm2_Vs": allowed,
        "epicstar_meta": meta_e,
        "reference_meta": meta_r,
        "reference_code": case.get("reference", {}).get("code"),
    }
    return out


def run_manifest(manifest_path, tool_dirs=None):
    manifest_path = Path(manifest_path)
    data = json.loads(manifest_path.read_text())
    if data.get("schema") != SCHEMA:
        raise ValueError(f"manifest schema must be {SCHEMA}")
    probe = probe_tools(tool_dirs)
    cases = data.get("cases", [])
    if not isinstance(cases, list):
        raise ValueError("manifest 'cases' must be a list")
    results = [compare_case(c, manifest_path.parent, probe) for c in cases]
    counts = {k: sum(1 for r in results if r["status"] == k)
              for k in ("pass", "fail", "skipped", "error")}
    return {"schema": SCHEMA, "manifest": str(manifest_path),
            "probe": probe, "counts": counts, "results": results}


def write_report(report, json_path=None, markdown_path=None):
    text = json.dumps(report, indent=2)
    if json_path:
        Path(json_path).write_text(text + "\n")
    if markdown_path:
        lines = [
            "# EPIC STAR cross-code benchmark report",
            "",
            f"Manifest: `{report.get('manifest', '-')}`",
            "",
            "## External tool availability",
            "",
            "| executable/module | status |",
            "|---|---|",
        ]
        for k, v in report["probe"]["executables"].items():
            lines.append(f"| `{k}` | {'available: `'+v+'`' if v else 'missing'} |")
        for k, v in report["probe"]["python_modules"].items():
            lines.append(f"| `{k}` (Python) | {'available' if v else 'missing'} |")
        lines += ["", "## Results", "",
                  "| case | status | EPIC STAR (cm2/Vs) | reference (cm2/Vs) | rel. diff | tol | reason |",
                  "|---|---|---:|---:|---:|---:|---|"]
        for r in report["results"]:
            if r["status"] in ("pass", "fail"):
                lines.append(
                    f"| {r['name']} | {r['status']} | "
                    f"{r['epicstar_cm2_Vs']:.5g} | {r['reference_cm2_Vs']:.5g} | "
                    f"{r['relative_difference']:.3e} | {r['relative_tolerance']:.3g} | |"
                )
            else:
                lines.append(f"| {r['name']} | {r['status']} | | | | | {r.get('reason','')} |")
        lines += ["", f"Counts: `{report['counts']}`", ""]
        Path(markdown_path).write_text("\n".join(lines))
    return text


def self_test():
    """Exercise pass/fail/skip, JSON and mobility.dat parsing, and units."""
    with tempfile.TemporaryDirectory(prefix="epicstar_cross_code_") as td:
        root = Path(td)
        (root / "run").mkdir()
        (root / "run" / "epic.mobility.dat").write_text(
            "#mobility in m^2.V^{-1}.s^{-1}\n"
            "# mu n mob_xx\n"
            "6.20 -0.2E+27 -0.02747 0.0 0.0 -0.02747 0.0 -0.02747\n"
            "6.50 0.1E+28 0.14800 0.0 0.0 0.14800 0.0 0.14800\n"
        )
        (root / "run" / "epic.sigma.dat").write_text(
            "#conductivity\n"
            "6.50 1.0E+22 2.371E+02 0.0 0.0 2.371E+02 0.0 2.371E+02\n"
        )
        (root / "ref.json").write_text(json.dumps({"mobility_cm2_Vs": 1480.0}))
        manifest = {
            "schema": SCHEMA,
            "cases": [
                {"name": "json-pass", "epicstar": {"mobility_dat": "run/epic.mobility.dat",
                  "selector": {"mu_eV": 6.5}, "component": "xx"},
                 "reference": {"code": "synthetic", "json": "ref.json",
                               "key": "mobility_cm2_Vs"},
                 "relative_tolerance": 0.01},
                {"name": "json-fail", "epicstar": {"mobility_dat": "run/epic.mobility.dat",
                  "selector": {"mu_eV": 6.5}, "component": "xx"},
                 "reference": {"value": 2000.0, "unit": "cm2/Vs"},
                 "relative_tolerance": 0.01},
                {"name": "sigma-convert", "epicstar": {"sigma_dat": "run/epic.sigma.dat",
                  "selector": {"mu_eV": 6.5}},
                 "reference": {"value": 0.148, "unit": "m2/Vs"},
                 "relative_tolerance": 0.01},
                {"name": "skip-missing-tool", "requires_code": "not_a_tool_xyz",
                 "epicstar": {"value": 1.0}, "reference": {"value": 1.0}},
            ],
        }
        mp = root / "manifest.json"
        mp.write_text(json.dumps(manifest, indent=2))
        rep = run_manifest(mp)
        statuses = {r["name"]: r["status"] for r in rep["results"]}
        expected = {"json-pass": "pass", "json-fail": "fail",
                    "sigma-convert": "pass", "skip-missing-tool": "skipped"}
        if statuses != expected:
            raise AssertionError(f"self-test status mismatch: {statuses} != {expected}")
        # Check JSON output and report generation.
        out_json = root / "report.json"
        out_md = root / "report.md"
        write_report(rep, out_json, out_md)
        if not out_json.exists() or not out_md.exists():
            raise AssertionError("report files not written")
        print("cross-code benchmark self-test: PASS", statuses)
        return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, help="cross-code manifest JSON")
    ap.add_argument("--tool-dir", action="append", default=[],
                    help="additional directory searched for executables (repeatable)")
    ap.add_argument("--json-out", type=Path, default=None)
    ap.add_argument("--markdown-out", type=Path, default=None)
    ap.add_argument("--probe", action="store_true", help="only print availability")
    ap.add_argument("--self-test", action="store_true", help="run internal comparison self-test")
    args = ap.parse_args(argv)
    if args.self_test:
        return self_test()
    if args.probe or not args.manifest:
        probe = probe_tools(args.tool_dir)
        print(json.dumps({"schema": "EPICSTAR_TOOL_PROBE_V1", "probe": probe}, indent=2))
        return 0
    report = run_manifest(args.manifest, args.tool_dir)
    write_report(report, args.json_out, args.markdown_out)
    print(json.dumps(report["counts"], indent=2))
    for r in report["results"]:
        if r["status"] in ("pass", "fail"):
            print(f"{r['status']:4s} {r['name']}: epicstar={r['epicstar_cm2_Vs']:.5g} "
                  f"ref={r['reference_cm2_Vs']:.5g} rel={r['relative_difference']:.3e}")
        else:
            print(f"{r['status']:7s} {r['name']}: {r.get('reason','')}")
    return 1 if report["counts"]["fail"] or report["counts"]["error"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
