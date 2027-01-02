#!/usr/bin/env python3
"""Run the local EPIC STAR validation/regression suite.

The suite always runs the installed self-contained checks:
  * syntax compilation of all scripts in this directory;
  * iterative BTE/MRTA validation (synthetic k-resolved kernel);
  * analytical high-throughput transport validation;
  * cross-code benchmark self-test;
  * optional external-tool probe (EPIC/QE/EPW/Perturbo/Phoebe/AMSET).
If ``--manifest`` is supplied, it also runs the cross-code comparison
manifest and fails the suite on comparison failures (unavailable optional
tools are reported as skipped, not failed).

Data-dependent validators that need a completed run directory
(``validate_alloy_table.py``, ``validate_frohlich_qdir.py``,
``validate_neutral_impurity.py``, ``validate_onsager_direct.py``,
``validate_optimized_tetra.py``, ``validate_soc.py``) are reported as
``skipped`` unless invoked separately with their required files.  This makes
the suite safe to run in a clean checkout without inventing fake data.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCHEMA = "EPICSTAR_VALIDATION_SUITE_V1"


def run_one(name, cmd, timeout):
    t0 = time.monotonic()
    try:
        p = subprocess.run(cmd, cwd=str(HERE), capture_output=True,
                           text=True, timeout=timeout)
        elapsed = time.monotonic() - t0
        tail = "\n".join((p.stdout + "\n" + p.stderr).strip().splitlines()[-12:])
        return {"name": name, "status": "pass" if p.returncode == 0 else "fail",
                "returncode": p.returncode, "elapsed_s": round(elapsed, 3),
                "output_tail": tail}
    except subprocess.TimeoutExpired as exc:
        elapsed = time.monotonic() - t0
        return {"name": name, "status": "fail", "returncode": None,
                "elapsed_s": round(elapsed, 3),
                "output_tail": f"TIMEOUT after {timeout}s: {exc}"}


def syntax_check():
    t0 = time.monotonic()
    bad = []
    files = sorted(HERE.glob("*.py"))
    for path in files:
        try:
            compile(path.read_text(), str(path), "exec")
        except Exception as exc:
            bad.append(f"{path.name}: {exc}")
    return {"name": "compile_all_scripts", "status": "pass" if not bad else "fail",
            "checked": len(files), "failures": bad,
            "elapsed_s": round(time.monotonic() - t0, 3)}


def write_report(report, json_path=None, md_path=None):
    text = json.dumps(report, indent=2)
    if json_path:
        Path(json_path).write_text(text + "\n")
    if md_path:
        lines = ["# EPIC STAR local validation/regression report", "",
                 f"Python: `{report['python']}`", "",
                 "## Checks", "", "| check | status | details |", "|---|---|---|"]
        for c in report["checks"]:
            detail = c.get("reason") or c.get("output_tail", "").replace("\n", " ; ")[:180]
            lines.append(f"| {c['name']} | {c['status']} | {detail} |")
        if report.get("probe"):
            lines += ["", "## Available tools", "", "| tool | status |", "|---|---|"]
            for k, v in report["probe"]["executables"].items():
                lines.append(f"| `{k}` | {('available: `'+v+'`') if v else 'missing'} |")
            for k, v in report["probe"]["python_modules"].items():
                lines.append(f"| `{k}` (Python) | {'available' if v else 'missing'} |")
        if report.get("cross_code"):
            lines += ["", "## Cross-code comparison", "",
                      f"Counts: `{report['cross_code']['counts']}`", ""]
            for r in report["cross_code"]["results"]:
                if r["status"] in ("pass", "fail"):
                    lines.append(f"- **{r['status']}** `{r['name']}`: "
                                 f"EPIC={r['epicstar_cm2_Vs']:.5g}, "
                                 f"ref={r['reference_cm2_Vs']:.5g}, "
                                 f"rel={r['relative_difference']:.3e}")
                else:
                    lines.append(f"- **{r['status']}** `{r['name']}`: {r.get('reason','')}")
        lines += ["", f"Summary: `{report['summary']}`", ""]
        Path(md_path).write_text("\n".join(lines))
    return text


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, default=None,
                    help="optional EPICSTAR_CROSS_CODE_V1 manifest")
    ap.add_argument("--tool-dir", action="append", default=[],
                    help="directory searched for optional executables")
    ap.add_argument("--report-json", type=Path, default=None)
    ap.add_argument("--report-md", type=Path, default=None)
    ap.add_argument("--timeout", type=int, default=600)
    args = ap.parse_args(argv)

    py = sys.executable
    checks = []
    checks.append(syntax_check())
    for name, script in (
        ("iterative_bte_validation", "validate_iterative_bte.py"),
        ("analytical_transport_validation", "validate_analytical_transport.py"),
        ("cross_code_self_test", "cross_code_benchmark.py"),
        ("q2d_validation", "validate_q2d.py"),
        ("q2d_wavefunction_validation", "q2d_dipolar.py"),
        ("q2d_fortran_validation", "validate_q2d_fortran.py"),
    ):
        cmd = [py, str(HERE / script)]
        if name in ("cross_code_self_test", "q2d_validation",
                    "q2d_wavefunction_validation"):
            cmd.append("--self-test")
        checks.append(run_one(name, cmd, args.timeout))

    # Explicitly report data-dependent validators as skipped (not silently lost).
    for script in ("validate_alloy_table.py", "validate_frohlich_qdir.py",
                   "validate_neutral_impurity.py", "validate_onsager_direct.py",
                   "validate_optimized_tetra.py", "validate_soc.py",
                   "validate_q2d.py"):
        checks.append({
            "name": script.replace("validate_", "data_").replace(".py", ""),
            "status": "skipped",
            "reason": "requires a completed run directory/input files; invoke directly with data arguments",
        })

    sys.path.insert(0, str(HERE))
    import cross_code_benchmark as CCB  # noqa: E402

    probe = CCB.probe_tools(args.tool_dir)
    cross_report = None
    if args.manifest:
        try:
            cross_report = CCB.run_manifest(args.manifest, args.tool_dir)
            counts = cross_report["counts"]
            ok = counts["fail"] == 0 and counts["error"] == 0
            checks.append({
                "name": "cross_code_manifest",
                "status": "pass" if ok else "fail",
                "reason": f"counts={counts}",
            })
        except Exception as exc:
            checks.append({
                "name": "cross_code_manifest", "status": "fail",
                "reason": str(exc),
            })

    counts = {"pass": sum(c["status"] == "pass" for c in checks),
              "fail": sum(c["status"] == "fail" for c in checks),
              "skipped": sum(c["status"] == "skipped" for c in checks)}
    report = {
        "schema": SCHEMA,
        "python": py,
        "checks": checks,
        "probe": probe,
        "cross_code": cross_report,
        "summary": counts,
    }
    write_report(report, args.report_json, args.report_md)
    for c in checks:
        if c["status"] == "pass":
            print(f"PASS    {c['name']}")
        elif c["status"] == "skipped":
            print(f"SKIP    {c['name']}: {c.get('reason','')}")
        else:
            print(f"FAIL    {c['name']}: {c.get('reason') or c.get('output_tail','')}")
            if c.get("output_tail"):
                print(c["output_tail"])
    print(json.dumps({"summary": counts}, indent=2))
    return 1 if counts["fail"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
