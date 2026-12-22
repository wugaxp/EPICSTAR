#!/usr/bin/env python3
"""Quantify electron alloy scattering in the EPIC STAR fixed-Si benchmark.

For each Ge mole fraction, this script runs the non-alloy ``eph`` reference
with the same fixed benchmark transport data and compares it with the
``eph-alloy`` calculation.  The difference isolates the effect of the PRL 97,
096606 (2006) n-type M-A/F alloy model on the electron mobility.

The joined input uses the shipped Si benchmark electronic structure and
electron-phonon matrix elements; it is an alloy-model sensitivity test, not a
converged SiGe VCA production mobility.  Alloy-channel fractions are read
from ``prefix.invtau_alloy.dat`` on the conduction-energy rows.
"""
import argparse
import csv
import json
import os
import subprocess
from pathlib import Path

BENCHMARK_FILES = ("transdos", "sigxx", "curv", "epic.g2", "epic.F")


def parse_mobility(path):
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            cols = s.split()
            if len(cols) < 3:
                continue
            return {
                "mu_grid_eV": float(cols[0]),
                "n_m3": float(cols[1]),
                "mobility_m2_Vs": float(cols[2]),
            }
    raise RuntimeError(f"no mobility data in {path}")


def run_eph(tau_bin, benchmark_dir, work, prefix, x, volume, timeout):
    work.mkdir(parents=True, exist_ok=True)
    for suffix in BENCHMARK_FILES:
        src = Path(benchmark_dir) / f"{prefix}.{suffix}"
        if not src.exists():
            raise FileNotFoundError(src)
        dst = work / f"{prefix}.{suffix}"
        if dst.exists() or dst.is_symlink():
            dst.unlink()
        dst.symlink_to(src.resolve())
    tau_input = "\n".join([
        prefix,
        "2",
        "300",
        "6.5 6.51",
        "2",
        "eph",
        f"{volume:.8f}",
        "",
    ]) + "\n"
    (work / "tau.in").write_text(tau_input)
    with open(work / "tau.in", "r") as inp, \
         open(work / "tau.out", "w") as out, \
         open(work / "tau.err", "w") as err:
        proc = subprocess.run(
            [tau_bin], cwd=work, stdin=inp, stdout=out, stderr=err,
            timeout=timeout,
        )
    if proc.returncode != 0:
        raise RuntimeError(
            f"tau.epic.x eph failed at x={x}: "
            f"{(work / 'tau.err').read_text(errors='replace')[-500:]}"
        )
    e = parse_mobility(work / f"{prefix}.e.mobility.dat")
    h = parse_mobility(work / f"{prefix}.h.mobility.dat")
    return e, h


def alloy_channel_fractions(path):
    """Return conduction weighted fractions of intra, g, f alloy channels."""
    rows = []
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split()
            if len(cols) < 6:
                continue
            intra, inter_g, inter_f, total = map(float, cols[2:6])
            if total <= 0.0:
                continue
            # Valence rows have only P_intra; the Delta g/f columns are
            # nonzero only for the conduction-electron alloy channels.
            if inter_g + inter_f > 0.0:
                rows.append((intra, inter_g, inter_f, total))
    if not rows:
        return {
            "n_conduction_rows": 0,
            "intravalley_fraction": None,
            "g_intervalley_fraction": None,
            "f_intervalley_fraction": None,
        }
    total = sum(r[3] for r in rows)
    return {
        "n_conduction_rows": len(rows),
        "intravalley_fraction": sum(r[0] for r in rows) / total,
        "g_intervalley_fraction": sum(r[1] for r in rows) / total,
        "f_intervalley_fraction": sum(r[2] for r in rows) / total,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary",
                    default="/home/wug/SiGe_mobility/epicstar_r2scan_mobility/mobility_summary.json",
                    help="existing eph-alloy benchmark summary JSON")
    ap.add_argument("--benchmark-dir",
                    default="/home/wug/SiGe_mobility/boltztrap_bench/Si.benchmark/boltztrap")
    ap.add_argument("--tau-bin", default="/home/wug/QE-dm/bin/tau.epic.x")
    ap.add_argument("--outdir",
                    default="/home/wug/SiGe_mobility/epicstar_r2scan_mobility/electron_effect")
    ap.add_argument("--prefix", default="Si")
    ap.add_argument("--parameter-set", default="published",
                    help="label to read from mobility_summary.json")
    ap.add_argument("--timeout", type=float, default=30.0)
    args = ap.parse_args()

    summary = json.load(open(args.summary))
    rows = [r for r in summary["rows"]
            if r["parameter_set"] == args.parameter_set]
    if not rows:
        raise SystemExit(f"no rows for parameter set {args.parameter_set!r}")
    rows.sort(key=lambda r: r["x_Ge"])

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    result_rows = []
    for row in rows:
        x = float(row["x_Ge"])
        volume = float(row["volume_angstrom3"])
        tag = f"x{round(x * 100):03d}"
        work = outdir / "eph_baseline" / tag
        e_ref, h_ref = run_eph(args.tau_bin, args.benchmark_dir, work,
                               args.prefix, x, volume, args.timeout)
        mu_e_total = float(row["electron_mobility_cm2_Vs"])
        mu_h_total = float(row["hole_mobility_cm2_Vs"])
        mu_e_eph = e_ref["mobility_m2_Vs"] * 1.0e4
        mu_h_eph = h_ref["mobility_m2_Vs"] * 1.0e4
        inv_alloy_e = 1.0 / mu_e_total - 1.0 / mu_e_eph
        mu_e_alloy_only = (1.0 / inv_alloy_e) if inv_alloy_e > 0.0 else None
        inv_alloy_h = 1.0 / mu_h_total - 1.0 / mu_h_eph
        mu_h_alloy_only = (1.0 / inv_alloy_h) if inv_alloy_h > 0.0 else None
        fractions = alloy_channel_fractions(
            Path(args.summary).parent / args.parameter_set / tag
            / f"{args.prefix}.invtau_alloy.dat"
        )
        result_rows.append({
            "x_Ge": x,
            "parameter_set": args.parameter_set,
            "electron_eph_only_cm2_Vs": mu_e_eph,
            "electron_eph_plus_alloy_cm2_Vs": mu_e_total,
            "electron_alloy_only_estimate_cm2_Vs": mu_e_alloy_only,
            "electron_mobility_reduction_percent": 100.0 * (1.0 - mu_e_total / mu_e_eph),
            "hole_eph_only_cm2_Vs": mu_h_eph,
            "hole_eph_plus_alloy_cm2_Vs": mu_h_total,
            "hole_alloy_only_estimate_cm2_Vs": mu_h_alloy_only,
            "hole_mobility_reduction_percent": 100.0 * (1.0 - mu_h_total / mu_h_eph),
            **fractions,
        })
        alloy_text = (f"{mu_e_alloy_only:.1f}"
                      if mu_e_alloy_only is not None else "inf")
        frac_text = ("(0,0,0)" if fractions["intravalley_fraction"] is None
                     else f"({fractions['intravalley_fraction']:.3f},"
                          f"{fractions['g_intervalley_fraction']:.3f},"
                          f"{fractions['f_intervalley_fraction']:.3f})")
        print(f"x={x:.2f} eph={mu_e_eph:.1f} total={mu_e_total:.1f} "
              f"alloy_only~{alloy_text} "
              f"drop={100.0 * (1.0 - mu_e_total / mu_e_eph):.1f}% "
              f"frac={frac_text}")

    out_json = outdir / "electron_alloy_effect.json"
    out_csv = outdir / "electron_alloy_effect.csv"
    with open(out_json, "w") as fh:
        json.dump({
            "scope": ("fixed Si benchmark e-ph data; PRL 97 n-type M-A/F "
                      "alloy model sensitivity, not SiGe VCA production"),
            "summary_source": os.path.abspath(args.summary),
            "benchmark_dir": os.path.abspath(args.benchmark_dir),
            "parameter_set": args.parameter_set,
            "rows": result_rows,
        }, fh, indent=2)
    fields = list(result_rows[0].keys())
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(result_rows)


if __name__ == "__main__":
    main()
