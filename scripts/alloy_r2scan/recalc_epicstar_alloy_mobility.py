#!/usr/bin/env python3
"""Recalculate EPIC STAR alloy-scattering benchmark mobilities.

This driver evaluates tau.epic.x on the shipped Si benchmark transport data
for x_Ge = 0.00..0.30 in 0.05 steps and compares the selectable alloy
parameter sets (published, r2scan-raw, r2scan-aligned).

The supplied benchmark electronic structure/phonon data is fixed Si data.
These numbers are a regression and parameter-sensitivity check for the new
r2SCAN hole alloy fit, not converged SiGe VCA production mobilities.  Use
composition-specific VCA NSCF/epa.k/epic.g2 data for production.

Example:
  python3 recalc_epicstar_alloy_mobility.py \
      --benchmark-dir /home/wug/SiGe_mobility/boltztrap_bench/Si.benchmark/boltztrap \
      --tau-bin /home/wug/QE-dm/bin/tau.epic.x \
      --outdir /home/wug/SiGe_mobility/epicstar_r2scan_mobility
"""
import argparse
import csv
import json
import os
import subprocess
from pathlib import Path

PARAM_SETS = {
    "published": "published PRB 75, 155201 (2007) scalar-relativistic fit",
    "r2scan-raw": "r2SCAN HGH-parent relaxed 64-atom raw N*dE fit",
    "r2scan-aligned": "r2SCAN HGH-parent relaxed 64-atom far-field aligned fit",
}

# same coefficients as tau.epic.f90 get_maf_hole_coeffs
HOLE_DV = {
    "published": (0.1250, -0.0787, 0.6992),
    "r2scan-raw": (-0.01569828, 0.04229629, 0.71739845),
    "r2scan-aligned": (0.25253308, -0.15827573, 0.65218451),
}
R2SCAN_LATTICE_FIT = (-0.0843475, 0.25516595, 5.3738138)


def optional_float(row, idx):
    try:
        return float(row[idx])
    except (IndexError, ValueError):
        return None


def parse_mobility_file(path):
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            cols = s.split()
            if len(cols) < 3:
                continue
            return {
                "mu_eV": float(cols[0]),
                "n_m3": optional_float(cols, 1),
                "mob_xx_m2_Vs": optional_float(cols, 2),
            }
    raise RuntimeError(f"no data rows in {path}")


def r2scan_volume(x):
    c2, c1, c0 = R2SCAN_LATTICE_FIT
    a = c2 * x * x + c1 * x + c0
    return a ** 3 / 4.0


def run_one(tau_bin, benchmark_dir, outdir, prefix, parameter_set, x,
            volume, timeout):
    tag = f"x{round(x * 100):03d}"
    work = Path(outdir) / parameter_set / tag
    work.mkdir(parents=True, exist_ok=True)
    for suffix in ("transdos", "sigxx", "curv", "epic.g2", "epic.F"):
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
        "eph-alloy",
        f"{volume:.8f}",
        "",
        f"{x:.2f} {parameter_set}",
        "",
    ])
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
            f"tau.epic.x failed for {parameter_set} x={x:.2f}: "
            f"{(work / 'tau.err').read_text(errors='replace')[-500:]}"
        )
    e = parse_mobility_file(work / f"{prefix}.e.mobility.dat")
    h = parse_mobility_file(work / f"{prefix}.h.mobility.dat")
    c2, c1, c0 = HOLE_DV[parameter_set]
    return {
        "x_Ge": x,
        "parameter_set": parameter_set,
        "alloy_label": PARAM_SETS[parameter_set],
        "volume_angstrom3": volume,
        "dV_h_eV": c2 * x * x + c1 * x + c0,
        "mu_eV": e["mu_eV"],
        "n_e_m3": e["n_m3"],
        "n_h_m3": h["n_m3"],
        "electron_mobility_m2_Vs": e["mob_xx_m2_Vs"],
        "hole_mobility_m2_Vs": h["mob_xx_m2_Vs"],
        "electron_mobility_cm2_Vs": e["mob_xx_m2_Vs"] * 1.0e4,
        "hole_mobility_cm2_Vs": h["mob_xx_m2_Vs"] * 1.0e4,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--benchmark-dir", required=True)
    ap.add_argument("--tau-bin", default="/home/wug/QE-dm/bin/tau.epic.x")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--prefix", default="Si")
    ap.add_argument("--volume", type=float, default=39.14770475,
                    help="fixed benchmark primitive-cell volume in Ang^3")
    ap.add_argument("--r2scan-volume", action="store_true",
                    help="use composition-dependent relaxed r2SCAN lattice volume")
    ap.add_argument("--parameter-sets",
                    default="published,r2scan-raw,r2scan-aligned")
    ap.add_argument("--compositions",
                    default="0.00,0.05,0.10,0.15,0.20,0.25,0.30")
    ap.add_argument("--timeout", type=float, default=30.0)
    args = ap.parse_args()
    sets = [s.strip() for s in args.parameter_sets.split(",") if s.strip()]
    xs = [float(s) for s in args.compositions.split(",") if s.strip()]
    for s in sets:
        if s not in HOLE_DV:
            raise SystemExit(f"invalid parameter set: {s}")

    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    rows = []
    for s in sets:
        for x in xs:
            volume = r2scan_volume(x) if args.r2scan_volume else args.volume
            row = run_one(args.tau_bin, args.benchmark_dir, args.outdir,
                          args.prefix, s, x, volume, args.timeout)
            rows.append(row)
            print(f"{s:15s} x={x:.2f} dV={row['dV_h_eV']:.6f} eV "
                  f"mue={row['electron_mobility_cm2_Vs']:.3f} "
                  f"muh={row['hole_mobility_cm2_Vs']:.3f} cm2/Vs")
    summary = {
        "scope": ("EPIC STAR Si benchmark transport data; parameter and "
                  "r2SCAN-alloy-fit sensitivity, not converged SiGe production"),
        "benchmark_dir": os.path.abspath(args.benchmark_dir),
        "fixed_prefix": args.prefix,
        "temperature_K": 300.0,
        "volume_mode": "r2scan_relaxed" if args.r2scan_volume else "benchmark_fixed",
        "rows": rows,
    }
    with open(Path(args.outdir) / "mobility_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    with open(Path(args.outdir) / "mobility_summary.csv", "w", newline="") as fh:
        fields = ["parameter_set", "x_Ge", "dV_h_eV", "volume_angstrom3",
                  "mu_eV", "n_e_m3", "n_h_m3",
                  "electron_mobility_m2_Vs", "hole_mobility_m2_Vs",
                  "electron_mobility_cm2_Vs", "hole_mobility_cm2_Vs"]
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
