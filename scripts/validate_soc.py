#!/usr/bin/env python3
"""Validate EPIC STAR spinor/SOC inputs and optional transport artifacts.

This is a read-only diagnostic intended for production SOC/noncollinear runs.
It checks the QE NSCF output, the converter's Kramers/``gs`` bookkeeping,
BoltzTraP ``.energyso``/``.epa.eig`` files and the ``tau.epic.x`` input line
that selects the spin degeneracy.  It is deliberately self-contained and can
be run on a completed benchmark or before a production calculation.

Examples::

    validate_soc.py --nscf-out nscf.out \
        --epa-eig fr00.epa.eig --reference-eig reference/fr00.epa.eig \
        --energyso fr00.energyso --tau-input tau_eph.in

Exit status is non-zero on a hard inconsistency (malformed file, wrong
spin/electron convention, or split Kramers pairs in a non-magnetic SOC run).
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np


def _load_converter():
    here = Path(__file__).resolve()
    src = here.parents[1] / "src" / "qe2boltz-epic.py"
    spec = importlib.util.spec_from_file_location("qe2boltz_epic", src)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load converter from {src}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _read_eig(path: Path):
    with path.open() as f:
        first = f.readline().split()
        if len(first) != 2:
            raise ValueError(f"{path}: missing 'nk nbnd' header")
        nk, nbnd = int(first[0]), int(first[1])
        rows = [np.array([float(x) for x in line.split()]) for line in f if line.strip()]
    if len(rows) != nk:
        raise ValueError(f"{path}: expected {nk} rows, found {len(rows)}")
    if any(len(r) != 3 + nbnd for r in rows):
        raise ValueError(f"{path}: row width does not match nbnd={nbnd}")
    arr = np.asarray(rows)
    if not np.isfinite(arr).all():
        raise ValueError(f"{path}: non-finite values")
    return nk, nbnd, arr


def _read_energyso(path: Path):
    with path.open() as f:
        title = f.readline().strip()
        nk = int(f.readline().strip())
        energies = []
        krows = []
        current = None
        for line in f:
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) == 4:
                # QE/BoltzTraP k header: kx ky kz nbnd
                krows.append((float(fields[0]), float(fields[1]), float(fields[2]), int(fields[3])))
                current = int(fields[3])
            else:
                if current is None:
                    raise ValueError(f"{path}: energy line before k header")
                energies.append(float(fields[0]))
    if len(krows) != nk:
        raise ValueError(f"{path}: expected {nk} k headers, found {len(krows)}")
    expected = sum(r[3] for r in krows)
    if len(energies) != expected:
        raise ValueError(f"{path}: expected {expected} eigenvalues, found {len(energies)}")
    return title, nk, krows, np.asarray(energies)


def _numeric_file_difference(a: Path, b: Path):
    """Compare all numeric tokens in two text files (e.g. epic.g2)."""
    def tokens(path):
        vals = []
        for line in path.read_text().splitlines():
            try:
                vals.extend(float(x) for x in line.split())
            except ValueError:
                pass
        return np.asarray(vals, dtype=float)
    x, y = tokens(a), tokens(b)
    if x.size != y.size:
        return None
    return float(np.max(np.abs(x - y))), float(np.max(np.abs(x - y) / (np.abs(y) + 1e-30)))


def _read_tau_input(path: Path):
    lines = path.read_text().splitlines()
    if len(lines) < 6:
        raise ValueError(f"{path}: tau.epic input is too short")
    gs = float(lines[1].split()[0])
    epic_type = lines[5].split()[0]
    return gs, epic_type


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nscf-out", type=Path, required=True)
    ap.add_argument("--epa-eig", type=Path, default=None)
    ap.add_argument("--reference-eig", type=Path, default=None)
    ap.add_argument("--energyso", type=Path, default=None)
    ap.add_argument("--tau-input", type=Path, default=None)
    ap.add_argument("--epic-g2", type=Path, default=None)
    ap.add_argument("--reference-g2", type=Path, default=None)
    ap.add_argument("--report", type=Path, default=None)
    args = ap.parse_args(argv)

    conv = _load_converter()
    data = conv.parse_qe_output(args.nscf_out)
    diag = conv.validate_spinor_data(data)
    if not diag["spinor"]:
        raise SystemExit("input is not noncollinear/SOC data")

    report = {
        "nscf_out": str(args.nscf_out),
        "diagnostics": diag,
        "checks": {},
    }
    failures = []

    if diag["kramers_checked"] and diag["kramers_ok"] is False:
        failures.append("non-magnetic spinor Kramers pairs are split")

    if args.epa_eig:
        nk, nbnd, arr = _read_eig(args.epa_eig)
        n_expected = data["nkpt"] * len(data["rot"]) * (2 if not data["magnetic"] else 1)
        report["checks"]["epa_eig"] = {
            "nk": nk,
            "nbnd": nbnd,
            "unique_k": int(len({tuple(np.round(r[:3], 6)) for r in arr})),
            "symmetry_upper_bound": n_expected,
            "nbnd_matches_qe": nbnd == data["nbnd"],
        }
        if nbnd != data["nbnd"]:
            failures.append("epa.eig nbnd differs from QE nbnd")
        if args.reference_eig:
            nk2, nb2, arr2 = _read_eig(args.reference_eig)
            if nb2 != nbnd:
                failures.append("reference epa.eig nbnd differs")
            else:
                d1 = {tuple(np.round(r[:3], 5)): np.sort(r[3:]) for r in arr}
                d2 = {tuple(np.round(r[:3], 5)): np.sort(r[3:]) for r in arr2}
                common = set(d1) & set(d2)
                if len(common) != len(d1) or len(common) != len(d2):
                    failures.append(
                        f"epa.eig k-point sets differ: {len(d1)} vs {len(d2)}, common {len(common)}"
                    )
                else:
                    max_diff = max(float(np.max(np.abs(d1[k] - d2[k]))) for k in common)
                    report["checks"]["epa_eig_reference"] = {
                        "common_k": len(common),
                        "max_energy_diff_eV": max_diff,
                    }
                    if max_diff > 1.0e-4:
                        failures.append(f"epa.eig differs from reference by {max_diff:.3e} eV")

    if args.energyso:
        title, nk, krows, energies = _read_energyso(args.energyso)
        report["checks"]["energyso"] = {
            "title": title,
            "nk": nk,
            "nbnd": krows[0][3] if krows else 0,
            "nk_matches_qe_irreducible": nk == data["nkpt"],
        }
        if nk != data["nkpt"]:
            failures.append("energyso nk differs from QE irreducible nk")

    if args.epic_g2 and args.reference_g2:
        diff = _numeric_file_difference(args.epic_g2, args.reference_g2)
        if diff is None:
            failures.append("epic.g2 files have different numeric token counts")
        else:
            report["checks"]["epic_g2_reference"] = {
                "max_abs_diff": diff[0],
                "max_rel_diff": diff[1],
            }
            if diff[0] > 1.0e-5:
                failures.append(f"epic.g2 differs from reference by {diff[0]:.3e}")

    if args.tau_input:
        gs, epic_type = _read_tau_input(args.tau_input)
        report["checks"]["tau_input"] = {"gs": gs, "epic_type": epic_type}
        if abs(gs - 1.0) > 1.0e-8:
            failures.append(f"tau input gs={gs} but spinor/SOC data requires gs=1")

    report["failures"] = failures
    text = json.dumps(report, indent=2, sort_keys=True)
    print(text)
    if args.report:
        args.report.write_text(text + "\n")
    if failures:
        for f in failures:
            print(f"FAIL: {f}", file=sys.stderr)
        return 1
    print("SOC validation OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
