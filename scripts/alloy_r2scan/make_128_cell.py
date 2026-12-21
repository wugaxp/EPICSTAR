#!/usr/bin/env python3
"""Generate a 128-atom (2x2x2 of the 16-atom cell) HGH defect cell.

Used only for the supercell-size spot check (PRB 75 used N=16,64,128).
"""
import argparse
import json
import math
import os
import sys

sys.path.insert(0, "/home/wug/epicstar-work/fork/scripts/alloy_r2scan")
from make_supercells import build_cell, inv3  # noqa: E402
import make_hgh_production_cells as mhg  # noqa: E402


def build_128(a):
    cell16, atoms16 = build_cell(16, a)
    cell = [[2.0 * x for x in row] for row in cell16]

    def cart(rows, s):
        return [sum(s[j] * rows[j][k] for j in range(3)) for k in range(3)]

    def f128(rows, c):
        inv = inv3(rows)
        return [sum(inv[i][j] * c[j] for j in range(3)) for i in range(3)]

    atoms = []
    for n1 in range(2):
        for n2 in range(2):
            for n3 in range(2):
                for s16 in atoms16:
                    c16 = cart(cell16, s16)
                    c = [c16[k] + n1 * cell16[0][k] + n2 * cell16[1][k] + n3 * cell16[2][k]
                         for k in range(3)]
                    atoms.append(f128(cell, c))
    return cell, atoms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--a", type=float, required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--host-pseudo", default="Si.pz-hgh.UPF")
    ap.add_argument("--host-label", default="Si")
    ap.add_argument("--host-mass", type=float, default=28.0855)
    ap.add_argument("--defect-label", default="none")
    ap.add_argument("--defect-pseudo", default="")
    ap.add_argument("--defect-mass", type=float, default=72.63)
    ap.add_argument("--template", default="/home/wug/SiGe_mobility/alloy_r2scan/scripts/shell_template_hgh_x0.json")
    ap.add_argument("--displacement-factor", type=float, default=1.0)
    ap.add_argument("--functional", default="r2scan")
    ap.add_argument("--nbnd", type=int, default=268)
    ap.add_argument("--k-grid", nargs=3, type=int, default=[2, 2, 2])
    ap.add_argument("--pseudo-dir", default="/home/wug/SiGe_mobility/alloy_r2scan/pseudos/hgh")
    args = ap.parse_args()

    cell, ideal = build_128(args.a)
    labels = [args.host_label] * len(ideal)
    if args.defect_label != "none":
        labels[0] = args.defect_label
    positions = [list(s) for s in ideal]
    matched = {}
    if args.defect_label != "none" and abs(args.displacement_factor) > 0:
        template, orbits = mhg.load_orbits(args.template)
        disp, matched = mhg.shell_displacements(cell, ideal, template, orbits, args.a)
        for i, u in enumerate(disp):
            n = math.sqrt(sum(x * x for x in u))
            if n < 1e-12:
                continue
            dr = [args.displacement_factor * x for x in u]
            ds = [sum(dr[j] * inv3(cell)[j][k] for j in range(3)) for k in range(3)]
            positions[i] = [ideal[i][k] + ds[k] for k in range(3)]

    species = [(args.host_label, args.host_mass, args.host_pseudo)]
    if args.defect_label != "none":
        species.append((args.defect_label, args.defect_mass, args.defect_pseudo))

    os.makedirs(args.outdir, exist_ok=True)
    lines = [
        "&CONTROL",
        "  calculation='scf',",
        f"  prefix='{args.prefix}',",
        "  outdir='./tmp',",
        f"  pseudo_dir='{args.pseudo_dir}',",
        "  verbosity='high',",
        "  tprnfor=.false.,",
        "  tstress=.false.,",
        "/",
        "&SYSTEM",
        "  ibrav=0,",
        f"  nat={len(ideal)},",
        f"  ntyp={len(species)},",
        f"  input_dft='{args.functional}',",
        "  ecutwfc=80.000000,",
        "  ecutrho=320.000000,",
        "  occupations='fixed',",
        "  nosym=.false.,",
        "  noinv=.false.,",
        f"  nbnd={args.nbnd},",
        "/",
        "&ELECTRONS",
        "  conv_thr=1.000e-08,",
        "  electron_maxstep=100,",
        "  mixing_beta=0.3,",
        "  diagonalization='david',",
        "  startingwfc='random',",
        "/",
        "ATOMIC_SPECIES",
    ]
    for lab, mass, pseudo in species:
        lines.append(f"  {lab} {mass:.4f} {pseudo}")
    lines.append("CELL_PARAMETERS angstrom")
    for row in cell:
        lines.append("  " + " ".join(f"{v:.10f}" for v in row))
    lines.append("ATOMIC_POSITIONS crystal")
    for lab, s in zip(labels, positions):
        lines.append(f"  {lab} {s[0]:.10f} {s[1]:.10f} {s[2]:.10f}")
    lines += ["K_POINTS automatic", f"  {args.k_grid[0]} {args.k_grid[1]} {args.k_grid[2]} 0 0 0"]
    open(os.path.join(args.outdir, "pw.in"), "w").write("\n".join(lines) + "\n")
    meta = {
        "cell_size": len(ideal),
        "a_angstrom": args.a,
        "prefix": args.prefix,
        "host_pseudo": args.host_pseudo,
        "defect_label": args.defect_label,
        "defect_pseudo": args.defect_pseudo,
        "displacement_factor": args.displacement_factor,
        "matched_orbit_counts": matched,
        "species": [{"label": l, "mass": m, "pseudo": p} for l, m, p in species],
        "cell_vectors_angstrom": cell,
        "positions_crystal": positions,
        "labels": labels,
        "k_grid": args.k_grid,
        "functional": args.functional,
    }
    json.dump(meta, open(os.path.join(args.outdir, "metadata.json"), "w"), indent=2)
    print("wrote", args.outdir, "nat", len(ideal), "matched", matched)


if __name__ == "__main__":
    main()
