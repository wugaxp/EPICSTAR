#!/usr/bin/env python3
"""Generate 16- or 64-atom r2SCAN dV host/defect cells.

The 16-atom cell is the 2x2x2 primitive diamond supercell; the 64-atom cell is
the 2x2x2 conventional cubic supercell.  Defect displacements are generated
from the symmetry-consistent Td orbits of the three near-neighbor shells
extracted from the 16-atom x=0 relaxation template
(``shell_template_x0.json``).  A composition-dependent scale factor is applied
by the caller: 1-x for Ge in a VCA host of Ge fraction x and -x for Si.

This script writes input and metadata only; it never runs QE.
"""
import argparse
import itertools
import json
import math
import os
import sys

sys.path.insert(0, "/home/wug/epicstar-work/fork/scripts/alloy_r2scan")
from make_supercells import build_cell, inv3  # noqa: E402

TETRA = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
TEMPLATE_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "shell_template_x0.json")


def mv(m, v):
    return [sum(m[i][j] * v[j] for j in range(3)) for i in range(3)]


def td_matrices():
    mats = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([1, -1], repeat=3):
            m = [[0] * 3 for _ in range(3)]
            for i, p in enumerate(perm):
                m[i][p] = signs[i]
            good = True
            for v in TETRA:
                w = mv(m, v)
                if not any(all(abs(w[t] - tv[t]) < 1e-8 for t in range(3)) for tv in TETRA):
                    good = False
                    break
            if good:
                mats.append(m)
    if len(mats) != 24:
        raise RuntimeError("unexpected Td matrix count: %d" % len(mats))
    return mats


def cart(rows, s):
    return [sum(s[j] * rows[j][k] for j in range(3)) for k in range(3)]


def norm(v):
    return math.sqrt(sum(x * x for x in v))


def nearest_image(rows, s):
    """Shortest Cartesian vector from the origin to an atom at fractional s."""
    best = None
    bestd = 1e99
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                v = cart(rows, [s[0] + i, s[1] + j, s[2] + k])
                d = norm(v)
                if d < bestd:
                    bestd = d
                    best = v
    return best, bestd


def load_orbits(template_path):
    data = json.load(open(template_path))
    mats = td_matrices()
    orbits = []
    for name, item in data["shells"].items():
        r_rep = item["r_rep_cart_angstrom"]
        u_rep = item["u_rep_cart_angstrom"]
        pts = []
        for m in mats:
            rr = mv(m, r_rep)
            uu = mv(m, u_rep)
            found = False
            for r0, u0 in pts:
                if norm([rr[t] - r0[t] for t in range(3)]) < 1e-5:
                    if norm([uu[t] - u0[t] for t in range(3)]) > 1e-5:
                        raise RuntimeError("inconsistent Td orbit for " + name)
                    found = True
                    break
            if not found:
                pts.append((rr, uu))
        orbits.append({
            "name": name,
            "distance_angstrom": item["distance_angstrom"],
            "points": pts,
        })
    return data, orbits


def shell_displacements(cell, ideal, template, orbits, a_target):
    """Return Cartesian displacements for each ideal atom (Angstrom)."""
    a0 = template["a0_angstrom"]
    scale = a0 / a_target
    out = [[0.0, 0.0, 0.0] for _ in ideal]
    matched = {}
    for idx, s in enumerate(ideal):
        if idx == 0:
            continue
        r, d = nearest_image(cell, s)
        d_equiv = d * scale
        if d < 1e-8:
            continue
        ru = [x / d for x in r]
        best = None
        bestdot = -2.0
        for orbit in orbits:
            if abs(d_equiv - orbit["distance_angstrom"]) > 0.12:
                continue
            for r0, u0 in orbit["points"]:
                n0 = norm(r0)
                r0u = [x / n0 for x in r0]
                dot = sum(ru[t] * r0u[t] for t in range(3))
                if dot > bestdot:
                    bestdot = dot
                    best = (orbit["name"], u0)
        if best is not None and bestdot > 1.0 - 1e-5:
            out[idx] = list(best[1])
            matched[best[0]] = matched.get(best[0], 0) + 1
    return out, matched


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--cell-size", type=int, choices=[16, 64], default=64)
    p.add_argument("--x", type=float, required=True, help="Ge mole fraction")
    p.add_argument("--a", type=float, required=True, help="conventional cubic lattice constant (Ang)")
    p.add_argument("--prefix", required=True)
    p.add_argument("--host-label", required=True)
    p.add_argument("--host-pseudo", required=True)
    p.add_argument("--host-mass", type=float, required=True)
    p.add_argument("--defect-label", default="none", choices=["none", "Si", "Ge"])
    p.add_argument("--defect-mass", type=float, default=None)
    p.add_argument("--defect-pseudo", default=None)
    p.add_argument("--displacement-factor", type=float, default=0.0,
                   help="scale of x=0 three-shell displacement template (0 host; 1-x / -x defects)")
    p.add_argument("--template", default=TEMPLATE_PATH)
    p.add_argument("--pseudo-dir", default="/home/wug/SiGe_mobility/alloy_r2scan/pseudos/hgh")
    p.add_argument("--k-grid", nargs=3, type=int, default=[2, 2, 2])
    p.add_argument("--nbnd", type=int, default=140)
    p.add_argument("--ecutwfc", type=float, default=80.0)
    p.add_argument("--ecutrho", type=float, default=320.0)
    p.add_argument("--functional", default="r2scan")
    p.add_argument("--conv-thr", type=float, default=1.0e-8)
    p.add_argument("--calculation", default="scf", choices=["scf", "relax"])
    args = p.parse_args()

    if args.defect_label != "none" and not args.defect_mass:
        raise SystemExit("--defect-mass is required for a defect cell")
    if args.defect_label != "none" and not (0.0 <= args.x <= 1.0):
        raise SystemExit("x must be in [0, 1]")

    cell, ideal = build_cell(args.cell_size, args.a)
    inv = inv3(cell)
    labels = [args.host_label] * len(ideal)
    if args.defect_label != "none":
        labels[0] = args.defect_label
    positions = [list(q) for q in ideal]
    matched = {}
    if args.defect_label != "none" and abs(args.displacement_factor) > 0.0:
        template, orbits = load_orbits(args.template)
        disp, matched = shell_displacements(cell, ideal, template, orbits, args.a)
        for i, u in enumerate(disp):
            if norm(u) < 1e-12:
                continue
            dr = [args.displacement_factor * x for x in u]
            ds = [sum(dr[j] * inv[j][k] for j in range(3)) for k in range(3)]
            positions[i] = [ideal[i][k] + ds[k] for k in range(3)]

    species = [(args.host_label, args.host_mass, args.host_pseudo)]
    if args.defect_label != "none":
        defect_pseudo = args.defect_pseudo
        if not defect_pseudo:
            raise SystemExit("--defect-pseudo is required for a defect cell")
        species.append((args.defect_label, args.defect_mass, defect_pseudo))

    os.makedirs(args.outdir, exist_ok=True)
    lines = [
        "&CONTROL",
        f"  calculation='{args.calculation}',",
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
        f"  ecutwfc={args.ecutwfc:.6f},",
        f"  ecutrho={args.ecutrho:.6f},",
        "  occupations='fixed',",
        "  nosym=.false.,",
        "  noinv=.false.,",
        f"  nbnd={args.nbnd},",
        "/",
        "&ELECTRONS",
        f"  conv_thr={args.conv_thr:.3e},",
        "  electron_maxstep=100,",
        "  mixing_beta=0.3,",
        "  diagonalization='david',",
        "/",
    ]
    if args.calculation == "relax":
        lines += ["&IONS", "  ion_dynamics='bfgs',", "/"]
    lines.append("ATOMIC_SPECIES")
    for lab, mass, pseudo in species:
        lines.append(f"  {lab} {mass:.4f} {pseudo}")
    lines.append("CELL_PARAMETERS angstrom")
    for row in cell:
        lines.append("  " + " ".join(f"{v:.10f}" for v in row))
    lines.append("ATOMIC_POSITIONS crystal")
    for lab, q in zip(labels, positions):
        lines.append(f"  {lab} {q[0]:.10f} {q[1]:.10f} {q[2]:.10f}")
    lines += ["K_POINTS automatic", f"  {args.k_grid[0]} {args.k_grid[1]} {args.k_grid[2]} 0 0 0"]

    with open(os.path.join(args.outdir, "pw.in"), "w") as f:
        f.write("\n".join(lines) + "\n")
    meta = {
        "cell_size": args.cell_size,
        "a_angstrom": args.a,
        "x_ge": args.x,
        "prefix": args.prefix,
        "host_label": args.host_label,
        "host_pseudo": args.host_pseudo,
        "host_mass": args.host_mass,
        "defect_label": args.defect_label,
        "defect_pseudo": args.defect_pseudo,
        "displacement_factor": args.displacement_factor,
        "matched_orbit_counts": matched,
        "template": args.template,
        "k_grid": args.k_grid,
        "calculation": args.calculation,
        "functional": args.functional,
        "ecutwfc": args.ecutwfc,
        "ecutrho": args.ecutrho,
        "nbnd": args.nbnd,
        "species": [{"label": l, "mass": m, "pseudo": u} for l, m, u in species],
        "cell_vectors_angstrom": cell,
        "positions_crystal": positions,
        "labels": labels,
    }
    with open(os.path.join(args.outdir, "metadata.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print("wrote", args.outdir, "cell_size=", args.cell_size, "nat=", len(ideal),
          "ntyp=", len(species), "defect=", args.defect_label,
          "factor=", args.displacement_factor, "matched=", matched)


if __name__ == "__main__":
    main()
