#!/usr/bin/env python3
"""Generate diamond-structure host/defect QE inputs for r2SCAN dV extraction.

The 16-atom pilot uses a 2x2x2 primitive fcc supercell (16 atoms).  The
64-atom production cell uses a 2x2x2 conventional cubic diamond supercell
(64 atoms).  Positions are written in supercell crystal coordinates, with a
defect (if requested) replacing atom 0 at the origin.

This script only writes inputs/metadata; it never runs QE.
"""
import argparse
import json
import math
import os


# primitive fcc vectors (rows), in units of the conventional cubic lattice a
PRIM_FCC = [
    [0.0, 0.5, 0.5],
    [0.5, 0.0, 0.5],
    [0.5, 0.5, 0.0],
]
# two-atom diamond basis in primitive fractional coordinates
PRIM_BASIS = [
    [0.0, 0.0, 0.0],
    [0.25, 0.25, 0.25],
]
# eight-atom diamond basis in conventional cubic fractional coordinates
CONV_BASIS = [
    [0.0, 0.0, 0.0],
    [0.0, 0.5, 0.5],
    [0.5, 0.0, 0.5],
    [0.5, 0.5, 0.0],
    [0.25, 0.25, 0.25],
    [0.25, 0.75, 0.75],
    [0.75, 0.25, 0.75],
    [0.75, 0.75, 0.25],
]


def mat_vec(rows, frac):
    return [sum(frac[j] * rows[i][j] for j in range(3)) for i in range(3)]


def inv3(rows):
    a, b, c = rows[0]
    d, e, f = rows[1]
    g, h, i = rows[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if abs(det) < 1e-12:
        raise ValueError("singular cell matrix")
    return [
        [(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
        [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
        [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det],
    ]


def frac_from_cart(cell_rows, cart):
    inv = inv3(cell_rows)
    # fractional (column) = inv * cart(column)
    return [
        sum(inv[i][j] * cart[j] for j in range(3))
        for i in range(3)
    ]


def build_cell(cell_size, a):
    if cell_size == 16:
        # 2x2x2 primitive supercell
        cell = [[2.0 * a * v for v in row] for row in PRIM_FCC]
        atoms = []
        for n1 in range(2):
            for n2 in range(2):
                for n3 in range(2):
                    t = [n1, n2, n3]
                    for b in PRIM_BASIS:
                        # Cartesian primitive-cell vector, then fractional
                        # in the supercell basis.
                        cart = mat_vec(
                            [[a * x for x in row] for row in PRIM_FCC],
                            [t[0] + b[0], t[1] + b[1], t[2] + b[2]],
                        )
                        atoms.append(frac_from_cart(cell, cart))
        return cell, atoms
    if cell_size == 64:
        # 2x2x2 conventional cubic diamond supercell
        cell = [[2.0 * a, 0.0, 0.0], [0.0, 2.0 * a, 0.0], [0.0, 0.0, 2.0 * a]]
        atoms = []
        for n1 in range(2):
            for n2 in range(2):
                for n3 in range(2):
                    for b in CONV_BASIS:
                        atoms.append([
                            (n1 + b[0]) / 2.0,
                            (n2 + b[1]) / 2.0,
                            (n3 + b[2]) / 2.0,
                        ])
        return cell, atoms
    raise ValueError("supported cell sizes: 16 or 64")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    p.add_argument("--cell-size", type=int, choices=[16, 64], required=True)
    p.add_argument("--a", type=float, required=True, help="conventional cubic lattice constant in Angstrom")
    p.add_argument("--prefix", required=True)
    p.add_argument("--host-label", default="Xx")
    p.add_argument("--host-pseudo", required=True)
    p.add_argument("--host-mass", type=float, default=28.0855)
    p.add_argument("--defect-label", default="none", help="none, Si, or Ge")
    p.add_argument("--defect-pseudo", default="")
    p.add_argument("--defect-mass", type=float, default=None)
    p.add_argument("--k-grid", nargs=3, type=int, default=[4, 4, 4])
    p.add_argument("--calculation", default="scf", choices=["scf", "relax", "vc-relax"])
    p.add_argument("--functional", default="r2scan")
    p.add_argument("--ecutwfc", type=float, default=80.0)
    p.add_argument("--ecutrho", type=float, default=320.0)
    p.add_argument("--nbnd", type=int, default=0, help="0: automatic from electron count")
    p.add_argument("--conv-thr", type=float, default=1e-9)
    p.add_argument("--defect-index", type=int, default=0)
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cell, atoms = build_cell(args.cell_size, args.a)
    if args.defect_label != "none":
        if not args.defect_pseudo:
            raise SystemExit("--defect-pseudo is required when --defect-label is not none")
        labels = [args.host_label] * len(atoms)
        labels[args.defect_index] = args.defect_label
    else:
        labels = [args.host_label] * len(atoms)

    # QE species list in order: host first, then defect if present.
    species = [(args.host_label, args.host_mass, args.host_pseudo)]
    if args.defect_label != "none" and args.defect_label != args.host_label:
        dmass = args.defect_mass
        if dmass is None:
            dmass = {"Si": 28.0855, "Ge": 72.630}.get(args.defect_label, args.host_mass)
        species.append((args.defect_label, dmass, args.defect_pseudo))

    controls = f"""&CONTROL
  calculation='{args.calculation}',
  prefix='{args.prefix}',
  outdir='./tmp',
  pseudo_dir='{os.path.abspath(os.path.join(args.outdir, 'pseudos'))}',
  verbosity='high',
  tprnfor=.true.,
  tstress=.true.,
  etot_conv_thr=1.0d-7,
  forc_conv_thr=1.0d-4,
/
&SYSTEM
  ibrav=0,
  nat={len(atoms)},
  ntyp={len(species)},
  input_dft='{args.functional}',
  ecutwfc={args.ecutwfc},
  ecutrho={args.ecutrho},
  occupations='fixed',
  nosym=.false.,
  noinv=.false.,
"""
    if args.nbnd > 0:
        controls += f"  nbnd={args.nbnd},\n"
    controls += f"""/
&ELECTRONS
  conv_thr={args.conv_thr:.3e},
  electron_maxstep=100,
  mixing_beta=0.3,
  diagonalization='david',
/
"""
    if args.calculation in ("relax", "vc-relax"):
        controls += "&IONS\n  ion_dynamics='bfgs',\n/\n"
    if args.calculation == "vc-relax":
        controls += "&CELL\n  cell_dynamics='bfgs',\n  press_conv_thr=0.1,\n/\n"

    lines = [controls.rstrip(), "ATOMIC_SPECIES"]
    for label, mass, pseudo in species:
        lines.append(f"  {label} {mass:.4f} {pseudo}")
    lines.append("CELL_PARAMETERS angstrom")
    for row in cell:
        lines.append("  " + " ".join(f"{x:.10f}" for x in row))
    lines.append("ATOMIC_POSITIONS crystal")
    for label, pos in zip(labels, atoms):
        lines.append(f"  {label} {pos[0]:.10f} {pos[1]:.10f} {pos[2]:.10f}")
    lines.append("K_POINTS automatic")
    lines.append(f"  {args.k_grid[0]} {args.k_grid[1]} {args.k_grid[2]} 0 0 0")

    with open(os.path.join(args.outdir, "pw.in"), "w") as f:
        f.write("\n".join(lines) + "\n")
    meta = {
        "cell_size": args.cell_size,
        "a_angstrom": args.a,
        "prefix": args.prefix,
        "host_label": args.host_label,
        "host_pseudo": args.host_pseudo,
        "defect_label": args.defect_label,
        "defect_pseudo": args.defect_pseudo,
        "defect_index": args.defect_index,
        "species": [{"label": s[0], "mass": s[1], "pseudo": s[2]} for s in species],
        "k_grid": args.k_grid,
        "calculation": args.calculation,
        "functional": args.functional,
        "ecutwfc": args.ecutwfc,
        "ecutrho": args.ecutrho,
        "cell_vectors_angstrom": cell,
        "positions_crystal": atoms,
        "labels": labels,
    }
    with open(os.path.join(args.outdir, "metadata.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"wrote {args.outdir}/pw.in with {len(atoms)} atoms, {len(species)} species")


if __name__ == "__main__":
    main()
