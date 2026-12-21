#!/usr/bin/env python3
"""Extract host/defect VBM shifts and far-field potential alignment from QE.

Inputs are QE SCF/relax output directories (containing tmp/<prefix>.save/
data-file-schema.xml) and Gaussian cube files produced by:
  pp.x with inputpp plot_num=1 and plot iflag=3, output_format=6.

The script reports raw and potential-aligned Gamma-point (and global) VBM
shifts.  XML eigenvalues are converted from Hartree to eV; the cube total
Kohn-Sham potential V_bare + V_H + V_xc is converted from Ry to eV.  Use
plot_num=1 (not plot_num=11, which omits V_xc) for the far-field potential
alignment of the valence-band eigenvalue shift.
"""
import argparse
import array
import json
import math
import os
import sys
import xml.etree.ElementTree as ET

HARTREE_EV = 27.211386245988
RY_EV = 13.605693122994


def local_name(tag):
    return tag.split("}", 1)[-1]


def find_xml(cell_dir, prefix):
    candidates = [
        os.path.join(cell_dir, "tmp", prefix + ".save", "data-file-schema.xml"),
        os.path.join(cell_dir, prefix + ".save", "data-file-schema.xml"),
        os.path.join(cell_dir, "data-file-schema.xml"),
    ]
    for p in candidates:
        if os.path.exists(p):
            return p
    # Also accept a direct path supplied as cell_dir.
    if os.path.isfile(cell_dir) and cell_dir.endswith(".xml"):
        return cell_dir
    raise FileNotFoundError("data-file-schema.xml not found for " + prefix)


def read_eigenvalues(xml_path):
    root = ET.parse(xml_path).getroot()
    bs_node = next((e for e in root.iter() if local_name(e.tag) == "band_structure"), None)
    if bs_node is None:
        raise ValueError("no band_structure in " + xml_path)
    def bs_text(tag):
        node = next((c for c in bs_node if local_name(c.tag) == tag), None)
        return (node.text or "").strip() if node is not None else ""
    nelec = float(bs_text("nelec")) if bs_text("nelec") else None
    lsda = bs_text("lsda").lower() == "true"
    noncolin = bs_text("noncolin").lower() == "true"
    ks_nodes = [e for e in root.iter() if local_name(e.tag) == "ks_energies"]
    if not ks_nodes:
        raise ValueError("no ks_energies in " + xml_path)
    fixed_nocc = None
    if nelec is not None and not lsda and not noncolin:
        if abs(nelec / 2.0 - round(nelec / 2.0)) < 1e-6:
            fixed_nocc = int(round(nelec / 2.0))
    points = []
    for idx, ks in enumerate(ks_nodes):
        k_node = next((c for c in ks if local_name(c.tag) == "k_point"), None)
        ev_node = next((c for c in ks if local_name(c.tag) == "eigenvalues"), None)
        occ_node = next((c for c in ks if local_name(c.tag) == "occupations"), None)
        if k_node is None or ev_node is None or occ_node is None:
            continue
        k = [float(x) for x in (k_node.text or "").split()[:3]]
        ev = [float(x) * HARTREE_EV for x in (ev_node.text or "").split()]
        occ = [float(x) for x in (occ_node.text or "").split()]
        if len(ev) != len(occ):
            raise ValueError("eigenvalue/occupation length mismatch at k index %d" % idx)
        if fixed_nocc is not None:
            if fixed_nocc <= 0 or fixed_nocc > len(ev):
                raise ValueError("invalid occupied-band count at k index %d" % idx)
            top = fixed_nocc - 1
        else:
            occupied = [i for i, o in enumerate(occ) if o > 0.5]
            if not occupied:
                raise ValueError("no occupied states at k index %d" % idx)
            top = max(occupied)
        vbm = ev[top]
        cbm = ev[top + 1] if top + 1 < len(ev) else float("nan")
        points.append({
            "index": idx,
            "k": k,
            "vbm_ev": vbm,
            "cbm_ev": cbm,
            "vbm_band": top + 1,
            "weights": occ,
        })
    if not points:
        raise ValueError("no usable k points in " + xml_path)
    gamma = min(points, key=lambda p: sum(x * x for x in p["k"]))
    global_vbm = max(points, key=lambda p: p["vbm_ev"])
    global_cbm = min(points, key=lambda p: p["cbm_ev"])
    return {
        "xml": xml_path,
        "nelec": nelec,
        "nocc_bands": fixed_nocc,
        "n_k": len(points),
        "gamma": gamma,
        "global_vbm": global_vbm,
        "global_cbm": global_cbm,
        "points": points,
    }


def read_cube(path):
    with open(path) as f:
        line = f.readline()
        if not line:
            raise ValueError("empty cube: " + path)
        line = f.readline()
        # Standard cube third line: natoms origin(3) [nval optional]
        parts = f.readline().split()
        natoms = int(parts[0])
        origin = [float(x) for x in parts[1:4]]
        grid = []
        for _ in range(3):
            p = f.readline().split()
            grid.append((int(p[0]), [float(x) for x in p[1:4]]))
        atoms = []
        for _ in range(abs(natoms)):
            p = f.readline().split()
            atoms.append({
                "z": int(float(p[0])),
                "charge": float(p[1]),
                "pos": [float(x) for x in p[2:5]],
            })
        data = array.array("d")
        for line in f:
            if not line.strip():
                continue
            for token in line.split():
                data.append(float(token))
    nx, ny, nz = grid[0][0], grid[1][0], grid[2][0]
    if len(data) != nx * ny * nz:
        raise ValueError("cube data size %d != %d*%d*%d in %s" %
                         (len(data), nx, ny, nz, path))
    # QE cube grid vectors are in Bohr; use them for fractional coordinates.
    # Cell vectors are the columns of A = [v1 v2 v3] with v_i = grid_i * n_i.
    steps = [g[1] for g in grid]
    cell_rows = [
        [steps[0][j] * nx for j in range(3)],
        [steps[1][j] * ny for j in range(3)],
        [steps[2][j] * nz for j in range(3)],
    ]
    return {
        "path": path,
        "natoms": natoms,
        "origin_bohr": origin,
        "shape": (nx, ny, nz),
        "steps_bohr": steps,
        "cell_rows_bohr": cell_rows,
        "atoms": atoms,
        "data": data,
    }


def inv3(rows):
    a, b, c = rows[0]
    d, e, f = rows[1]
    g, h, i = rows[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    if abs(det) < 1e-14:
        raise ValueError("singular cell")
    return [
        [(e * i - f * h) / det, (c * h - b * i) / det, (b * f - c * e) / det],
        [(f * g - d * i) / det, (a * i - c * g) / det, (c * d - a * f) / det],
        [(d * h - e * g) / det, (b * g - a * h) / det, (a * e - b * d) / det],
    ]


def frac_to_cart(cell_rows, s):
    return [sum(s[j] * cell_rows[j][i] for j in range(3)) for i in range(3)]


def far_potential_averages(cube, radii_bohr, defect_frac=(0.0, 0.0, 0.0)):
    """Average cube potential on grid points farther than each radius from
    the defect and all its periodic images.  Returns list of dicts."""
    nx, ny, nz = cube["shape"]
    cell = cube["cell_rows_bohr"]
    inv = inv3(cell)
    # Precompute Cartesian shifts for nearby integer lattice vectors.
    shifts = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                shifts.append(frac_to_cart(cell, (i, j, k)))
    # Pointwise average difference is computed later; here sum over grid.
    sums = [0.0] * len(radii_bohr)
    counts = [0] * len(radii_bohr)
    # Convert the cube origin to fractional coordinates so the mask is
    # centered on the defect even if a non-QE cube has a nonzero origin.
    # r = M^T s for row-vector matrix M; hence s = (M^-1)^T r.
    origin_frac = [
        sum(inv[i][j] * cube["origin_bohr"][i] for i in range(3))
        for j in range(3)
    ]
    do = [defect_frac[i] - origin_frac[i] for i in range(3)]
    # For QE cube origin is zero; handle nonzero origin generically by
    # expressing grid fraction in the cell and subtracting defect fraction.
    idx = 0
    for i in range(nx):
        si = i / float(nx) - do[0]
        for j in range(ny):
            sj = j / float(ny) - do[1]
            for k in range(nz):
                sk = k / float(nz) - do[2]
                # Reduce to nearest periodic cell, then search neighbors.
                base = [si - round(si), sj - round(sj), sk - round(sk)]
                r0 = frac_to_cart(cell, base)
                d2min = sum(r0[q] * r0[q] for q in range(3))
                # The rounded fractional point is the Wigner-Seitz candidate;
                # check nearby images for skewed cells.
                for sh in shifts:
                    dx = r0[0] + sh[0]
                    dy = r0[1] + sh[1]
                    dz = r0[2] + sh[2]
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 < d2min:
                        d2min = d2
                dmin = math.sqrt(d2min)
                val = cube["data"][idx]
                idx += 1
                for ir, r in enumerate(radii_bohr):
                    if dmin > r:
                        sums[ir] += val
                        counts[ir] += 1
    # Convert the averaged local potential from Ry to eV.
    return [
        {
            "r_bohr": r,
            "r_angstrom": r * 0.529177210903,
            "count": counts[ir],
            "mean_ev": sums[ir] / counts[ir] * RY_EV if counts[ir] else float("nan"),
        }
        for ir, r in enumerate(radii_bohr)
    ]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--host-dir", required=True)
    p.add_argument("--host-prefix", required=True)
    p.add_argument("--defect-dir", required=True)
    p.add_argument("--defect-prefix", required=True)
    p.add_argument("--host-cube", required=True)
    p.add_argument("--defect-cube", required=True)
    p.add_argument("--natoms", type=int, required=True)
    p.add_argument("--defect-frac", nargs=3, type=float, default=[0.0, 0.0, 0.0])
    p.add_argument("--radii-angstrom", default="", help="comma-separated far-field radii; default auto")
    p.add_argument("--out", default="")
    args = p.parse_args()

    host_xml = find_xml(args.host_dir, args.host_prefix)
    defect_xml = find_xml(args.defect_dir, args.defect_prefix)
    host_e = read_eigenvalues(host_xml)
    defect_e = read_eigenvalues(defect_xml)
    host_c = read_cube(args.host_cube)
    defect_c = read_cube(args.defect_cube)
    if host_c["shape"] != defect_c["shape"]:
        raise SystemExit("host and defect cube grids differ: %s vs %s" %
                         (host_c["shape"], defect_c["shape"]))
    if host_c["natoms"] != defect_c["natoms"]:
        raise SystemExit("host and defect cube atom counts differ")

    # Choose far-field radii if not supplied: fractions of the shortest
    # nonzero periodic repeat of the cell, while requiring a useful number of
    # grid points.  Callers can pass explicit values for convergence studies.
    if args.radii_angstrom:
        radii_a = [float(x) for x in args.radii_angstrom.split(",") if x.strip()]
    else:
        cell = host_c["cell_rows_bohr"]
        lengths = [math.sqrt(sum(x * x for x in row)) for row in cell]
        shortest_a = min(lengths) * 0.529177210903
        # Use 0.25, 0.30, 0.35 of the shortest cell repeat. For small cells
        # this still samples a useful far-field shell; inspect count/plateau.
        radii_a = [0.25 * shortest_a, 0.30 * shortest_a, 0.35 * shortest_a]
    radii_bohr = [r / 0.529177210903 for r in radii_a]

    h_av = far_potential_averages(host_c, radii_bohr, tuple(args.defect_frac))
    d_av = far_potential_averages(defect_c, radii_bohr, tuple(args.defect_frac))
    dvfar = []
    for h, d in zip(h_av, d_av):
        dvfar.append({
            "r_angstrom": h["r_angstrom"],
            "host_count": h["count"],
            "defect_count": d["count"],
            "host_mean_ev": h["mean_ev"],
            "defect_mean_ev": d["mean_ev"],
            "delta_v_far_ev": d["mean_ev"] - h["mean_ev"],
        })
    # Use the middle radius for the reported aligned shift; report all radii
    # so the plateau can be checked.  (All values are in eV.)
    mid = dvfar[len(dvfar) // 2] if dvfar else None
    dV_far = mid["delta_v_far_ev"] if mid else 0.0
    dE_raw_gamma = defect_e["gamma"]["vbm_ev"] - host_e["gamma"]["vbm_ev"]
    dE_raw_global = defect_e["global_vbm"]["vbm_ev"] - host_e["global_vbm"]["vbm_ev"]
    result = {
        "natoms": args.natoms,
        "host_xml": host_xml,
        "defect_xml": defect_xml,
        "host_cube": args.host_cube,
        "defect_cube": args.defect_cube,
        "host_gamma_vbm_ev": host_e["gamma"]["vbm_ev"],
        "defect_gamma_vbm_ev": defect_e["gamma"]["vbm_ev"],
        "host_global_vbm_ev": host_e["global_vbm"]["vbm_ev"],
        "defect_global_vbm_ev": defect_e["global_vbm"]["vbm_ev"],
        "host_gamma_cbm_ev": host_e["gamma"]["cbm_ev"],
        "defect_gamma_cbm_ev": defect_e["gamma"]["cbm_ev"],
        "host_gamma_k": host_e["gamma"]["k"],
        "defect_gamma_k": defect_e["gamma"]["k"],
        "dE_raw_gamma_ev": dE_raw_gamma,
        "dE_raw_global_ev": dE_raw_global,
        "far_field": dvfar,
        "delta_v_far_selected_ev": dV_far,
        "dE_aligned_gamma_ev": dE_raw_gamma - dV_far,
        "dE_aligned_global_ev": dE_raw_global - dV_far,
        "dV_gamma_ev": args.natoms * (dE_raw_gamma - dV_far),
        "dV_global_ev": args.natoms * (dE_raw_global - dV_far),
        "cube_potential_conversion": "Ry to eV: " + str(RY_EV),
    }
    if args.out:
        with open(args.out, "w") as f:
            json.dump(result, f, indent=2)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
