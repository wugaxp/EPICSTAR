#!/usr/bin/env python3
"""Extract relaxed 64-atom dV terms and compare with the pre-relax cells.

Assumes each completed cell has vtot.cube from pp.x (plot_num=1) and a final
data-file-schema.xml in tmp/<prefix>.save.  Host cubes/XML are taken from
hgh_production_64 (ideal host geometry, same lattice as the defect cell).
"""
import json
import math
import os
import re
import subprocess
import sys

ROOT = "/home/wug/SiGe_mobility/alloy_r2scan"
PROD = os.path.join(ROOT, "hgh_production_64")
RELAX = os.path.join(ROOT, "hgh_relax_64")
EXTRACT = "/home/wug/epicstar-work/fork/scripts/alloy_r2scan/extract_dv.py"
RADII = [3.5, 4.5, 6.0, 7.5, 8.0, 8.25, 8.5, 8.75]
PRIMARY_R = 8.25
CELLS = [
    ("x000", "defect_ge"),
    ("x010", "defect_ge"), ("x010", "defect_si"),
    ("x020", "defect_ge"), ("x020", "defect_si"),
    ("x030", "defect_ge"), ("x030", "defect_si"),
]


def prefix_of(path):
    t = open(path).read()
    m = re.search(r"prefix\s*=\s*['\"]([^'\"]+)['\"]", t)
    if not m:
        raise RuntimeError("no prefix in " + path)
    return m.group(1)


def parse_positions(text, marker=None):
    lines = text.splitlines()
    starts = [i for i, l in enumerate(lines)
              if l.strip().upper().startswith("ATOMIC_POSITIONS")]
    if marker is not None:
        ms = [i for i, l in enumerate(lines) if marker in l]
        if ms:
            starts = [i for i in starts if i > ms[-1]]
    if not starts:
        raise RuntimeError("no ATOMIC_POSITIONS")
    i = starts[-1] + 1
    out = []
    while i < len(lines):
        row = lines[i].strip()
        if not row:
            break
        parts = row.split()
        if len(parts) < 4:
            break
        try:
            out.append([float(x) for x in parts[1:4]])
        except ValueError:
            break
        i += 1
    return out


def cell_length(pw_in):
    t = open(pw_in).read()
    m = re.search(r"CELL_PARAMETERS\s+angstrom\s*\n\s*([-\d.]+)", t, re.I)
    if m:
        return float(m.group(1))
    m = re.search(r"celldm\(1\)\s*=\s*([-\d.]+)", t, re.I)
    if m:
        return float(m.group(1)) * 0.529177210903
    raise RuntimeError("cannot find cell length in " + pw_in)


def main():
    results = {}
    for comp, label in CELLS:
        d = os.path.join(RELAX, comp, label)
        cube = os.path.join(d, "vtot.cube")
        done_marker = os.path.join(d, "RELAX_DONE")
        if not (os.path.exists(done_marker) and os.path.exists(cube)):
            print("skip", comp, label)
            continue
        hdir = os.path.join(PROD, comp, "host")
        hcube = os.path.join(hdir, "vtot.cube")
        if not os.path.exists(hcube):
            print("missing host cube", hcube)
            continue
        hp = prefix_of(os.path.join(hdir, "pw.in"))
        dp = prefix_of(os.path.join(d, "pw.in"))
        out = os.path.join(d, label + "_extract_relaxed.json")
        cmd = [
            sys.executable, EXTRACT,
            "--host-dir", hdir, "--host-prefix", hp,
            "--defect-dir", d, "--defect-prefix", dp,
            "--host-cube", hcube, "--defect-cube", cube,
            "--natoms", "64",
            "--radii-angstrom", ",".join(str(x) for x in RADII),
            "--out", out,
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        ext = json.load(open(out))
        far = next(x["delta_v_far_ev"] for x in ext["far_field"]
                   if abs(x["r_angstrom"] - PRIMARY_R) < 1e-6)
        raw = 64.0 * ext["dE_raw_gamma_ev"]
        aligned = raw - 64.0 * far
        # Geometry change relative to the initial pw.in positions.
        out_txt = open(os.path.join(d, "pw.out")).read()
        prod_dir = os.path.join(PROD, comp, label)
        init = parse_positions(open(os.path.join(prod_dir, "pw.in")).read())
        fin = parse_positions(out_txt, marker="Begin final coordinates")
        a = cell_length(os.path.join(d, "pw.in"))
        mags = []
        for u, v in zip(init, fin):
            dv = [(v[k] - u[k]) - round(v[k] - u[k]) for k in range(3)]
            mags.append(a * math.sqrt(sum(x * x for x in dv)))
        results.setdefault(comp, {})
        results[comp][label] = {
            "raw_NdE_Ge_defect_eV": raw,
            "far_field_meV": far * 1000.0,
            "aligned_NdE_eV": aligned,
            "max_displacement_angstrom": max(mags),
            "rms_displacement_angstrom": math.sqrt(sum(x * x for x in mags) / len(mags)),
            "extract": ext,
        }
        print(f"{comp}/{label}: raw={raw:.5f} eV aligned={aligned:.5f} eV "
              f"maxdisp={max(mags):.6f} A fardv={far*1000:.3f} meV")

    # Combine Ge and Si defect terms using the same convention as
    # analyze_hgh_dv.py: dV = (raw_Ge - 64 far_Ge) - (raw_Si - 64 far_Si).
    summary = {}
    for comp, d in results.items():
        ge = d.get("defect_ge")
        si = d.get("defect_si")
        if not ge:
            continue
        entry = {"defect_ge": ge}
        ge_al = ge["aligned_NdE_eV"]
        raws = ge["raw_NdE_Ge_defect_eV"]
        if si:
            entry["defect_si"] = si
            si_al = si["aligned_NdE_eV"]
            entry["raw_dV_eV"] = raws - si["raw_NdE_Ge_defect_eV"]
            entry["dV_Ge_eV"] = ge_al
            entry["dV_Si_eV"] = si_al
            entry["dV_eV"] = ge_al - si_al
            print(f"{comp}: raw_NdV={entry['raw_dV_eV']:.5f} "
                  f"dV={entry['dV_eV']:.5f} eV")
        else:
            entry["raw_dV_eV"] = raws
            entry["dV_eV"] = ge_al
            print(f"{comp}: raw_NdV={entry['raw_dV_eV']:.5f} "
                  f"dV={entry['dV_eV']:.5f} eV")
        summary[comp] = entry
    path = os.path.join(RELAX, "relaxed_dv_summary.json")
    json.dump(summary, open(path, "w"), indent=2)
    print("wrote", path)


if __name__ == "__main__":
    main()
