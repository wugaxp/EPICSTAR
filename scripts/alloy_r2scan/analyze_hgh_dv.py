#!/usr/bin/env python3
"""Extract potential-aligned dV for the HGH production cells and fit dV(x)."""
import json
import os
import subprocess
import sys

ROOT = "/home/wug/SiGe_mobility/alloy_r2scan/hgh_production_64"
EXTRACT = "/home/wug/epicstar-work/fork/scripts/alloy_r2scan/extract_dv.py"
RADII = [3.5, 4.5, 6.0, 7.5, 8.0, 8.25, 8.5, 8.75]
PRIMARY_R = float(os.environ.get("PRIMARY_R", "8.25"))
COMPS = [
    ("x000", 0.0, ["host", "defect_ge"]),
    ("x010", 0.1, ["host", "defect_ge", "defect_si"]),
    ("x020", 0.2, ["host", "defect_ge", "defect_si"]),
    ("x030", 0.3, ["host", "defect_ge", "defect_si"]),
]


def prefix_of(cell):
    text = open(os.path.join(ROOT, cell, "pw.in")).read()
    for tok in text.replace(",", " ").split():
        if tok.startswith("prefix="):
            return tok.split("=", 1)[1].strip("'\"")
    raise RuntimeError("no prefix in " + cell)


def cube_ready(cell):
    return os.path.exists(os.path.join(ROOT, cell, "vtot.cube"))


def extract(comp, label):
    hcell = os.path.join(ROOT, comp, "host")
    dcell = os.path.join(ROOT, comp, label)
    out = os.path.join(ROOT, comp, label + "_extract.json")
    hp = prefix_of(os.path.join(comp, "host"))
    dp = prefix_of(os.path.join(comp, label))
    cubes = [
        os.path.join(hcell, "vtot.cube"),
        os.path.join(dcell, "vtot.cube"),
    ]
    if os.path.exists(out) and os.path.getmtime(out) >= max(os.path.getmtime(c) for c in cubes):
        return json.load(open(out))
    cmd = [
        sys.executable, EXTRACT,
        "--host-dir", hcell, "--host-prefix", hp,
        "--defect-dir", dcell, "--defect-prefix", dp,
        "--host-cube", os.path.join(hcell, "vtot.cube"),
        "--defect-cube", os.path.join(dcell, "vtot.cube"),
        "--natoms", "64",
        "--radii-angstrom", ",".join(str(x) for x in RADII),
        "--out", out,
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    return json.load(open(out))


def at_r(data, r):
    for x in data["far_field"]:
        if abs(x["r_angstrom"] - r) < 1e-6:
            return x["delta_v_far_ev"]
    raise KeyError(r)


def fit_quad(xs, ys):
    # normal equations for y = a x^2 + b x + c
    sx = [sum(x ** k for x in xs) for k in range(5)]
    sy = [sum(y * x ** k for x, y in zip(xs, ys)) for k in range(3)]
    A = [[sx[4], sx[3], sx[2]], [sx[3], sx[2], sx[1]], [sx[2], sx[1], len(xs)]]
    b = [sy[2], sy[1], sy[0]]
    for i in range(3):
        p = max(range(i, 3), key=lambda r: abs(A[r][i]))
        A[i], A[p] = A[p], A[i]
        b[i], b[p] = b[p], b[i]
        for r in range(i + 1, 3):
            f = A[r][i] / A[i][i]
            for c in range(i, 3):
                A[r][c] -= f * A[i][c]
            b[r] -= f * b[i]
    c = [0.0] * 3
    for i in reversed(range(3)):
        c[i] = (b[i] - sum(A[i][j] * c[j] for j in range(i + 1, 3))) / A[i][i]
    return c[0], c[1], c[2]


def main():
    results = {}
    xs, dVs, raws = [], [], []
    for comp, x, labels in COMPS:
        need = ["host"] + [l for l in labels if l != "host"]
        if not all(cube_ready(os.path.join(comp, l)) for l in need):
            print("SKIP (cubes not ready):", comp, need)
            continue
        data = {}
        for label in labels:
            if label == "host":
                continue
            data[label] = extract(comp, label)
        ge = data["defect_ge"]
        si = data.get("defect_si")
        raw_ge = 64 * ge["dE_raw_gamma_ev"]
        raw_si = 64 * si["dE_raw_gamma_ev"] if si else 0.0
        rows = []
        for r in RADII:
            dv_ge = raw_ge - 64 * at_r(ge, r)
            dv_si = raw_si - 64 * at_r(si, r) if si else 0.0
            rows.append({
                "r_angstrom": r,
                "delta_v_far_Ge_meV": at_r(ge, r) * 1000,
                "delta_v_far_Si_meV": at_r(si, r) * 1000 if si else None,
                "dV_Ge_eV": dv_ge,
                "dV_Si_eV": dv_si,
                "dV_eV": dv_ge - dv_si,
            })
        primary = next(row for row in rows if abs(row["r_angstrom"] - PRIMARY_R) < 1e-6)
        results[comp] = {
            "x": x,
            "raw_dE_gamma_meV": ge["dE_raw_gamma_ev"] * 1000,
            "raw_NdE_Ge_eV": raw_ge,
            "raw_NdE_Si_eV": raw_si if si else None,
            "raw_dV_eV": raw_ge - raw_si,
            "primary_r_angstrom": PRIMARY_R,
            "dV_Ge_eV": primary["dV_Ge_eV"],
            "dV_Si_eV": primary["dV_Si_eV"],
            "dV_eV": primary["dV_eV"],
            "radius_scan": rows,
            "extract_Ge": data["defect_ge"],
        }
        if si:
            results[comp]["extract_Si"] = si
        xs.append(x)
        dVs.append(primary["dV_eV"])
        raws.append(raw_ge - raw_si)
        print(f"{comp} x={x:.2f}: raw_NdV={raw_ge-raw_si:.4f} eV  "
              f"dV(r={PRIMARY_R})={primary['dV_eV']:.4f} eV  "
              f"dV_Ge={primary['dV_Ge_eV']:.4f}  dV_Si={primary['dV_Si_eV']:.4f}")

    summary = {"radii": RADII, "primary_r": PRIMARY_R, "compositions": results}
    if len(xs) >= 3:
        summary["fit_dV_primary"] = dict(zip(("a", "b", "c"), fit_quad(xs, dVs)))
        summary["fit_dV_raw"] = dict(zip(("a", "b", "c"), fit_quad(xs, raws)))
        for key in ("fit_dV_primary", "fit_dV_raw"):
            a, b, c = summary[key]["a"], summary[key]["b"], summary[key]["c"]
            print(f"{key}: a={a:.6f} b={b:.6f} c={c:.6f}")
    out = os.path.join(ROOT, "hgh_dv_summary.json")
    json.dump(summary, open(out, "w"), indent=2)
    print("wrote", out)


if __name__ == "__main__":
    main()
