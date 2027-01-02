#!/usr/bin/env python3
"""Unit/regression test for the Fortran q2d Keldysh kernel.

The test writes a small periodic k/q table, compiles the standalone Fortran
module with gfortran, runs a tiny driver, and compares the Fortran rates with
an independent Python evaluation of the same periodic-q Keldysh sum.

No QE binary or remote job is required.  If gfortran is unavailable the
check is reported as skipped (exit 0) so the validation suite remains
portable.
"""
from __future__ import annotations

import math
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODULE = HERE.parent / "src/qe8-overlay/PHonon/PH/q2d_keldysh_mod.f90"
HBAR_EV_S = 6.582119569e-16
KB_EV_K = 8.617333262e-5
CM1_EV = 1.239841984e-4


def make_table():
    # 2x2 periodic k grid and three nonzero q shifts.
    k = [(0.0, 0.0, 0.0), (0.5, 0.0, 0.03),
         (0.0, 0.5, 0.06), (0.5, 0.5, 0.00)]
    q = [(0.5, 0.0, [2, 1, 4, 3]),
         (0.0, 0.5, [3, 4, 1, 2]),
         (0.5, 0.5, [4, 3, 2, 1])]
    omega_cm = 300.0
    g2 = 2.0e-4
    lines = ["# EPIC STAR q2d ms table v1", "4 1 3 1",
             "300.0 0.01", "100.0",
             "1 0 0", "0 1 0", "0 0 1"]
    for k1, k2, e in k:
        lines.append(f"{k1} {k2} {e}")
    for q1, q2, mp in q:
        lines.append(f"{q1} {q2} " + " ".join(str(x) for x in mp))
    lines.append(str(omega_cm))
    lines.extend([f"{g2}"] * (len(k) * len(q)))
    return "\n".join(lines) + "\n", k, q, omega_cm, g2


def python_rate(egrid, k, q, omega_cm, g2):
    sigma = 0.01
    w = omega_cm * CM1_EV
    nB = 1.0 / math.expm1(w / (KB_EV_K * 300.0))
    pref = 2.0 * math.pi / HBAR_EV_S
    states = []
    for ik, (_, _, ek) in enumerate(k):
        r = 0.0
        for q1, q2, mp in q:
            jk = mp[ik] - 1
            ekq = k[jk][2]
            dabs = ekq - ek - w
            dem = ekq - ek + w
            ga = math.exp(-0.5 * (dabs / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)
            ge = math.exp(-0.5 * (dem / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)
            r += pref * g2 * (nB * ga + (nB + 1.0) * ge) / len(q)
        states.append((ek, r))
    states.sort()
    uniq = []
    for e, r in states:
        if not uniq or abs(e - uniq[-1][0]) > 1.0e-7:
            uniq.append([e, r, 1])
        else:
            uniq[-1][1] += r
            uniq[-1][2] += 1
    for u in uniq:
        u[1] /= u[2]
    out = []
    tol = max(0.05, 5.0 * sigma)
    for E in egrid:
        if E < uniq[0][0] - tol or E > uniq[-1][0] + tol:
            out.append(0.0)
        elif E <= uniq[0][0]:
            out.append(uniq[0][1])
        elif E >= uniq[-1][0]:
            out.append(uniq[-1][1])
        else:
            i1 = max(i for i, u in enumerate(uniq) if u[0] <= E)
            lo, rlo = uniq[i1][0], uniq[i1][1]
            hi, rhi = uniq[i1 + 1][0], uniq[i1 + 1][1]
            if hi - lo <= 1.0e-12:
                out.append(rlo)
            else:
                out.append((1.0 - (E - lo) / (hi - lo)) * rlo +
                           (E - lo) / (hi - lo) * rhi)
    return out

def main():
    gfortran = shutil.which("gfortran")
    if gfortran is None:
        print("SKIP: gfortran not found")
        return 0
    if not MODULE.exists():
        raise SystemExit(f"missing Fortran module: {MODULE}")
    text, k, q, omega_cm, g2 = make_table()
    egrid = [-0.05, 0.0, 0.03, 0.06, 0.10]
    expected = python_rate(egrid, k, q, omega_cm, g2)
    with tempfile.TemporaryDirectory(prefix="q2d_fortran_") as td:
        tdir = Path(td)
        (tdir / "test.q2d.ms").write_text(text)
        (tdir / "driver.f90").write_text(f"""program q2d_valid
  use q2d_keldysh_mod, only : q2d_compute_energy_rates
  implicit none
  integer, parameter :: nE = {len(egrid)}
  real(8) :: egrid(nE) = (/ {', '.join(str(x) + 'd0' for x in egrid)} /)
  real(8), allocatable :: rate(:,:)
  integer :: nm, ierr, i
  call q2d_compute_energy_rates('test.q2d.ms', nE, egrid, nm, rate, ierr)
  if (ierr /= 0 .or. nm /= 1) stop 2
  do i = 1, nE
    write(6,'(es18.8)') rate(1,i)
  end do
end program q2d_valid
""")
        subprocess.run([gfortran, "-O2", "-c", str(MODULE), "-o", "q2d_keldysh_mod.o"],
                       cwd=tdir, check=True)
        subprocess.run([gfortran, "-O2", "driver.f90", "q2d_keldysh_mod.o", "-o", "driver"],
                       cwd=tdir, check=True)
        p = subprocess.run(["./driver"], cwd=tdir, capture_output=True, text=True, check=True)
        got = [float(x) for x in p.stdout.split()]
    if len(got) != len(expected):
        raise SystemExit(f"length mismatch: {len(got)} vs {len(expected)}")
    max_rel = 0.0
    for a, b in zip(got, expected):
        if b == 0.0:
            if abs(a) > 1.0e-20:
                raise SystemExit(f"unexpected nonzero rate: {a} vs {b}")
        else:
            max_rel = max(max_rel, abs(a - b) / abs(b))
    if max_rel > 1.0e-8:
        raise SystemExit(f"Fortran/Python Keldysh mismatch: rel={max_rel}")
    print(f"q2d Fortran Keldysh validation PASS (max rel diff {max_rel:.2e})")
    print("Fortran rates:", got)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
