#!/usr/bin/env python3
"""Self-contained validation of the analytical high-throughput transport mode.

Checks:
  1. Constant neutral-impurity rate reproduces the exact Drude mobility
     e*tau/m* for a single parabolic band at several (T, n) points.
  2. The closed-form Fröhlich POP rate agrees with an independent numerical
     angular quadrature of the 1/q^2 Fermi golden rule.
  3. The Brooks-Herring ionized-impurity and isotropic piezoelectric rates
     agree with independent numerical angular quadratures.
  4. Analytical mode rejects combination with DFPT EPA flags and produces
     finite, positive mobility in a representative mixed-channel calculation.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analytical_transport as AT  # noqa: E402


def check_constant_tau():
    m = 0.3 * AT.M0
    n_neutral = 1.0e23
    eps = 11.7
    cfg = {
        "material": "test-neutral",
        "temperature_K": [300.0, 600.0],
        "carrier_density_m3": [1.0e16, 1.0e20],
        "dielectric": {"static": eps, "high_frequency": eps},
        "bands": {"electron": {"bands": [{"mass_m0": 0.3, "valley_degeneracy": 1}],
                               "spin_degeneracy": 2}},
        "scattering": {"neutral": {"n_neutral_m3": n_neutral}},
    }
    rate = AT._neutral_rate(m, n_neutral, eps)
    expected = AT.E_CHARGE / (m * rate) * 1.0e4
    res = AT.run_config(cfg, carriers=["electron"], energy_points=3000)
    maxrel = 0.0
    for row in res["results"]:
        rel = abs(row["mobility_cm2_Vs"] - expected) / expected
        maxrel = max(maxrel, rel)
        if not (row["mobility_cm2_Vs"] > 0 and math.isfinite(row["mobility_cm2_Vs"])):
            raise AssertionError("non-finite neutral mobility")
    print(f"constant-tau: expected={expected:.6f} cm2/Vs max_rel={maxrel:.3e}")
    if maxrel > 2.0e-3:
        raise AssertionError("constant-tau mobility deviates from e*tau/m*")
    return maxrel


def numeric_pop_rate(e_j, mass, temperature, omega_j, eps_s, eps_h):
    """Independent angular quadrature of the Fröhlich golden-rule rate."""
    pref = (AT.E_CHARGE ** 2 * omega_j / (2.0 * AT.EPS0)) * (1.0 / eps_h - 1.0 / eps_s)
    n_b = 1.0 / math.expm1(omega_j / (AT.KB * temperature))
    k = math.sqrt(2.0 * mass * e_j) / AT.HBAR
    mu = np.linspace(-1.0, 1.0, 4001)

    def one(e_final, factor):
        kp = math.sqrt(2.0 * mass * e_final) / AT.HBAR
        q2 = k * k + kp * kp - 2.0 * k * kp * mu
        ang = 2.0 * math.pi * AT._trapz(1.0 / q2, mu)
        integ = (kp ** 2) * (mass / (AT.HBAR ** 2 * kp)) * ang / (2.0 * math.pi) ** 3
        return factor * (2.0 * math.pi / AT.HBAR) * pref * integ

    out = one(e_j + omega_j, n_b)
    if e_j > omega_j:
        out += one(e_j - omega_j, n_b + 1.0)
    return out


def check_pop():
    m = 0.3 * AT.M0
    eps_s, eps_h = 11.7, 10.5
    omega_j = 0.05 * AT.EV
    T = 300.0
    maxrel = 0.0
    for e_ev in (0.02, 0.05, 0.1):
        an = AT._pop_rate(np.array([e_ev * AT.EV]), m, T,
                          omega_j / AT.EV, eps_s, eps_h)[0]
        num = numeric_pop_rate(e_ev * AT.EV, m, T, omega_j, eps_s, eps_h)
        rel = abs(an - num) / num
        maxrel = max(maxrel, rel)
        if not (an > 0.0 and math.isfinite(an)):
            raise AssertionError("non-finite POP rate")
    print(f"POP quadrature: max_rel={maxrel:.3e}")
    if maxrel > 2.0e-4:
        raise AssertionError("POP analytic rate disagrees with angular quadrature")
    return maxrel


def numeric_imp_rate(e_j, mass, n_imp, z, eps_s, beta2):
    k = math.sqrt(2.0 * mass * e_j) / AT.HBAR
    mu = np.linspace(-1.0, 1.0, 4001)
    q2 = 2.0 * k * k * (1.0 - mu)
    ang = 2.0 * math.pi * AT._trapz((1.0 - mu) / (q2 + beta2) ** 2, mu)
    integ = mass * k / (AT.HBAR ** 2) * ang / (2.0 * math.pi) ** 3
    return ((2.0 * math.pi / AT.HBAR) * n_imp *
            (z * AT.E_CHARGE ** 2 / (AT.EPS0 * eps_s)) ** 2 * integ)


def check_imp():
    m = 0.3 * AT.M0
    n_imp = 1.0e23
    z = 1.0
    eps_s = 11.7
    beta2 = AT.E_CHARGE ** 2 * n_imp / (AT.EPS0 * eps_s * AT.KB * 300.0)
    maxrel = 0.0
    for e_ev in (0.02, 0.05, 0.1):
        an = AT._ionized_rate(np.array([e_ev * AT.EV]), m, n_imp, z, eps_s, beta2)[0]
        num = numeric_imp_rate(e_ev * AT.EV, m, n_imp, z, eps_s, beta2)
        rel = abs(an - num) / num
        maxrel = max(maxrel, rel)
        if not (an > 0.0 and math.isfinite(an)):
            raise AssertionError("non-finite IMP rate")
    print(f"IMP quadrature: max_rel={maxrel:.3e}")
    if maxrel > 2.0e-3:
        raise AssertionError("IMP rate disagrees with angular quadrature")
    return maxrel


def numeric_piezo_rate(e_j, mass, temperature, p_c_m2, c_pa, eps_s, eps_h, beta2):
    pref = (AT.E_CHARGE ** 2 * p_c_m2 ** 2 * AT.KB * temperature /
            (AT.EPS0 ** 2 * eps_s ** 2 * c_pa))
    k = math.sqrt(2.0 * mass * e_j) / AT.HBAR
    mu = np.linspace(-1.0, 1.0, 200001)
    q2 = 2.0 * k * k * (1.0 - mu)
    ang = 2.0 * math.pi * AT._trapz(1.0 / (q2 + beta2), mu)
    integ = mass * k / (AT.HBAR ** 2) * ang / (2.0 * math.pi) ** 3
    return (2.0 * math.pi / AT.HBAR) * pref * integ


def check_piezo():
    m = 0.3 * AT.M0
    p_c = 0.2
    c_pa = 160.0e9
    eps_s, eps_h = 11.7, 10.5
    n = 1.0e22
    T = 300.0
    beta2 = AT.E_CHARGE ** 2 * n / (AT.EPS0 * eps_h * AT.KB * T)
    maxrel = 0.0
    for e_ev in (0.02, 0.05, 0.1):
        an = AT._piezo_rate(np.array([e_ev * AT.EV]), m, T, p_c, c_pa,
                            eps_s, eps_h, beta2)[0]
        num = numeric_piezo_rate(e_ev * AT.EV, m, T, p_c, c_pa,
                                 eps_s, eps_h, beta2)
        rel = abs(an - num) / num
        maxrel = max(maxrel, rel)
        if not (an > 0.0 and math.isfinite(an)):
            raise AssertionError("non-finite PIE rate")
    print(f"PIE quadrature: max_rel={maxrel:.3e}")
    if maxrel > 2.0e-3:
        raise AssertionError("PIE analytic rate disagrees with angular quadrature")
    return maxrel


def check_mixed_and_exclusion():
    cfg = {
        "material": "test-mixed",
        "temperature_K": [300.0],
        "carrier_density_m3": [1.0e17, 1.0e19],
        "dielectric": {"static": 11.7, "high_frequency": 10.5},
        "bands": {
            "electron": {"bands": [{"mass_m0": 0.3, "valley_degeneracy": 1}],
                         "spin_degeneracy": 2},
            "hole": {"bands": [{"mass_m0": 0.45, "valley_degeneracy": 1}],
                     "spin_degeneracy": 2},
        },
        "scattering": {
            "adp": {"deformation_potential_eV": 8.0, "elastic_constant_GPa": 160.0},
            "piezo": {"piezo_constant_C_m2": 0.2, "elastic_constant_GPa": 160.0},
            "pop": {"frequency_eV": 0.05},
            "imp": {"n_imp_m3": 1.0e22},
            "neutral": {"n_neutral_m3": 1.0e19},
            "alloy": {"potential_eV": 0.5, "alloy_weight": 0.25,
                      "volume_A3": 40.0},
        },
    }
    res = AT.run_config(cfg, carriers=["electron", "hole"], energy_points=2000)
    for row in res["results"]:
        if not (row["mobility_cm2_Vs"] > 0.0 and math.isfinite(row["mobility_cm2_Vs"])):
            raise AssertionError("non-finite mixed-channel mobility")
    cfg_bad = dict(cfg)
    cfg_bad["dfpt_epa"] = True
    try:
        AT.compute_point(cfg_bad, "electron", 300.0, 1.0e18, energy_points=1000)
    except ValueError as exc:
        if "mutually exclusive" not in str(exc):
            raise
    else:
        raise AssertionError("DFPT EPA combination was not rejected")
    print(f"mixed-channel: {len(res['results'])} points ran; DFPT exclusion checked")
    return True


def main():
    check_constant_tau()
    check_pop()
    check_imp()
    check_piezo()
    check_mixed_and_exclusion()
    print("analytical transport validation: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
