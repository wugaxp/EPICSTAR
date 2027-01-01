#!/usr/bin/env python3
"""Lightweight analytical transport mode for EPIC STAR.

This is an explicitly approximate, AMSET-style high-throughput mode.  It
uses isotropic parabolic bands and analytical scattering channels (ADP, POP,
Brooks-Herring ionized impurity, Erginsoy neutral impurity and a constant
alloy potential) to compute a rapid room-to-high-temperature mobility table.
It is intentionally separate from the DFPT/EPA ``epic.x`` + ``tau.epic.x``
workflow and never reads ``epic.g2`` or mixes framework scattering rates.

The model is useful for rapid screening and order-of-magnitude checks.  It is
not a replacement for the k-resolved DFPT EPA or Wannier/BTE transport path.
See ``docs/WORKFLOW.md`` for the input schema, assumptions and limitations.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

# SI / CODATA constants
HBAR = 1.054571817e-34  # J s
E_CHARGE = 1.602176634e-19  # C
M0 = 9.1093837015e-31  # kg
EPS0 = 8.8541878128e-12  # F/m
KB = 1.380649e-23  # J/K
EV = E_CHARGE  # J/eV

MODEL_NAME = "EPICSTAR_ANALYTICAL_PARABOLIC_RTA_V1"


def _trapz(y, x):
    """Trapezoidal integral (avoids NumPy version-dependent trapz aliases)."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x, dtype=float)
    if y.size < 2:
        return 0.0
    return float(np.sum(0.5 * (y[:-1] + y[1:]) * np.diff(x)))


def _as_positive_list(value, name):
    if value is None:
        raise ValueError(f"missing {name}")
    vals = value if isinstance(value, (list, tuple)) else [value]
    out = [float(v) for v in vals]
    if not out or any((not math.isfinite(v)) or v <= 0.0 for v in out):
        raise ValueError(f"{name} must contain finite positive values")
    return out


def _get_first(cfg, names, default=None):
    for name in names:
        if name in cfg:
            return cfg[name]
    return default


def _parse_bands(cfg, carrier):
    bands_cfg = cfg.get("bands", {})
    if carrier not in bands_cfg:
        raise ValueError(f"config has no bands block for carrier '{carrier}'")
    block = bands_cfg[carrier]
    raw = block.get("bands")
    if raw is None:
        raw = [block]
    if not isinstance(raw, list) or not raw:
        raise ValueError(f"bands.{carrier}.bands must be a non-empty list")
    bands = []
    for i, b in enumerate(raw):
        mass = float(_get_first(b, ("mass_m0", "effective_mass_m0", "mass")))
        if not math.isfinite(mass) or mass <= 0.0:
            raise ValueError(f"bands.{carrier}.bands[{i}] has invalid mass")
        deg = float(b.get("valley_degeneracy", 1.0))
        edge = float(b.get("edge_offset_eV", 0.0))
        if deg <= 0.0 or edge < 0.0:
            raise ValueError(f"bands.{carrier}.bands[{i}] invalid edge/degeneracy")
        bands.append({
            "mass_m0": mass,
            "mass_kg": mass * M0,
            "valley_degeneracy": deg,
            "edge_offset_J": edge * EV,
            "edge_offset_eV": edge,
        })
    spin = float(block.get("spin_degeneracy", 2.0))
    if spin <= 0.0:
        raise ValueError("spin_degeneracy must be positive")
    return bands, spin


def _dielectric(cfg):
    d = cfg.get("dielectric", {})
    eps_s = _get_first(d, ("static", "eps_static", "static_dielectric"))
    eps_h = _get_first(d, ("high_frequency", "eps_high_frequency", "high_frequency_dielectric"))
    if eps_s is None:
        eps_s = _get_first(cfg, ("eps_static", "static_dielectric"))
    if eps_h is None:
        eps_h = _get_first(cfg, ("eps_high_frequency", "high_frequency_dielectric"))
    if eps_s is None or eps_h is None:
        raise ValueError("dielectric.static and dielectric.high_frequency are required")
    eps_s = float(eps_s)
    eps_h = float(eps_h)
    if not (eps_s > 0.0 and eps_h > 0.0):
        raise ValueError("dielectric constants must be positive")
    return eps_s, eps_h


def _channel_cfg(sc, *names):
    for name in names:
        if name in sc:
            return sc[name]
    return None


def _band_dos_per_spin(E_abs, bands):
    """Total DOS per spin [states / (m^3 J)] at absolute energy E_abs."""
    total = np.zeros_like(E_abs, dtype=float)
    for b in bands:
        x = E_abs - b["edge_offset_J"]
        m = b["mass_kg"]
        pos = x > 0.0
        if np.any(pos):
            pref = b["valley_degeneracy"] / (4.0 * math.pi ** 2)
            pref *= (2.0 * m / HBAR ** 2) ** 1.5
            total[pos] += pref * np.sqrt(x[pos])
    return total


def _band_dos_band_per_spin(E_abs, band):
    x = E_abs - band["edge_offset_J"]
    out = np.zeros_like(E_abs, dtype=float)
    pos = x > 0.0
    if np.any(pos):
        pref = band["valley_degeneracy"] / (4.0 * math.pi ** 2)
        pref *= (2.0 * band["mass_kg"] / HBAR ** 2) ** 1.5
        out[pos] = pref * np.sqrt(x[pos])
    return out


def _elastic_constant_pa(channel_cfg, channel_name):
    """Elastic constant in Pa from GPa or density and sound velocity."""
    if "elastic_constant_GPa" in channel_cfg:
        c_pa = float(channel_cfg["elastic_constant_GPa"]) * 1.0e9
    else:
        if "density_kg_m3" not in channel_cfg or "sound_velocity_m_s" not in channel_cfg:
            raise ValueError(
                f"{channel_name} needs elastic_constant_GPa or "
                "density_kg_m3 + sound_velocity_m_s"
            )
        rho = float(channel_cfg["density_kg_m3"])
        vs = float(channel_cfg["sound_velocity_m_s"])
        c_pa = rho * vs * vs
    if not (math.isfinite(c_pa) and c_pa > 0.0):
        raise ValueError(f"{channel_name} has invalid elastic constant")
    return c_pa


def _acoustic_rate(E_abs, bands, adp_cfg, temperature_K):
    """Return ADP rate [1/s] at absolute energies E_abs."""
    d_eV = float(_get_first(adp_cfg, ("deformation_potential_eV", "D_eV", "D")))
    c_pa = _elastic_constant_pa(adp_cfg, "adp")
    if not (math.isfinite(d_eV) and d_eV > 0.0):
        raise ValueError("invalid acoustic deformation potential parameters")
    d_j = d_eV * EV
    g_total = _band_dos_per_spin(E_abs, bands)
    return (2.0 * math.pi / HBAR) * (d_j * d_j * KB * temperature_K / c_pa) * g_total


def _piezo_rate(E_kinetic, mass_kg, temperature_K, p_c_m2, c_pa,
                 eps_s, eps_h, beta2):
    """Isotropic screened piezoelectric acoustic rate [1/s].

    Uses the long-wavelength longitudinal acoustic piezoelectric matrix
    element with an effective scalar coupling ``p_eff`` (C/m^2), elastic
    constant ``C=rho v_s^2`` (Pa), static dielectric ``eps_s`` for the
    potential and ``eps_h`` for free-carrier screening.  This is a scalar
    isotropic approximation to the full cubic piezoelectric tensor; it is
    opt-in and documented as such.
    """
    if p_c_m2 <= 0.0 or c_pa <= 0.0:
        raise ValueError("piezo requires positive piezo_constant and elastic constant")
    if beta2 <= 0.0:
        raise ValueError("piezo requires positive screening beta2")
    out = np.zeros_like(E_kinetic, dtype=float)
    pos = E_kinetic > 0.0
    if not np.any(pos):
        return out
    e = E_kinetic[pos]
    m = mass_kg
    k = np.sqrt(2.0 * m * e) / HBAR
    b = 4.0 * k * k / beta2
    pref = (E_CHARGE ** 2 * p_c_m2 ** 2 * KB * temperature_K * m /
            (4.0 * math.pi * EPS0 ** 2 * eps_s ** 2 * c_pa * HBAR ** 3 * k))
    out[pos] = pref * np.log1p(b)
    return out


def _pop_rate(E_kinetic, mass_kg, temperature_K, omega_eV, eps_s, eps_h):
    """Fröhlich polar-optical rate for a 3D parabolic band [1/s].

    Uses the angular integration of |M_q|^2 proportional to 1/q^2 for
    absorption and emission of a single effective LO mode.
    """
    if omega_eV <= 0.0:
        raise ValueError("POP frequency must be positive")
    omega_j = omega_eV * EV
    if temperature_K <= 0.0:
        raise ValueError("temperature must be positive")
    x_bose = omega_j / (KB * temperature_K)
    n_b = 1.0 / math.expm1(x_bose) if x_bose < 700.0 else 0.0
    A = (E_CHARGE ** 2 * omega_j / (2.0 * EPS0)) * (1.0 / eps_h - 1.0 / eps_s)
    if A <= 0.0:
        raise ValueError("POP requires eps_static > eps_high_frequency")
    m = mass_kg
    out = np.zeros_like(E_kinetic, dtype=float)
    pos = E_kinetic > 0.0
    if not np.any(pos):
        return out
    e = E_kinetic[pos]
    k = np.sqrt(2.0 * m * e) / HBAR
    # absorption: E' = E + hbar omega
    kp_abs = np.sqrt(2.0 * m * (e + omega_j)) / HBAR
    log_abs = np.log((k + kp_abs) / np.abs(kp_abs - k))
    integ = n_b * log_abs
    # emission: E' = E - hbar omega when E > hbar omega
    em = e > omega_j
    if np.any(em):
        kp_em = np.sqrt(2.0 * m * (e[em] - omega_j)) / HBAR
        log_em = np.log((k[em] + kp_em) / np.abs(k[em] - kp_em))
        integ[em] += (n_b + 1.0) * log_em
    out[pos] = A * m / (2.0 * math.pi * HBAR ** 3 * k) * integ
    return out


def _ionized_rate(E_kinetic, mass_kg, n_imp_m3, z_imp, eps_s, beta2):
    """Brooks-Herring ionized-impurity momentum relaxation rate [1/s]."""
    if n_imp_m3 <= 0.0:
        return np.zeros_like(E_kinetic, dtype=float)
    if beta2 <= 0.0:
        raise ValueError("invalid screening length beta2 <= 0")
    out = np.zeros_like(E_kinetic, dtype=float)
    pos = E_kinetic > 0.0
    if not np.any(pos):
        return out
    e = E_kinetic[pos]
    b = 8.0 * mass_kg * e / (HBAR ** 2 * beta2)
    # log1p(b) is stable for small b; b/(1+b) -> 1 at large b.
    bracket = np.log1p(b) - b / (1.0 + b)
    pref = (n_imp_m3 * (z_imp * E_CHARGE) ** 2 * E_CHARGE ** 2 /
            (16.0 * math.pi * (EPS0 * eps_s) ** 2 *
             np.sqrt(2.0 * mass_kg) * e ** 1.5))
    out[pos] = pref * bracket
    return out


def _neutral_rate(mass_kg, n_neutral_m3, eps_s):
    """Erginsoy neutral-impurity rate [1/s] (constant in energy)."""
    if n_neutral_m3 <= 0.0:
        return 0.0
    return (20.0 * eps_s * EPS0 * n_neutral_m3 * HBAR ** 3 /
            (E_CHARGE ** 2 * mass_kg ** 2))


def _alloy_rate(E_abs, bands, alloy_cfg):
    """Constant-potential alloy scattering rate [1/s]."""
    if "volume_m3" in alloy_cfg:
        vol = float(alloy_cfg["volume_m3"])
    elif "volume_A3" in alloy_cfg:
        vol = float(alloy_cfg["volume_A3"]) * 1.0e-30
    else:
        raise ValueError("alloy channel requires volume_m3 or volume_A3")
    u = float(_get_first(alloy_cfg, ("potential_eV", "U_eV", "U")))
    w = float(alloy_cfg.get("alloy_weight", 1.0))
    if vol <= 0.0 or w < 0.0:
        raise ValueError("invalid alloy volume/weight")
    g_total = _band_dos_per_spin(E_abs, bands)
    return (math.pi / HBAR) * w * vol * (u * EV) ** 2 * g_total


def _transport_grid(bands, temperature_K, carrier_density_m3, spin, npoints):
    """Return energy grid and fixed-density chemical potential [J]."""
    kbT = KB * temperature_K
    # Crude degenerate Fermi-energy estimate using the lightest band mass.
    m_est = min(b["mass_kg"] for b in bands)
    deg = max(1.0, sum(b["valley_degeneracy"] for b in bands) * spin)
    ef_est = (HBAR ** 2 / (2.0 * m_est)) * (
        3.0 * math.pi ** 2 * carrier_density_m3 / deg
    ) ** (2.0 / 3.0)
    edge_max = max(b["edge_offset_J"] for b in bands)
    e_top = edge_max + max(40.0 * kbT, 8.0 * ef_est + 20.0 * kbT)
    E = np.linspace(0.0, e_top, int(npoints))

    def density_for_mu(mu):
        f = 1.0 / (1.0 + np.exp(np.clip((E - mu) / kbT, -700.0, 700.0)))
        g = spin * _band_dos_per_spin(E, bands)
        return float(_trapz(g * f, E))

    # Bracket mu on a broad monotonic interval around the classical estimate.
    lo = -50.0 * kbT
    hi = edge_max + max(50.0 * kbT, 4.0 * ef_est + 30.0 * kbT)
    # Expand if needed (very high density).
    for _ in range(60):
        if density_for_mu(hi) >= carrier_density_m3:
            break
        hi += max(40.0 * kbT, ef_est)
    for _ in range(60):
        if density_for_mu(lo) <= carrier_density_m3:
            break
        lo -= max(40.0 * kbT, ef_est)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if density_for_mu(mid) < carrier_density_m3:
            lo = mid
        else:
            hi = mid
        if abs(hi - lo) < 1.0e-6 * max(1.0e-30, abs(mid)):
            break
    mu = 0.5 * (lo + hi)
    return E, mu, kbT, ef_est


def compute_point(cfg, carrier, temperature_K, carrier_density_m3,
                  energy_points=3000):
    """Compute one fixed-(T, n) mobility point for one carrier."""
    if carrier not in ("electron", "hole"):
        raise ValueError("carrier must be 'electron' or 'hole'")
    if cfg.get("dfpt_epa") or cfg.get("use_dfpt_epa"):
        raise ValueError(
            "analytical mode is mutually exclusive with DFPT EPA; "
            "remove dfpt_epa/use_dfpt_epa and run tau.epic.x separately"
        )
    bands, spin = _parse_bands(cfg, carrier)
    eps_s, eps_h = _dielectric(cfg)
    sc = cfg.get("scattering", {})
    if not sc:
        raise ValueError("at least one analytical scattering channel is required")

    # Validate and cache scattering-channel parameters.
    adp = _channel_cfg(sc, "adp", "acoustic_deformation_potential")
    piezo = _channel_cfg(sc, "piezo", "piezoelectric", "piezoelectric_acoustic")
    pop = _channel_cfg(sc, "pop", "polar_optical")
    imp = _channel_cfg(sc, "imp", "ionized_impurity")
    neutral = _channel_cfg(sc, "neutral", "neutral_impurity")
    alloy = _channel_cfg(sc, "alloy", "alloy_constant_potential")
    if adp is not None:
        # Validate coefficients before building the energy grid.
        if "elastic_constant_GPa" not in adp:
            if "density_kg_m3" not in adp or "sound_velocity_m_s" not in adp:
                raise ValueError("adp needs elastic_constant_GPa or density+sound_velocity")
        if float(_get_first(adp, ("deformation_potential_eV", "D_eV", "D"))) <= 0.0:
            raise ValueError("adp deformation potential must be positive")
    piezo_p = None
    piezo_c = None
    if piezo is not None:
        piezo_p = float(_get_first(piezo, ("piezo_constant_C_m2", "e14_C_m2", "piezo_constant")))
        piezo_c = _elastic_constant_pa(piezo, "piezo")
        if not (math.isfinite(piezo_p) and piezo_p > 0.0):
            raise ValueError("piezo_constant_C_m2 must be positive")
    pop_freq = None
    if pop is not None:
        pop_freq = _get_first(pop, ("frequency_eV", "omega_eV", "pop_frequency_eV"))
        if pop_freq is None:
            thz = _get_first(pop, ("frequency_THz", "omega_THz"))
            if thz is None:
                raise ValueError("pop needs frequency_eV or frequency_THz")
            pop_freq = float(thz) * 1.0e12 * 2.0 * math.pi * HBAR / EV
        pop_freq = float(pop_freq)
    imp_n = imp_z = None
    if imp is not None:
        imp_n = float(imp["n_imp_m3"])
        imp_z = float(imp.get("charge_state", 1.0))
        if imp_n < 0.0:
            raise ValueError("n_imp_m3 must be non-negative")
    neutral_n = float(neutral["n_neutral_m3"]) if neutral is not None else 0.0
    if neutral_n < 0.0:
        raise ValueError("n_neutral_m3 must be non-negative")
    if alloy is not None:
        if "volume_m3" not in alloy and "volume_A3" not in alloy:
            raise ValueError("alloy channel requires volume_m3 or volume_A3")

    E, mu, kbT, _ = _transport_grid(
        bands, temperature_K, carrier_density_m3, spin, energy_points
    )
    g_total = _band_dos_per_spin(E, bands)
    f = 1.0 / (1.0 + np.exp(np.clip((E - mu) / kbT, -700.0, 700.0)))
    dfdE = f * (1.0 - f) / kbT  # -df/dE, positive

    # Screening length from the fixed-density Fermi surface.
    beta2 = 0.0
    beta2_pie = 0.0
    if (imp is not None and imp_n > 0.0) or piezo is not None:
        # beta^2 = e^2/(eps0 eps_screen) * dn/dmu
        dn_dmu = spin * float(_trapz(g_total * f * (1.0 - f) / kbT, E))
        if dn_dmu <= 0.0:
            raise ValueError("computed dn/dmu <= 0 for screening")
        if imp is not None and imp_n > 0.0:
            beta2 = (E_CHARGE ** 2 / (EPS0 * eps_s)) * dn_dmu
            if beta2 <= 0.0:
                raise ValueError("computed beta2 <= 0 for ionized impurity screening")
        if piezo is not None:
            beta2_pie = (E_CHARGE ** 2 / (EPS0 * eps_h)) * dn_dmu
            if beta2_pie <= 0.0:
                raise ValueError("computed beta2 <= 0 for piezoelectric screening")

    sigma_integrand = np.zeros_like(E, dtype=float)
    for band in bands:
        x = E - band["edge_offset_J"]
        pos = x > 0.0
        if not np.any(pos):
            continue
        gb = _band_dos_band_per_spin(E, band)
        rate = np.zeros_like(E, dtype=float)
        if adp is not None:
            rate += _acoustic_rate(E, bands, adp, temperature_K)
        if piezo is not None:
            rpz = np.zeros_like(E, dtype=float)
            rpz[pos] = _piezo_rate(x[pos], band["mass_kg"], temperature_K,
                                   piezo_p, piezo_c, eps_s, eps_h, beta2_pie)
            rate += rpz
        if pop is not None:
            # only states in this band have kinetic energy x
            rp = np.zeros_like(E, dtype=float)
            rp[pos] = _pop_rate(x[pos], band["mass_kg"], temperature_K,
                                pop_freq, eps_s, eps_h)
            rate += rp
        if imp is not None and imp_n > 0.0:
            rate += _ionized_rate(x, band["mass_kg"], imp_n, imp_z,
                                  eps_s, beta2)
        if neutral is not None:
            rate += _neutral_rate(band["mass_kg"], neutral_n, eps_s)
        if alloy is not None:
            rate += _alloy_rate(E, bands, alloy)
        tau = np.zeros_like(E)
        positive = rate > 0.0
        tau[positive] = 1.0 / rate[positive]
        v2 = np.zeros_like(E)
        v2[pos] = 2.0 * x[pos] / band["mass_kg"]
        sigma_integrand += (gb * v2 * tau / 3.0) * dfdE
    sigma = spin * E_CHARGE ** 2 * float(_trapz(sigma_integrand, E))
    if sigma <= 0.0:
        raise ValueError("non-positive conductivity; check scattering channels")
    n_check = spin * float(_trapz(g_total * f, E))
    mobility = sigma / (E_CHARGE * carrier_density_m3)
    return {
        "model": MODEL_NAME,
        "carrier": carrier,
        "temperature_K": float(temperature_K),
        "carrier_density_m3": float(carrier_density_m3),
        "fermi_level_eV": float(mu / EV),
        "density_integral_check_m3": n_check,
        "conductivity_S_m": sigma,
        "mobility_m2_Vs": mobility,
        "mobility_cm2_Vs": mobility * 1.0e4,
        "spin_degeneracy": spin,
        "bands": [
            {k: v for k, v in b.items() if k != "mass_kg"}
            for b in bands
        ],
        "channels_enabled": sorted([
            name for name, value in (
                ("adp", adp), ("piezo", piezo), ("pop", pop),
                ("imp", imp), ("neutral", neutral), ("alloy", alloy)
            ) if value is not None
        ]),
        "energy_points": int(energy_points),
        "approximations": [
            "isotropic parabolic bands",
            "intravalley elastic/LO rates only",
            "no intervalley/valley-repopulation scattering",
            "piezoelectric channel is isotropic scalar approximation (no full tensor anisotropy)",
            "mutually exclusive with DFPT EPA/epic.g2",
        ],
        "uses_dfpt_epa": False,
        "mutually_exclusive_with_dfpt_epa": True,
    }


def run_config(cfg, carriers=None, energy_points=3000):
    """Run all requested carrier/temperature/density combinations."""
    if "material" not in cfg:
        raise ValueError("config requires 'material'")
    temps = _as_positive_list(_get_first(cfg, ("temperature_K", "temperatures_K"), 300.0),
                              "temperature_K")
    densities = _as_positive_list(
        _get_first(cfg, ("carrier_density_m3", "carrier_densities_m3", "n_m3"), None),
        "carrier_density_m3",
    )
    if carriers is None:
        if "carrier" in cfg:
            c = cfg["carrier"]
            carriers = [c] if c != "both" else ["electron", "hole"]
        else:
            carriers = [c for c in ("electron", "hole") if c in cfg.get("bands", {})]
    if not carriers:
        raise ValueError("no carrier selected; use --carrier electron|hole|both")
    rows = []
    for carrier in carriers:
        for t in temps:
            for n in densities:
                rows.append(compute_point(cfg, carrier, t, n, energy_points))
    return {
        "model": MODEL_NAME,
        "material": str(cfg["material"]),
        "uses_dfpt_epa": False,
        "mutually_exclusive_with_dfpt_epa": True,
        "results": rows,
    }


def write_csv(path, result):
    fields = [
        "carrier", "temperature_K", "carrier_density_m3", "fermi_level_eV",
        "conductivity_S_m", "mobility_m2_Vs", "mobility_cm2_Vs",
    ]
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for row in result["results"]:
            w.writerow({k: row[k] for k in fields})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("config", type=Path, help="material/physics JSON config")
    ap.add_argument("--carrier", choices=("electron", "hole", "both", "auto"),
                    default="auto")
    ap.add_argument("--output", type=Path, default=None, help="JSON output path")
    ap.add_argument("--csv", type=Path, default=None, help="optional CSV output")
    ap.add_argument("--energy-points", type=int, default=3000)
    args = ap.parse_args(argv)
    cfg = json.loads(args.config.read_text())
    carriers = None if args.carrier == "auto" else (
        ["electron", "hole"] if args.carrier == "both" else [args.carrier]
    )
    result = run_config(cfg, carriers=carriers, energy_points=args.energy_points)
    text = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(text + "\n")
    else:
        print(text)
    if args.csv:
        write_csv(args.csv, result)
    for row in result["results"]:
        print(
            f"{row['carrier']:8s} T={row['temperature_K']:8.2f} K "
            f"n={row['carrier_density_m3']:.3e} m^-3 -> "
            f"{row['mobility_cm2_Vs']:.4g} cm^2/Vs"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
