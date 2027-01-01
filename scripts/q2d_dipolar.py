#!/usr/bin/env python3
"""Direct wavefunction Q2D dipolar EPI and 2D Keldysh integral.

This module is the no-Wannier side of the EPIC STAR Q2D implementation.  It
reads QE ``prefix.save`` wavefunctions and a QE ``dyn.xml`` (or a simple
JSON mode model), evaluates the atom-resolved overlaps

    M_{kappa mn}(k,Q) = <psi_m(k+q)|exp(-|Q||z-z_kappa|) exp(i Q.r)|psi_n(k)>
    S_{kappa mn}(k,Q) = <psi_m(k+q)|sgn(z-z_kappa) exp(-|Q||z-z_kappa|) exp(iQ.r)|psi_n(k)>

and the Q2D dipolar matrix element of Deng et al., arXiv:2010.02437.
The Keldysh scattering integral is evaluated numerically for a parabolic 2D
band and can be used to validate the q-resolved kernel independently of the
Fortran Gaussian/tetrahedron EPA machinery.

Units in the public API:
  * wavefunction/lattice coordinates are in Bohr;
  * q and Q are in Bohr^-1;
  * alpha_2D is in Bohr (2*pi*alpha_2D in Bohr);
  * returned M/S overlaps are dimensionless;
  * the vertex is returned in Hartree (multiply by Hartree/eV for eV).
The command-line ``probe`` mode writes a JSON summary for a selected QE save.
"""
from __future__ import annotations

import argparse
import json
import math
import struct
import sys
import warnings
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

BOHR_ANG = 0.52917720859
HARTREE_EV = 27.211386245988
RY_EV = HARTREE_EV / 2.0
CM1_HARTREE = 4.5563352529120e-6
EV_J = 1.602176634e-19
HBAR_SI = 1.054571817e-34
ME_SI = 9.1093837015e-31
ANG_M = 1.0e-10


def _read_fortran_records(path: Path):
    data = path.read_bytes()
    pos = 0
    out = []
    while pos + 8 <= len(data):
        n = struct.unpack_from("<i", data, pos)[0]
        pos += 4
        if n < 0 or pos + n + 4 > len(data):
            break
        out.append(data[pos:pos + n])
        pos += n
        n2 = struct.unpack_from("<i", data, pos)[0]
        pos += 4
        if n2 != n:
            raise ValueError(f"bad Fortran record marker in {path}")
    if pos != len(data):
        raise ValueError(f"trailing bytes in {path}")
    return out


def _tag_vectors(text: str, shape: tuple[int, int]) -> np.ndarray:
    vals = np.fromstring(text, sep=" ", dtype=float)
    if vals.size < shape[0] * shape[1]:
        raise ValueError(f"expected {shape[0] * shape[1]} values, got {vals.size}")
    return vals[:shape[0] * shape[1]].reshape(shape)


@dataclass
class SaveData:
    cell: np.ndarray
    positions: np.ndarray
    species: list[str]
    fft_shape: tuple[int, int, int]
    nbnd: int
    wfc_files: list[Path]


def read_save_xml(save_dir: Path) -> SaveData:
    xml = save_dir / "data-file-schema.xml"
    if not xml.exists():
        raise FileNotFoundError(xml)
    root = ET.parse(xml).getroot()
    ast = root.find(".//atomic_structure")
    if ast is None:
        raise ValueError("missing atomic_structure")
    cell_el = ast.find("cell")
    if cell_el is None:
        raise ValueError("missing cell")
    cell = np.array([
        [float(x) for x in cell_el.findtext("a1").split()],
        [float(x) for x in cell_el.findtext("a2").split()],
        [float(x) for x in cell_el.findtext("a3").split()],
    ], dtype=float)
    pos_el = ast.find("atomic_positions")
    positions = []
    species = []
    for atom in pos_el.findall("atom"):
        positions.append([float(x) for x in (atom.text or "").split()])
        species.append(atom.attrib.get("name", "?"))
    positions = np.array(positions, dtype=float)
    fft = root.find(".//fft_smooth")
    if fft is None:
        fft = root.find(".//fft_grid")
    if fft is None:
        raise ValueError("missing fft_smooth in save XML")
    shape = tuple(int(fft.attrib[k]) for k in ("nr1", "nr2", "nr3"))
    nbnd_el = root.find(".//band_structure/nbnd")
    nbnd = int(nbnd_el.text) if nbnd_el is not None else 0
    wfc_files = sorted(save_dir.glob("wfc*.dat"),
                       key=lambda p: int(p.stem[3:]))
    return SaveData(cell, positions, species, shape, nbnd, wfc_files)


@dataclass
class WfcBlock:
    ik: int
    k: np.ndarray
    ispin: int
    gamma_only: bool
    scale: float
    ngw: int
    igwx: int
    npol: int
    nbnd: int
    b: np.ndarray
    mill: np.ndarray
    coeff: np.ndarray  # (nbnd, npol, igwx)


def read_wfc(path: Path, max_bands: int | None = None) -> WfcBlock:
    rec = _read_fortran_records(path)
    if len(rec) < 5:
        raise ValueError(f"truncated wfc file {path}")
    r0 = rec[0]
    if len(r0) < 44:
        raise ValueError("bad wfc header")
    ik = struct.unpack_from("<i", r0, 0)[0]
    xk = np.array(struct.unpack_from("<3d", r0, 4), dtype=float)
    ispin = struct.unpack_from("<i", r0, 28)[0]
    gamma_only = bool(struct.unpack_from("<i", r0, 32)[0])
    scale = struct.unpack_from("<d", r0, 36)[0]
    ngw, igwx, npol, nbnd = struct.unpack("<4i", rec[1][:16])
    b = np.frombuffer(rec[2], dtype="<f8").reshape(3, 3).copy()
    # xml order is a1,a2,a3; the wfc record is b1,b2,b3
    mill = np.frombuffer(rec[3], dtype="<i4").reshape(igwx, 3).copy()
    nb = nbnd if max_bands is None else min(nbnd, max_bands)
    coeff = np.zeros((nb, npol, igwx), dtype=np.complex128)
    for ib in range(nb):
        arr = np.frombuffer(rec[4 + ib], dtype="<c16")
        if arr.size < npol * igwx:
            raise ValueError(f"band {ib} short in {path}")
        coeff[ib] = arr[:npol * igwx].reshape(npol, igwx)
    return WfcBlock(ik, xk, ispin, gamma_only, scale, ngw, igwx,
                    npol, nb, b, mill, coeff)


def wavefunction_rspace(block: WfcBlock, ib: int,
                        shape: tuple[int, int, int]) -> np.ndarray:
    """Return normalized real-space spinor ``psi[npol, nr1, nr2, nr3]``."""
    nr1, nr2, nr3 = shape
    igwx = block.igwx
    i1 = block.mill[:, 0] % nr1
    i2 = block.mill[:, 1] % nr2
    i3 = block.mill[:, 2] % nr3
    out = np.empty((block.npol, nr1, nr2, nr3), dtype=np.complex128)
    for ispin in range(block.npol):
        f = np.zeros((nr1, nr2, nr3), dtype=np.complex128)
        f[i1, i2, i3] = block.coeff[ib, ispin]
        # QE forward/inverse FFT convention supplies the G -> r phase.
        w = np.fft.ifftn(f) * math.sqrt(nr1 * nr2 * nr3)
        out[ispin] = w
    norm = math.sqrt(float(np.sum(np.abs(out) ** 2)) / (nr1 * nr2 * nr3))
    if norm > 0.0:
        out /= norm
    return out


@dataclass
class DynData:
    cell_bohr: np.ndarray
    positions_bohr: np.ndarray
    masses: np.ndarray
    epsilon: np.ndarray
    zstar: np.ndarray  # (nat, 3, 3)
    frequencies_cm1: np.ndarray
    modes: np.ndarray  # (nmodes, nat, 3) complex


def read_dyn_xml(path: Path) -> DynData:
    root = ET.parse(path).getroot()
    geom = root.find("GEOMETRY_INFO")
    if geom is None:
        raise ValueError("missing GEOMETRY_INFO")
    celldm = [float(x) for x in (geom.findtext("CELL_DIMENSIONS") or "").split()]
    alat = celldm[0]
    at = _tag_vectors(geom.findtext("AT") or "", (3, 3)) * alat
    nat = int((geom.findtext("NUMBER_OF_ATOMS") or "0").strip())
    type_masses = []
    for it in range(1, 20):
        mt = geom.findtext(f"MASS.{it}")
        if mt is not None:
            type_masses.append(float(mt))
    positions = []
    atom_masses = []
    for ia in range(1, nat + 1):
        atom = geom.find(f"ATOM.{ia}")
        if atom is None:
            raise ValueError(f"missing ATOM.{ia}")
        vals = np.array([float(x) for x in atom.attrib["TAU"].split()])
        positions.append(vals * alat)
        sp = atom.attrib.get("SPECIES", "")
        idx = None
        for it in range(1, len(type_masses) + 1):
            nm = (geom.findtext(f"TYPE_NAME.{it}") or "").strip()
            if nm == sp:
                idx = it - 1
                break
        if idx is None and type_masses:
            idx = 0
        atom_masses.append(type_masses[idx] if idx is not None else 1.0)
    positions = np.array(positions, dtype=float)
    masses = np.array(atom_masses, dtype=float)
    eps_el = root.find(".//EPSILON")
    epsilon = _tag_vectors(eps_el.text if eps_el is not None else "", (3, 3))
    zstar = np.zeros((nat, 3, 3), dtype=float)
    for ia in range(1, nat + 1):
        zel = root.find(f".//Z_AT_.{ia}")
        if zel is not None:
            zstar[ia - 1] = _tag_vectors(zel.text or "", (3, 3))
    freq_el = root.find(".//FREQUENCIES_THZ_CMM1")
    if freq_el is None:
        raise ValueError("missing FREQUENCIES_THZ_CMM1")
    freqs = []
    modes = []
    for im in range(1, 4 * nat + 1):
        oel = freq_el.find(f"OMEGA.{im}")
        if oel is None:
            break
        vals = [float(x) for x in (oel.text or "").split()]
        freqs.append(vals[1])
        del_ = freq_el.find(f"DISPLACEMENT.{im}")
        if del_ is None:
            raise ValueError(f"missing DISPLACEMENT.{im}")
        vals = [float(x) for x in (del_.text or "").split()]
        cplx = vals[0::2] + 1j * np.array(vals[1::2])
        modes.append(cplx[: 3 * nat].reshape(nat, 3))
    return DynData(at, positions, masses, epsilon, zstar,
                   np.array(freqs), np.array(modes))


def slab_geometry(cell: np.ndarray):
    a1, a2, a3 = cell
    area_vec = np.cross(a1, a2)
    area = float(np.linalg.norm(area_vec))
    if area <= 0.0:
        raise ValueError("degenerate 2D cell")
    nhat = area_vec / area
    volume = abs(float(np.dot(area_vec, a3)))
    c = volume / area
    return area, c, nhat


def alpha2d_bohr(epsilon: np.ndarray, cell: np.ndarray) -> tuple[np.ndarray, float, float, np.ndarray]:
    area, c, nhat = slab_geometry(cell)
    P = np.eye(3) - np.outer(nhat, nhat)
    eps_p = P @ epsilon @ P
    alpha = c * (eps_p - P) / (4.0 * math.pi)
    return alpha, area, c, nhat


def grid_coordinates(shape: tuple[int, int, int], cell: np.ndarray):
    nr1, nr2, nr3 = shape
    x1 = np.arange(nr1) / nr1
    x2 = np.arange(nr2) / nr2
    x3 = np.arange(nr3) / nr3
    r = (x1[:, None, None, None] * cell[0]
         + x2[None, :, None, None] * cell[1]
         + x3[None, None, :, None] * cell[2])
    return r


def ms_overlaps(psi_m: np.ndarray, psi_n: np.ndarray, r: np.ndarray,
                z: np.ndarray, z_atoms: np.ndarray, Q: np.ndarray,
                Q_max: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Return atom-resolved M and S for one pair and one Q vector.

    ``Q`` is a 3D in-plane vector in Bohr^-1; ``z_atoms`` is in Bohr modulo
    the slab period.  The integral is an average over the FFT grid because the
    wavefunctions were normalized by sum |psi|^2 / Ngrid = 1.
    """
    qmag = float(np.linalg.norm(Q))
    if Q_max > 0.0 and qmag > Q_max:
        return np.zeros(len(z_atoms), dtype=complex), np.zeros(len(z_atoms), dtype=complex)
    # r is (n1,n2,n3,3); Q is perpendicular to the slab normal.
    phase = np.exp(1j * (r @ Q))
    w = np.sum(np.conj(psi_m) * psi_n, axis=0) * phase
    norm = w.size
    M = np.zeros(len(z_atoms), dtype=complex)
    S = np.zeros(len(z_atoms), dtype=complex)
    for ia, za in enumerate(z_atoms):
        dz = z - za
        decay = np.exp(-qmag * np.abs(dz))
        # periodic wrap of the slab normal coordinate
        sgn = np.sign(dz)
        M[ia] = np.sum(w * decay) / norm
        S[ia] = np.sum(w * decay * sgn) / norm
    return M, S


def q2d_vertex(psi_m, psi_n, r, z, z_atoms, tau, Q, mode, zstar,
               masses, omega_bohr, alpha, area_bohr2, nhat,
               Q_max: float = 0.0) -> complex:
    """Q2D dipolar matrix element for one phonon mode and Q vector.

    Atomic units: lengths Bohr, energy Hartree, masses in electron masses.
    The returned value is a Hartree-valued matrix element.
    """
    M, S = ms_overlaps(psi_m, psi_n, r, z, z_atoms, Q, Q_max=Q_max)
    qmag = float(np.linalg.norm(Q))
    if qmag == 0.0:
        return 0.0 + 0.0j
    qhat = Q / qmag
    zhat = nhat
    # hp = Q_hat . alpha_2D . Q_hat; alpha is a 3x3 Bohr tensor
    hp = float(qhat @ alpha @ qhat)
    denom = 1.0 + 2.0 * math.pi * hp * qmag
    pref = 1j * (2.0 * math.pi / area_bohr2) / denom
    val = 0.0 + 0.0j
    for ia in range(len(z_atoms)):
        z_eff = zstar[ia].T @ mode[ia]  # Z*_kappa . e_kappa,nu
        zin = complex(np.dot(qhat, z_eff))
        zout = complex(np.dot(zhat, z_eff))
        # M and S are atom-resolved; phase e^{-i Q.tau}
        efac = np.exp(-1j * float(np.dot(Q, tau[ia])))
        term = (zin * M[ia] + 1j * zout * S[ia])
        # mass-weighted normalization per atom; N=1 unit cell
        m_atom = max(float(masses[ia]), 1.0) * 1822.888486209
        val += efac * term / math.sqrt(2.0 * m_atom * omega_bohr)
    return pref * val


def q2d_rate_2d_parabolic(E_ev: float, m_eff: float, omega_ev: float,
                          C2_ev2: float, alpha2d_bohr: float,
                          area_bohr2: float, temperature: float = 300.0):
    """Exact 2D Keldysh integral for an isotropic parabolic band.

    C2_ev2 is |g(Q=0)|^2 in eV^2 for one mode, alpha2d_bohr is the in-plane
    Keldysh polarizability (r_eff = 2*pi*alpha), area_bohr2 is the unit-cell
    area.  Returns absorption, emission and total rates in s^-1.
    """
    if E_ev <= 0.0 or m_eff <= 0.0:
        return 0.0, 0.0, 0.0
    if omega_ev <= 0.0:
        return 0.0, 0.0, 0.0
    E = E_ev * EV_J
    w = omega_ev * EV_J
    m = m_eff * ME_SI
    k = math.sqrt(2.0 * m * E) / HBAR_SI
    r = 2.0 * math.pi * alpha2d_bohr * BOHR_ANG * 1.0e-10
    area = area_bohr2 * (BOHR_ANG * 1.0e-10) ** 2
    C2 = C2_ev2 * EV_J ** 2
    beta = 1.0 / (1.380649e-23 * temperature)
    nph = 1.0 / math.expm1(w * beta)

    # Numerical reference integral using scipy.integrate.quad.
    try:
        from scipy.integrate import quad
    except Exception as exc:  # pragma: no cover
        raise RuntimeError("scipy is required for the reference integral") from exc

    def one_side(dE: float) -> float:
        q0sq = 2.0 * m * dE / (HBAR_SI ** 2)
        q0 = math.sqrt(abs(q0sq))
        qlo = max(0.0, abs(k - math.sqrt(k * k + q0 * q0)))
        qhi = k + math.sqrt(k * k + q0 * q0)
        if qhi <= qlo:
            return 0.0
        # q = qlo + (qhi-qlo) sin^2(t), t in [0,pi/2]
        def integrand(t):
            q = qlo + (qhi - qlo) * math.sin(t) ** 2
            dqdt = 2.0 * (qhi - qlo) * math.sin(t) * math.cos(t)
            if q <= 0.0:
                return 0.0
            A = HBAR_SI ** 2 * q * q / (2.0 * m) - dE
            B = HBAR_SI ** 2 * k * q / m
            disc = B * B - A * A
            if disc <= 0.0:
                return 0.0
            g2 = C2 / (1.0 + r * q) ** 2
            return (q * g2 / (2.0 * math.pi ** 2 * math.sqrt(disc))) * dqdt
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            val, _ = quad(integrand, 0.0, 0.5 * math.pi, epsabs=1e-14,
                          epsrel=1e-10, limit=200)
        return val

    I_abs = one_side(w)
    I_em = one_side(-w) if E > w else 0.0
    # The q integral above already includes the (2*pi)^-2 angular factor:
    # I = (1/(2*pi)^2) int d^2q ... ; prefactor is 2*pi/hbar * A.
    rate_abs = (2.0 * math.pi / HBAR_SI) * area * (nph + 1.0) * I_abs
    rate_em = (2.0 * math.pi / HBAR_SI) * area * nph * I_em
    return rate_abs, rate_em, rate_abs + rate_em


def reciprocal_cell(cell: np.ndarray) -> np.ndarray:
    """Rows are b1,b2,b3 in Bohr^-1 (2*pi included)."""
    return 2.0 * math.pi * np.linalg.inv(cell).T


def q2d_vertex_sum(psi_m, psi_n, r, z, z_atoms, tau, q_parallel, B,
                   mode, zstar, masses, omega_bohr, alpha, area_bohr2,
                   nhat, gmax: int = 2, qmax: float = 0.0) -> complex:
    """Sum the Q2D vertex over Q = q_parallel + m1*b1 + m2*b2.

    In-plane B rows must be the two reciprocal vectors of the slab.  The
    caller supplies the 3D wavefunctions and the 2D geometry.
    """
    val = 0.0 + 0.0j
    for m1 in range(-gmax, gmax + 1):
        for m2 in range(-gmax, gmax + 1):
            Q = q_parallel + m1 * B[0] + m2 * B[1]
            Q = Q - nhat * float(np.dot(Q, nhat))
            if qmax > 0.0 and float(np.linalg.norm(Q)) > qmax:
                continue
            val += q2d_vertex(psi_m, psi_n, r, z, z_atoms, tau, Q, mode,
                              zstar, masses, omega_bohr, alpha, area_bohr2,
                              nhat, Q_max=qmax)
    return val


def _probe(save_dir: Path, dyn_path: Path, band_v: int, band_c: int,
           k_index: int, q_frac: Sequence[float]):
    sv = read_save_xml(save_dir)
    if not sv.wfc_files:
        raise FileNotFoundError(f"no wfc*.dat in {save_dir}")
    wfc = read_wfc(sv.wfc_files[k_index])
    dyn = read_dyn_xml(dyn_path)
    alpha, area, c, nhat = alpha2d_bohr(dyn.epsilon, sv.cell)
    r = grid_coordinates(sv.fft_shape, sv.cell)
    z = r @ nhat
    z_atoms = np.mod(dyn.positions_bohr @ nhat, c)
    psi_v = wavefunction_rspace(wfc, band_v, sv.fft_shape)
    psi_c = wavefunction_rspace(wfc, band_c, sv.fft_shape)
    M, S = ms_overlaps(psi_v, psi_v, r, z, z_atoms, np.zeros(3))
    q = np.zeros(3)
    if any(abs(v) > 0 for v in q_frac):
        B = reciprocal_cell(sv.cell)
        q = q_frac[0] * B[0] + q_frac[1] * B[1] + q_frac[2] * B[2]
    return {
        "save_dir": str(save_dir),
        "k_point_bohr^-1": wfc.k.tolist(),
        "q_point_bohr^-1": q.tolist(),
        "band_response": int(band_v),
        "M_diag_q0": M.real.tolist(),
        "S_diag_q0": S.real.tolist(),
        "alpha2d_bohr_trace": float(np.trace(alpha)),
        "alpha2d_ang_trace": float(np.trace(alpha) * BOHR_ANG),
        "area_bohr2": area,
        "height_bohr": c,
        "nmodes": int(len(dyn.frequencies_cm1)),
        "mode_norms": [float(np.linalg.norm(m)) for m in dyn.modes],
        "mode_frequencies_cm1": dyn.frequencies_cm1.tolist(),
    }


def probe_save(save_dir: Path, band_v: int = 0, band_c: int = 0,
               k_index: int = 0) -> dict:
    sv = read_save_xml(save_dir)
    wfc = read_wfc(sv.wfc_files[k_index], max_bands=max(band_v, band_c) + 1)
    area, c, nhat = slab_geometry(sv.cell)
    r = grid_coordinates(sv.fft_shape, sv.cell)
    z = r @ nhat
    z_atoms = np.mod(sv.positions @ nhat, c)
    psi_v = wavefunction_rspace(wfc, band_v, sv.fft_shape)
    psi_c = wavefunction_rspace(wfc, band_c, sv.fft_shape)
    M, S = ms_overlaps(psi_v, psi_c, r, z, z_atoms, np.zeros(3))
    return {
        "save_dir": str(save_dir),
        "k_point_bohr^-1": wfc.k.tolist(),
        "M_q0": M.real.tolist(),
        "S_q0": S.real.tolist(),
        "area_bohr2": area,
        "height_bohr": c,
        "species": sv.species,
        "fft_shape": list(sv.fft_shape),
        "nbands_file": sv.nbnd,
    }


def _self_test() -> int:
    cell = np.diag([10.0, 10.0, 40.0])
    r = grid_coordinates((8, 8, 32), cell)
    nhat = np.array([0.0, 0.0, 1.0])
    z = r @ nhat
    psi = np.ones((1, 8, 8, 32), dtype=complex)
    z_atoms = np.array([10.0, 30.0])
    M, S = ms_overlaps(psi, psi, r, z, z_atoms, np.zeros(3))
    assert np.allclose(M, 1.0, atol=1e-12)
    expect = 1.0 - 2.0 * z_atoms / 40.0
    assert np.allclose(S.real, expect, atol=5e-2), (S, expect)
    E, me, w = 0.05, 0.5, 0.03
    C2, A = 0.01, 100.0
    r0 = q2d_rate_2d_parabolic(E, me, w, C2, 0.0, A)
    r1 = q2d_rate_2d_parabolic(E, me, w, C2, 20.0, A)
    assert all(math.isfinite(x) and x > 0 for x in r0)
    assert all(math.isfinite(x) and x > 0 for x in r1)
    assert r1[2] < r0[2], (r0, r1)
    print("q2d_dipolar self-test PASS")
    print("  M(q=0) =", M.real.tolist(), "S =", S.real.tolist())
    print("  rates without/with alpha2D =", r0, r1)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--save", type=Path)
    ap.add_argument("--dyn", type=Path)
    ap.add_argument("--band-v", type=int, default=0)
    ap.add_argument("--band-c", type=int, default=0)
    ap.add_argument("--k-index", type=int, default=0)
    ap.add_argument("--q-frac", type=float, nargs=3, default=[0.0, 0.0, 0.0])
    ap.add_argument("--probe-save", action="store_true",
                    help="probe M/S for a QE save without a dyn.xml")
    ap.add_argument("--update-q2d", type=Path,
                    help="update a .froh.q2d table with wavefunction S^2")
    ap.add_argument("--template-q2d", type=Path,
                    help="write a .froh.q2d template from dyn.xml")
    ns = ap.parse_args(argv)
    if ns.self_test:
        return _self_test()
    if ns.probe_save:
        if not ns.save:
            ap.error("--probe-save requires --save")
        print(json.dumps(probe_save(ns.save, ns.band_v, ns.band_c,
                                    ns.k_index), indent=2))
        return 0
    if ns.template_q2d:
        if not (ns.save and ns.dyn):
            ap.error("--template-q2d requires --save and --dyn")
        a, area, c, rows = q2d_template_from_dyn(ns.save, ns.dyn)
        write_q2d_table(ns.template_q2d, len(rows), area, c, a, rows)
        print(f"wrote {ns.template_q2d} ({len(rows)} modes)")
        return 0
    if ns.update_q2d:
        if not (ns.save and ns.dyn):
            ap.error("--update-q2d requires --save and --dyn")
        vals = update_q2d_s2(ns.save, ns.dyn, ns.update_q2d,
                             ns.band_c, ns.k_index)
        print(json.dumps({"updated": str(ns.update_q2d),
                          "s2": [{"freq_cm1": f, "s2": s} for f, s in vals]},
                         indent=2))
        return 0
    if ns.save and ns.dyn:
        print(json.dumps(_probe(ns.save, ns.dyn, ns.band_v, ns.band_c,
                                ns.k_index, ns.q_frac), indent=2))
        return 0
    ap.error("provide --self-test, --probe-save, or --save/--dyn")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())


def read_q2d_table(path: Path):
    lines = path.read_text().splitlines()
    if not lines or "EPIC STAR frohlich q2d" not in lines[0]:
        raise ValueError("not a frohlich q2d table")
    head = lines[1].split()
    nmodes = int(head[0])
    area = float(head[1])
    c = float(head[2])
    alpha = []
    for i in range(3):
        alpha.append([float(x) for x in lines[2 + i].split()[:3]])
    modes = []
    for i in range(nmodes):
        vals = [float(x) for x in lines[5 + i].split()]
        if len(vals) < 4:
            raise ValueError("bad q2d mode row")
        modes.append(vals[:4])
    return nmodes, area, c, np.array(alpha), modes


def write_q2d_table(path: Path, nmodes: int, area_ang2: float,
                    c_ang: float, alpha_ang: np.ndarray,
                    modes: Sequence[Sequence[float]]):
    out = ["# EPIC STAR frohlich q2d v1",
           f"{nmodes:8d}{area_ang2:18.8f}{c_ang:18.8f}"]
    for i in range(3):
        out.append("".join(f"{alpha_ang[i, j]:18.8f}" for j in range(3)))
    for row in modes:
        out.append("".join(f"{float(x):18.8f}" for x in row[:4]))
    path.write_text("\n".join(out) + "\n")


def q2d_template_from_dyn(save_dir: Path, dyn_path: Path):
    """Return Q2D table data from dyn.xml plus cell geometry."""
    sv = read_save_xml(save_dir)
    dyn = read_dyn_xml(dyn_path)
    alpha, area_bohr2, c_bohr, nhat = alpha2d_bohr(dyn.epsilon, sv.cell)
    area_ang2 = area_bohr2 * BOHR_ANG ** 2
    c_ang = c_bohr * BOHR_ANG
    alpha_ang = alpha * BOHR_ANG
    rows = []
    for im, (freq, mode) in enumerate(zip(dyn.frequencies_cm1, dyn.modes)):
        if freq <= 0.0:
            c2in = c2out = 0.0
        else:
            w2 = (freq * CM1_HARTREE / RY_EV * 2.0) ** 2  # Ry^2? see below
            # Use RY_TO_CMM1 from QE constants: 109737.315... cm^-1/Ry
            ry_cm1 = 109737.31568539
            w2_ry = (freq / ry_cm1) ** 2
            meffc = np.zeros(3, dtype=complex)
            for ia in range(len(dyn.masses)):
                # QE dyn.xml DISPLACEMENT is the mass-weighted eigenvector u;
                # the mode effective charge uses z = u/sqrt(AMU_RY*M), then
                # z*sqrt(AMU_RY) = u/sqrt(M) (M in amu).
                zeff = dyn.zstar[ia].T @ mode[ia] / math.sqrt(max(dyn.masses[ia], 1.0))
                meffc += zeff
            m2 = float(np.vdot(meffc, meffc).real)
            mn = float(np.vdot(nhat, meffc).real)
            mplane2 = max(0.0, m2 - mn * mn)
            factor = ((2.0 * math.pi * 2.0 / area_bohr2) ** 2
                      / 911.444242 / 2.0 / math.sqrt(w2_ry)
                      * RY_EV ** 2)
            c2in = factor * 0.5 * mplane2
            c2out = factor * mn * mn
        rows.append([freq, c2in, c2out, 0.0])
    return alpha_ang, area_ang2, c_ang, rows


def update_q2d_s2(save_dir: Path, dyn_path: Path, q2d_path: Path,
                  band: int, k_index: int):
    """Compute a band-resolved out-of-plane S^2 per mode and update q2d."""
    sv = read_save_xml(save_dir)
    dyn = read_dyn_xml(dyn_path)
    wfc = read_wfc(sv.wfc_files[k_index], max_bands=max(band + 1, 1))
    psi = wavefunction_rspace(wfc, band, sv.fft_shape)
    alpha, area, c, nhat = alpha2d_bohr(dyn.epsilon, sv.cell)
    r = grid_coordinates(sv.fft_shape, sv.cell)
    z = r @ nhat
    z_atoms = np.mod(dyn.positions_bohr @ nhat, c)
    _, S = ms_overlaps(psi, psi, r, z, z_atoms, np.zeros(3))
    nmodes, a2, cc, alpha_tab, rows = read_q2d_table(q2d_path)
    if nmodes != len(rows):
        raise ValueError("q2d mode count mismatch")
    for im, row in enumerate(rows):
        if abs(row[0]) < 20.0:
            row[3] = 0.0
            continue
        zout = 0.0 + 0.0j
        for ia in range(len(dyn.masses)):
            z_eff = dyn.zstar[ia].T @ dyn.modes[im][ia]
            zout += np.dot(nhat, z_eff)
        if abs(zout) > 1.0e-12:
            # atom-resolved S weighted by the z component of Z*.e
            num = 0.0 + 0.0j
            for ia in range(len(dyn.masses)):
                z_eff = dyn.zstar[ia].T @ dyn.modes[im][ia] / math.sqrt(max(dyn.masses[ia], 1.0))
                num += S[ia] * np.dot(nhat, z_eff)
            row[3] = float(abs(num / zout) ** 2)
        else:
            row[3] = 0.0
    write_q2d_table(q2d_path, nmodes, a2, cc, alpha_tab, rows)
    return [(row[0], row[3]) for row in rows]


def keldysh_rate_2d_grid(E_grid, q_fracs, g2_q_ev2, omega_ev,
                         temperature: float = 300.0,
                         sigma_ev: float = 0.01):
    """Full numerical 2D Keldysh rate on a periodic band/q grid.

    E_grid is a periodic (nk1,nk2) band energy array in eV.  q_fracs is a
    sequence of (dq1,dq2) fractional shifts; g2_q_ev2 is the corresponding
    |g(Q;q)|^2 array in eV^2 (one per q shift).  The returned array has the
    same shape as E_grid and is the total absorption+emission rate in s^-1.
    """
    E = np.asarray(E_grid, dtype=float)
    nk1, nk2 = E.shape
    qs = [(float(a), float(b)) for a, b in q_fracs]
    g2 = np.asarray(g2_q_ev2, dtype=float)
    if len(g2) != len(qs):
        raise ValueError("g2_q_ev2 and q_fracs length mismatch")
    if sigma_ev <= 0.0 or omega_ev <= 0.0:
        raise ValueError("sigma_ev and omega_ev must be positive")
    w = omega_ev * EV_J
    beta = 1.0 / (1.380649e-23 * temperature)
    nph = 1.0 / math.expm1(w * beta)
    sig = sigma_ev * EV_J
    pref = 2.0 * math.pi / HBAR_SI
    out = np.zeros_like(E)
    for i1 in range(nk1):
        for i2 in range(nk2):
            ek = E[i1, i2] * EV_J
            acc = 0.0
            for (dq1, dq2), gv in zip(qs, g2):
                j1 = (i1 + int(round(dq1 * nk1))) % nk1
                j2 = (i2 + int(round(dq2 * nk2))) % nk2
                ekq = E[j1, j2] * EV_J
                for sgn, nfac in ((+1.0, nph), (-1.0, nph + 1.0)):
                    d = ekq - ek - sgn * w
                    delta = math.exp(-0.5 * (d / sig) ** 2) / (math.sqrt(2.0 * math.pi) * sig)
                    acc += gv * EV_J ** 2 * nfac * delta
            out[i1, i2] = pref * acc / max(1, len(qs))
    return out
