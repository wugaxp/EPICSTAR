#!/usr/bin/env python3
r"""Optional k-resolved RTA / MRTA / iterative Boltzmann transport solver.

EPIC STAR's native ``tau.epic.x`` route is an energy-averaged single-mode
relaxation-time method.  A genuine MRTA or iterative BTE correction requires
the k- and angle-resolved collision operator \(W_{n k,n' k'}\); this script
provides that optional solver without adding Wannier interpolation to the
native EPIC workflow.

Input NPZ schema
----------------
Required:
  energies_eV      (nstate,) band energies in eV (added only for diagnostics)
  velocities_m_s   (nstate, 3) band velocities in m/s
  weights          (nstate,) BZ integration weights; for a full uniform grid
                   sum(weights) is the number of bands represented (normally
                   one per band if each band is an independent active branch)
  occupations      (nstate,) equilibrium carrier occupation in [0,1], OR
  temperature_K, mu_eV  to construct the Fermi occupation automatically
  volume_A3        scalar unit-cell volume in Angstrom**3
  W_i, W_j, W_v    sparse symmetric linearized collision kernel (i != j) in
                   s**-1; OR a dense symmetric array ``W``.  The kernel is
                   W_{ij} = P_{ij} f_i(1-f_j) = W_{ji} in the linearized BTE
                   convention.  The diagonal is ignored and must be zero or
                   is reset to zero with a warning.
Optional:
  carrier_density_m3  scalar for the mobility denominator (m^-3); otherwise
                      n_carrier = sum(weights*occupations)/volume is used.

Methods
-------
RTA:       chi_i = b_i / sum_{j!=i} W_ij
MRTA:      chi_i = b_i / sum_{j!=i} W_ij (1 - v_i.v_j/(|v_i||v_j|))
iterative: solve L chi = b, L_ii=sum_{j!=i} W_ij, L_ij=-W_ij, with the
           constant-mode gauge removed when L is singular.
For a unit field along beta, b_i^beta = v_{i,beta} f_i(1-f_i), and
sigma_ab = e^2/(kBT V) sum_i w_i v_{i,a} f_i(1-f_i) chi_i^beta.

This is a k-resolved solver: it does *not* pretend that an energy-averaged
EPIC ``.epic.g2`` file contains the missing angular information.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, cg, spsolve

E_CHARGE = 1.602176634e-19
K_B = 1.380649e-23
EV_TO_J = E_CHARGE
K_B_EV = K_B / EV_TO_J


def fermi_occupation(energies_eV: np.ndarray, temperature_K: float, mu_eV: float) -> np.ndarray:
    """Fermi-Dirac occupation with protection against overflow."""
    if temperature_K <= 0.0:
        raise ValueError("temperature_K must be positive")
    x = (energies_eV - mu_eV) / (K_B_EV * temperature_K)
    out = np.empty_like(x, dtype=float)
    pos = x >= 0.0
    out[pos] = np.exp(-x[pos]) / (1.0 + np.exp(-x[pos]))
    ex = np.exp(x[~pos])
    out[~pos] = 1.0 / (1.0 + ex)
    return out


def _read_input(path: str | Path) -> dict:
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        required = {"energies_eV", "velocities_m_s", "weights", "volume_A3"}
        missing = sorted(required - keys)
        if missing:
            raise ValueError(f"{path}: missing NPZ keys {missing}")

        e = np.asarray(z["energies_eV"], dtype=float).reshape(-1)
        v = np.asarray(z["velocities_m_s"], dtype=float)
        w = np.asarray(z["weights"], dtype=float).reshape(-1)
        vol = float(np.asarray(z["volume_A3"], dtype=float).reshape(-1)[0])

        n = e.size
        if v.shape != (n, 3):
            raise ValueError(f"velocities_m_s must have shape ({n},3), got {v.shape}")
        if w.size != n:
            raise ValueError(f"weights must have length {n}, got {w.size}")
        if not np.all(np.isfinite(e)) or not np.all(np.isfinite(v)) or not np.all(np.isfinite(w)):
            raise ValueError("non-finite energies, velocities or weights")
        if vol <= 0.0 or not math.isfinite(vol):
            raise ValueError("volume_A3 must be positive and finite")
        if np.any(w < 0.0) or not np.any(w > 0.0):
            raise ValueError("weights must be non-negative with a positive sum")

        if "occupations" in keys:
            f = np.asarray(z["occupations"], dtype=float).reshape(-1)
            if f.size != n:
                raise ValueError("occupations length does not match states")
            if "temperature_K" in keys:
                temp = float(np.asarray(z["temperature_K"], dtype=float).reshape(-1)[0])
            else:
                temp = 300.0
        else:
            if "temperature_K" not in keys or "mu_eV" not in keys:
                raise ValueError("provide occupations or both temperature_K and mu_eV")
            temp = float(np.asarray(z["temperature_K"], dtype=float).reshape(-1)[0])
            mu = float(np.asarray(z["mu_eV"], dtype=float).reshape(-1)[0])
            f = fermi_occupation(e, temp, mu)
        if f.size != n or not np.all(np.isfinite(f)):
            raise ValueError("occupations must be finite and match states")
        if np.any(f < 0.0) or np.any(f > 1.0):
            raise ValueError("occupations must lie in [0,1]")
        if temp <= 0.0:
            raise ValueError("temperature_K must be positive")

        if "W" in keys:
            W = sparse.csr_matrix(np.asarray(z["W"], dtype=float))
        elif all(k in keys for k in ("W_i", "W_j", "W_v")):
            row = np.asarray(z["W_i"], dtype=int).reshape(-1)
            col = np.asarray(z["W_j"], dtype=int).reshape(-1)
            val = np.asarray(z["W_v"], dtype=float).reshape(-1)
            if row.size != col.size or row.size != val.size:
                raise ValueError("W_i, W_j and W_v must have equal lengths")
            if row.size and (row.min() < 0 or col.min() < 0 or row.max() >= n or col.max() >= n):
                raise ValueError("sparse W indices out of range")
            W = sparse.coo_matrix((val, (row, col)), shape=(n, n)).tocsr()
        else:
            raise ValueError("provide dense W or sparse W_i/W_j/W_v")

        if "carrier_density_m3" in keys:
            carrier_density = float(np.asarray(z["carrier_density_m3"], dtype=float).reshape(-1)[0])
            if carrier_density <= 0.0:
                raise ValueError("carrier_density_m3 must be positive")
        else:
            carrier_density = None

    if W.shape != (n, n):
        raise ValueError("W shape does not match states")
    if W.nnz and not np.all(np.isfinite(W.data)):
        raise ValueError("non-finite W entries")
    if W.nnz and np.min(W.data) < 0.0:
        raise ValueError("W must be non-negative")
    if W.nnz and np.any(np.abs(W.diagonal()) > 0.0):
        W = W.copy()
        W.setdiag(0.0)
        W.eliminate_zeros()
    # A symmetric W is the detailed-balance linearized kernel required by the
    # solver; reject a convention error rather than silently symmetrizing it.
    if W.nnz:
        asym = W - W.T
        max_asym = float(np.max(np.abs(asym.data))) if asym.nnz else 0.0
        scale = float(np.max(np.abs(W.data))) if W.nnz else 0.0
        if max_asym > 1e-8 * max(scale, 1e-300):
            raise ValueError("W is not symmetric (max |W-W.T| / max|W| = %.3e)" %
                             (max_asym / max(scale, 1e-300)))
    # Canonicalize to full symmetric CSR (matters if the input supplied one
    # triangle only; we reject that above, so keep as-is and just sort).
    W = W.tocsr()
    W.sort_indices()
    return {"e": e, "v": v, "w": w, "f": f, "temp": temp,
            "volume_A3": vol, "W": W, "carrier_density": carrier_density}


def _mrta_diagonal(W: sparse.csr_matrix, v: np.ndarray) -> np.ndarray:
    """Row sums sum_j W_ij (1 - cos theta_ij), excluding diagonal."""
    n = v.shape[0]
    if W.nnz == 0:
        return np.zeros(n, dtype=float)
    W = W.tocoo()
    vi = v[W.row]
    vj = v[W.col]
    ni = np.linalg.norm(vi, axis=1)
    nj = np.linalg.norm(vj, axis=1)
    denom = ni * nj
    cos = np.zeros_like(denom)
    good = denom > 1e-30
    cos[good] = np.einsum("ij,ij->i", vi[good], vj[good]) / denom[good]
    cos = np.clip(cos, -1.0, 1.0)
    return np.bincount(W.row, weights=W.data * (1.0 - cos), minlength=n)


def _solve_iterative(L: sparse.csr_matrix, B: np.ndarray) -> tuple[np.ndarray, dict]:
    """Solve L X = B for columns of B with constant-null gauge treatment."""
    n = L.shape[0]
    diag = np.asarray(L.diagonal(), dtype=float).copy()
    if np.any(diag <= 0.0):
        raise ValueError("iterative BTE collision operator has non-positive diagonal")
    row_res = L @ np.ones(n)  # L * 1 = diag - sum_offdiag; zero if conservative
    singular = float(np.max(np.abs(row_res))) <= 1e-7 * max(float(np.max(diag)), 1e-300)

    bnorm = np.linalg.norm(B, axis=0)
    if singular:
        u = np.ones(n, dtype=float) / math.sqrt(n)
        alpha = float(np.mean(diag))
        Bproj = B - np.outer(u, u @ B)
        dropped = np.linalg.norm(B - Bproj, axis=0)
        def matvec(x):
            return L @ x + alpha * u * (u @ x)
        A = LinearOperator((n, n), matvec=matvec, dtype=float)
    else:
        Bproj = B
        dropped = np.zeros(B.shape[1], dtype=float)
        A = L

    M = LinearOperator((n, n), matvec=lambda x: x / diag, dtype=float)
    X = np.zeros_like(Bproj, dtype=float)
    info_out = {"singular": singular, "dropped_source_norm": dropped.tolist()}
    for c in range(Bproj.shape[1]):
        b = Bproj[:, c]
        nb = float(np.linalg.norm(b))
        if nb == 0.0:
            x = np.zeros(n, dtype=float)
        else:
            x, info = cg(A, b, rtol=1e-11, atol=0.0, maxiter=max(2000, 5 * n), M=M)
            resid = float(np.linalg.norm(L @ x - b) / nb)
            if info != 0 or resid > 1e-7:
                if n <= 5000:
                    # Small/medium validation models: a direct fallback keeps
                    # the solver deterministic if CG loses conditioning.
                    if singular:
                        dense = (L + alpha * np.outer(u, u)).toarray()
                        x = np.linalg.solve(dense, b)
                    else:
                        x = spsolve(L.tocsc(), b)
                    resid = float(np.linalg.norm(L @ x - b) / nb)
                else:
                    raise RuntimeError(
                        f"CG failed for RHS {c}: info={info}, rel. residual={resid:.3e}; "
                        "try a better-conditioned/more compact kernel")
            X[:, c] = x
        info_out.setdefault("rel_residual", []).append(resid if nb else 0.0)
    if singular:
        X = X - np.mean(X, axis=0, keepdims=True)
    info_out["rel_residual"] = info_out.get("rel_residual", [])
    return X, info_out


def solve(path: str | Path, methods: tuple[str, ...] = ("rta", "mrta", "iterative")) -> dict:
    data = _read_input(path)
    e, v, w, f, temp = data["e"], data["v"], data["w"], data["f"], data["temp"]
    vol_A3, W = data["volume_A3"], data["W"]
    n = e.size
    diag = np.asarray(W.sum(axis=1)).ravel()
    active = diag > 0.0
    if not np.any(active):
        raise ValueError("W has no non-zero rows")
    idx = np.flatnonzero(active)
    na = idx.size
    Wsub = W[idx][:, idx].tocsr()
    diag_sub = diag[idx]
    L = (sparse.diags(diag_sub, format="csr") - Wsub).tocsr()
    vsub = v[idx]
    fsub = f[idx]
    wsub = w[idx]

    fw = f * (1.0 - f)
    B_full = v * fw[:, None]
    bsub = B_full[idx]
    # unit-field beta source is v_{i,beta} f_i(1-f_i)
    fwsub = fsub * (1.0 - fsub)
    vol_m3 = vol_A3 * 1e-30
    if data["carrier_density"] is not None:
        carrier = data["carrier_density"]
    else:
        carrier = float(np.sum(w * f) / vol_m3)
    beta = 1.0 / (K_B * temp)
    pref = (E_CHARGE ** 2) * beta / vol_m3

    def sigma_from_chi(chi_sub: np.ndarray) -> np.ndarray:
        # sigma_ab = e^2 beta / V sum_i w_i v_ia f_i(1-f_i) chi_i^b
        chi = np.zeros((n, 3), dtype=float)
        chi[idx] = chi_sub
        return pref * (v.T @ ((w * fw)[:, None] * chi))

    result = {
        "schema": "EPICSTAR_K_RESOLVED_BTE_V1",
        "nstate": int(n), "nactive": int(na),
        "temperature_K": temp, "volume_A3": vol_A3,
        "carrier_density_m3": carrier,
        "methods": {},
    }

    if "rta" in methods:
        chi_rta = np.zeros_like(bsub)
        good = diag_sub > 0.0
        chi_rta[good] = bsub[good] / diag_sub[good, None]
        sig = sigma_from_chi(chi_rta)
        result["methods"]["rta"] = {
            "conductivity_S_m": sig.tolist(),
            "mobility_m2_V_s": (sig / (E_CHARGE * carrier)).tolist() if carrier > 0 else None,
        }

    if "mrta" in methods:
        md = _mrta_diagonal(Wsub, vsub)
        chi_mrta = np.zeros_like(bsub)
        good = md > 0.0
        chi_mrta[good] = bsub[good] / md[good, None]
        sig = sigma_from_chi(chi_mrta)
        result["methods"]["mrta"] = {
            "conductivity_S_m": sig.tolist(),
            "mobility_m2_V_s": (sig / (E_CHARGE * carrier)).tolist() if carrier > 0 else None,
            "momentum_rate_max_s-1": float(np.max(md)) if na else 0.0,
        }

    if "iterative" in methods:
        chi_it, info = _solve_iterative(L, bsub)
        sig = sigma_from_chi(chi_it)
        result["methods"]["iterative"] = {
            "conductivity_S_m": sig.tolist(),
            "mobility_m2_V_s": (sig / (E_CHARGE * carrier)).tolist() if carrier > 0 else None,
            "solver": info,
        }

    # A physical conductivity tensor is symmetric; report the diagnostic max
    # antisymmetric fraction for every method so input/kernel errors are visible.
    for m in result["methods"].values():
        s = np.asarray(m["conductivity_S_m"], dtype=float)
        den = float(np.max(np.abs(s))) if s.size else 0.0
        m["symmetry_residual"] = float(np.max(np.abs(s - s.T)) / den) if den > 0 else 0.0
    return result


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="input NPZ (see module docstring)")
    ap.add_argument("--methods", default="rta,mrta,iterative",
                    help="comma-separated subset of rta,mrta,iterative")
    ap.add_argument("--output", default="-", help="JSON output path (default stdout)")
    args = ap.parse_args()
    methods = tuple(x.strip().lower() for x in args.methods.split(",") if x.strip())
    bad = sorted(set(methods) - {"rta", "mrta", "iterative"})
    if bad:
        raise SystemExit(f"unknown methods: {bad}")
    res = solve(args.input, methods=methods)
    text = json.dumps(res, indent=2, sort_keys=True) + "\n"
    if args.output == "-":
        print(text, end="")
    else:
        Path(args.output).write_text(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
