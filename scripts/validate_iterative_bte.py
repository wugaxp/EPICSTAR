#!/usr/bin/env python3
"""Self-checks for scripts/iterative_bte.py.

The validation covers (i) an exact two-state model where iterative BTE and
MRTA agree and RTA differs by the backscattering factor, (ii) an isotropic
sphere model where MRTA/iterative match their angular expectation, (iii) an
independent dense solve of a random symmetric kernel, and (iv) rejection of a
non-symmetric kernel.  It uses synthetic k-resolved data only; the native
EPIC STAR energy-averaged workflow does not contain the angular kernel.
"""
from __future__ import annotations

import importlib.util
import math
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("iterative_bte", HERE / "iterative_bte.py")
ibte = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(ibte)


def _save(path, e, v, w, f, temp, vol, W):
    n = e.size
    coo = W.tocoo()
    np.savez(path, energies_eV=e, velocities_m_s=v, weights=w,
             occupations=f, temperature_K=temp, volume_A3=vol,
             W_i=coo.row.astype(np.int64), W_j=coo.col.astype(np.int64),
             W_v=coo.data.astype(float))


def _dense_reference(W, v, f, w, vol_A3, temp):
    n = v.shape[0]
    Wd = W.toarray()
    diag = Wd.sum(axis=1)
    L = np.diag(diag) - Wd
    u = np.ones(n) / math.sqrt(n)
    alpha = float(np.mean(diag))
    A = L + alpha * np.outer(u, u)
    b = v * (f * (1.0 - f))[:, None]
    b = b - np.outer(u, u @ b)
    chi = np.linalg.solve(A, b)
    chi -= chi.mean(axis=0, keepdims=True)
    pref = ibte.E_CHARGE ** 2 / (ibte.K_B * temp) / (vol_A3 * 1e-30)
    sig = pref * (v.T @ ((w * f * (1.0 - f))[:, None] * chi))
    return sig


def main() -> None:
    # (i) two-state exact backscattering model: iterative == MRTA
    with tempfile.TemporaryDirectory(prefix="epic_bte_") as td:
        td = Path(td)
        e = np.array([0.0, 0.0])
        v = np.array([[1.0e5, 0.0, 0.0], [-1.0e5, 0.0, 0.0]])
        f = np.array([1.0e-3, 1.0e-3])
        w = np.array([0.5, 0.5])
        W = np.array([[0.0, 1.0e12], [1.0e12, 0.0]])
        from scipy import sparse
        _save(td / "two.npz", e, np.array(v), w, f, 300.0, 40.0, sparse.csr_matrix(W))
        res = ibte.solve(td / "two.npz")
        rta = res["methods"]["rta"]["conductivity_S_m"][0][0]
        mrta = res["methods"]["mrta"]["conductivity_S_m"][0][0]
        it = res["methods"]["iterative"]["conductivity_S_m"][0][0]
        # RTA uses rate w; iterative/MRTA use 2w for backscattering.
        assert abs(mrta / rta - 0.5) < 1e-9, (rta, mrta)
        assert abs(it / mrta - 1.0) < 1e-8, (it, mrta)
        # Analytic conductivity ratio: 1/(2w) vs 1/w.
        assert rta > 0.0 and it > 0.0
        print("two-state: RTA/MRTA/iter = %.6e %.6e %.6e" % (rta, mrta, it))

    # (ii) isotropic sphere, MRTA and iterative approach the same angular rate
    with tempfile.TemporaryDirectory(prefix="epic_bte_sphere_") as td:
        td = Path(td)
        n = 512
        # Fibonacci sphere directions
        idx = np.arange(n) + 0.5
        phi = np.pi * (1.0 + 5.0 ** 0.5) * idx
        z = 1.0 - 2.0 * idx / n
        r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
        dirs = np.column_stack([r * np.cos(phi), r * np.sin(phi), z])
        v = 1.0e5 * dirs
        e = np.full(n, 0.05)
        f = np.full(n, 1.0e-3)
        w = np.full(n, 1.0 / n)
        cos = dirs @ dirs.T
        np.fill_diagonal(cos, 0.0)
        base = 1.0e12 * f[0] * (1.0 - f[0])
        for a in (0.0, 0.5):
            W = base * (1.0 + a * cos)
            np.fill_diagonal(W, 0.0)
            from scipy import sparse
            _save(td / f"sphere_{a:.1f}.npz", e, v, w, f, 300.0, 40.0,
                  sparse.csr_matrix(W))
            res = ibte.solve(td / f"sphere_{a:.1f}.npz")
            sr = res["methods"]["rta"]["conductivity_S_m"][0][0]
            sm = res["methods"]["mrta"]["conductivity_S_m"][0][0]
            si = res["methods"]["iterative"]["conductivity_S_m"][0][0]
            if a == 0.0:
                assert abs(si / sm - 1.0) < 2e-2, (sm, si)
            else:
                # continuum angular expectation: MRTA/RTA = 1/(1-a/3)
                expected = 1.0 / (1.0 - a / 3.0)
                assert abs(si / sr - expected) < 0.08, (sr, sm, si, expected)
                assert abs(sm / si - 1.0) < 0.08, (sm, si)
            print(f"sphere a={a}: RTA/MRTA/iter ratio = {si/sr:.5f}")

    # (iii) independent dense solve of a random symmetric kernel
    rng = np.random.default_rng(1234)
    n = 20
    with tempfile.TemporaryDirectory(prefix="epic_bte_random_") as td:
        td = Path(td)
        v = rng.normal(0.0, 1.0e5, size=(n, 3))
        f = np.full(n, 0.2)
        e = rng.normal(0.1, 0.02, size=n)
        w = np.full(n, 1.0 / n)
        A = rng.random((n, n))
        Wmat = 0.5 * (A + A.T)
        np.fill_diagonal(Wmat, 0.0)
        from scipy import sparse
        _save(td / "random.npz", e, v, w, f, 300.0, 40.0, sparse.csr_matrix(Wmat))
        res = ibte.solve(td / "random.npz", methods=("iterative",))
        sig_ref = _dense_reference(sparse.csr_matrix(Wmat), v, f, w, 40.0, 300.0)
        sig_it = np.asarray(res["methods"]["iterative"]["conductivity_S_m"])
        rel = np.max(np.abs(sig_it - sig_ref)) / max(np.max(np.abs(sig_ref)), 1e-30)
        assert rel < 1e-8, (rel, sig_it, sig_ref)
        print(f"random dense reference: max rel. diff = {rel:.3e}")

    # (iv) non-symmetric kernel must be rejected
    with tempfile.TemporaryDirectory(prefix="epic_bte_bad_") as td:
        td = Path(td)
        from scipy import sparse
        v = np.array([[1.0e5, 0.0, 0.0], [0.0, 1.0e5, 0.0]])
        Wbad = np.array([[0.0, 1.0], [0.0, 0.0]])
        _save(td / "bad.npz", np.zeros(2), v, np.array([0.5, 0.5]),
              np.array([0.1, 0.1]), 300.0, 40.0, sparse.csr_matrix(Wbad))
        try:
            ibte.solve(td / "bad.npz")
        except ValueError as exc:
            assert "not symmetric" in str(exc)
        else:
            raise AssertionError("non-symmetric W was not rejected")
    print("validation_iterative_bte: all checks passed")


if __name__ == "__main__":
    main()
