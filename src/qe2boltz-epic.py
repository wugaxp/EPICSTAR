#!/usr/bin/env python3
"""Convert a Quantum ESPRESSO ``pw.x`` output to BoltzTraP/EPIC STAR inputs.

The converter is the bridge between a dense QE NSCF run and EPIC STAR:

* it parses QE 6.x/7.x/8.x scalar-relativistic, LSDA, noncollinear and
  spin-orbit outputs;
* it writes ``BoltzTraP.def``, ``<prefix>.intrans``, ``<prefix>.energy``
  (or ``<prefix>.energyso`` for spinor/LSDA data), and ``<prefix>.struct``
  inside the BoltzTraP working directory;
* with ``--epa-eig`` it also writes ``<prefix>.epa.eig``, a simple text file
  consumed by the optional 7th input line of ``epic.x``.  This file is used
  for mixed-functional workflows (for example PBE DFPT electron-phonon
  matrix elements combined with r2SCAN NSCF eigenvalues).

Required QE output: a ``pw.x`` NSCF run (``calculation='nscf'``) with
``verbosity='high'`` so that the band eigenvalues, crystal-coordinate k
points, symmetry operations, and Fermi/HOMO-LUMO record are printed.
``calculation='bands'`` outputs can contain ``band energies (ev)`` blocks but
normally omit the Fermi/HOMO-LUMO record; the converter rejects them instead
of inventing a Fermi level.  Energies printed by QE in eV are converted to Ry
for BoltzTraP; ``--epa-eig`` writes energies back in eV because ``epic.x``
divides them by ``rytoev`` internally.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np

rydberg = 13.605691930242389083319508233427
NUM_RE = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+)?|[-+]?\d+(?:[EeDd][-+]?\d+)?")
# QE prints eigenvalues with FORMAT('  ',8F9.4): values <= -100 eV (or
# >= 1000 eV) fill the 9-character field and touch their neighbour
# ("-105.1234-100.5000"), so split on the numbers themselves, not blanks.
BAND_NUM_RE = re.compile(r"[-+]?\d+\.\d+")
BAND_LINE_RE = re.compile(r"(?:[-+]?\d+\.\d+\s*)+")


def _parse_symmetry_ops(lines, nsym):
    """Return ``(rot, t_rev)`` for the first ``nsym`` QE symmetry operations.

    ``rot`` holds the crystallographic matrices in BoltzTraP order.
    ``t_rev`` holds QE's per-operation time-reversal flag (1 when the spatial
    operation is combined with time reversal in a magnetic noncollinear or
    collinear-magnetic run).  QE prints a ``Time Reversal <0|1>`` line just
    before the matrix of each such operation; without those lines all flags
    are 0.

    QE prints each operation as three rows beginning with ``cryst. s(i) =``.
    In QE 8 a row may continue with a fractional-translation column
    ``f = ( 0.2500000 )``; that column must not be parsed as part of the
    integer rotation matrix.  We therefore match the first parenthesized
    group containing exactly three signed integers on each row and transpose
    the row-major QE matrix because BoltzTraP stores the columns contiguously.
    """
    idxsym = []
    t_rev = []
    pending = 0
    for i, line in enumerate(lines):
        if line.lstrip().startswith("Time Reversal"):
            pending = int(line.split()[-1])
        elif re.search(r"cryst\.\s*s\s*\(\s*\d+\s*\)\s*=", line):
            idxsym.append(i)
            t_rev.append(pending)
            pending = 0
    if len(idxsym) < nsym:
        raise ValueError(
            f"Found {len(idxsym)} crystallographic symmetry entries, expected {nsym}; "
            "use verbosity='high' and check the QE output"
        )

    int_triplet = re.compile(r"\(\s*([-+]?\d+)\s+([-+]?\d+)\s+([-+]?\d+)\s*\)")
    rot = []
    for ir in range(nsym):
        rows = []
        for k in range(3):
            line = lines[idxsym[ir] + k]
            m = int_triplet.search(line)
            if not m:
                raise ValueError(
                    f"Could not parse crystallographic symmetry row {ir + 1}.{k + 1}: {line!r}"
                )
            row = [int(m.group(1)), int(m.group(2)), int(m.group(3))]
            rows.append(row)
        # Validate that this is a reciprocal-lattice automorphism (integer
        # determinant +-1) without assuming entries are limited to +-1 in
        # non-orthogonal crystal bases.
        det = (
            rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
            - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
            + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0])
        )
        if abs(det) != 1:
            raise ValueError(
                f"Crystallographic symmetry {ir + 1} is not unimodular (det={det}): {rows}"
            )
        # BoltzTraP expects the transpose of the QE row-major rotation.
        rot.append([
            rows[0][0], rows[1][0], rows[2][0],
            rows[0][1], rows[1][1], rows[2][1],
            rows[0][2], rows[1][2], rows[2][2],
        ])
    return rot, t_rev[:nsym]


def parse_qe_output(fname_pw: Path):
    """Parse the fields needed from a QE ``pw.x`` output.

    Returns a dictionary with:
    ``alat``, ``avec`` (Bohr), ``nsym``, ``rot`` (BoltzTraP-ordered 3x3
    symmetry rotations), ``efermi`` (Ry), ``nelec``, ``nkpt``, ``nbnd``,
    ``kpoint`` (crystal coordinates), ``energy`` (Ry, one list per k block),
    ``spin`` (collinear LSDA), ``soc`` and ``noncolin`` flags, ``t_rev``
    (per-operation time-reversal flags) and ``magnetic`` (QE printed
    time-reversal flags, i.e. global k -> -k symmetry is not available).
    """
    lines = fname_pw.read_text(errors="replace").splitlines()
    alat = None
    avec = []
    nsym = 1
    efermi_scf = None
    nelec = None
    nkpt = None
    nbnd = None
    spin = False
    soc = False
    noncolin = False
    kpoint = []
    band_blocks = []

    i = 0
    while i < len(lines):
        line = lines[i]
        if "lattice parameter (alat)" in line:
            vals = NUM_RE.findall(line)
            if vals:
                alat = float(vals[0].replace("D", "E").replace("d", "e"))
        elif re.search(r"\ba\(\s*[123]\s*\)\s*=", line):
            m = re.search(r"=\s*\((.*?)\)", line)
            if m:
                vals = [float(x.replace("D", "E").replace("d", "e"))
                        for x in m.group(1).split()]
                if len(vals) == 3:
                    avec.append([vals[0] * alat, vals[1] * alat, vals[2] * alat])
        elif "Sym.Ops." in line or "Sym. Ops." in line:
            vals = re.findall(r"\d+", line)
            if vals:
                nsym = int(vals[0])
        elif "the Fermi energy is" in line:
            vals = NUM_RE.findall(line)
            if vals:
                efermi_scf = float(vals[-1].replace("D", "E").replace("d", "e")) / rydberg
        elif "the spin up/dw Fermi energies are" in line:
            vals = NUM_RE.findall(line)
            if len(vals) >= 2:
                efermi_scf = (
                    float(vals[-2].replace("D", "E").replace("d", "e"))
                    + float(vals[-1].replace("D", "E").replace("d", "e"))
                ) / (2.0 * rydberg)
        elif "highest occupied, lowest unoccupied level" in line:
            vals = NUM_RE.findall(line)
            if len(vals) >= 2:
                efermi_scf = (
                    float(vals[-2].replace("D", "E").replace("d", "e"))
                    + float(vals[-1].replace("D", "E").replace("d", "e"))
                ) / (2.0 * rydberg)
        elif "highest occupied level" in line:
            vals = NUM_RE.findall(line)
            if vals:
                efermi_scf = float(vals[-1].replace("D", "E").replace("d", "e")) / rydberg
        elif "number of electrons" in line:
            # LSDA QE 8 can print:
            #   number of electrons = 8.00 (up: 4.00, down: 4.00)
            # The final number is the down-spin count, not the total.  Take
            # the first value after '=' (total) and only fall back to the
            # last token for older/simple formats.
            m = re.search(
                r"number of electrons\s*=\s*([-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?)",
                line,
            )
            if m:
                nelec = float(m.group(1).replace("D", "E").replace("d", "e"))
            else:
                vals = NUM_RE.findall(line)
                if vals:
                    nelec = float(vals[-1].replace("D", "E").replace("d", "e"))
        elif "number of k points=" in line:
            vals = re.findall(r"number of k points\s*=\s*(\d+)", line)
            if vals:
                nkpt = int(vals[0])
        elif "number of Kohn-Sham states=" in line:
            vals = re.findall(r"number of Kohn-Sham states\s*=\s*(\d+)", line)
            if vals:
                nbnd = int(vals[0])
        elif "cryst. coord." in line and "positions" not in line:
            # QE prints k points in crystal coordinates for NSCF runs.  Read
            # all consecutive k(...) lines and leave i on the last one.
            j = i + 1
            while j < len(lines):
                # QE prints the index as i5: beyond 99999 it becomes '*****'.
                m = re.search(r"k\(\s*[\d*]+\s*\)\s*=\s*\((.*?)\)", lines[j])
                if not m:
                    if kpoint:
                        break
                    j += 1
                    continue
                vals = [float(x.replace("D", "E").replace("d", "e"))
                        for x in NUM_RE.findall(m.group(1))]
                if len(vals) >= 3:
                    kpoint.append(vals[:3])
                j += 1
            i = j - 1
        elif ("bands (ev)" in line or "band energies (ev)" in line) and "k =" in line:
            # QE prints 'bands (ev):' after an scf/nscf run and
            # 'band energies (ev):' for some bands calculations.  Both have
            # the same body: one or more continuation lines of eigenvalues.
            if nbnd is None:
                raise ValueError("number of Kohn-Sham states not found before band block")
            vals = []
            j = i + 1
            while j < len(lines) and len(vals) < nbnd:
                s = lines[j].strip()
                if not s:
                    j += 1
                    continue
                if ("occupation numbers" in s.lower()
                        or ("k =" in s and ("bands (ev)" in s or "band energies (ev)" in s))):
                    break
                if "*" in s:
                    raise ValueError(
                        f"overflowed eigenvalue field at output line {j + 1}: {s!r}"
                    )
                if not BAND_LINE_RE.fullmatch(s):
                    j += 1
                    continue
                vals.extend(float(x) for x in BAND_NUM_RE.findall(s))
                j += 1
            if len(vals) < nbnd:
                raise ValueError(
                    f"expected {nbnd} bands at output line {i + 1}, got {len(vals)}"
                )
            band_blocks.append(vals[:nbnd])
            i = j - 1
        elif "------ SPIN" in line:
            spin = True
        elif re.search(r"with\s+spin[\s-]*orbit", line, re.I):
            soc = True
            noncolin = True
        elif re.search(r"Noncollinear\s+calculation", line, re.I):
            noncolin = True
        i += 1

    if alat is None or len(avec) != 3:
        raise ValueError("Could not parse lattice parameter / lattice vectors from QE output")
    if nelec is None or nkpt is None or nbnd is None:
        raise ValueError("Could not parse number of electrons / k points / Kohn-Sham states")
    if len(kpoint) != nkpt:
        raise ValueError(
            f"Parsed {len(kpoint)} k points, expected {nkpt}; use verbosity='high'"
        )
    expected_blocks = nkpt * 2 if (spin and not soc) else nkpt
    if len(band_blocks) < expected_blocks:
        raise ValueError(
            f"Parsed {len(band_blocks)} band blocks, expected {expected_blocks}; "
            "use verbosity='high' and check the QE output"
        )
    if efermi_scf is None:
        raise ValueError(
            "Could not parse HOMO/LUMO or Fermi level from QE output; "
            "use a calculation='nscf' output with verbosity='high'"
        )

    rot, t_rev = _parse_symmetry_ops(lines, nsym)
    magnetic = any(l.lstrip().startswith("Time Reversal") for l in lines)
    return {
        "alat": alat,
        "avec": avec,
        "nsym": nsym,
        "rot": rot,
        "t_rev": t_rev,
        "magnetic": magnetic,
        "efermi": efermi_scf,
        "nelec": nelec,
        "nkpt": nkpt,
        "nbnd": nbnd,
        "kpoint": kpoint,
        "energy": [[e / rydberg for e in block] for block in band_blocks],
        "spin": spin,
        "soc": soc,
        "noncolin": noncolin,
    }


def validate_spinor_data(data):
    """Check spinor/SOC consistency of parsed QE data.

    In a noncollinear/SOC calculation every QE Kohn-Sham state is a
    two-component spinor and carries one electron (not two).  Non-magnetic
    time-reversal symmetry makes the eigenvalues at each k point doubly
    degenerate (Kramers pairs); a large pair splitting usually means either
    a magnetic run or a malformed/incorrectly parsed output was passed as
    spin-orbit data.  Return a JSON-serialisable diagnostic dictionary.
    """
    spinor = bool(data.get("soc") or data.get("noncolin"))
    diag = {
        "spinor": spinor,
        "soc": bool(data.get("soc")),
        "noncolin": bool(data.get("noncolin")),
        "magnetic": bool(data.get("magnetic")),
        "nbnd": int(data.get("nbnd", 0)),
        "nelec": float(data.get("nelec", 0.0)),
    }
    if not spinor:
        return diag
    nbnd = int(data["nbnd"])
    nelec = float(data["nelec"])
    diag["kramers_checked"] = not bool(data.get("magnetic"))
    diag["kramers_max_split_eV"] = None
    diag["kramers_ok"] = None
    if nelec < -1.0e-6 or nelec > nbnd + 1.0e-6:
        raise ValueError(
            f"spinor/SOC data has nelec={nelec:g} outside [0, nbnd={nbnd}]; "
            "for spinor data each band carries one electron"
        )
    if nbnd % 2:
        diag["kramers_ok"] = False
        print(
            f"WARNING: spinor/SOC data has odd nbnd={nbnd}; a complete "
            "non-magnetic calculation has Kramers pairs (even nbnd)",
            file=sys.stderr,
        )
        return diag
    if not diag["kramers_checked"]:
        return diag
    max_split = 0.0
    for block in data["energy"]:
        es = sorted(float(x) for x in block)
        for i in range(0, len(es) - 1, 2):
            max_split = max(max_split, abs(es[i + 1] - es[i]))
    max_split *= rydberg
    diag["kramers_max_split_eV"] = max_split
    diag["kramers_ok"] = max_split <= 5.0e-3
    if not diag["kramers_ok"]:
        print(
            f"WARNING: non-magnetic spinor/SOC eigenvalues have Kramers "
            f"pair splitting {max_split:.6g} eV (> 5 meV); check that the "
            "run is non-magnetic and that the pseudopotential is fully "
            "relativistic",
            file=sys.stderr,
        )
    return diag


def write_epa_eig(path: Path, data, nbnd_exclude: int = 0, include_time_reversal: bool = True):
    """Write the optional external eigenvalue file for ``epic.x``.

    The file format is::

        nk nbnd
        kx ky kz e1 e2 ... enbnd

    with k in crystal coordinates and energies in eV.  All ``nbnd`` bands are
    written even when ``nbnd_exclude > 0``: ``epic.x`` indexes bands exactly as
    in ``prefix.epa.k``, so removing low bands here would shift valence or
    conduction band indices (and make ``nbnd_ext < nbnd``).  ``nbnd_exclude``
    only affects the BoltzTraP input generated by :func:`write_boltz_inputs`.

    QE reduces the NSCF k-point list by crystal symmetry/time reversal when
    symmetry is enabled, whereas ``prefix.epa.k`` contains k and k+q points
    in the shifted ph.x grid.  We therefore expand each NSCF eigenvalue over
    the full point-group star (and, by default, its time-reversed images)
    using the crystal rotations parsed from the same QE output before writing
    the file.  This keeps the external-eigenvalue workflow valid with
    symmetry enabled.  For a ``nosym`` full grid the star is the identity and
    nothing is duplicated.

    Magnetic runs: QE then prints a time-reversal flag per operation and has
    no global k -> -k symmetry.  An operation with ``t_rev=1`` maps
    k -> -S k (as in QE's ``kpoint_grid``), one with ``t_rev=0`` maps
    k -> S k, and the global -k images are not added.  This is detected
    automatically; ``include_time_reversal=False`` (``--no-time-reversal``)
    only suppresses the global -k images in a non-magnetic run.
    """
    if data["spin"] and not data["soc"]:
        raise ValueError(
            "--epa-eig is not implemented for collinear LSDA (two spin channels)"
        )
    nbnd = data["nbnd"]
    # data['rot'] stores the transposed QE crystal rotations for BoltzTraP.
    # Transpose back to obtain the raw QE row-major S; in crystal coordinates
    # the reciprocal-space mapping observed from QE is k' = S @ k.
    sym_ops = [np.asarray(r, dtype=int).reshape(3, 3).T for r in data["rot"]]
    t_rev = data.get("t_rev") or [0] * len(sym_ops)
    use_global_tr = include_time_reversal and not data.get("magnetic", False)
    seen = set()
    records = []
    for ik in range(data["nkpt"]):
        k0 = np.asarray(data["kpoint"][ik], dtype=float)
        e = [data["energy"][ik][ib] * rydberg for ib in range(nbnd)]
        for sym, tr in zip(sym_ops, t_rev):
            # Non-magnetic QE k-grid reduction uses time reversal (k -> -k)
            # in addition to the spatial rotations; this matters for
            # non-centrosymmetric cells (GaAs), not for centrosymmetric SiGe.
            # A magnetic t_rev=1 operation maps k -> -S k.
            s0 = -1.0 if tr else 1.0
            for sign in ((s0, -s0) if use_global_tr else (s0,)):
                k = sign * (sym @ k0)
                k = k - np.floor(k + 0.5)  # wrap to [-1/2, 1/2)
                # The rounding key only removes exact symmetry duplicates;
                # points on opposite rounding bins are still written and
                # harmless.
                key = tuple(np.round(k * 1.0e6).astype(int))
                if key in seen:
                    continue
                seen.add(key)
                records.append((k, e))
    with path.open("w") as f:
        f.write(f"{len(records)} {nbnd}\n")
        for k, e in records:
            f.write(
                " ".join(f"{x:.12f}" for x in k)
                + " "
                + " ".join(f"{x:.12f}" for x in e)
                + "\n"
            )
    print(
        f"Wrote external EPIC STAR eigenvalues: {path} "
        f"({len(records)} symmetry-expanded k points x {nbnd} bands, eV)"
    )



def _symmetry_records(data, include_time_reversal=True):
    """Expand an irreducible QE k list into the full uniform star grid.

    The expansion is identical to :func:`write_epa_eig` (spatial rotations,
    QE per-operation time-reversal flags and, for non-magnetic runs, global
    k -> -k).  Return ``(krystal_k, energy_ry)`` pairs with duplicates removed.
    """
    if data["spin"] and not data["soc"]:
        raise ValueError(
            "--onsager is not implemented for collinear LSDA (two spin channels)"
        )
    nbnd = data["nbnd"]
    sym_ops = [np.asarray(r, dtype=int).reshape(3, 3).T for r in data["rot"]]
    t_rev = data.get("t_rev") or [0] * len(sym_ops)
    use_global_tr = include_time_reversal and not data.get("magnetic", False)
    seen = set()
    records = []
    for ik in range(data["nkpt"]):
        k0 = np.asarray(data["kpoint"][ik], dtype=float)
        e = np.asarray(data["energy"][ik][:nbnd], dtype=float)
        for sym, tr in zip(sym_ops, t_rev):
            s0 = -1.0 if tr else 1.0
            for sign in ((s0, -s0) if use_global_tr else (s0,)):
                k = sign * (sym @ k0)
                k = k - np.floor(k + 0.5)
                key = tuple(np.round(k * 1.0e6).astype(int))
                if key in seen:
                    continue
                seen.add(key)
                records.append((k, e))
    return records


def _uniform_grid(records, tol=2.0e-4):
    """Map symmetry-expanded k points onto a uniform reciprocal grid.

    Returns ``(energies[n1,n2,n3,nb], axes_steps)`` in the QE crystal
    coordinate ordering.  A non-uniform (bands-path) input is rejected.
    """
    kpts = np.asarray([r[0] for r in records], dtype=float)
    ener = np.asarray([r[1] for r in records], dtype=float)
    coords = []
    for axis in range(3):
        vals = np.sort(np.unique(np.round(kpts[:, axis], 5)))
        if len(vals) == 0:
            raise ValueError("empty k grid")
        if len(vals) > 1:
            steps = np.diff(vals)
            h = 1.0 / len(vals)
            if np.max(np.abs(steps - h)) > tol:
                raise ValueError(
                    "direct Onsager mode requires a uniform full k mesh "
                    f"(axis {axis}: spacing {steps[:4]} vs {h:.6f})"
                )
        coords.append(vals)
    shape = tuple(len(c) for c in coords)
    if int(np.prod(shape)) != len(kpts):
        raise ValueError(
            "symmetry-expanded k list is not a complete uniform mesh "
            f"({len(kpts)} points vs {shape})"
        )
    idx = np.zeros((len(kpts), 3), dtype=int)
    for axis in range(3):
        vals = coords[axis]
        # nearest unique coordinate; coordinates are sorted after expansion
        for ik, x in enumerate(kpts[:, axis]):
            j = int(np.argmin(np.abs(vals - x)))
            if abs(vals[j] - x) > tol:
                raise ValueError(f"k point {x} does not lie on the inferred mesh")
            idx[ik, axis] = j
    out = np.full(shape + (ener.shape[1],), np.nan)
    for ix, e in zip(idx, ener):
        out[tuple(ix)] = e
    if not np.isfinite(out).all():
        raise ValueError("uniform k mesh has unfilled grid points")
    return out, shape


def _direct_spectral_files(outdir: Path, prefix: str, nscf: Path,
                           g2_file: Path, nbnd_exclude: int,
                           include_time_reversal: bool = True, refine: int = 4,
                           allow_spinor: bool = False):
    """Write direct Onsager DOS, velocity-squared DOS and effective mass.

    This is the fallback/validation route that does not call BoltzTraP.  It
    expands the QE NSCF eigenvalues to the full uniform k grid, differentiates
    the band energies with central finite differences in crystal coordinates,
    and bins the resulting velocity tensor on the energy grid implied by
    ``prefix.epic.g2``.  Velocities use the Rydberg atomic velocity convention
    of the BoltzTraP ``sigxx`` path; the generated files therefore have the
    same file format and normalization as ``prefix.transdos``/``prefix.sigxx``.
    """
    data = parse_qe_output(nscf)
    if (data["soc"] or data["noncolin"]) and not allow_spinor:
        raise ValueError(
            "direct Onsager spectra are not validated for spinor/SOC data; "
            "use the default BoltzTraP/TETRA route, or pass "
            "--onsager-allow-spinor to accept the experimental direct path"
        )
    records = _symmetry_records(data, include_time_reversal=include_time_reversal)
    e_grid, shape = _uniform_grid(records)
    n1, n2, n3, nbnd = e_grid.shape
    if nbnd_exclude < 0 or nbnd_exclude >= nbnd:
        raise ValueError("nbnd_exclude out of range for --onsager")
    e_grid = e_grid[..., nbnd_exclude:]
    nbnd_eff = nbnd - nbnd_exclude

    # Reciprocal lattice B: k_cart = k_crystal @ B (Bohr^-1).  QE prints
    # avec in Bohr and crystal coordinates; the row transform is verified
    # by the free-electron check documented in docs/WORKFLOW.md.
    a_lat = np.asarray(data["avec"], dtype=float)
    b_lat = 2.0 * np.pi * np.linalg.inv(a_lat).T
    inv_b_t = np.linalg.inv(b_lat).T
    inv_b = np.linalg.inv(b_lat)

    # Read the epic.g2 energy window used by tau.epic.x.
    with g2_file.open() as f:
        f.readline()
        ev, dev, nev, ndev = map(float, f.readline().split())
        ec, dec, nec, ndec = map(float, f.readline().split())
    de_ev = abs(dev)
    val_lo = min(ev, ev + dev * (int(nev) - 1))
    val_hi = max(ev, ev + dev * (int(nev) - 1))
    con_lo = min(ec, ec + dec * (int(nec) - 1))
    con_hi = max(ec, ec + dec * (int(nec) - 1))
    low = min(val_lo, con_lo)
    high = max(val_hi, con_hi)
    ngrid = int(round((high - low) / de_ev)) + 1
    en_ev = low + np.arange(ngrid) * de_ev
    de_ry = de_ev / rydberg
    en_ry = en_ev / rydberg

    # Direct Onsager spectral integration with periodic Fourier refinement of
    # the uniform NSCF mesh.  The raw mesh has discrete level spacing close to
    # the thermal window; zero-padding the reciprocal-space Fourier coefficients
    # gives a smooth periodic band surface without Wannier projection or a
    # BoltzTraP call.  Velocities and the mass tensor are then evaluated on the
    # refined mesh with central differences.
    refine = max(1, int(refine))
    mshape = (n1 * refine, n2 * refine, n3 * refine)
    hstep = [1.0 / m for m in mshape]
    dos = np.zeros(ngrid)
    sig = np.zeros((3, 3, ngrid))
    me_num = np.zeros(ngrid)
    me_wgt = np.zeros(ngrid)
    nk = float(len(records))
    refine_vol = float(refine ** 3)

    for ib in range(nbnd_eff):
        e_in = e_grid[:, :, :, ib]  # Ry
        if refine == 1:
            e_ref = e_in
        else:
            fcoef = np.fft.fftn(e_in)
            fpad = np.zeros(mshape, dtype=complex)
            fshift = np.fft.fftshift(fcoef)
            cs = tuple(m // 2 for m in mshape)
            ss = tuple(n // 2 for n in e_in.shape)
            fpad[cs[0] - ss[0]:cs[0] - ss[0] + e_in.shape[0],
                 cs[1] - ss[1]:cs[1] - ss[1] + e_in.shape[1],
                 cs[2] - ss[2]:cs[2] - ss[2] + e_in.shape[2]] = fshift
            e_ref = np.real(np.fft.ifftn(np.fft.ifftshift(fpad))) * refine_vol
        # First derivatives on the refined mesh (Ry per crystal coordinate)
        vc = []
        for ax in range(3):
            vc.append(
                (np.roll(e_ref, -1, axis=ax) - np.roll(e_ref, 1, axis=ax))
                / (2.0 * hstep[ax])
            )
        vc = np.stack(vc, axis=-1)
        v_ref = vc @ inv_b_t
        # Second derivatives for m_eff (only polar/impurity branches use it)
        hs = np.zeros(mshape + (3, 3))
        for ax in range(3):
            hs[..., ax, ax] = (
                np.roll(e_ref, -1, axis=ax) - 2.0 * e_ref
                + np.roll(e_ref, 1, axis=ax)
            ) / (hstep[ax] ** 2)
        for a in range(3):
            for b in range(a + 1, 3):
                hab = (
                    np.roll(np.roll(e_ref, -1, axis=a), -1, axis=b)
                    - np.roll(np.roll(e_ref, -1, axis=a), 1, axis=b)
                    - np.roll(np.roll(e_ref, 1, axis=a), -1, axis=b)
                    + np.roll(np.roll(e_ref, 1, axis=a), 1, axis=b)
                ) / (4.0 * hstep[a] * hstep[b])
                hs[..., a, b] = hab
                hs[..., b, a] = hab
        hc = np.einsum("ai,...ab,bj->...ij", inv_b, 0.5 * hs, inv_b.T)
        det_h = np.linalg.det(hc)
        mass = np.zeros_like(e_ref)
        mok_grid = np.abs(det_h) > 1.0e-12
        mass[mok_grid] = 1.0 / np.cbrt(np.abs(det_h[mok_grid]))
        ev_b = e_ref.ravel() * rydberg
        vv_b = v_ref.reshape(-1, 3)
        mm_b = mass.ravel()
        xx = (ev_b - low) / de_ev
        k0 = np.floor(xx).astype(int)
        w = xx - k0
        mask = (k0 >= 0) & (k0 + 1 < ngrid)
        if not np.any(mask):
            continue
        k0 = k0[mask]
        w = w[mask]
        vv_b = vv_b[mask]
        mm_b = mm_b[mask]
        base_w = 1.0 / (nk * refine_vol * de_ry)
        wt = base_w * (1.0 - w)
        ww2 = base_w * w
        dos += np.bincount(k0, weights=wt, minlength=ngrid)
        dos += np.bincount(k0 + 1, weights=ww2, minlength=ngrid)
        for a in range(3):
            for b in range(3):
                val = vv_b[:, a] * vv_b[:, b]
                sig[a, b] += np.bincount(k0, weights=val * wt, minlength=ngrid)
                sig[a, b] += np.bincount(k0 + 1, weights=val * ww2, minlength=ngrid)
        mok = mm_b > 0.0
        if np.any(mok):
            kk = k0[mok]
            w1 = wt[mok]
            w2 = ww2[mok]
            me_num += np.bincount(kk, weights=mm_b[mok] * w1, minlength=ngrid)
            me_num += np.bincount(kk + 1, weights=mm_b[mok] * w2, minlength=ngrid)
            me_wgt += np.bincount(kk, weights=w1, minlength=ngrid)
            me_wgt += np.bincount(kk + 1, weights=w2, minlength=ngrid)
    with (outdir / (prefix + ".onsager.transdos")).open("w") as f:
        f.write("#DOS(states/Ry/spin) direct Onsager spectral integral\n")
        for i in range(ngrid):
            f.write(f"{en_ry[i]:22.12e} {dos[i]:22.12e} {0.0:22.12e}\n")
    with (outdir / (prefix + ".onsager.sigxx")).open("w") as f:
        for i in range(ngrid):
            vals = [sig[u, v, i] for v in range(3) for u in range(3)]
            f.write(f"{en_ry[i]:22.12e} " + " ".join(f"{x:22.12e}" for x in vals) + "\n")
    with (outdir / (prefix + ".onsager.m_eff")).open("w") as f:
        for i in range(ngrid):
            m = me_num[i] / me_wgt[i] if me_wgt[i] > 0 else 0.0
            f.write(f"{en_ev[i]:16.8f} {m:16.8e}\n")
    print(
        f"Wrote direct Onsager spectra to {outdir} "
        f"({len(records)} k points, {nbnd_eff} bands, {ngrid} energy points, "
        f"de={de_ev:.6g} eV)"
    )


def write_boltz_inputs(boltz_dir: Path, prefix: str, data, nbnd_exclude: int):
    """Write BoltzTraP input files from parsed QE data.

    ``nbnd_exclude`` removes the lowest bands from the BoltzTraP eigenvalue
    and transport input (for example deep semicore bands).  For spinor/SOC
    data each band holds one electron; for scalar/LSDA data each band holds
    two electrons.  The Fermi level is stored in Ry as expected by
    BoltzTraP; the energy file stores eigenvalues in Ry.
    """
    nkpt = data["nkpt"]
    nbnd = data["nbnd"]
    spin = bool(data["spin"] and not data["soc"] and not data["noncolin"])
    spinor = bool(data["soc"] or data["noncolin"])
    if spinor:
        nelec = data["nelec"] - nbnd_exclude
    else:
        nelec = data["nelec"] - 2 * nbnd_exclude
    fname_energy = prefix + (".energyso" if (spin or spinor) else ".energy")

    deltae = 0.0002
    ecut = 0.2
    lpfac = 5
    efcut = 0.15
    tmax = 300.0
    deltat = 300.0
    ecut2 = -1.0
    dosmethod = "TETRA"

    def_text = (
        f"5, '{prefix}.intrans',      'old',    'formatted',0\n"
        f"6,'{prefix}.outputtrans',      'unknown',    'formatted',0\n"
        f"20,'{prefix}.struct',         'old',    'formatted',0\n"
        f"10,'{fname_energy}',         'old',    'formatted',0\n"
        f"48,'{prefix}.engre',         'unknown',    'unformatted',0\n"
        f"49,'{prefix}.transdos',        'unknown',    'formatted',0\n"
        f"50,'{prefix}.sigxx',        'unknown',    'formatted',0\n"
        f"51,'{prefix}.sigxxx',        'unknown',    'formatted',0\n"
        f"152,'{prefix}.v2dos',        'unknown',    'formatted',0\n"
        f"153,'{prefix}.curv',        'unknown',    'formatted',0\n"
        f"154,'{prefix}.mm1',        'unknown',    'formatted',0\n"
    )
    (boltz_dir / "BoltzTraP.def").write_text(def_text)

    intrans = (
        "GENE                      # Format of DOS\n"
        "0 1 0 0.0                 # iskip (not presently used) idebug setgap shiftgap\n"
        f"{data['efermi']} {deltae} {ecut} {nelec}    # Fermi level (Ry), energygrid, energy span, number of electrons\n"
        "CALC                      # CALC (calculate expansion coeff), NOCALC read from file\n"
        f"{lpfac}                         # lpfac, number of lattice points per k-point\n"
        "BOLTZ                     # run mode (only BOLTZ is supported)\n"
        f"{efcut}                      # energy range of chemical potential\n"
        f"{tmax} {deltat}                # Tmax, temperature grid\n"
        f"{ecut2}                      # energy range of bands given individual DOS output sig_xxx and dos_xxx\n"
        f"{dosmethod}\n"
    )
    (boltz_dir / (prefix + ".intrans")).write_text(intrans)

    # Stream the eigenvalue file instead of growing a giant string in memory.
    energy = data["energy"]
    with (boltz_dir / fname_energy).open("w") as f_energy:
        f_energy.write(f"{prefix}\n{nkpt}\n")
        if spin:
            for ik in range(nkpt):
                k = data["kpoint"][ik]
                f_energy.write(
                    f"{k[0]} {k[1]} {k[2]} {nbnd * 2 - nbnd_exclude * 2}\n"
                )
                sorted_energy = np.sort(
                    np.array(energy[ik] + energy[ik + nkpt], dtype=float)
                )
                for ib in range(nbnd_exclude * 2, nbnd * 2):
                    f_energy.write(f"{sorted_energy[ib]}\n")
        else:
            for ik in range(nkpt):
                k = data["kpoint"][ik]
                f_energy.write(f"{k[0]} {k[1]} {k[2]} {nbnd - nbnd_exclude}\n")
                for ib in range(nbnd_exclude, nbnd):
                    f_energy.write(f"{energy[ik][ib]}\n")

    struct = prefix + "\n"
    for i in range(3):
        struct += f"{data['avec'][i][0]} {data['avec'][i][1]} {data['avec'][i][2]}\n"
    struct += f"{len(data['rot'])}\n"
    for r in data["rot"]:
        struct += " ".join(str(x) for x in r) + "\n"
    (boltz_dir / (prefix + ".struct")).write_text(struct)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Convert Quantum ESPRESSO pw.x output to BoltzTraP/EPIC STAR inputs"
    )
    parser.add_argument("prefix", help="system prefix")
    parser.add_argument("nscf_out", type=Path, help="QE pw.x output file")
    parser.add_argument(
        "nbnd_exclude",
        nargs="?",
        type=int,
        default=0,
        help="number of lowest bands to exclude from BoltzTraP input (default: 0)",
    )
    parser.add_argument(
        "--epa-eig",
        action="store_true",
        help="write prefix.epa.eig for the optional epic.x external-eigenvalue line",
    )
    parser.add_argument(
        "--epa-eig-file",
        type=Path,
        default=None,
        help="output path for --epa-eig (default: prefix.epa.eig)",
    )
    parser.add_argument(
        "--soc",
        action="store_true",
        help="force spin-orbit/spinor energy treatment (.energyso)",
    )
    parser.add_argument(
        "--no-time-reversal",
        action="store_true",
        help="when expanding --epa-eig stars, omit global k -> -k images; magnetic "
             "runs are detected from QE's 'Time Reversal' flags automatically",
    )
    parser.add_argument(
        "--boltz-dir",
        type=Path,
        default=None,
        help="BoltzTraP input directory (default: ./<prefix>-boltz)",
    )
    parser.add_argument(
        "--onsager",
        action="store_true",
        help="also write direct Onsager spectral files from the NSCF eigenvalues "
             "(no BoltzTraP run needed; requires prefix.epic.g2)",
    )
    parser.add_argument(
        "--onsager-allow-spinor",
        action="store_true",
        help="allow the experimental direct Onsager spectra for spinor/SOC data "
             "(not validated; default BoltzTraP/TETRA is recommended for SOC)",
    )
    parser.add_argument(
        "--epic-g2",
        type=Path,
        default=None,
        help="epic.g2 header used for the direct Onsager energy grid "
             "(default: ./<prefix>.epic.g2)",
    )
    parser.add_argument(
        "--onsager-dir",
        type=Path,
        default=None,
        help="directory for direct Onsager files (default: boltz-dir)",
    )
    parser.add_argument(
        "--onsager-refine",
        type=int,
        default=3,
        help="Fourier zero-padding factor for direct Onsager spectra (default: 3; 1=raw mesh)",
    )
    args = parser.parse_args(argv)

    data = parse_qe_output(args.nscf_out)
    if args.soc:
        data["soc"] = True
        data["noncolin"] = True
    data["spinor_diagnostics"] = validate_spinor_data(data)
    if data["spinor_diagnostics"]["spinor"]:
        d = data["spinor_diagnostics"]
        if d["kramers_checked"]:
            print(
                f"SOC/spinor: nelec={d['nelec']:g}, nbnd={d['nbnd']}, "
                f"Kramers max split={d['kramers_max_split_eV']:.3e} eV "
                f"({'OK' if d['kramers_ok'] else 'WARNING'})"
            )
        else:
            print(
                f"SOC/spinor (magnetic): nelec={d['nelec']:g}, "
                f"nbnd={d['nbnd']}; Kramers pair check skipped"
            )
    nbnd_exclude = args.nbnd_exclude
    if nbnd_exclude < 0 or nbnd_exclude >= data["nbnd"]:
        raise ValueError("nbnd_exclude must be in [0, nbnd-1]")

    if args.epa_eig:
        eig_path = args.epa_eig_file or Path(args.prefix + ".epa.eig")
        write_epa_eig(
            eig_path,
            data,
            nbnd_exclude,
            include_time_reversal=not args.no_time_reversal,
        )

    cwd = Path.cwd()
    boltz_dir = args.boltz_dir or (cwd / (args.prefix + "-boltz"))
    boltz_dir.mkdir(parents=True, exist_ok=True)
    write_boltz_inputs(boltz_dir, args.prefix, data, nbnd_exclude)

    if args.onsager:
        g2 = args.epic_g2 or (boltz_dir / (args.prefix + ".epic.g2"))
        if not g2.exists():
            raise FileNotFoundError(
                f"--onsager requires {g2}; pass --epic-g2 or run epic.x first"
            )
        odir = args.onsager_dir or boltz_dir
        odir.mkdir(parents=True, exist_ok=True)
        _direct_spectral_files(
            odir, args.prefix, args.nscf_out, g2, nbnd_exclude,
            include_time_reversal=not args.no_time_reversal,
            refine=args.onsager_refine,
            allow_spinor=args.onsager_allow_spinor,
        )

    spin = bool(data["spin"] and not data["soc"] and not data["noncolin"])
    spinor = bool(data["soc"] or data["noncolin"])
    effective_nelec = (
        data["nelec"] - nbnd_exclude if spinor
        else data["nelec"] - 2 * nbnd_exclude
    )
    print(
        f"Wrote BoltzTraP inputs to {boltz_dir} "
        f"(soc={bool(data['soc'])}, noncolin={data['noncolin']}, lsda={spin}, "
        f"nelec={effective_nelec}, nk={data['nkpt']}, nbnd={data['nbnd']})"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
