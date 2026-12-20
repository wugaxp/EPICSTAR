#!/usr/bin/env python3
"""Convert a Quantum ESPRESSO pw.x output to BoltzTraP/EPIC STAR inputs.

Supports QE 6.x/7.x/8.x scalar-relativistic, LSDA, and noncollinear/SOC output.
The optional --epa-eig flag writes an external eigenvalue file consumed by
epic.x (crystal coordinates, energies in eV) for mixed-functional workflows
such as PBE DFPT electron-phonon data plus r2SCAN bands.
"""
import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np

rydberg = 13.605691930242389083319508233427
NUM_RE = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+)(?:[EeDd][-+]?\d+)?|[-+]?\d+(?:[EeDd][-+]?\d+)?")


def parse_qe_output(fname_pw: Path):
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
                vals = [float(x.replace("D", "E").replace("d", "e")) for x in m.group(1).split()]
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
                efermi_scf = (float(vals[-2].replace("D", "E").replace("d", "e")) +
                              float(vals[-1].replace("D", "E").replace("d", "e"))) / (2.0 * rydberg)
        elif "highest occupied, lowest unoccupied level" in line:
            vals = NUM_RE.findall(line)
            if len(vals) >= 2:
                efermi_scf = (float(vals[-2].replace("D", "E").replace("d", "e")) +
                              float(vals[-1].replace("D", "E").replace("d", "e"))) / (2.0 * rydberg)
        elif "highest occupied level" in line:
            vals = NUM_RE.findall(line)
            if vals:
                efermi_scf = float(vals[-1].replace("D", "E").replace("d", "e")) / rydberg
        elif "number of electrons" in line:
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
            j = i + 1
            while j < len(lines):
                m = re.search(r"k\(\s*\d+\s*\)\s*=\s*\((.*?)\)", lines[j])
                if not m:
                    if kpoint:
                        break
                    j += 1
                    continue
                vals = [float(x.replace("D", "E").replace("d", "e")) for x in NUM_RE.findall(m.group(1))]
                if len(vals) >= 3:
                    kpoint.append(vals[:3])
                j += 1
            i = j - 1
        elif "bands (ev)" in line and "k =" in line:
            if nbnd is None:
                raise ValueError("number of Kohn-Sham states not found before band block")
            vals = []
            j = i + 1
            while j < len(lines) and len(vals) < nbnd:
                s = lines[j].strip()
                if not s:
                    j += 1
                    continue
                if "occupation numbers" in s.lower() or ("k =" in s and "bands (ev)" in s):
                    break
                try:
                    nums = [float(x.replace("D", "E").replace("d", "e")) for x in s.split()]
                except ValueError:
                    j += 1
                    continue
                vals.extend(nums)
                j += 1
            if len(vals) < nbnd:
                raise ValueError(f"expected {nbnd} bands at output line {i + 1}, got {len(vals)}")
            band_blocks.append(vals[:nbnd])
            i = j - 1
        elif "------ SPIN" in line:
            spin = True
        elif "with spin-orbit" in line:
            soc = True
            noncolin = True
        elif "Noncollinear calculation" in line or "Non magnetic calculation" in line:
            noncolin = True
        i += 1

    if alat is None or len(avec) != 3:
        raise ValueError("Could not parse lattice parameter / lattice vectors from QE output")
    if nelec is None or nkpt is None or nbnd is None:
        raise ValueError("Could not parse number of electrons / k points / Kohn-Sham states")
    if len(kpoint) != nkpt:
        raise ValueError(f"Parsed {len(kpoint)} k points, expected {nkpt}; use verbosity='high'")
    expected_blocks = nkpt * 2 if (spin and not soc) else nkpt
    if len(band_blocks) < expected_blocks:
        raise ValueError(f"Parsed {len(band_blocks)} band blocks, expected {expected_blocks}; "
                         "use verbosity='high' and check the QE output")
    if efermi_scf is None:
        raise ValueError("Could not parse HOMO/LUMO or Fermi level from QE output")
    return {
        "alat": alat, "avec": avec, "nsym": nsym, "efermi": efermi_scf,
        "nelec": nelec, "nkpt": nkpt, "nbnd": nbnd, "kpoint": kpoint,
        "energy": [[e / rydberg for e in block] for block in band_blocks],
        "spin": spin, "soc": soc, "noncolin": noncolin,
    }


def write_epa_eig(path: Path, data, nbnd_exclude: int):
    if data["spin"] and not data["soc"]:
        raise ValueError("--epa-eig is not implemented for collinear LSDA (two spin channels)")
    nbnd = data["nbnd"]
    if nbnd_exclude:
        start = nbnd_exclude
    else:
        start = 0
    nb = nbnd - start
    with path.open("w") as f:
        f.write(f"{data['nkpt']} {nb}\n")
        for ik in range(data["nkpt"]):
            k = data["kpoint"][ik]
            e = [data["energy"][ik][ib] * rydberg for ib in range(start, nbnd)]
            f.write(" ".join(f"{x:.12f}" for x in k) + " " +
                    " ".join(f"{x:.12f}" for x in e) + "\n")
    print(f"Wrote external EPIC STAR eigenvalues: {path} ({data['nkpt']} k points x {nb} bands, eV)")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Convert Quantum ESPRESSO pw.x output to BoltzTraP/EPIC STAR inputs")
    parser.add_argument("prefix", help="system prefix")
    parser.add_argument("nscf_out", type=Path, help="QE pw.x output file")
    parser.add_argument("nbnd_exclude", nargs="?", type=int, default=0,
                        help="number of lowest bands to exclude (default: 0)")
    parser.add_argument("--epa-eig", action="store_true",
                        help="write prefix.epa.eig for epic.x external eigenvalues")
    parser.add_argument("--epa-eig-file", type=Path, default=None,
                        help="output path for --epa-eig (default: prefix.epa.eig)")
    parser.add_argument("--soc", action="store_true",
                        help="force spin-orbit/spinor energy treatment (.energyso)")
    parser.add_argument("--boltz-dir", type=Path, default=None,
                        help="BoltzTraP input directory (default: ./<prefix>-boltz)")
    args = parser.parse_args(argv)

    data = parse_qe_output(args.nscf_out)
    if args.soc:
        data["soc"] = True
        data["noncolin"] = True
    prefix = args.prefix
    nbnd_exclude = args.nbnd_exclude
    if nbnd_exclude < 0 or nbnd_exclude >= data["nbnd"]:
        raise ValueError("nbnd_exclude must be in [0, nbnd-1]")

    spin = bool(data["spin"] and not data["soc"] and not data["noncolin"])
    spinor = bool(data["soc"] or data["noncolin"])
    soc = bool(data["soc"])
    if spinor:
        nelec = data["nelec"] - nbnd_exclude
    else:
        nelec = data["nelec"] - 2 * nbnd_exclude

    if args.epa_eig:
        eig_path = args.epa_eig_file or Path(prefix + ".epa.eig")
        write_epa_eig(eig_path, data, nbnd_exclude)

    cwd = Path.cwd()
    boltz_dir = args.boltz_dir or (cwd / (prefix + "-boltz"))
    boltz_dir.mkdir(parents=True, exist_ok=True)
    fname_energy = prefix + (".energyso" if (spinor or spin) else ".energy")
    deltae = 0.0002
    ecut = 0.2
    lpfac = 5
    efcut = 0.15
    tmax = 300.0
    deltat = 300.0
    ecut2 = -1.0
    dosmethod = "TETRA"

    rot = []
    # QE prints each symmetry as three rows beginning with "cryst. s(i) =".
    lines = args.nscf_out.read_text(errors="replace").splitlines()
    idxsym = []
    for i, line in enumerate(lines):
        if "cryst." in line and "s(" in line and "=" in line:
            idxsym.append(i)
    if len(idxsym) < data["nsym"]:
        raise ValueError(f"Found {len(idxsym)} symmetry entries, expected {data['nsym']}")
    for ir in range(data["nsym"]):
        rows = []
        for k in range(3):
            vals = re.findall(r"[-+]?\d+", lines[idxsym[ir] + k])
            # The row begins with "s( i ) = ("; take the final three integers.
            if len(vals) < 3:
                raise ValueError("Could not parse crystallographic symmetry row")
            rows.append([int(vals[-3]), int(vals[-2]), int(vals[-1])])
        # BoltzTraP expects the transpose of the QE row-major rotation matrix.
        rot.append([rows[0][0], rows[1][0], rows[2][0],
                    rows[0][1], rows[1][1], rows[2][1],
                    rows[0][2], rows[1][2], rows[2][2]])

    # Write BoltzTraP input files.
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

    energy = data["energy"]
    nkpt = data["nkpt"]
    nbnd = data["nbnd"]
    f_energy = f"{prefix}\n{nkpt}\n"
    if spin:
        for ik in range(nkpt):
            k = data["kpoint"][ik]
            f_energy += f"{k[0]} {k[1]} {k[2]} {nbnd * 2 - nbnd_exclude * 2}\n"
            sorted_energy = np.sort(np.array(energy[ik] + energy[ik + nkpt], dtype=float))
            for ib in range(nbnd_exclude * 2, nbnd * 2):
                f_energy += f"{sorted_energy[ib]}\n"
    else:
        for ik in range(nkpt):
            k = data["kpoint"][ik]
            f_energy += f"{k[0]} {k[1]} {k[2]} {nbnd - nbnd_exclude}\n"
            for ib in range(nbnd_exclude, nbnd):
                f_energy += f"{energy[ik][ib]}\n"
    (boltz_dir / fname_energy).write_text(f_energy)

    struct = prefix + "\n"
    for i in range(3):
        struct += f"{data['avec'][i][0]} {data['avec'][i][1]} {data['avec'][i][2]}\n"
    struct += f"{len(rot)}\n"
    for r in rot:
        struct += " ".join(str(x) for x in r) + "\n"
    (boltz_dir / (prefix + ".struct")).write_text(struct)
    print(f"Wrote BoltzTraP inputs to {boltz_dir} "
          f"(soc={soc}, noncolin={data['noncolin']}, lsda={spin}, nelec={nelec}, nk={nkpt}, nbnd={nbnd})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
