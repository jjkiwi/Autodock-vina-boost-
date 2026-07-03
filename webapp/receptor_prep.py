"""Automatic receptor preparation for AutoDock Vina.

Pipeline:
  1. clean the PDB     -> strip waters / hetero-atoms / alt-locs / hydrogens,
                          optional chain selection
  2. protonate + PDBQT -> OpenBabel at a given pH (rigid receptor)
  3. carbonyl cleanup  -> remove residual polar H that OpenBabel wrongly places
                          on carbonyl oxygens (C=O is an acceptor, never a donor)

The module is dependency-light (OpenBabel CLI + numpy) so it works on raw PDB
files with disulfides / hetero-atoms that fragment Meeko's polymer machinery.
"""

import os
import shutil
import tempfile
import subprocess

import numpy as np

WATER_RESN = {"HOH", "WAT", "H2O", "TIP", "TIP3", "DOD"}
# monoatomic ions / metals worth keeping in a docking receptor
METAL_RESN = {
    "ZN", "MG", "MN", "FE", "FE2", "FE3", "CA", "CU", "CU1", "CO", "NI",
    "NA", "K", "CD", "HG", "MO", "W", "CL", "BR", "IOD", "F",
}

CARBONYL_CO_MAX = 1.30   # A, C=O bond length threshold (vs ~1.4 for C-OH)
SS_BOND_MAX = 2.5        # A, S-S disulfide distance


def _atom_element(line):
    """Element symbol for a PDB ATOM/HETATM line."""
    el = line[76:78].strip()
    if el:
        return el.upper()
    # fall back to atom name
    name = line[12:16].strip()
    for ch in name:
        if ch.isalpha():
            return ch.upper()
    return ""


def clean_pdb(pdb_text, remove_waters=True, keep_hetatms=False,
              keep_metals=True, chains=None):
    """Return (cleaned_pdb_text, report dict)."""
    chains = set(chains) if chains else None
    lines = pdb_text.splitlines()

    removed = {"waters": 0, "hetatms": 0, "hydrogens": 0, "altloc": 0, "other_chain": 0}

    # pass 1: choose best alt-loc per atom key (highest occupancy)
    best_occ = {}
    for line in lines:
        rec = line[:6]
        if rec not in ("ATOM  ", "HETATM"):
            continue
        altloc = line[16:17]
        if altloc == " ":
            continue
        key = (line[12:16], line[17:20], line[21:22], line[22:26], line[26:27])
        try:
            occ = float(line[54:60])
        except ValueError:
            occ = 0.0
        if key not in best_occ or occ > best_occ[key][0]:
            best_occ[key] = (occ, altloc)

    out = []
    seen_residues = set()
    chain_set = set()
    for line in lines:
        rec = line[:6]
        if rec not in ("ATOM  ", "HETATM"):
            continue
        resn = line[17:20].strip()
        chain = line[21:22]

        if chains is not None and chain not in chains:
            removed["other_chain"] += 1
            continue

        # drop hydrogens (re-added during protonation)
        if _atom_element(line) in ("H", "D"):
            removed["hydrogens"] += 1
            continue

        # alt-loc handling: keep blank, else the highest-occupancy conformer
        altloc = line[16:17]
        if altloc != " ":
            key = (line[12:16], line[17:20], line[21:22], line[22:26], line[26:27])
            if best_occ.get(key, (0, altloc))[1] != altloc:
                removed["altloc"] += 1
                continue

        if rec == "HETATM":
            if resn in WATER_RESN:
                if remove_waters:
                    removed["waters"] += 1
                    continue
            elif resn in METAL_RESN:
                if not keep_metals:
                    removed["hetatms"] += 1
                    continue
            else:
                if not keep_hetatms:
                    removed["hetatms"] += 1
                    continue

        # normalise: blank the alt-loc indicator
        line = line[:16] + " " + line[17:]
        out.append(line)
        chain_set.add(chain)
        seen_residues.add((chain, line[22:26], resn))

    cleaned = "\n".join(out) + "\nEND\n"
    report = {
        "removed": removed,
        "kept_atoms": len(out),
        "kept_residues": len(seen_residues),
        "chains": sorted(c for c in chain_set if c.strip()),
    }
    return cleaned, report


def _parse_xyz_type(pdbqt_text):
    coords, types = [], []
    for line in pdbqt_text.splitlines():
        if line[:6] in ("ATOM  ", "HETATM"):
            try:
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                types.append(line.split()[-1])
            except (ValueError, IndexError):
                coords.append([0.0, 0.0, 0.0])
                types.append("")
    return np.array(coords), types


def strip_carbonyl_hydrogens(pdbqt_text):
    """Remove polar H bonded to a carbonyl oxygen. Returns (text, n_removed)."""
    lines = pdbqt_text.splitlines()
    atom_lines = [i for i, l in enumerate(lines) if l[:6] in ("ATOM  ", "HETATM")]
    if not atom_lines:
        return pdbqt_text, 0

    coords, types = _parse_xyz_type(pdbqt_text)
    is_h = np.array([t in ("HD", "H") for t in types])
    is_c = np.array([t in ("C", "A") for t in types])
    is_o = np.array([t in ("OA", "OS", "O") for t in types])
    carbon_coords = coords[is_c] if is_c.any() else None

    # which oxygens are carbonyl (close to a carbon)
    carbonyl_o = np.zeros(len(types), dtype=bool)
    if carbon_coords is not None:
        for i in np.where(is_o)[0]:
            if float(np.min(np.linalg.norm(carbon_coords - coords[i], axis=1))) <= CARBONYL_CO_MAX:
                carbonyl_o[i] = True

    o_carbonyl_coords = coords[carbonyl_o] if carbonyl_o.any() else None

    drop = set()
    if o_carbonyl_coords is not None:
        for i in np.where(is_h)[0]:
            d = np.linalg.norm(o_carbonyl_coords - coords[i], axis=1)
            if float(np.min(d)) <= 1.3:
                drop.add(i)

    if not drop:
        return pdbqt_text, 0

    # rebuild, skipping dropped atom lines (map atom-order index -> line index)
    kept = []
    atom_counter = -1
    for i, line in enumerate(lines):
        if line[:6] in ("ATOM  ", "HETATM"):
            atom_counter += 1
            if atom_counter in drop:
                continue
        kept.append(line)
    return "\n".join(kept) + "\n", len(drop)


def _detect_disulfides(cleaned_pdb_text):
    sg = []
    for line in cleaned_pdb_text.splitlines():
        if line[:6] == "ATOM  " and line[12:16].strip() == "SG":
            try:
                sg.append(np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]))
            except ValueError:
                pass
    count = 0
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            if np.linalg.norm(sg[i] - sg[j]) <= SS_BOND_MAX:
                count += 1
    return count


def prepare_receptor(pdb_text, out_pdbqt_path, ph=7.4, remove_waters=True,
                     keep_hetatms=False, keep_metals=True, chains=None):
    """Full pipeline. Writes out_pdbqt_path and returns (cleaned_pdb_text, report)."""
    cleaned, clean_rep = clean_pdb(
        pdb_text, remove_waters=remove_waters, keep_hetatms=keep_hetatms,
        keep_metals=keep_metals, chains=chains)

    if clean_rep["kept_atoms"] == 0:
        raise ValueError("Po oczyszczeniu nie został żaden atom — sprawdź plik wejściowy / wybór łańcucha.")

    obabel = shutil.which("obabel")
    if not obabel:
        raise RuntimeError("Nie znaleziono OpenBabel (obabel) w PATH.")

    tmpdir = tempfile.mkdtemp(prefix="recprep_")
    try:
        in_pdb = os.path.join(tmpdir, "clean.pdb")
        tmp_pdbqt = os.path.join(tmpdir, "out.pdbqt")
        with open(in_pdb, "w", encoding="utf-8") as f:
            f.write(cleaned)

        proc = subprocess.run(
            [obabel, in_pdb, "-O", tmp_pdbqt, "-xr", "-p", str(ph)],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if not os.path.exists(tmp_pdbqt) or os.path.getsize(tmp_pdbqt) == 0:
            raise RuntimeError(f"OpenBabel nie wygenerował PDBQT: {proc.stderr[-300:]}")

        with open(tmp_pdbqt, encoding="utf-8", errors="ignore") as f:
            pdbqt_text = f.read()
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    polar_h = sum(1 for l in pdbqt_text.splitlines()
                  if l[:6] in ("ATOM  ", "HETATM") and l.split()[-1:] == ["HD"])

    pdbqt_text, carbonyl_removed = strip_carbonyl_hydrogens(pdbqt_text)

    with open(out_pdbqt_path, "w", encoding="utf-8") as f:
        f.write(pdbqt_text)

    out_atoms = sum(1 for l in pdbqt_text.splitlines() if l[:6] in ("ATOM  ", "HETATM"))

    report = {
        "input_residues": clean_rep["kept_residues"],
        "chains": clean_rep["chains"],
        "removed_waters": clean_rep["removed"]["waters"],
        "removed_hetatms": clean_rep["removed"]["hetatms"],
        "removed_altloc": clean_rep["removed"]["altloc"],
        "removed_hydrogens": clean_rep["removed"]["hydrogens"],
        "polar_hydrogens_added": polar_h,
        "carbonyl_hydrogens_removed": carbonyl_removed,
        "disulfides": _detect_disulfides(cleaned),
        "output_atoms": out_atoms,
        "ph": ph,
    }
    warnings = []
    if report["disulfides"]:
        warnings.append(f"Wykryto {report['disulfides']} mostek(i) disiarczkowy(ch) — zachowane jako atomy (model sztywny).")
    if carbonyl_removed:
        warnings.append(f"Usunięto {carbonyl_removed} błędnych wodorów z tlenów karbonylowych.")
    report["warnings"] = warnings

    return cleaned, report
