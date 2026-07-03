"""Library parsing and ligand preparation for batch (virtual) screening.

Self-contained (rdkit + meeko only, no app import) so it can be reused by a
de-novo generator in v2: a generator just produces the same {name, smiles}
entries that parse_library returns here.
"""

import io
import warnings

warnings.filterwarnings("ignore")

from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation

# SMARTS for the common ionizable groups at physiological pH (~7.4).
# Acids we deprotonate; basic aliphatic amines we protonate. Kept deliberately
# conservative: anilines, amides, imidazole and guanidine tautomers are left as
# drawn (their pKa is ambiguous / tautomer-dependent).
_ACIDIC_OH = Chem.MolFromSmarts(
    "[$([OX2H1][CX3]=O),$([OX2H1][SX4](=O)=O),$([OX2H1][PX4]=O)]")
_BASIC_AMINE_N = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!$(N-C=O);!$(N-C=S);!$(N=*);!$(N#*);!$([N+]);!$(N-a);!$(N-[!#6;!#1])]")


def protonate_ph(mol):
    """Set physiological (pH ~7.4) protonation on common ionizable groups so the
    docked ligand matches the pH-7.4 receptor. Mutates and returns mol."""
    rw = Chem.RWMol(mol)
    changed = False
    for match in mol.GetSubstructMatches(_ACIDIC_OH):
        a = rw.GetAtomWithIdx(match[0])
        a.SetFormalCharge(-1)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        changed = True
    for match in mol.GetSubstructMatches(_BASIC_AMINE_N):
        rw.GetAtomWithIdx(match[0]).SetFormalCharge(1)  # AddHs adds the proton
        changed = True
    if not changed:
        return mol
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def parse_library(data_bytes, filename):
    """Parse an uploaded library into entries.

    Supports: .smi/.smiles/.txt (one 'SMILES [name]' per line) and .sdf
    (multi-molecule, keeps 3D coordinates). Returns list of dicts with a
    'name' and either 'smiles' or 'mol_block'.
    """
    ext = filename.lower().rsplit(".", 1)[-1] if "." in filename else ""
    entries = []

    if ext in ("smi", "smiles", "txt"):
        text = data_bytes.decode("utf-8", errors="ignore")
        for i, line in enumerate(text.splitlines()):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            smi = parts[0]
            name = parts[1] if len(parts) > 1 else f"lig_{i + 1}"
            entries.append({"name": name, "smiles": smi})

    elif ext == "sdf":
        suppl = Chem.ForwardSDMolSupplier(io.BytesIO(data_bytes), removeHs=False)
        for i, mol in enumerate(suppl):
            if mol is None:
                continue
            try:
                name = mol.GetProp("_Name").strip()
            except KeyError:
                name = ""
            if not name:
                name = f"mol_{i + 1}"
            entries.append({"name": name, "mol_block": Chem.MolToMolBlock(mol)})

    return entries


def prep_to_pdbqt(entry, out_path):
    """Prepare one library entry to a PDBQT file. Returns (ok, error, smiles)."""
    try:
        smiles = entry.get("smiles")
        if smiles:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                return False, "Nieprawidłowy SMILES", smiles
            # drop salts / counter-ions: keep the largest fragment
            frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
            if len(frags) > 1:
                mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
                smiles = Chem.MolToSmiles(mol)
            mol = protonate_ph(mol)
            mol = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 0xC0FFEE
            if AllChem.EmbedMolecule(mol, params) != 0:
                return False, "Nie udało się wygenerować 3D", smiles
            AllChem.MMFFOptimizeMolecule(mol)
        else:
            mol = Chem.MolFromMolBlock(entry["mol_block"], removeHs=False)
            if mol is None:
                return False, "Nie udało się wczytać struktury", None
            mol = Chem.RemoveHs(mol)
            mol = protonate_ph(mol)
            mol = Chem.AddHs(mol, addCoords=True)
            if mol.GetNumConformers() == 0:
                AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
                AllChem.MMFFOptimizeMolecule(mol)
            smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))

        preparator = MoleculePreparation()
        preparator.prepare(mol)
        pdbqt = preparator.write_pdbqt_string()
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(pdbqt)
        return True, None, smiles
    except Exception as e:  # noqa: BLE001
        return False, str(e), entry.get("smiles")
