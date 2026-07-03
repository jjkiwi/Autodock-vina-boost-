import os
import re
import uuid
import shutil
import subprocess
import threading

import numpy as np
from flask import Flask, request, jsonify, render_template, send_from_directory

import json as _json

import receptor_prep
import pocket_detection
import screening
import library_sources
import novelty

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(BASE_DIR)
JOBS_DIR = os.path.join(BASE_DIR, "jobs")
VINA_EXE = os.path.join(ROOT_DIR, "vina_1.2.7_win.exe")

os.makedirs(JOBS_DIR, exist_ok=True)

app = Flask(__name__)

# in-memory job registry: job_id -> dict(status, log, returncode)
JOBS = {}

# in-memory batch-screening registry: job_id -> dict(status, done, total, results, log, cancel)
SCREEN_JOBS = {}


def job_path(job_id, *parts):
    return os.path.join(JOBS_DIR, job_id, *parts)


@app.route("/")
def index():
    return render_template("index.html")


@app.route("/api/new_job", methods=["POST"])
def new_job():
    job_id = uuid.uuid4().hex[:12]
    os.makedirs(job_path(job_id), exist_ok=True)
    return jsonify({"job_id": job_id})


def _save_upload(job_id, field_name, dest_name):
    if field_name not in request.files:
        return None, "Brak pliku"
    f = request.files[field_name]
    if f.filename == "":
        return None, "Nie wybrano pliku"
    dest = job_path(job_id, dest_name)
    f.save(dest)
    return dest, None


@app.route("/api/upload_receptor", methods=["POST"])
def upload_receptor():
    job_id = request.form.get("job_id")
    if not job_id:
        return jsonify({"error": "Brak job_id"}), 400

    f = request.files.get("file")
    if not f or f.filename == "":
        return jsonify({"error": "Nie wybrano pliku receptora"}), 400

    ext = os.path.splitext(f.filename)[1].lower()
    if ext not in (".pdb", ".pdbqt"):
        return jsonify({"error": "Obsługiwane formaty receptora: .pdb, .pdbqt"}), 400

    raw_path = job_path(job_id, f"receptor_input{ext}")
    f.save(raw_path)

    # preparation options (sent as form fields)
    def _flag(name, default):
        v = request.form.get(name)
        if v is None:
            return default
        return v.lower() in ("1", "true", "yes", "on")

    remove_waters = _flag("remove_waters", True)
    keep_hetatms = _flag("keep_hetatms", False)
    try:
        ph = float(request.form.get("ph", 7.4))
    except ValueError:
        ph = 7.4
    chains_raw = (request.form.get("chains") or "").strip()
    chains = [c.strip() for c in chains_raw.split(",") if c.strip()] or None

    pdbqt_path = job_path(job_id, "receptor.pdbqt")
    box_source = raw_path
    report = None

    try:
        if ext == ".pdbqt":
            # fix possible carbonyl-protonation artifacts even in ready PDBQT
            with open(raw_path, encoding="utf-8", errors="ignore") as fh:
                text = fh.read()
            fixed, removed = receptor_prep.strip_carbonyl_hydrogens(text)
            with open(pdbqt_path, "w", encoding="utf-8") as fh:
                fh.write(fixed)
            report = {"source": "pdbqt", "carbonyl_hydrogens_removed": removed,
                      "warnings": ([f"Usunięto {removed} błędnych wodorów karbonylowych."]
                                   if removed else [])}
        else:
            with open(raw_path, encoding="utf-8", errors="ignore") as fh:
                pdb_text = fh.read()
            cleaned, report = receptor_prep.prepare_receptor(
                pdb_text, pdbqt_path, ph=ph, remove_waters=remove_waters,
                keep_hetatms=keep_hetatms, chains=chains)
            report["source"] = "pdb"
            # use the cleaned structure for the grid box & 3D view
            cleaned_path = job_path(job_id, "receptor_clean.pdb")
            with open(cleaned_path, "w", encoding="utf-8") as fh:
                fh.write(cleaned)
            box_source = cleaned_path
    except Exception as e:
        return jsonify({"error": f"Błąd przygotowania receptora: {e}"}), 400

    center, size = _calculate_grid_box(box_source)

    return jsonify({
        "ok": True,
        "pdbqt": "receptor.pdbqt",
        "pdb_view": os.path.basename(box_source),
        "report": report,
        "box": {
            "center_x": round(float(center[0]), 3),
            "center_y": round(float(center[1]), 3),
            "center_z": round(float(center[2]), 3),
            "size_x": round(float(size[0]), 3),
            "size_y": round(float(size[1]), 3),
            "size_z": round(float(size[2]), 3),
        },
    })


@app.route("/api/upload_ligand", methods=["POST"])
def upload_ligand():
    job_id = request.form.get("job_id")
    if not job_id:
        return jsonify({"error": "Brak job_id"}), 400

    f = request.files.get("file")
    if not f or f.filename == "":
        return jsonify({"error": "Nie wybrano pliku ligandu"}), 400

    ext = os.path.splitext(f.filename)[1].lower()
    if ext not in (".sdf", ".mol", ".mol2", ".pdb", ".pdbqt"):
        return jsonify({"error": "Obsługiwane formaty ligandu: .sdf, .mol, .mol2, .pdb, .pdbqt"}), 400

    raw_path = job_path(job_id, f"ligand_input{ext}")
    f.save(raw_path)

    try:
        pdbqt_path = job_path(job_id, "ligand.pdbqt")
        if ext == ".pdbqt":
            shutil.copy(raw_path, pdbqt_path)
        else:
            _prepare_ligand(raw_path, ext, pdbqt_path)
    except Exception as e:
        return jsonify({"error": f"Błąd przygotowania ligandu: {e}"}), 400

    return jsonify({"ok": True, "pdbqt": "ligand.pdbqt"})


@app.route("/api/ligand_from_smiles", methods=["POST"])
def ligand_from_smiles():
    data = request.get_json(force=True)
    job_id = data.get("job_id")
    smiles = (data.get("smiles") or "").strip()
    if not job_id or not smiles:
        return jsonify({"error": "Brak job_id lub SMILES"}), 400

    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from meeko import MoleculePreparation

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return jsonify({"error": "Nieprawidłowy SMILES"}), 400
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 0xC0FFEE
        if AllChem.EmbedMolecule(mol, params) != 0:
            return jsonify({"error": "Nie udało się wygenerować geometrii 3D"}), 400
        AllChem.MMFFOptimizeMolecule(mol)

        preparator = MoleculePreparation()
        preparator.prepare(mol)
        pdbqt_string = preparator.write_pdbqt_string()

        pdbqt_path = job_path(job_id, "ligand.pdbqt")
        with open(pdbqt_path, "w") as fh:
            fh.write(pdbqt_string)
    except Exception as e:
        return jsonify({"error": f"Błąd generowania ligandu z SMILES: {e}"}), 400

    return jsonify({"ok": True, "pdbqt": "ligand.pdbqt"})


def _prepare_ligand(in_file, ext, out_pdbqt):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation

    mol = None
    if ext == ".sdf":
        suppl = Chem.SDMolSupplier(in_file, removeHs=False)
        mol = suppl[0]
    elif ext == ".mol":
        mol = Chem.MolFromMolFile(in_file, removeHs=False)
    elif ext == ".mol2":
        mol = Chem.MolFromMol2File(in_file, removeHs=False)
    elif ext == ".pdb":
        mol = Chem.MolFromPDBFile(in_file, removeHs=False)

    if mol is None:
        raise Exception("Nie udało się wczytać struktury liganda")

    mol = Chem.AddHs(mol, addCoords=True)

    if mol.GetNumConformers() == 0:
        params = AllChem.ETKDGv3()
        AllChem.EmbedMolecule(mol, params)
        AllChem.MMFFOptimizeMolecule(mol)

    preparator = MoleculePreparation()
    preparator.prepare(mol)
    pdbqt_string = preparator.write_pdbqt_string()

    with open(out_pdbqt, "w") as f:
        f.write(pdbqt_string)


def _calculate_grid_box(struct_file):
    coords = []
    with open(struct_file, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                if line[17:20].strip() in receptor_prep.WATER_RESN:
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    coords.append([x, y, z])
                except ValueError:
                    continue
    coords = np.array(coords)
    if len(coords) == 0:
        return np.array([0.0, 0.0, 0.0]), np.array([20.0, 20.0, 20.0])
    center = coords.mean(axis=0)
    ptp = np.ptp(coords, axis=0) + 10
    return center, ptp


@app.route("/api/dock", methods=["POST"])
def dock():
    data = request.get_json(force=True)
    job_id = data.get("job_id")
    if not job_id:
        return jsonify({"error": "Brak job_id"}), 400

    jdir = job_path(job_id)
    receptor = os.path.join(jdir, "receptor.pdbqt")
    ligand = os.path.join(jdir, "ligand.pdbqt")
    if not os.path.exists(receptor):
        return jsonify({"error": "Brak przygotowanego receptora"}), 400
    if not os.path.exists(ligand):
        return jsonify({"error": "Brak przygotowanego liganda"}), 400

    try:
        center_x = float(data["center_x"])
        center_y = float(data["center_y"])
        center_z = float(data["center_z"])
        size_x = float(data["size_x"])
        size_y = float(data["size_y"])
        size_z = float(data["size_z"])
        exhaustiveness = int(data.get("exhaustiveness", 8))
        num_modes = int(data.get("num_modes", 9))
        energy_range = float(data.get("energy_range", 3))
    except (KeyError, ValueError):
        return jsonify({"error": "Nieprawidłowe parametry siatki dokowania"}), 400

    exhaustiveness = max(1, min(exhaustiveness, 64))
    num_modes = max(1, min(num_modes, 20))
    energy_range = max(1, min(energy_range, 10))

    out_pdbqt = os.path.join(jdir, "out.pdbqt")
    log_path = os.path.join(jdir, "vina_log.txt")

    cmd = [
        VINA_EXE,
        "--receptor", receptor,
        "--ligand", ligand,
        "--center_x", str(center_x),
        "--center_y", str(center_y),
        "--center_z", str(center_z),
        "--size_x", str(size_x),
        "--size_y", str(size_y),
        "--size_z", str(size_z),
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--energy_range", str(energy_range),
        "--out", out_pdbqt,
    ]

    JOBS[job_id] = {"status": "running", "log": "", "returncode": None}

    def run():
        try:
            with open(log_path, "w") as logf:
                proc = subprocess.run(cmd, cwd=jdir, stdout=subprocess.PIPE,
                                       stderr=subprocess.STDOUT, text=True)
                logf.write(proc.stdout or "")
                JOBS[job_id]["log"] = proc.stdout or ""
                JOBS[job_id]["returncode"] = proc.returncode
                JOBS[job_id]["status"] = "done" if proc.returncode == 0 else "error"
        except Exception as e:
            JOBS[job_id]["status"] = "error"
            JOBS[job_id]["log"] = str(e)

    threading.Thread(target=run, daemon=True).start()
    return jsonify({"ok": True})


@app.route("/api/detect_pockets/<job_id>")
def detect_pockets(job_id):
    receptor = job_path(job_id, "receptor.pdbqt")
    if not os.path.exists(receptor):
        return jsonify({"error": "Najpierw wgraj receptor"}), 400

    # ligand-seeded pockets from the original upload (best box seeds)
    ligand_pockets = []
    for name in ("receptor_input.pdb", "receptor_input.pdbqt"):
        raw = job_path(job_id, name)
        if os.path.exists(raw):
            with open(raw, encoding="utf-8", errors="ignore") as fh:
                ligand_pockets = pocket_detection.ligand_seed_pockets(fh.read())
            break

    with open(receptor, encoding="utf-8", errors="ignore") as fh:
        geometric = pocket_detection.detect_pockets(fh.read())

    return jsonify({"ligand_pockets": ligand_pockets, "pockets": geometric})


@app.route("/api/status/<job_id>")
def status(job_id):
    info = JOBS.get(job_id)
    if not info:
        return jsonify({"status": "unknown"})
    return jsonify({"status": info["status"], "log": info["log"]})


@app.route("/api/results/<job_id>")
def results(job_id):
    out_path = job_path(job_id, "out.pdbqt")
    if not os.path.exists(out_path):
        return jsonify({"error": "Brak wyników"}), 404

    poses = []
    current_model = 0
    with open(out_path, "r") as f:
        for line in f:
            m = re.match(r"MODEL\s+(\d+)", line)
            if m:
                current_model = int(m.group(1))
            m2 = re.match(r"REMARK VINA RESULT:\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)\s+(-?\d+\.?\d*)", line)
            if m2:
                poses.append({
                    "mode": current_model,
                    "affinity": float(m2.group(1)),
                    "rmsd_lb": float(m2.group(2)),
                    "rmsd_ub": float(m2.group(3)),
                })

    return jsonify({"poses": poses})


WATER_RESN = {"HOH", "WAT", "H2O"}

# AutoDock atom-type semantics (last column of a PDBQT ATOM line)
ACCEPTOR_TYPES = {"OA", "NA", "SA", "OS"}      # H-bond acceptors
HYDROPHOBIC_TYPES = {"C", "A"}                 # aliphatic / aromatic carbon
AROMATIC_RING_TYPES = {"A", "NA", "N", "OA", "OS", "SA"}  # non-sp3 ring members

# geometric cutoffs
POCKET_CUTOFF = 4.5        # A, receptor atom within this of ligand -> pocket residue
H_ACC_CUTOFF = 2.7         # A, H...acceptor distance
HBOND_HEAVY_CUTOFF = 3.6   # A, donor-heavy...acceptor distance
HBOND_MIN_ANGLE = 120.0    # deg, D-H...A angle
HD_BOND_CUTOFF = 1.3       # A, HD to its parent heavy atom
HYDROPHOBIC_CUTOFF = 4.0   # A, carbon...carbon
PISTACK_CENTROID = 5.5     # A, ring centroid distance
PI_PARALLEL_MAX = 30.0     # deg, plane angle for parallel stacking
PI_TSHAPE_MIN = 60.0       # deg, plane angle for T-shaped stacking
SALT_BRIDGE_CUTOFF = 5.0   # A, distance between oppositely charged centers
LIG_BOND_CUTOFF = 1.9      # A, heavy-atom bond perception for the ligand

# charged sidechain groups of the receptor: resn -> (sign, atom names)
CHARGED_RES_GROUPS = {
    "ARG": ("+", ["NH1", "NH2", "NE"]),
    "LYS": ("+", ["NZ"]),
    "HIS": ("+", ["ND1", "NE2"]),
    "HID": ("+", ["ND1", "NE2"]),
    "HIE": ("+", ["ND1", "NE2"]),
    "HIP": ("+", ["ND1", "NE2"]),
    "ASP": ("-", ["OD1", "OD2"]),
    "GLU": ("-", ["OE1", "OE2"]),
}

# aromatic ring atom-name templates (by residue) for the receptor
AROMATIC_RES_RINGS = {
    "PHE": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "TYR": [["CG", "CD1", "CD2", "CE1", "CE2", "CZ"]],
    "HIS": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HID": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HIE": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "HIP": [["CG", "ND1", "CD2", "CE1", "NE2"]],
    "TRP": [["CG", "CD1", "NE1", "CE2", "CD2"],
            ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"]],
}


def _parse_pdbqt_atoms(text):
    atoms = []
    for line in text.splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            try:
                atoms.append({
                    "name": line[12:16].strip(),
                    "resn": line[17:20].strip(),
                    "chain": line[21:22].strip(),
                    "resi": line[22:26].strip(),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                    "type": line.split()[-1],
                })
            except (ValueError, IndexError):
                continue
    return atoms


def _split_models(text):
    models = []
    current = []
    for line in text.splitlines():
        if line.startswith("MODEL"):
            current = []
        elif line.startswith("ENDMDL"):
            models.append("\n".join(current))
        else:
            current.append(line)
    if not models and current:
        models.append("\n".join(current))
    return models


def _xyz(a):
    return {"x": round(float(a[0]), 3), "y": round(float(a[1]), 3), "z": round(float(a[2]), 3)}


def _hd_parent_map(atoms, coords):
    """Map each HD (polar hydrogen) atom index to its bonded heavy-atom index."""
    hd_idx = [i for i, a in enumerate(atoms) if a["type"] == "HD"]
    heavy_idx = [i for i, a in enumerate(atoms) if not a["type"].startswith("H")]
    parents = {}
    if not hd_idx or not heavy_idx:
        return parents
    heavy_coords = coords[heavy_idx]
    for i in hd_idx:
        d = np.linalg.norm(heavy_coords - coords[i], axis=1)
        j = int(np.argmin(d))
        if d[j] <= HD_BOND_CUTOFF:
            parents[i] = heavy_idx[j]
    return parents


def _filter_donor_parents(parents, atoms, coords):
    """Keep only chemically valid H-bond donors: heavy atom must be N/O/S, and
    an oxygen must not be a carbonyl (guards against tools that erroneously
    protonate C=O, e.g. OpenBabel on a receptor PDB)."""
    carbon_idx = [j for j, a in enumerate(atoms) if _element(a["type"]) == "C"]
    cc = coords[carbon_idx] if carbon_idx else None
    valid = {}
    for h, p in parents.items():
        el = _element(atoms[p]["type"])
        if el not in ("N", "O", "S"):
            continue
        if el == "O" and cc is not None:
            if float(np.min(np.linalg.norm(cc - coords[p], axis=1))) <= 1.30:
                continue  # carbonyl oxygen -> acceptor only
        valid[h] = p
    return valid


def _angle(p1, p2, p3):
    """Angle (deg) at p2 formed by p1-p2-p3."""
    v1 = p1 - p2
    v2 = p3 - p2
    n1 = np.linalg.norm(v1)
    n2 = np.linalg.norm(v2)
    if n1 == 0 or n2 == 0:
        return 180.0
    cos = np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)
    return float(np.degrees(np.arccos(cos)))


def _ring_plane(coords):
    """Centroid, unit normal and planarity RMS for a set of ring-atom coords."""
    centroid = coords.mean(axis=0)
    u, s, vt = np.linalg.svd(coords - centroid)
    normal = vt[2]
    rms = float(np.sqrt((((coords - centroid) @ normal) ** 2).mean()))
    return centroid, normal, rms


def _plane_angle(n1, n2):
    cos = np.clip(abs(float(np.dot(n1, n2))), 0.0, 1.0)
    return float(np.degrees(np.arccos(cos)))


def _receptor_aromatic_rings(atoms, coords):
    """Build aromatic rings of the receptor from residue/atom-name templates."""
    by_res = {}
    for i, a in enumerate(atoms):
        if a["resn"] in WATER_RESN or a["resn"] not in AROMATIC_RES_RINGS:
            continue
        by_res.setdefault((a["chain"], a["resi"], a["resn"]), {})[a["name"]] = i

    rings = []
    for (chain, resi, resn), name_map in by_res.items():
        for template in AROMATIC_RES_RINGS[resn]:
            idxs = [name_map[n] for n in template if n in name_map]
            if len(idxs) < len(template):
                continue
            ring_coords = coords[idxs]
            centroid, normal, _ = _ring_plane(ring_coords)
            rings.append({
                "label": f"{resn}{resi}",
                "centroid": centroid,
                "normal": normal,
            })
    return rings


def _ligand_aromatic_rings(model_text, atoms, coords):
    """Perceive ligand ring connectivity with OpenBabel, then keep planar
    rings whose members are all non-sp3 (aromatic) atom types."""
    rings = []
    try:
        from openbabel import pybel
        obmol = pybel.readstring("pdbqt", model_text).OBMol
        sssr = obmol.GetSSSR()
    except Exception:
        return rings

    for ring in sssr:
        try:
            path = [idx - 1 for idx in ring._path]  # 1-based -> 0-based
        except Exception:
            continue
        if not (5 <= len(path) <= 6):
            continue
        if any(idx < 0 or idx >= len(atoms) for idx in path):
            continue
        if any(atoms[idx]["type"] not in AROMATIC_RING_TYPES for idx in path):
            continue
        ring_coords = coords[path]
        centroid, normal, rms = _ring_plane(ring_coords)
        if rms > 0.4:  # not planar -> not aromatic
            continue
        rings.append({"centroid": centroid, "normal": normal})
    return rings


def _element(atom_type):
    t = atom_type.upper()
    if t in ("C", "A"):
        return "C"
    if t in ("N", "NA", "NS"):
        return "N"
    if t in ("O", "OA", "OS"):
        return "O"
    if t in ("S", "SA"):
        return "S"
    if t == "P":
        return "P"
    if t in ("HD", "H"):
        return "H"
    return t


def _receptor_charged_groups(atoms, coords):
    by_res = {}
    for i, a in enumerate(atoms):
        if a["resn"] in WATER_RESN or a["resn"] not in CHARGED_RES_GROUPS:
            continue
        by_res.setdefault((a["chain"], a["resi"], a["resn"]), {})[a["name"]] = i

    groups = []
    for (chain, resi, resn), name_map in by_res.items():
        sign, names = CHARGED_RES_GROUPS[resn]
        idxs = [name_map[n] for n in names if n in name_map]
        if not idxs:
            continue
        groups.append({
            "sign": sign,
            "label": f"{resn}{resi}",
            "center": coords[idxs].mean(axis=0),
        })
    return groups


def _ligand_charged_groups(atoms, coords):
    """Detect ionizable groups of the ligand from a distance-based bond graph.
    Carboxylate/phosphonate/sulfonate -> anion; guanidinium/amidinium and
    aliphatic amines (excluding amides) -> cation."""
    heavy = [i for i, a in enumerate(atoms) if _element(a["type"]) != "H"]
    if not heavy:
        return []
    hc = coords[heavy]
    n = len(heavy)
    # adjacency among heavy atoms
    adj = {i: [] for i in heavy}
    for ai in range(n):
        for bi in range(ai + 1, n):
            if np.linalg.norm(hc[ai] - hc[bi]) <= LIG_BOND_CUTOFF:
                adj[heavy[ai]].append(heavy[bi])
                adj[heavy[bi]].append(heavy[ai])

    el = {i: _element(atoms[i]["type"]) for i in heavy}

    def is_carbonyl_carbon(ci):
        # carbon double-bonded to an oxygen (short C=O ~1.23 A)
        for nb in adj[ci]:
            if el[nb] == "O" and np.linalg.norm(coords[ci] - coords[nb]) <= 1.35:
                return True
        return False

    groups = []
    used_anion = set()

    # carboxylate: C bonded to >=2 terminal O
    for i in heavy:
        if el[i] != "C":
            continue
        term_o = [nb for nb in adj[i] if el[nb] == "O" and len(adj[nb]) == 1]
        if len(term_o) >= 2:
            key = tuple(sorted(term_o))
            if key in used_anion:
                continue
            used_anion.add(key)
            groups.append({"sign": "-", "label": "COO⁻",
                           "center": coords[term_o].mean(axis=0)})

    # phosphonate / sulfonate: P or S with >=3 O neighbors
    for i in heavy:
        if el[i] not in ("P", "S"):
            continue
        o_nb = [nb for nb in adj[i] if el[nb] == "O"]
        if len(o_nb) >= 3:
            groups.append({"sign": "-", "label": el[i] + "O₃⁻",
                           "center": coords[o_nb].mean(axis=0)})

    # guanidinium / amidinium: C bonded to >=2 N
    guanid_n = set()
    for i in heavy:
        if el[i] != "C":
            continue
        n_nb = [nb for nb in adj[i] if el[nb] == "N"]
        if len(n_nb) >= 2:
            guanid_n.update(n_nb)
            groups.append({"sign": "+", "label": "guanidyna⁺",
                           "center": coords[n_nb].mean(axis=0)})

    # aliphatic amine: N whose heavy neighbours are all carbon, none carbonyl
    for i in heavy:
        if el[i] != "N" or i in guanid_n:
            continue
        heavy_nb = [nb for nb in adj[i] if el[nb] != "H"]
        if heavy_nb and all(el[nb] == "C" for nb in heavy_nb) \
                and not any(is_carbonyl_carbon(nb) for nb in heavy_nb):
            groups.append({"sign": "+", "label": "amina⁺",
                           "center": coords[i].copy()})

    return groups


def _analyze_pose(receptor_atoms, rec_coords, model_text):
    """Compute the full interaction profile of one ligand pose against the
    receptor. Returns a dict (used by the interactions route and screening)."""
    ligand_atoms = _parse_pdbqt_atoms(model_text)
    lig_coords = np.array([[a["x"], a["y"], a["z"]] for a in ligand_atoms])
    if len(rec_coords) == 0 or len(lig_coords) == 0:
        return {"pocket_residues": [], "hbonds": [],
                "hydrophobic": [], "pi_stacking": [], "salt_bridges": []}

    # full pairwise distances (receptor x ligand)
    diff = rec_coords[:, None, :] - lig_coords[None, :, :]
    dist = np.sqrt((diff ** 2).sum(axis=2))

    is_water = np.array([a["resn"] in WATER_RESN for a in receptor_atoms])

    # --- pocket residues (non-water receptor atoms within cutoff) ---
    pocket_keys = set()
    pocket_residues = []
    rec_within_pocket = np.where(dist.min(axis=1) <= POCKET_CUTOFF)[0]
    for i in rec_within_pocket:
        a = receptor_atoms[i]
        if is_water[i]:
            continue
        key = (a["chain"], a["resi"], a["resn"])
        if key not in pocket_keys:
            pocket_keys.add(key)
            pocket_residues.append({"chain": a["chain"], "resi": a["resi"], "resn": a["resn"]})

    # --- hydrogen bonds (directional: donor HD ... acceptor) ---
    rec_parents = _filter_donor_parents(
        _hd_parent_map(receptor_atoms, rec_coords), receptor_atoms, rec_coords)
    lig_parents = _filter_donor_parents(
        _hd_parent_map(ligand_atoms, lig_coords), ligand_atoms, lig_coords)
    hbonds = []
    seen_hb = set()

    def add_hbond(donor_side, donor_heavy_i, h_i, acc_i, h_acc_dist,
                  rec_is_donor):
        if rec_is_donor:
            d_atom, a_atom = receptor_atoms[donor_heavy_i], ligand_atoms[acc_i]
            d_co, a_co = rec_coords[donor_heavy_i], lig_coords[acc_i]
            key = ("rd", donor_heavy_i, acc_i)
            label = f"{d_atom['resn']}{d_atom['resi']} {d_atom['name']} → ligand {a_atom['name']}"
        else:
            d_atom, a_atom = ligand_atoms[donor_heavy_i], receptor_atoms[acc_i]
            d_co, a_co = lig_coords[donor_heavy_i], rec_coords[acc_i]
            key = ("ld", donor_heavy_i, acc_i)
            label = f"ligand {d_atom['name']} → {a_atom['resn']}{a_atom['resi']} {a_atom['name']}"
        if key in seen_hb:
            return
        heavy_dist = float(np.linalg.norm(d_co - a_co))
        if heavy_dist > HBOND_HEAVY_CUTOFF:
            return
        seen_hb.add(key)
        hbonds.append({
            "donor": donor_side,
            "label": label,
            "distance": round(heavy_dist, 2),
            "a": _xyz(d_co),
            "b": _xyz(a_co),
        })

    # receptor donor (HD on receptor) ... ligand acceptor
    lig_acc = [j for j, a in enumerate(ligand_atoms) if a["type"] in ACCEPTOR_TYPES]
    for h_i, donor_i in rec_parents.items():
        if is_water[donor_i]:
            continue
        for acc_i in lig_acc:
            d_ha = float(np.linalg.norm(rec_coords[h_i] - lig_coords[acc_i]))
            if d_ha > H_ACC_CUTOFF:
                continue
            ang = _angle(rec_coords[donor_i], rec_coords[h_i], lig_coords[acc_i])
            if ang >= HBOND_MIN_ANGLE:
                add_hbond("receptor", donor_i, h_i, acc_i, d_ha, True)

    # ligand donor (HD on ligand) ... receptor acceptor (non-water)
    rec_acc = [i for i, a in enumerate(receptor_atoms)
               if a["type"] in ACCEPTOR_TYPES and not is_water[i]]
    for h_i, donor_i in lig_parents.items():
        for acc_i in rec_acc:
            d_ha = float(np.linalg.norm(lig_coords[h_i] - rec_coords[acc_i]))
            if d_ha > H_ACC_CUTOFF:
                continue
            ang = _angle(lig_coords[donor_i], lig_coords[h_i], rec_coords[acc_i])
            if ang >= HBOND_MIN_ANGLE:
                add_hbond("ligand", donor_i, h_i, acc_i, d_ha, False)

    # --- hydrophobic contacts (carbon...carbon, per-residue closest) ---
    rec_hp = np.array([i for i, a in enumerate(receptor_atoms)
                       if a["type"] in HYDROPHOBIC_TYPES and not is_water[i]])
    lig_hp = np.array([j for j, a in enumerate(ligand_atoms)
                       if a["type"] in HYDROPHOBIC_TYPES])
    hydrophobic = []
    if len(rec_hp) and len(lig_hp):
        sub = dist[np.ix_(rec_hp, lig_hp)]
        ri, lj = np.where(sub <= HYDROPHOBIC_CUTOFF)
        best = {}  # residue key -> (distance, rec_i, lig_j)
        for r, l in zip(ri, lj):
            rec_i = int(rec_hp[r])
            lig_j = int(lig_hp[l])
            a = receptor_atoms[rec_i]
            key = (a["chain"], a["resi"], a["resn"])
            d = float(sub[r, l])
            if key not in best or d < best[key][0]:
                best[key] = (d, rec_i, lig_j)
        for (chain, resi, resn), (d, rec_i, lig_j) in best.items():
            hydrophobic.append({
                "label": f"{resn}{resi}",
                "distance": round(d, 2),
                "a": _xyz(rec_coords[rec_i]),
                "b": _xyz(lig_coords[lig_j]),
            })
        hydrophobic.sort(key=lambda x: x["distance"])

    # --- pi-pi stacking (aromatic ring pairs) ---
    pi_stacking = []
    rec_rings = _receptor_aromatic_rings(receptor_atoms, rec_coords)
    lig_rings = _ligand_aromatic_rings(model_text, ligand_atoms, lig_coords)
    for rr in rec_rings:
        for lr in lig_rings:
            cdist = float(np.linalg.norm(rr["centroid"] - lr["centroid"]))
            if cdist > PISTACK_CENTROID:
                continue
            ang = _plane_angle(rr["normal"], lr["normal"])
            if ang <= PI_PARALLEL_MAX:
                kind = "parallel"
            elif ang >= PI_TSHAPE_MIN:
                kind = "t-shaped"
            else:
                continue
            pi_stacking.append({
                "kind": kind,
                "label": rr["label"],
                "distance": round(cdist, 2),
                "angle": round(ang, 1),
                "a": _xyz(rr["centroid"]),
                "b": _xyz(lr["centroid"]),
            })
    pi_stacking.sort(key=lambda x: x["distance"])

    # --- salt bridges (oppositely charged groups) ---
    salt_bridges = []
    rec_charged = _receptor_charged_groups(receptor_atoms, rec_coords)
    lig_charged = _ligand_charged_groups(ligand_atoms, lig_coords)
    for rg in rec_charged:
        for lg in lig_charged:
            if rg["sign"] == lg["sign"]:
                continue
            d = float(np.linalg.norm(rg["center"] - lg["center"]))
            if d > SALT_BRIDGE_CUTOFF:
                continue
            salt_bridges.append({
                "label": f"{rg['label']} ({rg['sign']}) ⋯ ligand {lg['label']}",
                "distance": round(d, 2),
                "a": _xyz(rg["center"]),
                "b": _xyz(lg["center"]),
            })
    salt_bridges.sort(key=lambda x: x["distance"])

    return {
        "pocket_residues": pocket_residues,
        "hbonds": hbonds,
        "hydrophobic": hydrophobic,
        "pi_stacking": pi_stacking,
        "salt_bridges": salt_bridges,
    }


@app.route("/api/interactions/<job_id>/<int:pose_idx>")
def interactions(job_id, pose_idx):
    receptor_path = job_path(job_id, "receptor.pdbqt")
    out_path = job_path(job_id, "out.pdbqt")
    if not os.path.exists(receptor_path) or not os.path.exists(out_path):
        return jsonify({"error": "Brak danych do analizy interakcji"}), 404

    with open(receptor_path) as f:
        receptor_atoms = _parse_pdbqt_atoms(f.read())
    with open(out_path) as f:
        models = _split_models(f.read())

    if pose_idx < 0 or pose_idx >= len(models):
        return jsonify({"error": "Nieprawidłowy numer pozycji"}), 400

    rec_coords = np.array([[a["x"], a["y"], a["z"]] for a in receptor_atoms])
    return jsonify(_analyze_pose(receptor_atoms, rec_coords, models[pose_idx]))


SCREEN_MAX_LIB = 500  # safety cap for a laptop


@app.route("/api/upload_library", methods=["POST"])
def upload_library():
    job_id = request.form.get("job_id")
    if not job_id:
        return jsonify({"error": "Brak job_id"}), 400
    f = request.files.get("file")
    if not f or f.filename == "":
        return jsonify({"error": "Nie wybrano pliku biblioteki"}), 400

    ext = os.path.splitext(f.filename)[1].lower()
    if ext not in (".smi", ".smiles", ".txt", ".sdf"):
        return jsonify({"error": "Obsługiwane formaty biblioteki: .smi, .txt, .sdf"}), 400

    try:
        entries = screening.parse_library(f.read(), f.filename)
    except Exception as e:
        return jsonify({"error": f"Błąd wczytywania biblioteki: {e}"}), 400

    if not entries:
        return jsonify({"error": "Nie znaleziono cząsteczek w pliku"}), 400

    truncated = False
    if len(entries) > SCREEN_MAX_LIB:
        entries = entries[:SCREEN_MAX_LIB]
        truncated = True

    with open(job_path(job_id, "library.json"), "w", encoding="utf-8") as fh:
        _json.dump(entries, fh)

    return jsonify({"ok": True, "count": len(entries), "truncated": truncated,
                    "max": SCREEN_MAX_LIB})


@app.route("/api/fetch_library", methods=["POST"])
def fetch_library():
    data = request.get_json(force=True)
    job_id = data.get("job_id")
    if not job_id:
        return jsonify({"error": "Brak job_id"}), 400
    if not os.path.isdir(job_path(job_id)):
        return jsonify({"error": "Najpierw wgraj receptor"}), 400

    source = data.get("source", "chembl")
    try:
        limit = int(data.get("limit", 100))
    except ValueError:
        limit = 100
    name_contains = (data.get("name_contains") or "").strip() or None
    try:
        max_mw = float(data.get("max_mw", 600))
    except ValueError:
        max_mw = 600.0

    try:
        if source == "chembl":
            entries, meta = library_sources.fetch_chembl_approved(
                limit=limit, name_contains=name_contains, max_mw=max_mw)
        else:
            return jsonify({"error": f"Nieznane źródło: {source}"}), 400
    except Exception as e:
        return jsonify({"error": f"Błąd pobierania z bazy: {e}"}), 502

    if not entries:
        return jsonify({"error": "Baza nie zwróciła żadnych związków dla tych kryteriów"}), 404

    with open(job_path(job_id, "library.json"), "w", encoding="utf-8") as fh:
        _json.dump(entries, fh)

    return jsonify({"ok": True, "count": len(entries), "source": source, "meta": meta})


@app.route("/api/screen", methods=["POST"])
def screen():
    data = request.get_json(force=True)
    job_id = data.get("job_id")
    if not job_id:
        return jsonify({"error": "Brak job_id"}), 400

    jdir = job_path(job_id)
    receptor = os.path.join(jdir, "receptor.pdbqt")
    lib_path = os.path.join(jdir, "library.json")
    if not os.path.exists(receptor):
        return jsonify({"error": "Brak przygotowanego receptora"}), 400
    if not os.path.exists(lib_path):
        return jsonify({"error": "Najpierw wgraj bibliotekę"}), 400

    try:
        box = {k: float(data[k]) for k in ("center_x", "center_y", "center_z",
                                           "size_x", "size_y", "size_z")}
        exhaustiveness = max(1, min(int(data.get("exhaustiveness", 4)), 32))
    except (KeyError, ValueError):
        return jsonify({"error": "Nieprawidłowe parametry siatki"}), 400

    # persist the box so re-docking uses the *same* grid as the screen (else the
    # mean±sd comparison would mix two different search spaces)
    with open(os.path.join(jdir, "screen_box.json"), "w", encoding="utf-8") as fh:
        _json.dump(box, fh)

    with open(lib_path, encoding="utf-8") as fh:
        entries = _json.load(fh)

    with open(receptor) as fh:
        receptor_atoms = _parse_pdbqt_atoms(fh.read())
    rec_coords = np.array([[a["x"], a["y"], a["z"]] for a in receptor_atoms])

    SCREEN_JOBS[job_id] = {"status": "running", "done": 0, "total": len(entries),
                           "results": [], "log": "", "cancel": False}

    def worker():
        info = SCREEN_JOBS[job_id]
        for i, entry in enumerate(entries):
            if info["cancel"]:
                info["status"] = "cancelled"
                return
            lig_pdbqt = os.path.join(jdir, f"screen_{i}.pdbqt")
            out_pdbqt = os.path.join(jdir, f"screen_{i}_out.pdbqt")
            ok, err, smiles = screening.prep_to_pdbqt(entry, lig_pdbqt)
            if not ok:
                info["results"].append({"index": i, "name": entry["name"],
                                        "smiles": smiles, "error": err or "prep failed"})
                info["done"] = i + 1
                continue
            cmd = [
                VINA_EXE, "--receptor", receptor, "--ligand", lig_pdbqt,
                "--center_x", str(box["center_x"]), "--center_y", str(box["center_y"]),
                "--center_z", str(box["center_z"]), "--size_x", str(box["size_x"]),
                "--size_y", str(box["size_y"]), "--size_z", str(box["size_z"]),
                "--exhaustiveness", str(exhaustiveness), "--num_modes", "5",
                "--out", out_pdbqt,
            ]
            try:
                subprocess.run(cmd, cwd=jdir, stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL, timeout=600)
            except Exception as e:  # noqa: BLE001
                info["results"].append({"index": i, "name": entry["name"],
                                        "smiles": smiles, "error": str(e)})
                info["done"] = i + 1
                continue

            res = {"index": i, "name": entry["name"], "smiles": smiles}
            if os.path.exists(out_pdbqt):
                with open(out_pdbqt) as fh:
                    models = _split_models(fh.read())
                aff = None
                for line in models[0].splitlines() if models else []:
                    m = re.match(r"REMARK VINA RESULT:\s+(-?\d+\.?\d*)", line)
                    if m:
                        aff = float(m.group(1))
                        break
                res["affinity"] = aff
                if aff is None:
                    res["error"] = "dokowanie nie zwróciło score"
                if models:
                    prof = _analyze_pose(receptor_atoms, rec_coords, models[0])
                    res["n_hbond"] = len(prof["hbonds"])
                    res["n_salt"] = len(prof["salt_bridges"])
                    res["n_pi"] = len(prof["pi_stacking"])
                    res["n_hydrophobic"] = len(prof["hydrophobic"])
            else:
                res["error"] = "brak wyniku dokowania"
            info["results"].append(res)
            info["done"] = i + 1

        info["status"] = "done"

    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"ok": True, "total": len(entries)})


@app.route("/api/screen_status/<job_id>")
def screen_status(job_id):
    info = SCREEN_JOBS.get(job_id)
    if not info:
        return jsonify({"status": "unknown"})
    return jsonify({"status": info["status"], "done": info["done"], "total": info["total"]})


@app.route("/api/screen_cancel/<job_id>", methods=["POST"])
def screen_cancel(job_id):
    info = SCREEN_JOBS.get(job_id)
    if info:
        info["cancel"] = True
    return jsonify({"ok": True})


@app.route("/api/screen_results/<job_id>")
def screen_results(job_id):
    info = SCREEN_JOBS.get(job_id)
    if not info:
        return jsonify({"error": "Brak wyników screeningu"}), 404
    scored = [r for r in info["results"] if r.get("affinity") is not None]
    failed = [r for r in info["results"] if r.get("affinity") is None]
    scored.sort(key=lambda r: r["affinity"])
    for rank, r in enumerate(scored, 1):
        r["rank"] = rank
    return jsonify({"status": info["status"], "ranked": scored, "failed": failed})


def _vina_best_affinity(out_path):
    if not os.path.exists(out_path):
        return None
    with open(out_path) as fh:
        for line in fh:
            m = re.match(r"REMARK VINA RESULT:\s+(-?\d+\.?\d*)", line)
            if m:
                return float(m.group(1))
    return None


@app.route("/api/redock/<job_id>", methods=["POST"])
def redock(job_id):
    data = request.get_json(force=True)
    info = SCREEN_JOBS.get(job_id)
    if not info:
        return jsonify({"error": "Brak wyników screeningu do re-dockingu"}), 400

    jdir = job_path(job_id)
    receptor = os.path.join(jdir, "receptor.pdbqt")
    if not os.path.exists(receptor):
        return jsonify({"error": "Brak receptora"}), 400

    # always re-dock in the SAME box the screen used (persisted at screen time);
    # fall back to the request box only if the persisted one is missing
    box_path = os.path.join(jdir, "screen_box.json")
    try:
        if os.path.exists(box_path):
            with open(box_path, encoding="utf-8") as fh:
                box = _json.load(fh)
        else:
            box = {k: float(data[k]) for k in ("center_x", "center_y", "center_z",
                                               "size_x", "size_y", "size_z")}
        top_n = max(1, min(int(data.get("top_n", 5)), 25))
        exhaustiveness = max(1, min(int(data.get("exhaustiveness", 16)), 64))
        n_seeds = max(1, min(int(data.get("n_seeds", 3)), 10))
    except (KeyError, ValueError):
        return jsonify({"error": "Nieprawidłowe parametry re-dockingu"}), 400

    scored = sorted([r for r in info["results"] if r.get("affinity") is not None],
                    key=lambda r: r["affinity"])[:top_n]
    if not scored:
        return jsonify({"error": "Brak zadokowanych związków"}), 400

    rd = {"status": "running", "done": 0, "total": len(scored), "results": [],
          "params": {"exhaustiveness": exhaustiveness, "n_seeds": n_seeds}}
    info["redock"] = rd

    def worker():
        for hit in scored:
            idx = hit["index"]
            lig = os.path.join(jdir, f"screen_{idx}.pdbqt")
            if not os.path.exists(lig):
                rd["done"] += 1
                continue
            affinities = []
            best_aff, best_pose = None, None
            for seed in range(1, n_seeds + 1):
                out = os.path.join(jdir, f"redock_{idx}_s{seed}.pdbqt")
                cmd = [
                    VINA_EXE, "--receptor", receptor, "--ligand", lig,
                    "--center_x", str(box["center_x"]), "--center_y", str(box["center_y"]),
                    "--center_z", str(box["center_z"]), "--size_x", str(box["size_x"]),
                    "--size_y", str(box["size_y"]), "--size_z", str(box["size_z"]),
                    "--exhaustiveness", str(exhaustiveness), "--num_modes", "3",
                    "--seed", str(seed), "--out", out,
                ]
                try:
                    subprocess.run(cmd, cwd=jdir, stdout=subprocess.DEVNULL,
                                   stderr=subprocess.DEVNULL, timeout=900)
                except Exception:  # noqa: BLE001
                    continue
                aff = _vina_best_affinity(out)
                if aff is not None:
                    affinities.append(aff)
                    if best_aff is None or aff < best_aff:
                        best_aff, best_pose = aff, out

            entry = {"index": idx, "name": hit["name"],
                     "screen_affinity": round(hit["affinity"], 2)}
            if affinities:
                arr = np.array(affinities)
                mean, sd = float(arr.mean()), float(arr.std())
                entry.update({
                    "mean": round(mean, 2), "sd": round(sd, 2),
                    "min": round(float(arr.min()), 2), "n": len(affinities),
                    "verdict": ("stabilny" if sd <= 0.5 else
                                "zmienny" if sd > 1.0 else "umiarkowany"),
                })
                # refine the displayed pose: overwrite the screening pose with the best seed
                if best_pose:
                    shutil.copy(best_pose, os.path.join(jdir, f"screen_{idx}_out.pdbqt"))
            else:
                entry["error"] = "re-docking nie zwrócił wyniku"
            rd["results"].append(entry)
            rd["done"] += 1
        rd["status"] = "done"

    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"ok": True, "total": len(scored)})


@app.route("/api/redock_status/<job_id>")
def redock_status(job_id):
    info = SCREEN_JOBS.get(job_id)
    if not info or "redock" not in info:
        return jsonify({"status": "unknown"})
    rd = info["redock"]
    return jsonify({"status": rd["status"], "done": rd["done"], "total": rd["total"],
                    "results": rd["results"], "params": rd.get("params", {})})


@app.route("/api/novelty/<job_id>", methods=["POST"])
def novelty_check(job_id):
    info = SCREEN_JOBS.get(job_id)
    if not info:
        return jsonify({"error": "Brak wyników screeningu do oceny"}), 400
    hits = [r for r in info["results"] if r.get("affinity") is not None]
    if not hits:
        return jsonify({"error": "Brak zadokowanych związków"}), 400

    nov = {"status": "running", "done": 0, "total": len(hits), "results": {}}
    info["novelty"] = nov

    def worker():
        def progress(done, total):
            nov["done"] = done
        nov["results"] = novelty.annotate_hits(hits, progress=progress)
        nov["status"] = "done"

    threading.Thread(target=worker, daemon=True).start()
    return jsonify({"ok": True, "total": len(hits)})


@app.route("/api/novelty_status/<job_id>")
def novelty_status(job_id):
    info = SCREEN_JOBS.get(job_id)
    if not info or "novelty" not in info:
        return jsonify({"status": "unknown"})
    nov = info["novelty"]
    return jsonify({"status": nov["status"], "done": nov["done"],
                    "total": nov["total"], "results": nov["results"]})


@app.route("/api/screen_select/<job_id>/<int:index>", methods=["POST"])
def screen_select(job_id, index):
    src = job_path(job_id, f"screen_{index}_out.pdbqt")
    if not os.path.exists(src):
        return jsonify({"error": "Brak pozy dla tego związku"}), 404
    shutil.copy(src, job_path(job_id, "out.pdbqt"))
    return jsonify({"ok": True})


@app.route("/api/file/<job_id>/<path:filename>")
def get_file(job_id, filename):
    safe_name = os.path.basename(filename)
    return send_from_directory(job_path(job_id), safe_name)


if __name__ == "__main__":
    app.run(debug=True, port=5050)
