"""Geometric binding-pocket detection (LIGSITE-style).

No external binaries: builds a 3D grid around the receptor, flags grid points
that are buried in protein along multiple scan directions (protein-solvent-
protein, "PSP"), clusters them, and reports ranked pockets with a suggested
docking box. Works on any receptor PDBQT, so it solves "where to dock" on an
unannotated target such as GDF11.
"""

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

WATER_RESN = {"HOH", "WAT", "H2O", "TIP", "TIP3", "DOD"}
# monoatomic ions are not useful as small-molecule box seeds
ION_RESN = {
    "NA", "K", "CL", "BR", "IOD", "F", "MG", "ZN", "MN", "FE", "FE2", "FE3",
    "CA", "CU", "CO", "NI", "CD", "HG", "SO4", "PO4",
}

# 7 LIGSITE scan directions: 3 axes + 4 cube diagonals
SCAN_DIRS = [
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1),
]


def _parse_protein_atoms(pdbqt_text):
    atoms = []
    for line in pdbqt_text.splitlines():
        if line[:6] in ("ATOM  ", "HETATM"):
            resn = line[17:20].strip()
            if resn in WATER_RESN:
                continue
            atype = line.split()[-1] if line.split() else ""
            if atype in ("HD", "H"):
                continue
            try:
                atoms.append({
                    "x": float(line[30:38]), "y": float(line[38:46]), "z": float(line[46:54]),
                    "resn": resn, "resi": line[22:26].strip(), "chain": line[21:22].strip(),
                })
            except ValueError:
                continue
    return atoms


def ligand_seed_pockets(raw_pdb_text):
    """Pockets defined by a bound ligand / cofactor / crystallization agent
    (any non-water, non-ion HETATM group) in the *original* structure. These
    are the empirically best box seeds — e.g. the PG4 cleft on GDF11/5E4G."""
    groups = {}
    for line in raw_pdb_text.splitlines():
        if line[:6] != "HETATM":
            continue
        resn = line[17:20].strip()
        if resn in WATER_RESN or resn in ION_RESN:
            continue
        atype = line.split()[-1] if line.split() else ""
        if atype in ("HD", "H"):
            continue
        try:
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        except ValueError:
            continue
        key = (line[21:22], line[22:26].strip(), resn)
        groups.setdefault(key, []).append(xyz)

    pockets = []
    for (chain, resi, resn), pts in groups.items():
        pts = np.array(pts)
        if len(pts) < 3:
            continue
        center = pts.mean(axis=0)
        ext = pts.max(axis=0) - pts.min(axis=0)
        size = np.clip(ext + 10.0, 16.0, 30.0)
        pockets.append({
            "kind": "ligand",
            "label": f"{resn} {chain}{resi}".strip(),
            "center": {"x": round(float(center[0]), 3),
                       "y": round(float(center[1]), 3),
                       "z": round(float(center[2]), 3)},
            "size": {"x": round(float(size[0]), 1),
                     "y": round(float(size[1]), 1),
                     "z": round(float(size[2]), 1)},
            "n_atoms": int(len(pts)),
        })
    return pockets


def _shift(arr, vec, k):
    """Shift a 3D boolean array by k*vec, filling exposed edges with False."""
    out = np.zeros_like(arr)
    src = [slice(None)] * 3
    dst = [slice(None)] * 3
    for i, v in enumerate(vec):
        s = v * k
        if s > 0:
            dst[i] = slice(s, None)
            src[i] = slice(0, -s)
        elif s < 0:
            dst[i] = slice(0, s)
            src[i] = slice(-s, None)
    out[tuple(dst)] = arr[tuple(src)]
    return out


def detect_pockets(pdbqt_text, spacing=1.0, occupancy_radius=2.0,
                   scan_steps=10, min_psp=5, min_volume=30, margin=6.0,
                   max_pockets=8):
    """Return a list of pockets ranked by volume.

    Each pocket: {rank, score(volume_A3), center{x,y,z}, size{x,y,z},
                  n_points, residues:[...]}.
    """
    atoms = _parse_protein_atoms(pdbqt_text)
    if len(atoms) < 10:
        return []

    coords = np.array([[a["x"], a["y"], a["z"]] for a in atoms])
    lo = coords.min(axis=0) - margin
    hi = coords.max(axis=0) + margin

    # auto-coarsen the grid if it would be too large
    dims = np.ceil((hi - lo) / spacing).astype(int) + 1
    while int(np.prod(dims)) > 6_000_000:
        spacing *= 1.25
        scan_steps = max(4, int(scan_steps / 1.25))
        dims = np.ceil((hi - lo) / spacing).astype(int) + 1

    nx, ny, nz = (int(d) for d in dims)

    # protein occupancy: grid point within occupancy_radius of any atom
    gx = lo[0] + np.arange(nx) * spacing
    gy = lo[1] + np.arange(ny) * spacing
    gz = lo[2] + np.arange(nz) * spacing
    grid_pts = np.stack(np.meshgrid(gx, gy, gz, indexing="ij"), axis=-1).reshape(-1, 3)

    tree = cKDTree(coords)
    nn_dist, _ = tree.query(grid_pts, workers=-1)
    protein = (nn_dist <= occupancy_radius).reshape(nx, ny, nz)

    # buriedness: count scan directions enclosed by protein on both sides
    psp = np.zeros((nx, ny, nz), dtype=np.uint8)
    for d in SCAN_DIRS:
        pos = np.zeros_like(protein)
        neg = np.zeros_like(protein)
        for k in range(1, scan_steps + 1):
            pos |= _shift(protein, d, k)
            neg |= _shift(protein, d, -k)
        psp += (pos & neg).astype(np.uint8)

    pocket_grid = (psp >= min_psp) & (~protein)
    if not pocket_grid.any():
        return []

    # cluster pocket points (26-connectivity)
    labels, n = ndimage.label(pocket_grid, structure=np.ones((3, 3, 3)))
    if n == 0:
        return []

    cell_vol = spacing ** 3
    res_tree = tree  # reuse atom tree for lining residues
    pockets = []
    for lab in range(1, n + 1):
        idx = np.argwhere(labels == lab)
        volume = len(idx) * cell_vol
        if volume < min_volume:
            continue
        world = lo + idx * spacing
        center = world.mean(axis=0)
        ext = world.max(axis=0) - world.min(axis=0)
        size = np.clip(ext + 8.0, 14.0, 30.0)

        # residues lining the pocket (atoms within 4 A of any pocket point)
        nearby = res_tree.query_ball_point(world, r=4.0, workers=-1)
        res_keys = {}
        for hits in nearby:
            for ai in hits:
                a = atoms[ai]
                key = (a["chain"], a["resi"], a["resn"])
                res_keys[key] = True
        residues = [{"chain": c, "resi": ri, "resn": rn} for (c, ri, rn) in res_keys]

        pockets.append({
            "score": round(float(volume), 1),
            "n_points": int(len(idx)),
            "center": {"x": round(float(center[0]), 3),
                       "y": round(float(center[1]), 3),
                       "z": round(float(center[2]), 3)},
            "size": {"x": round(float(size[0]), 1),
                     "y": round(float(size[1]), 1),
                     "z": round(float(size[2]), 1)},
            "residues": residues,
        })

    pockets.sort(key=lambda p: p["score"], reverse=True)
    pockets = pockets[:max_pockets]
    for i, p in enumerate(pockets):
        p["rank"] = i + 1
    return pockets
