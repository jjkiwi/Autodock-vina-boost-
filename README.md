# AutoDock Vina — Web GUI for structure-based virtual screening

A lightweight web interface (Flask + 3Dmol.js) around **AutoDock Vina** that
turns single-ligand docking into a small discovery pipeline: prepare a receptor,
find pockets, screen a compound library, confirm the best hits, and flag which
ones are genuinely novel for a target.

Built as a research tool for hunting **small-molecule modulators of the GDF11
signalling axis** (the bundled example receptor `5E4G` is mature human GDF11),
but it works on any receptor/ligand.

## Features

- **Receptor preparation** — clean a `.pdb` (strip waters/hetero-atoms/alt-locs),
  protonate at a chosen pH (OpenBabel), and fix OpenBabel's carbonyl-protonation
  artefact. Uploaded `.pdbqt` files get the same carbonyl clean-up.
- **Pocket detection** — geometric (LIGSITE-style) pockets plus ligand-seeded
  pockets from any bound ligand/cofactor in the original structure; one click
  sets the docking grid box.
- **Interaction analysis** — directional H-bonds (donor→acceptor with angle
  check), hydrophobic contacts, π–π stacking (parallel/T-shaped) and salt
  bridges, drawn in 3D and listed per pose.
- **Batch screening** — dock a library (`.smi`/`.sdf` or fetched from **ChEMBL**
  approved drugs) into the grid, ranked by affinity + interaction fingerprint.
  Ligands are protonated to pH ~7.4 for consistency with the receptor.
- **Re-docking (confirmation)** — re-dock the top hits at higher exhaustiveness
  over several random seeds and report mean ± SD (stable vs variable).
- **Novelty check** — count PubMed co-mentions of each hit with the target so you
  can focus on compound–target pairs that are not yet described.

## Requirements

- Python 3.10+
- Packages: see `requirements.txt` (`flask numpy scipy rdkit meeko openbabel-wheel`)
- `vina_1.2.7_win.exe` in the project root (bundled). AutoDock Vina runs on CPU.

```bash
pip install -r requirements.txt
```

## Running

```bash
cd webapp
python app.py
```

Then open <http://127.0.0.1:5050>. On Windows you can also use the
`webapp/launch_autodock.bat` launcher.

## Layout

```
webapp/
  app.py               Flask app + docking / screening / re-dock endpoints
  receptor_prep.py     PDB cleaning + pH protonation + PDBQT
  pocket_detection.py  LIGSITE-style + ligand-seeded pocket detection
  screening.py         library parsing, ligand prep, pH-7.4 protonation
  library_sources.py   fetch libraries from ChEMBL REST
  novelty.py           PubMed co-occurrence novelty check
  templates/ static/   frontend (3Dmol.js)
vina_1.2.7_win.exe     AutoDock Vina executable (CPU)
5E4G.pdb, ...          example GDF11 receptor + ligand data
```

## Notes / caveats

Docking scores are approximate and this pipeline is a **hypothesis generator**,
not a source of truth — hits should be validated experimentally. Novelty is a
name-based literature heuristic. GPU docking (Uni-Dock/AutoDock-GPU) and
MD/MM-GBSA refinement are planned but not yet included.

AutoDock Vina: Eberhardt, J., Santos-Martins, D., Tillack, A.F., Forli, S.
*J. Chem. Inf. Model.* (2021).
