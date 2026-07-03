import os
import requests
import subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation

def download_pdb(pdb_id, output_file):
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    print(f"Downloading {url}...")
    response = requests.get(url)
    if response.status_code == 200:
        with open(output_file, 'wb') as f:
            f.write(response.content)
    else:
        raise Exception(f"Failed to download PDB: {response.status_code}")

def download_ligand(name, output_file):
    print(f"Downloading {name} directly...")
    # Try 3D SDF
    url_3d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/record/SDF/?record_type=3d"
    response = requests.get(url_3d)
    if response.status_code == 200:
        print("Downloaded 3D SDF from PubChem")
        with open(output_file, 'wb') as f:
            f.write(response.content)
    else:
        # Fallback 2D
        url_2d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/record/SDF"
        response2 = requests.get(url_2d)
        if response2.status_code == 200:
            with open(output_file, 'wb') as f:
                f.write(response2.content)
            
            mol = Chem.SDMolSupplier(output_file)[0]
            if mol is None:
                raise Exception("RDKit failed to parse downloaded SDF.")
            mol = Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol, AllChem.ETKDG())
            AllChem.MMFFOptimizeMolecule(mol)
            writer = Chem.SDWriter(output_file)
            writer.write(mol)
            writer.close()
        else:
            raise Exception(f"Failed to download ligand SDF: {response2.status_code}")

def prepare_receptor(pdb_file, out_pdbqt):
    print(f"Preparing receptor {pdb_file} with OpenBabel...")
    from openbabel import pybel
    mol = next(pybel.readfile("pdb", pdb_file))
    mol.addh()
    mol.write("pdbqt", out_pdbqt, overwrite=True, opt={"r": None})
    print(f"Receptor saved to {out_pdbqt}")

def prepare_ligand(sdf_file, out_pdbqt):
    print(f"Preparing ligand {sdf_file}...")
    suppl = Chem.SDMolSupplier(sdf_file, removeHs=False)
    mol = suppl[0]
    if mol is None:
        raise Exception("Failed to read SDF with RDKit.")
    
    mol = Chem.AddHs(mol, addCoords=True)
    
    preparator = MoleculePreparation()
    preparator.prepare(mol)
    pdbqt_string = preparator.write_pdbqt_string()
    
    with open(out_pdbqt, 'w') as f:
        f.write(pdbqt_string)
    print(f"Ligand saved to {out_pdbqt}")

def calculate_grid_box(pdb_file):
    coords = []
    with open(pdb_file, 'r') as f:
        for line in f:
            if line.startswith("ATOM  "):
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append([x, y, z])
    coords = np.array(coords)
    center = coords.mean(axis=0)
    ptp = np.ptp(coords, axis=0) + 15
    return center, ptp

def main():
    os.chdir(r"c:\Users\Laptop\Downloads\autodockvina")
    pdb_id = "5E4G"
    ligand_name = "Stigmasterol"
    
    # We already have 5E4G.pdb, but let's download just in case
    if not os.path.exists(f"{pdb_id}.pdb"):
        download_pdb(pdb_id, f"{pdb_id}.pdb")
    download_ligand(ligand_name, "ligand.sdf")
    
    prepare_receptor(f"{pdb_id}.pdb", f"{pdb_id}_receptor.pdbqt")
    prepare_ligand("ligand.sdf", "ligand.pdbqt")
    
    center, size = calculate_grid_box(f"{pdb_id}.pdb")
    
    with open("config.txt", "w") as f:
        f.write(f"receptor = {pdb_id}_receptor.pdbqt\n")
        f.write(f"ligand = ligand.pdbqt\n")
        f.write(f"center_x = {center[0]:.3f}\n")
        f.write(f"center_y = {center[1]:.3f}\n")
        f.write(f"center_z = {center[2]:.3f}\n")
        f.write(f"size_x = {size[0]:.3f}\n")
        f.write(f"size_y = {size[1]:.3f}\n")
        f.write(f"size_z = {size[2]:.3f}\n")
        f.write("exhaustiveness = 8\n")
        f.write("num_modes = 9\n")
        f.write("energy_range = 3\n")
    print("config.txt generated successfully.")

if __name__ == "__main__":
    main()
