import os
from rdkit import Chem
from rdkit.Chem import AllChem
from utils.request_tools import safe_request_short


def search_pubchem_ligand_smiles(name: str):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/IsomericSMILES/JSON"
    try:
        r = safe_request_short(url, return_ori_r=True)
        data = r.json()
        return data['PropertyTable']['Properties'][0]['SMILES']
    except Exception as exc:
        print("Error:", exc)
        return None

def search_chembl_ligand_smiles(name):
    try:
        from chembl_webresource_client.new_client import new_client
        molecule = new_client.molecule
        res = molecule.filter(pref_name__iexact=name)  # 精确匹配首选名
        results = list(res)
        if not results:
            return None

        mol = results[0]
        smiles = mol.get("molecule_structures", {}).get("canonical_smiles", None)
        print(f"[Info] Found: {mol.get('pref_name')} (ChEMBL ID: {mol.get('molecule_chembl_id')})")
        print(f"[SMILES] {smiles}")
        return smiles
    except Exception as exc:
        print("Error:", exc)
        return None


def search_pdb_ligand_smiles(name: str):
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{name.upper()}"
    try:
        r = safe_request_short(url, return_ori_r=True)
        data = r.json()
        return data.get("pdbx_ideal_coordinates_smiles_canonical")
    except Exception as exc:
        print("Error:", exc)
        return None


def get_pdb_from_smiles(smiles, output_path, add_H=True):
    if os.path.exists(output_path):
        return
    mol = Chem.MolFromSmiles(smiles)
    try:
        Chem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ADJUSTHS)
    except:
        pass
    if add_H:
        mol = Chem.AddHs(mol)  
    AllChem.EmbedMolecule(mol, AllChem.ETKDG())  
    Chem.MolToPDBFile(mol, output_path)  


def get_critical_ligand_smiles(name: str) -> str:
    # 根据小分子名字，构建pdb文件
    name = name.strip()

    # 1. 从数据库搜索
    # smiles_3 = []
    for fn in [search_pubchem_ligand_smiles, search_chembl_ligand_smiles, search_pdb_ligand_smiles]:
        smiles = fn(name)
        if smiles:
            print(f"✅ Found SMILES from {fn.__name__}: {smiles}")
            return smiles
    return None


def prepare_critical_ligand_pdb(name: str, output_dir: str) -> str:
    os.makedirs(output_dir, exist_ok=True)
    smiles = get_critical_ligand_smiles(name)   # 先获取smiles
    output_path = f"{output_dir}/{name.replace(' ', '_')}.pdb"
    get_pdb_from_smiles(smiles, output_path)
    return smiles, output_path
    # return output_path

