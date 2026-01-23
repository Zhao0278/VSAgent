import numpy as np
import pandas as pd
import os
import subprocess
import glob
from Bio.PDB import PDBParser
from tqdm import tqdm
import tempfile
import pickle
from rdkit import Chem
from rdkit.Chem import Descriptors
import sys
import re
from collections import defaultdict



def fix_pdbqt_atom_type_from_lines(lines, with_elec=True):
    fixed_lines = []
    halogens = {"CL": "Cl", "BR": "Br", "I": "I", "F": "F"}
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            atom_name = line[12:16].strip().upper()
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            atom_type = line.split()[-1].strip()

            # 判断是否是被截断的卤素（如 BR -> B）
            elec = "+0.000" if with_elec else "      "
            surfix = '\n'  if with_elec else ""
            if atom_type == "B" and ("BR" in atom_name or "BR" in element):
                line = line[:70] + f"{elec} Br{surfix}"
            elif atom_type == "C" and "CL" in atom_name:
                line = line[:70] + f"{elec} Cl{surfix}"
            elif atom_type == "I" and not atom_name.startswith("I"):
                line = line[:70] + f"{elec} I{surfix}"
        fixed_lines.append(line)
    return fixed_lines


def fix_pdbqt_atom_type(input_file, output_file=None):
    if not os.path.exists(input_file):
        return
    if output_file is None:
        output_file = input_file  # 原地覆盖

    # 修复 pdbqt 文件中错误的原子类型（如 B → Br）
    with open(input_file, "r") as f:
        lines = f.readlines()
    fixed_lines = fix_pdbqt_atom_type_from_lines(lines)

    with open(output_file, "w") as f:
        f.writelines(fixed_lines)


def get_molecular_weight(sdf_file):
    try:
        suppl = Chem.SDMolSupplier(sdf_file)
        mol = suppl[0]
        mw = Descriptors.MolWt(mol)  # 计算分子量
        return mw
    except:
        return None


def strip_model_tags(file_path):
    with open(file_path, "r") as f:
        lines = f.readlines()
    # 去掉 MODEL / ENDMDL 行
    lines = [line for line in lines if not line.startswith("MODEL") and not line.startswith("ENDMDL")]
    with open(file_path, "w") as f:
        f.writelines(lines)


def split_residue_ids(residue_list):
    """
    将类似 ["A_12", "A_9", "C_23", "B_5"] 的列表拆分为：
    keys = ["A", "C", "B"]
    values = [[12, 9], [23], [5]]
    """
    group = defaultdict(list)

    for item in residue_list:
        match = re.match(r"([A-Za-z]+)_(\d+)", item)
        if match:
            chain, num = match.groups()
            group[chain].append(int(num))
        else:
            raise ValueError(f"格式不匹配: {item}")

    # 保留插入顺序（Python 3.7+ 字典有序）
    keys = list(group.keys())
    values = [group[k] for k in keys]
    return keys, values


def get_pocket_box_from_residues(pdb_file, raw_residue_ids, buffer=4.0):
    chain_ids, residue_ids = split_residue_ids(raw_residue_ids)

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_file)

    coords = []
    for model in structure:
        for chain in model:
            for chain_id, residue_ids_one_chain in zip(chain_ids, residue_ids):
                if chain.id == chain_id:
                    for res in chain:
                        if res.id[1] in residue_ids_one_chain:
                            for atom in res.get_atoms():
                                coords.append(atom.coord)

    coords = np.array(coords)
    if len(coords) == 0:
        raise ValueError("No atoms found for the specified residues.")

    center = coords.mean(axis=0)
    min_coords = coords.min(axis=0)
    max_coords = coords.max(axis=0)
    size = max_coords - min_coords + buffer
    return center.tolist(), size.tolist()




# 关键：单个vina任务独立子进程执行
def run_vina_subprocess(protein_file, ligand_file, protein_pdb_ref_file, protein_name, ligand_name, output_dir, raw_resi_list=None):
    print(f'Docking: {protein_name} + {ligand_name}...')
    # os.makedirs(f'{output_dir}/pdbqts', exist_ok=True)
    os.makedirs(f'{output_dir}/pkls', exist_ok=True)
    output_pdbqt = f'{output_dir}/{protein_name}-{ligand_name}_vina_output.pdbqt'
    output_energy_pkl = f'{output_dir}/pkls/{protein_name}-{ligand_name}_energy.pkl'

    
    try:
        # 临时保存 center/size (vina不支持参数传递)
        center, size = get_pocket_box_from_residues(protein_pdb_ref_file, raw_resi_list, buffer=10.0)

        # 把 vina 指令写成python子程序文本
        if not os.path.exists(output_energy_pkl):
            if os.path.exists(output_pdbqt):
                strip_model_tags(output_pdbqt)
                vina_script = f"""
from vina import Vina
v = Vina(sf_name='vina')
v.set_receptor(r'{protein_file}')
v.set_ligand_from_file(r'{output_pdbqt}')
v.compute_vina_maps(center={center}, box_size={size})
energy = v.score()
with open(r'{output_energy_pkl}', 'wb') as f:
    import pickle
    pickle.dump(energy[0], f)
"""
            else:
                strip_model_tags(ligand_file)
                vina_script = f"""
from vina import Vina
v = Vina(sf_name='vina')
v.set_receptor(r'{protein_file}')
v.set_ligand_from_file(r'{ligand_file}')
v.compute_vina_maps(center={center}, box_size={size})
v.dock(exhaustiveness=32, n_poses=20)
v.write_poses(r'{output_pdbqt}', n_poses=1, overwrite=True)
energy = v.score()
with open(r'{output_energy_pkl}', 'wb') as f:
    import pickle
    pickle.dump(energy[0], f)
"""

                # 写入临时脚本
                tmp_py = tempfile.NamedTemporaryFile(delete=False, suffix='.py')
                tmp_py.write(vina_script.encode())
                tmp_py.close()

                # 启动子进程
                # result = subprocess.run(['python' , tmp_py.name], timeout=900)  # 每个任务最多 15 min
                result = subprocess.run([sys.executable , tmp_py.name], timeout=600)  # 每个任务最多 10 min
                os.remove(tmp_py.name)

                # 修正输出的pdbqt
                fix_pdbqt_atom_type(output_pdbqt)

        # 读取结果
        with open(output_energy_pkl, 'rb') as f:
            energy = pickle.load(f)
        # os.remove(output_energy_pkl)
        return energy, output_pdbqt

    except Exception as e:
        print(f"Failed on {protein_name} with {ligand_name}: {str(e)}")
        return None
    


def virtual_screening_vina(protein_pdbqt_paths: list, protein_pdb_paths: list, ligand_pdbqt_paths: list,
                           pocket_resi_ids: list,
                           output_dir: str, 
                           do_sort: bool=True, do_save_csv: bool=True) -> list[dict]:
    
    result_csv = f"{output_dir}/vina_result.csv"
    if os.path.exists(result_csv):
        df = pd.read_csv(result_csv)
        energy_list = df.to_dict(orient="records")
        return energy_list

    os.makedirs(output_dir, exist_ok=True)

    energy_list = []
    for protein_file, protein_pdb_ref_file in zip(protein_pdbqt_paths, protein_pdb_paths):
        # 假设是同一种蛋白，共用一个pocket_resi_ids
        protein_name = protein_file.split('/')[-1].split('.')[0]

        for ligand_file in ligand_pdbqt_paths:
            ligand_name = ligand_file.split('/')[-1].split('.')[0]
            energy, output_pdbqt = run_vina_subprocess(protein_file, ligand_file, protein_pdb_ref_file, protein_name, ligand_name, output_dir, 
                                                       raw_resi_list=pocket_resi_ids)
            energy_list.append({
                'protein': protein_name,
                'ligand': ligand_name,
                'vina energy': energy, 
                'result_pdbqt_path': output_pdbqt
            })

    if do_sort:
        # 按vina energy从小到大排序
        energy_list = sorted(energy_list, key=lambda x: x["vina energy"])

    if do_save_csv:
        result_df = pd.DataFrame(energy_list)
        result_df.to_csv(result_csv, index=False)

    return energy_list