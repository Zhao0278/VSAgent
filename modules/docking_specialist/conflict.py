import os
import numpy as np
from rdkit import Chem
from Bio.PDB import PDBParser
from scipy.spatial import distance_matrix



def get_coords_from_ligand(file_path):
    """
    同时支持 pdbqt 和 sdf 格式的坐标提取
    """
    ext = os.path.splitext(file_path)[-1].lower()

    # --- 处理 PDBQT (使用 Biopython) ---
    if ext == '.pdbqt':
        parser = PDBParser(QUIET=True)
        try:
            structure = parser.get_structure("ligand", file_path)
            # 过滤掉 H 原子的坐标（如果你只需要重原子）
            coords = np.array([atom.coord for atom in structure.get_atoms() if atom.element != 'H'])
            return coords
        except Exception as e:
            print(f"PDBQT 解析失败: {e}")
            return None

    # --- 处理 SDF (使用 RDKit) ---
    elif ext == '.sdf':
        # 必须设置 sanitize=False 以防止 Vina 导出的 N 价键错误导致读取返回 None
        suppl = Chem.SDMolSupplier(file_path, sanitize=False, removeHs=False)
        if len(suppl) == 0 or suppl[0] is None:
            print(f"SDF 读取失败: {file_path}")
            return None
        
        mol = suppl[0]
        try:
            # 更新属性缓存但不进行严格校验
            mol.UpdatePropertyCache(strict=False)
            conf = mol.GetConformer()
            
            # 提取非氢原子坐标
            coords = []
            for i, atom in enumerate(mol.GetAtoms()):
                if atom.GetSymbol() != 'H':
                    pos = conf.GetAtomPosition(i)
                    coords.append([pos.x, pos.y, pos.z])
            
            return np.array(coords)
        except Exception as e:
            print(f"SDF 坐标提取失败: {e}")
            return None

    else:
        print(f"不支持的文件格式: {ext}")
        return None
    

def get_coords_from_pdbqt(pdbqt_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("ligand", pdbqt_path)
    coords = np.array([atom.coord for atom in structure.get_atoms()])
    return coords

def ligand_region_mask(ref_coords, margin=4.0):
    center = np.mean(ref_coords, axis=0)
    return center, margin

def compute_blocking_score(ref_coords, cand_coords, radius=4.0):
    dmat = distance_matrix(ref_coords, cand_coords)
    close_contacts = np.sum(dmat < radius)
    total = cand_coords.shape[0]
    blocking_ratio = close_contacts / total
    return blocking_ratio

def blocking_score(ref_coords, cand_coords, radius=4.0):
    center_ref = np.mean(ref_coords, axis=0)
    center_cand = np.mean(cand_coords, axis=0)
    overlap = compute_blocking_score(ref_coords, cand_coords, radius)
    dist = np.linalg.norm(center_ref - center_cand)
    score = overlap * np.exp(-dist / 5)
    return score, overlap, dist


def evaluate_blocking_effect(ref_ligand_pdbqt, candidate_list, radius=4.0, sort=True):
    ref_coords = get_coords_from_pdbqt(ref_ligand_pdbqt)
    results = []

    for cand_path in candidate_list:
        cand_coords = get_coords_from_ligand(cand_path)
        score, overlap, dist = blocking_score(ref_coords, cand_coords, radius)
        results.append({
            "file": cand_path,
            "blocking_score": round(score, 3),
            # "overlap_ratio": round(overlap, 3),
            # "center_distance": round(dist, 3),
        })
    
    if sort:
        results.sort(key=lambda x: x["blocking_score"], reverse=True)
    return results


def compute_conflict_scores(ref_pdbqt_path: str, candidate_paths: list, sort: bool=True) -> list[dict]:
    results = evaluate_blocking_effect(ref_pdbqt_path, candidate_paths, sort)
    return results