import os
import subprocess
import pandas as pd


def run_p2rank(protein_pdb, output_dir):
    if os.path.exists(output_dir):
        return
    os.makedirs(output_dir, exist_ok=True)
    # p2rank predict -f <protein_pdb> -o <output_dir>
    command = [
        '/home/yifei/AI4Science/tools/p2rank_2.3/prank','predict',
        '-f', protein_pdb,
        '-o', output_dir
    ]
    subprocess.run(command)#, capture_output=True)


def detect_pocket(protein_name: str, protein_pdb_path: str, p2rank_out_dir: str, return_first: bool=False) -> str:
    run_p2rank(protein_pdb_path, p2rank_out_dir)
    # 读取p2rank结果
    p2rank_csv = f'{p2rank_out_dir}/{protein_name}.pdb_predictions.csv'
    df = pd.read_csv(p2rank_csv)
    df.rename(columns={'name     ': 'name', ' residue_ids': 'residue_ids'}, inplace=True)
    df = df[["name", "residue_ids"]]

    if return_first:
        return df.iloc[0]['residue_ids'].strip()
    
    lines = ["name, residue_ids"]
    for _, row in df.iterrows():
        lines.append(f"{row['name']},{row['residue_ids']}")
    result_str = "\n".join(lines)
    return result_str