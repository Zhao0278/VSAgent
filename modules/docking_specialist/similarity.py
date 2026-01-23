from rdkit import Chem, DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator


def tanimoto(smiles1, smiles2):
    m1 = Chem.MolFromSmiles(smiles1)
    m2 = Chem.MolFromSmiles(smiles2)

    gen = GetMorganGenerator(radius=2, fpSize=2048)
    fp1 = gen.GetFingerprint(m1)
    fp2 = gen.GetFingerprint(m2)

    return DataStructs.TanimotoSimilarity(fp1, fp2)


def rank_by_structure_similarity(ligand_name_list: list, smiles_list: str, critical_ligand_smiles: str, sort: bool = False) -> list[dict]:
    # 按结构相似度从大到小排序
    similarity_list = []
    for ligand_name, smiles in zip(ligand_name_list, smiles_list):
        similarity = tanimoto(critical_ligand_smiles, smiles)
        similarity_list.append({
            'drug_name': ligand_name,
            'similarity': similarity,
        })
    if sort:
        sorted_similarity_list = sorted(similarity_list, key=lambda x: x["similarity"], reverse=True)
        return sorted_similarity_list
    return similarity_list