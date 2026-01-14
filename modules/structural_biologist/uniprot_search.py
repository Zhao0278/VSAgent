import json
from typing import List, Dict, Tuple
from utils.request_tools import safe_request



def search_uniprot_info(entity_name):
    # example: https://rest.uniprot.org/uniprotkb/search?query=PAR1%20AND%20human&format=tsv&fields=accession,id,xref_pdb,ft_topo_dom,ft_transmem,sequence
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": f"{entity_name.replace(' ', '+')} AND human AND database:pdb",
        # "format": "tsv",
        "fields": "accession,id,xref_pdb,ft_topo_dom,ft_transmem,sequence"
    }
    headers = {
        "User-Agent": "python-requests/2.x"  # 很重要，有些 API 拒绝没有 UA 的请求
    }
    search_result = safe_request(url, params=params, headers=headers, timeout=30)
    search_result_top_info = json.loads(search_result)['results'][0] # 取 top1
    useful_info = {}

    # 关联pdb
    pdb_infos = search_result_top_info['uniProtKBCrossReferences']
    pdb_list = [info['id'] for info in pdb_infos]
    
    # 结构信息
    structure_infos = []
    for feature in search_result_top_info['features']:
        res_start = feature['location']['start']['value']
        res_end = feature['location']['end']['value']
        info = f"{feature['type']}\t{res_start}-{res_end}\t{feature['description']}"
        structure_infos.append(info)
    structure_infos_str = "\n".join(structure_infos)
    
    useful_info = {
        "uniprot id": search_result_top_info['primaryAccession'],
        "name": search_result_top_info['uniProtkbId'],
        "sequence": search_result_top_info['sequence']['value'],
        "pdb list": pdb_list,
        "structure info": structure_infos_str,
    }
    return useful_info



def search_uniprot(protein_name: str, max_pdb_num: str=12) -> Tuple[list, str, str]:
    # 按名字搜索uniprot id返回信息
    uniprot_info = search_uniprot_info(protein_name)
    pdb_list = uniprot_info['pdb list'][:max_pdb_num]
    sequence = uniprot_info['sequence']
    structure_info = uniprot_info['structure info']
    return pdb_list, sequence, structure_info