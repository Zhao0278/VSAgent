import json
from utils.request_tools import safe_request
from modules.pathologist_modules.pubmed_search import pubmed_fetch_abstracts



def get_pdb_structure_info(pdb_id):
    # Ref: https://data.rcsb.org/#data-api
    entry_url = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    response = safe_request(entry_url)
    entry_info = json.loads(response)
    try:
        # 标题
        struct_title = entry_info['struct']['title']
        # 文献
        # paper_title = entry_info['rcsb_primary_citation']['title']
        paper_pmid = entry_info['rcsb_primary_citation']['pdbx_database_id_pub_med']
        paper_info = pubmed_fetch_abstracts([str(paper_pmid)])[str(paper_pmid)]
    except:
        struct_title = None
        paper_info = None
    # 实体数量
    identifiers = entry_info['rcsb_entry_container_identifiers']
    polymer_entity_ids = identifiers['polymer_entity_ids'] if 'polymer_entity_ids' in identifiers.keys() else []
    nonpolymer_entity_ids = identifiers['non_polymer_entity_ids'] if 'non_polymer_entity_ids' in identifiers.keys() else []
    branched_entity_ids = identifiers['branched_entity_ids'] if 'branched_entity_ids' in identifiers.keys() else []

    # 太多实体的话，排除
    if len(polymer_entity_ids) + len(nonpolymer_entity_ids) + len(branched_entity_ids) > 10:
        return None

    # 实体内部信息
    entity_descriptions = []
    for id in polymer_entity_ids:
        entity_url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{id}"
        response = safe_request(entity_url)
        entity_info = json.loads(response)
        description = entity_info['rcsb_polymer_entity']['pdbx_description']
        entity_descriptions.append(description)
    for id in nonpolymer_entity_ids:
        entity_url = f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/{id}"
        response = safe_request(entity_url)
        entity_info = json.loads(response)
        description = entity_info['rcsb_nonpolymer_entity']['pdbx_description']
        entity_descriptions.append(description)
    for id in branched_entity_ids:
        entity_url = f"https://data.rcsb.org/rest/v1/core/branched_entity/{pdb_id}/{id}"
        response = safe_request(entity_url)
        entity_info = json.loads(response)
        description = entity_info['rcsb_branched_entity']['pdbx_description']
        entity_descriptions.append(description)

    res_info = {
        "pdb_id": pdb_id,
        "struct_title": struct_title,
        "citation_info": paper_info,
        "included_entity_names": entity_descriptions
    }
    return res_info




def get_info_by_pdb_ids(pdb_ids: list) -> str:
    # 获取rcsdb中pdb id的信息
    pdb_infos = []
    for id in pdb_ids:
        pdb_info = get_pdb_structure_info(id)
        if pdb_info:
            pdb_infos.append(pdb_info)
    return json.dumps(pdb_infos)