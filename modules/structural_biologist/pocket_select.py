from utils.llm_tools import llm


def select_pdb(prompts, purpose: str, pdb_infos: str) -> str:
    # 推测最好的pdb
    pdb_select_messages=[
        {"role": "system", "content": prompts['pdb_select']},
        {"role": "system", "content": purpose},
        {"role": "user", "content": pdb_infos},
    ]
    pdb_select_result = llm(pdb_select_messages)
    return pdb_select_result['selected_pdb_id']
    # return pdb_select_result