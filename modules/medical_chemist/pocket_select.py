from utils.llm_tools import llm


def select_pocket(prompts, purpose: str, structure_info: str, p2rank_result: str) -> dict:
    # 从p2rank结果中推测最适合的口袋
    pocket_select_messages=[
        {"role": "system", "content": prompts['pocket_select']},
        {"role": "system", "content": purpose},
        {"role": "system", "content": structure_info},
        {"role": "user", "content": p2rank_result}
    ]
    pocket_select_result = llm(pocket_select_messages)
    return pocket_select_result