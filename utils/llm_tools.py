import yaml
import os
import json
from openai import OpenAI


def load_prompts(path="prompts.yaml"):
    with open(path, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)


def llm(messages: list[dict], is_json: bool=True) -> str:
    client = OpenAI(
        base_url=os.getenv("OPENAI_URL"),
        api_key=os.getenv("OPENAI_API_KEY"),
    )
    response = client.chat.completions.create(
        model=os.getenv("CHAT_MODEL"),
        messages=messages,
        temperature=0,  # 保证稳定
        response_format={"type": "json_object"} if is_json else None
    )
    result = response.choices[0].message.content
    if is_json:
        result = json.loads(result)
    print(result)
    return result