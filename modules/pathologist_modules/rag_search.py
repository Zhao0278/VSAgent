import os
import json
import requests
from typing import List, Dict, Tuple
from sentence_transformers import SentenceTransformer
import numpy as np
from openai import OpenAI
import urllib.parse
from utils.llm_tools import llm

# Optional: faiss. If you prefer to use other vector DBs replace this block.
try:
    import faiss
except Exception as e:
    faiss = None
    print("faiss not available. Install faiss-cpu or adapt to another vector store.")


def build_resilient_pubmed_query(protein):
    def norm(x):
        return " ".join(x.replace("_", " ").replace("-", " ").replace("+", " ").split())

    protein = norm(protein)

    # 处理 protein 的各种写法
    protein_block = " OR ".join([
        f'"{protein}"[Title/Abstract]',
        f'"{protein}"[MeSH Terms]',
        f'{protein.replace(" ", "")}[Title/Abstract]',  # MAO B → MAOB
        f'"{protein}"[All Fields]'
    ])

    # pathway / mechanism block
    mech_terms = [
        "mechanism", "pathway", "signaling", "cascade", "activation",
        "regulation", "interaction", "binding", "pocket", "active site"
    ]
    mech_block = " OR ".join([f'"{m}"[Title/Abstract]' for m in mech_terms])

    # 组合
    query = f"({protein_block}) AND ({mech_block}) NOT (review[pt] OR case report[pt])"
    query = " ".join(query.split())

    # URL encode
    encoded = urllib.parse.quote_plus(query, safe="()[]\"")
    full_url = "https://pubmed.ncbi.nlm.nih.gov/?term=" + encoded
    return query


def split_into_passages(text: str, max_tokens: int = 250) -> List[str]:
    """
    Naive passage splitter by sentences aiming for <max_tokens tokens per passage.
    For production use, use a proper tokenizer to control token lengths.
    """
    import nltk
    nltk_dir = os.getenv("NLTK_DIR")
    if not os.path.exists(nltk_dir):
        nltk.download('punkt', download_dir=nltk_dir)
        nltk.download('punkt_tab', download_dir=nltk_dir)
    nltk.data.path.append(nltk_dir)
    from nltk.tokenize import sent_tokenize
    sents = sent_tokenize(text)
    passages, current = [], []
    cur_len = 0
    for s in sents:
        # approximate tokens by words
        toks = len(s.split())
        if cur_len + toks > max_tokens and current:
            passages.append(" ".join(current))
            current = [s]
            cur_len = toks
        else:
            current.append(s)
            cur_len += toks
    if current:
        passages.append(" ".join(current))
    return passages


def embed_texts_openai(texts: List[str], openai_api_key: str) -> List[List[float]]:
    """
    Create embeddings via OpenAI. This function assumes openai package or REST call.
    We implement a simple REST POST to the OpenAI embeddings endpoint for portability.
    """
    import os, json
    if openai_api_key is None or openai_api_key.startswith("<PUT"):
        raise ValueError("OpenAI API key not set. Provide OPENAI_API_KEY env var or set in script.")
    url = "https://api.openai.com/v1/embeddings"
    headers = {"Authorization": f"Bearer {openai_api_key}", "Content-Type": "application/json"}
    payload = {"model": os.getenv("EMBEDDING_MODEL"), "input": texts}
    r = requests.post(url, headers=headers, data=json.dumps(payload), timeout=60)
    r.raise_for_status()
    j = r.json()
    embeddings = [item["embedding"] for item in j["data"]]
    return embeddings

def build_faiss_index(embeddings):
    """
    Build or update a FAISS index (L2 normalized) — simple example.
    """
    import numpy as np
    if faiss is None:
        raise RuntimeError("faiss not installed; install faiss-cpu or replace with another vector DB.")
    arr = np.array(embeddings).astype("float32")
    dim = arr.shape[1]
    # L2 index
    index = faiss.IndexFlatL2(dim)
    index.add(arr)
    return index

def search_index(index, query_emb, k=5):
    import numpy as np
    D, I = index.search(np.array([query_emb]).astype("float32"), k)
    return I[0].tolist(), D[0].tolist()


def get_sentence_embeddings(passages: List[str]) -> np.ndarray:
    """
    Use a local sentence-transformers model to create embeddings.
    Returns np.ndarray of shape (n, dim)
    """
    model = SentenceTransformer(os.getenv("EMBEDDING_MODEL"))
    embeddings = model.encode(passages, convert_to_numpy=True, show_progress_bar=True)
    return embeddings



def generate_prompt(retrieved_passages: List[Tuple[str,str]], 
                    target_protein: str, disease: str) -> str:
    """
    Build a rigorous prompt for the LLM. retrieved_passages is a list of tuples (pmid, passage_text).
    """
    passages_text = ""
    if retrieved_passages:
        for pmid, p in retrieved_passages:
            passages_text += f"[PMID:{pmid}] {p}\\n\\n"
    prompt = f"""You are a careful molecular biologist assistant. Based strictly on the supporting passages below, \
generate a detailed, citation-backed molecular mechanism summary for the protein {target_protein} in the context of {disease}, and design expected drug effects for diseases. \
You should only add facts not present in the passages into 'other_knowledge_by_llm'. For each factual claim include (in parentheses) the supporting PMID(s). \
Structure the output as JSON with fields: target_protein, disease, knowledge{{overview, molecular_event, pocket_discription, structural_change, signaling, physiological_effect, references}}, other_knowledge_by_llm.\n\n\
Supporting passages:\n\n{passages_text}\n\nOUTPUT JSON only."""
    return prompt



def build_and_query_rag(prompts, target_protein: str, disease: str, full_text_list: list, top_k: int = 5):
    if full_text_list:
        # 4) Create embeddings (batching)
        texts = [p for (_, p) in full_text_list]
        embeddings = get_sentence_embeddings(texts)

        # 5) Build FAISS index
        index = build_faiss_index(embeddings)

        # 6) Embed query and search
        query_text = f"{target_protein} {disease} activation mechanism"
        q_emb = get_sentence_embeddings([query_text])[0]
        ids, dists = search_index(index, q_emb, k=top_k)
        retrieved = [(full_text_list[i][0], full_text_list[i][1]) for i in ids]
        print("Top retrieved PMIDs:", [r[0] for r in retrieved])
    else:
        retrieved = None

    # 7) Build prompt and call LLM
    user_prompt = generate_prompt(retrieved, target_protein, disease)
    messages = [
                {"role": "system", "content": prompts['rag_prompt']},
                {"role": "user", "content": user_prompt},
            ],
    out = llm(messages, is_json=True)
    return out