import os
import re
import json
from typing import List, Dict, Tuple
from bs4 import BeautifulSoup
from Bio import Entrez
import urllib.parse

from utils.request_tools import safe_request, safe_fetch


def norm(x):
        return " ".join(x.replace("_", " ").replace("-", " ").replace("+", " ").split())


def build_query(protein):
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


def pubmed_search(term: str, retmax: int = 20) -> List[str]:
    """
    Use NCBI ESearch to find PMIDs for a query term.
    Returns list of PMIDs (strings).
    """
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {
        "db": "pubmed",
        "term": term,
        "retmode": "json",
        "retmax": retmax,
        "email": os.getenv("EMAIL")
    }
    ncbi_key = os.getenv("NCBI_API_KEY")
    if ncbi_key:
        params["api_key"] = ncbi_key
    txt = safe_request(base, params=params)
    js = json.loads(txt)
    idlist = js.get("esearchresult", {}).get("idlist", [])
    return idlist


def pubmed_fetch_abstracts(pmids: List[str]) -> Dict[str, Dict]:
    """
    Use EFetch to retrieve abstracts and metadata for a list of PMIDs.
    Returns a dict: pmid -> {title, abstract, journal, year, xml_raw}
    """
    if not pmids:
        return {}
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    params = {
        "db": "pubmed",
        "rettype": "abstract",
        "retmode": "xml",
        "id": ",".join(pmids),
        "email": os.getenv("EMAIL")
    }
    ncbi_key = os.getenv("NCBI_API_KEY")
    if ncbi_key:
        params["api_key"] = ncbi_key
    txt = safe_request(base, params=params)
    soup = BeautifulSoup(txt, "lxml")
    records = {}
    for art in soup.find_all("pubmedarticle"):
        pmid = art.find("pmid").text.strip()
        title_tag = art.find("articletitle")
        title = title_tag.text.strip() if title_tag else ""
        abstract_text = ""
        abs_tag = art.find("abstract")
        if abs_tag:
            # join abstract text from multiple sections if present
            pieces = [p.text.strip() for p in abs_tag.find_all("abstracttext")]
            abstract_text = "\n".join(pieces)
        journal = art.find("journal")
        journal_title = journal.find("title").text.strip() if journal and journal.find("title") else ""
        year_tag = art.find("pubdate")
        year = ""
        if year_tag and year_tag.find("year"):
            year = year_tag.find("year").text.strip()
        records[pmid] = {
            "title": title,
            "abstract": abstract_text,
            "journal": journal_title,
            "year": year,
            "xml": str(art)
        }
    return records


def fetch_fulltext_from_pmc(pmid):
    """根据 PubMed ID 获取对应的 PMC 全文（如果有）"""
    Entrez.email = os.getenv("EMAIL")
    try:
        # 先查找 PMC ID
        handle = safe_fetch(Entrez.efetch, dbfrom="pubmed", db="pmc", id=pmid, linkname="pubmed_pmc")
        record = Entrez.read(handle)
        if not record[0]["LinkSetDb"]:
            return None  # 无全文
        pmc_id = record[0]["LinkSetDb"][0]["Link"][0]["Id"]

        # 抓取 PMC XML 全文
        handle = safe_fetch(Entrez.efetch, db="pmc", id=pmc_id, rettype="full", retmode="xml")
        xml_data = handle.read()
        soup = BeautifulSoup(xml_data, "lxml-xml")

        # 拼接正文所有段落
        paragraphs = [p.get_text(" ", strip=True) for p in soup.find_all("p")]
        full_text = "\n".join(paragraphs)
        return full_text if len(full_text) > 200 else None
    except Exception as e:
        return None


def build_and_query_rag(protein_name: str):
    q = build_query(protein_name)
    q = " ".join(q.split())  # 清理多余空格
    print("Searching PubMed for:", q)
    pmids = pubmed_search(q, retmax=100)
    print("Found PMIDs:", pmids)
    full_text_list = None
    if pmids:
        # 2) Fetch abstracts
        records = pubmed_fetch_abstracts(pmids)

        # 3) Fetch Full text, Create passages and collect mapping
        full_text_list = []  # list of (pmid, full_text)
        for pmid, rec in records.items():
            full_text = fetch_fulltext_from_pmc(pmid)
            if not full_text:
                # 若没有全文，退回使用摘要
                full_text = rec.get("title", "") + "\n" + rec.get("abstract", "")
                print(f"[Warning] No PMC full text for PMID {pmid}, using abstract.")
            full_text_list.append((pmid, full_text))
        print(f"Generated {len(full_text_list)} full texts / abstracts from {len(records)} records.")
    return full_text_list
