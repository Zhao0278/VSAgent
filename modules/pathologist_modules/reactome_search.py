from utils.request_tools import safe_request
from bs4 import BeautifulSoup


def reactome_search(protein_name, max_reactions=20):
    """在 Reactome 网页搜索中查找与蛋白名匹配的实体。"""
    params = {
        "q": protein_name,
        "species": "Homo sapiens",
        "types": "Reaction",
        "cluster": "true",
    }
    try:
        res = safe_request("https://reactome.org/content/query", params=params, timeout=20)
        soup = BeautifulSoup(res, "html.parser")
        categories = soup.select("div.result-category")
        reactions = []

        for cat in categories:
            title_tag = cat.select_one("h3 a")
            if not title_tag:
                continue
            cat_name = title_tag.get_text(strip=True)

            if cat_name.lower().startswith("reaction"):
                # 找该分类下的每个反应条目
                for div in cat.select("div.result.clearfix")[:max_reactions]:
                    title_link = div.select_one("h4.title a")
                    ident = div.find("strong", string="Identifier: ")
                    ident_value = ident.find_next(text=True).strip() if ident else None
                    if ident:
                        # identifier 的值通常在它的下一个兄弟文本节点中
                        next_text = ident.find_next_sibling(text=True)
                        ident_value = next_text.strip() if next_text else None
                    else:
                        ident_value = None
                    summary = div.select_one("div.summation")
                    reactions.append({
                        "title": title_link.get_text(strip=True) if title_link else None,
                        "id": ident_value,
                        # "url": title_link["href"] if title_link else None,
                        "summary": summary.get_text(" ", strip=True) if summary else None
                    })
        return reactions
    except:
        return None