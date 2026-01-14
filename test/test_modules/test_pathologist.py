from dotenv import load_dotenv
from modules.pathologist_modules.reactome_search import reactome_search
from modules.pathologist_modules.pubmed_search import build_and_query_rag


load_dotenv()



def test_reactome_search():
    protein_name = "TP53"
    result = reactome_search(protein_name)
    assert isinstance(result, list)
    assert len(result) > 0
    print(result)


def test_pubmed_search():
    protein_name = "TP53"
    result = build_and_query_rag(protein_name)
    assert isinstance(result, list)
    assert len(result) > 0
    print(result)

