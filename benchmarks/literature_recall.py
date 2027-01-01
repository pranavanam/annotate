"""How many of the papers CIViC curators cite for a variant does the literature search reach?

    python benchmarks/literature_recall.py civic_evidence.jsonl [cache_dir]

For each variant, the PubMed ids cited by accepted CIViC evidence are looked up in Europe PMC together with
the engine's own queries. Needs network access to Europe PMC. Result of 1 January 2027 is in the README."""
import collections
import json
import sys

from varanno.evidence import literature as L, mentions as M
from varanno.evidence.fetch import Fetcher

CASES = ["EGFR L858R", "KRAS G12C", "BRAF V600E", "TP53 R175H", "PIK3CA H1047R", "IDH1 R132H", "KRAS G12D", "EGFR T790M", "NRAS Q61K",
         "JAK2 V617F"]


def main(path: str, cache: str = ".evidence-cache") -> None:
    cited = collections.defaultdict(set)
    for line in open(path):
        r = json.loads(line)
        if r["molecularProfile"].get("name") in CASES and r["source"].get("sourceType") == "PUBMED":
            cited[r["molecularProfile"]["name"]].add(str(r["source"]["citationId"]))
    fx, aliases, total = Fetcher(cache), M.load_aliases(), [0, 0, 0, 0]
    for name in CASES:
        gene, change = name.split()
        q, ids, ta, ft, rs = L.queries(M.target(gene, aa_change=change, aliases=aliases)), sorted(cited[name]), set(), set(), set()
        for i in range(0, len(ids), 15):
            idq = " OR ".join(f"EXT_ID:{x}" for x in ids[i:i + 15])
            for key, found in (("title_abstract", ta), ("full_text", ft), ("residue", rs)):
                j, _ = fx.get_json(L.SEARCH, {"query": f"({q[key]}) AND ({idq}) AND SRC:MED", "format": "json", "pageSize": 100,
                                              "resultType": "lite"}, source="europepmc")
                found.update(r["id"] for r in j["resultList"]["result"])
        if ids:
            print(f"{name}: cited {len(ids)}, title or abstract {len(ta)}, with open full text {len(ta | ft)}, with residue-only papers {len(ta | ft | rs)}")
            total = [total[0] + len(ids), total[1] + len(ta), total[2] + len(ta | ft), total[3] + len(ta | ft | rs)]
    print(f"all: cited {total[0]}, title or abstract {total[1]} ({total[1] / total[0]:.1%}), with open full text {total[2]} ({total[2] / total[0]:.1%}), "
          f"with residue-only papers {total[3]} ({total[3] / total[0]:.1%})")


if __name__ == "__main__":
    main(*sys.argv[1:3])
