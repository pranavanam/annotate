"""Tumour type matching through the Disease Ontology hierarchy."""
from __future__ import annotations

import re
from typing import Optional

import pyarrow.parquet as pq

_WORD = re.compile(r"[a-z0-9]+")
_SPELL = {"tumour": "tumor", "tumours": "tumors", "leukaemia": "leukemia", "oesophageal": "esophageal", "oesophagus": "esophagus",
          "haematologic": "hematologic", "nsclc": "lung non small cell carcinoma", "sclc": "lung small cell carcinoma",
          "aml": "acute myeloid leukemia", "cml": "chronic myeloid leukemia", "crc": "colorectal cancer",
          "gist": "gastrointestinal stromal tumor", "hcc": "hepatocellular carcinoma"}


def _norm(text: str) -> str:
    return " ".join(_SPELL.get(w, w) for w in _WORD.findall(text.lower()))


class Diseases:
    def __init__(self, rows: list[dict]):
        self.name = {r["doid"]: r["name"] for r in rows}
        self.parents = {r["doid"]: list(r["parents"] or []) for r in rows}
        self.by_text: dict[str, str] = {}
        for r in rows:                              # a term's own name wins over another term's synonym
            for s in r["synonyms"] or []:
                self.by_text.setdefault(_norm(s), r["doid"])
        for r in rows:
            self.by_text[_norm(r["name"])] = r["doid"]
        self._anc: dict[str, frozenset] = {}

    @classmethod
    def load(cls, parquet) -> "Diseases":
        return cls(pq.read_table(parquet).to_pylist())

    def resolve(self, text: Optional[str]) -> Optional[str]:
        """Ontology id for a tumour type as written on a request: an id, a name or an exact synonym.
        The same words in another order are accepted when only one term has them."""
        if not text:
            return None
        m = re.fullmatch(r"\s*(?:DOID:)?(\d+)\s*", text, re.I)
        if m:
            return m.group(1) if m.group(1) in self.name else None
        n = _norm(text)
        if n in self.by_text:
            return self.by_text[n]
        for variant in (n.replace("cancer", "carcinoma"), n.replace("carcinoma", "cancer")):
            if variant in self.by_text:
                return self.by_text[variant]
        words = sorted(n.split())
        hits = {d for t, d in self.by_text.items() if sorted(t.split()) == words}
        return hits.pop() if len(hits) == 1 else None

    def ancestors(self, doid: str) -> frozenset:
        if doid not in self._anc:
            seen, todo = set(), list(self.parents.get(doid, []))
            while todo:
                p = todo.pop()
                if p not in seen:
                    seen.add(p)
                    todo.extend(self.parents.get(p, []))
            self._anc[doid] = frozenset(seen)
        return self._anc[doid]

    def relation(self, patient: Optional[str], evidence: Optional[str]) -> Optional[str]:
        """same: one term. narrower: the patient's tumour type is a kind of the
        evidence's disease, so the evidence covers it. broader: the evidence is
        about a subtype of what was reported. different: neither. None: unknown."""
        if not patient or not evidence or patient not in self.name or evidence not in self.name:
            return None
        if patient == evidence:
            return "same"
        if evidence in self.ancestors(patient):
            return "narrower"
        if patient in self.ancestors(evidence):
            return "broader"
        return "different"
