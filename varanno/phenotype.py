"""Match a patient's phenotype (HPO terms) to genes.

For every gene with annotated diseases the model asks how much more likely
the patient's findings are if that gene's disease is the cause than in rare
disease in general (a likelihood ratio per finding, in the manner of LIRICAL,
Robinson et al. 2020, Am J Hum Genet 107:403), and turns the result into a
share for each gene: the model's estimate of the chance that this gene is the
one, among all annotated genes, given only the phenotype.

The model sees no variant. Its numbers are measured on real published cases
in benchmarks/phenotype_phenopackets.py and the parameters below were chosen
there on one half of the genes and reported on the other half.

Draft. Not clinically validated.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

import numpy as np
import pyarrow.parquet as pq

from .bundle import find_bundles

ROOT_PHENOTYPE = "HP:0000118"   # Phenotypic abnormality

# Model parameters. Chosen on the training half of the benchmark genes.
PARAMS = {
    "unexplained_lr": 0.4,     # likelihood ratio of a finding the disease does not explain at all
    "relative_penalty": 0.1,   # a finding matched only through a shared broader term
    "max_frequency": 0.98,     # no finding is treated as certain
    "min_frequency": 0.01,     # nor as impossible in a disease annotated with it
    "excluded_floor": 0.05,    # lowest likelihood ratio an excluded finding can give
    "temperature": 4.0,        # softens the shares; 1 is the plain model
}


# Share to probability. The plain shares are too confident in the middle of
# the range, so they are read through a table measured on the training half
# of the benchmark genes: [share, rate at which a gene given that share was
# the causal one]. One table per profile, because the profiles load different
# annotation sources. Written by benchmarks/phenotype_phenopackets.py tune.
CALIBRATION: dict[str, list[list[float]]] = {
    "commercial": [[0.0002, 0.00016], [0.0139, 0.02443], [0.0302, 0.04895], [0.069, 0.12513], [0.1213, 0.19257], [0.1723, 0.23821], [0.2439, 0.33565], [0.3417, 0.35833], [0.4523, 0.43529], [0.546, 0.45455], [0.6512, 0.58491], [0.79125, 0.78523], [0.95615, 0.81308], [0.9969, 0.83636]],
    "research": [[0.0001, 9e-05], [0.0138, 0.03376], [0.0301, 0.07431], [0.069, 0.15556], [0.122, 0.24513], [0.1726, 0.36941], [0.2445, 0.38852], [0.3432, 0.47826], [0.4592, 0.59058], [0.5496, 0.68212], [0.6498, 0.73077], [0.7501, 0.825], [0.8563, 0.85806], [0.928, 0.92308], [0.9738, 0.95775], [0.9978, 0.99327]],
}


def calibrate(share, table):
    """Read shares (a number or an array) through a calibration table by
    straight-line interpolation; below the first point towards zero."""
    if not table:
        return share
    xs = np.array([0.0] + [p[0] for p in table])
    ys = np.array([0.0] + [p[1] for p in table])
    return np.interp(share, xs, ys)


class Ontology:
    """HPO terms with ancestors. Old and merged ids resolve to current ones."""

    def __init__(self, rows: Iterable[dict], version: str = ""):
        self.version = version
        self.name: dict[str, str] = {}
        self.parents: dict[str, tuple[str, ...]] = {}
        self._alias: dict[str, str] = {}
        for r in rows:
            if r.get("obsolete"):
                if r.get("replaced_by"):
                    self._alias[r["id"]] = r["replaced_by"]
                continue
            self.name[r["id"]] = r["name"]
            self.parents[r["id"]] = tuple(p for p in (r.get("parents") or "").split("|") if p)
            for a in (r.get("alt_ids") or "").split("|"):
                if a:
                    self._alias[a] = r["id"]
        self._anc: dict[str, frozenset[str]] = {}

    @classmethod
    def load(cls, parquet_path, version: str = "") -> "Ontology":
        return cls(pq.read_table(parquet_path).to_pylist(), version)

    def resolve(self, term: str) -> Optional[str]:
        t = term.strip()
        seen = set()
        while t not in self.name and t in self._alias and t not in seen:
            seen.add(t)
            t = self._alias[t]
        return t if t in self.name else None

    def ancestors(self, term: str) -> frozenset[str]:
        """The term and everything above it."""
        a = self._anc.get(term)
        if a is None:
            out, stack = {term}, [term]
            while stack:
                for p in self.parents.get(stack.pop(), ()):
                    if p not in out:
                        out.add(p)
                        stack.append(p)
            a = self._anc[term] = frozenset(out)
        return a

    def is_phenotype(self, term: str) -> bool:
        return ROOT_PHENOTYPE in self.ancestors(term)

    def most_specific(self, terms: Iterable[str]) -> list[str]:
        """Drop terms that are ancestors of another term in the list."""
        ts = sorted(set(terms))
        return [t for t in ts if not any(t != o and t in self.ancestors(o) for o in ts)]


@dataclass
class GeneMatch:
    gene: str
    share: float            # model's chance that this gene explains the phenotype, among annotated genes
    rank: int               # 1 is the best matching gene
    log_lr: float           # log10 of the combined likelihood ratio for the gene's best disease
    disease_id: str
    disease_name: str
    moi: Optional[str]
    matched: list[str]      # the patient's findings this disease explains, as term names


class PhenotypeModel:
    def __init__(self, ontology: Ontology, rows: list[dict], sources: list[str] | None = None, params: dict | None = None,
                 profile: str = "commercial"):
        self.onto = ontology
        self.sources = sources or []
        self.profile = profile
        self.params = dict(PARAMS, **(params or {}))
        diseases: dict[tuple[str, str], dict] = {}
        for r in rows:
            t = ontology.resolve(r["hpo_id"])
            if t is None:
                continue
            d = diseases.setdefault((r["gene"], r["disease_id"]), {"name": r["disease_name"], "moi": r.get("moi"), "terms": {}})
            f = float(r["frequency"])
            d["terms"][t] = max(d["terms"].get(t, 0.0), f)
        self.keys = sorted(diseases)
        self.meta = [diseases[k] for k in self.keys]
        self.genes = sorted({g for g, _ in self.keys})
        gi = self.gene_index = {g: i for i, g in enumerate(self.genes)}
        self.gene_of = np.array([gi[g] for g, _ in self.keys], dtype=np.int32)
        n = len(self.keys)
        lo, hi = self.params["min_frequency"], self.params["max_frequency"]
        # closure: for a term, the highest frequency of it or anything below it in each disease
        col: dict[str, dict[int, float]] = {}
        for i, d in enumerate(self.meta):
            best: dict[str, float] = {}
            for t, f in d["terms"].items():
                if f <= 0:
                    continue        # a finding the disease is annotated NOT to have
                f = min(hi, max(lo, f))
                for a in ontology.ancestors(t):
                    if f > best.get(a, 0.0):
                        best[a] = f
            for a, f in best.items():
                col.setdefault(a, {})[i] = f
        self._idx = {t: np.fromiter(v.keys(), dtype=np.int32, count=len(v)) for t, v in col.items()}
        self._frq = {t: np.fromiter(v.values(), dtype=np.float64, count=len(v)) for t, v in col.items()}
        # background: how often a term (or anything below it) is seen across all the diseases
        self.background = {t: max(float(f.sum()) / n, 1.0 / (n + 1)) for t, f in self._frq.items()} if n else {}
        self._n = n

    @classmethod
    def load(cls, bundle_root, profile: str = "commercial", params: dict | None = None) -> Optional["PhenotypeModel"]:
        """Model from the bundles the profile may use, or None if the ontology
        or every gene-phenotype bundle is missing."""
        onto, rows, used = None, [], []
        for b in find_bundles(bundle_root):
            if profile != "research" and b.get("commercial_use") != "yes":
                continue
            if b.get("key") == "ontology" and b["source"] == "hpo":
                onto = Ontology.load(b["path"], b.get("version", ""))
            elif b.get("key") == "phenotype":
                rows += pq.read_table(b["path"]).to_pylist()
                used.append(f"{b['source']} {b.get('version', '')}".strip())
        if onto is None or not rows:
            return None
        return cls(onto, rows, used, params, profile)

    def clean(self, terms: Iterable[str]) -> tuple[list[str], list[str]]:
        """Current ids of the phenotype terms given, and the ones not recognised."""
        ok, bad = [], []
        for t in terms:
            r = self.onto.resolve(t)
            if r is None or not self.onto.is_phenotype(r):
                bad.append(t)
            else:
                ok.append(r)
        return sorted(set(ok)), bad

    def _term_lr(self, term: str) -> tuple[np.ndarray, np.ndarray]:
        """Likelihood ratio of one observed finding for every disease, and
        whether the disease explains it directly."""
        p = self.params
        lr = np.full(self._n, p["unexplained_lr"])
        direct = np.zeros(self._n, dtype=bool)
        for c in self.onto.ancestors(term):
            idx = self._idx.get(c)
            if idx is None or c == "HP:0000001":
                continue
            v = self._frq[c] / self.background[c]
            if c != term:
                v = v * p["relative_penalty"]
            else:
                direct[idx] = True
            lr[idx] = np.maximum(lr[idx], v)
        return lr, direct

    def _excluded_lr(self, term: str) -> np.ndarray:
        lr = np.full(self._n, 1.0)
        idx = self._idx.get(term)
        bg = self.background.get(term, 0.0)
        lr /= max(1e-6, 1.0 - min(bg, 0.5))
        if idx is not None:
            lr[idx] = np.maximum(self.params["excluded_floor"], (1.0 - self._frq[term]) / max(1e-6, 1.0 - min(bg, 0.5)))
        return lr

    def disease_scores(self, observed: Iterable[str], excluded: Iterable[str] = ()) -> tuple[np.ndarray, list[str], list[np.ndarray]]:
        obs = self.onto.most_specific(self.clean(observed)[0])
        exc = [t for t in self.clean(excluded)[0] if not any(t in self.onto.ancestors(o) for o in obs)]
        score = np.zeros(self._n)
        direct = []
        for t in obs:
            lr, d = self._term_lr(t)
            score += np.log10(lr)
            direct.append(d)
        for t in exc:
            score += np.log10(self._excluded_lr(t))
        return score, obs, direct

    def gene_scores(self, observed: Iterable[str], excluded: Iterable[str] = ()):
        """Arrays over self.genes: share, rank (1 is best), log10 likelihood
        ratio and the index of each gene's best disease; plus the cleaned
        findings and, per finding, which diseases explain it directly.
        None when no usable finding was given."""
        if not self._n:
            return None
        score, obs, direct = self.disease_scores(observed, excluded)
        if not obs:
            return None
        ng = len(self.genes)
        best = np.full(ng, -np.inf)
        np.maximum.at(best, self.gene_of, score)
        which = np.full(ng, -1, dtype=np.int64)
        order = np.argsort(score, kind="stable")    # the last write per gene is its best disease
        which[self.gene_of[order]] = order
        z = best * math.log(10) / self.params["temperature"]
        z -= z.max()
        share = np.exp(z)
        share /= share.sum()
        rank = np.empty(ng, dtype=np.int64)
        rank[np.argsort(-best, kind="stable")] = np.arange(1, ng + 1)
        return share, rank, best, which, obs, direct

    def match(self, observed: Iterable[str], excluded: Iterable[str] = (), genes: Iterable[str] | None = None) -> dict[str, GeneMatch]:
        """Match of the phenotype to each annotated gene (or only to `genes`), keyed by gene."""
        res = self.gene_scores(observed, excluded)
        if res is None:
            return {}
        share, rank, best, which, obs, direct = res
        want = None if genes is None else set(genes)
        out = {}
        for g, name in enumerate(self.genes):
            if want is not None and name not in want:
                continue
            i = int(which[g])
            m = self.meta[i]
            out[name] = GeneMatch(name, float(share[g]), int(rank[g]), float(best[g]), self.keys[i][1], m["name"], m.get("moi"),
                                  [self.onto.name[t] for t, d in zip(obs, direct) if d[i]])
        return out
