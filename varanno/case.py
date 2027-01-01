"""What is known about the patient and the family, as given on the request.

A case names the proband, lists the phenotype as HPO terms, and names the
relatives who were sequenced in the same VCF with whether each is affected.
It can be written as a small YAML or JSON file:

    proband: {sample: P1, sex: male, affected: true}
    phenotypes: [HP:0001250, HP:0001263]
    excluded_phenotypes: [HP:0001631]
    family:
      mother: {sample: M1, affected: false}
      father: {sample: F1, affected: false}
      relatives:
        - {sample: S1, relation: sibling, sex: female, affected: true}
    parentage: auto        # auto (checked from the genotypes), confirmed or assumed

or put together from a pedigree (PED) file and a list of HPO terms, or read
from a GA4GH phenopacket (phenotype only).
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Optional

import yaml

RELATIONS = ("mother", "father", "sibling", "child", "other")
PARENTAGE = ("auto", "confirmed", "assumed")
_SEX = {"1": "male", "2": "female", "m": "male", "f": "female", "male": "male", "female": "female"}


@dataclass
class Member:
    sample: Optional[str]              # sample name in the VCF; None if not sequenced
    relation: str = "other"
    affected: Optional[bool] = None    # None: not stated
    sex: Optional[str] = None


@dataclass
class Case:
    proband: Optional[str] = None      # sample name in the VCF
    sex: Optional[str] = None
    affected: bool = True
    hpo: list[str] = field(default_factory=list)
    excluded_hpo: list[str] = field(default_factory=list)
    members: list[Member] = field(default_factory=list)
    parentage: str = "auto"

    def __post_init__(self):
        if self.parentage not in PARENTAGE:
            raise ValueError(f"parentage must be one of {PARENTAGE}, got {self.parentage!r}")
        for m in self.members:
            if m.relation not in RELATIONS:
                raise ValueError(f"relation must be one of {RELATIONS}, got {m.relation!r}")
        for rel in ("mother", "father"):
            if sum(m.relation == rel for m in self.members) > 1:
                raise ValueError(f"more than one {rel} given")
        names = [m.sample for m in self.members if m.sample] + ([self.proband] if self.proband else [])
        if len(names) != len(set(names)):
            raise ValueError("the same sample is named twice in the case")

    def parent(self, which: str) -> Optional[Member]:
        return next((m for m in self.members if m.relation == which), None)

    @property
    def samples(self) -> list[str]:
        """Relatives' sample names, in the order given."""
        return [m.sample for m in self.members if m.sample]

    def to_dict(self) -> dict:
        return asdict(self)

    # ---- readers ----

    @classmethod
    def from_dict(cls, d: dict) -> "Case":
        known = {"proband", "phenotypes", "excluded_phenotypes", "family", "parentage"}
        extra = set(d) - known
        if extra:
            raise ValueError(f"unknown keys in the case file: {sorted(extra)}; expected {sorted(known)}")
        p = d.get("proband") or {}
        if isinstance(p, str):
            p = {"sample": p}
        fam = d.get("family") or {}
        members = []
        for rel in ("mother", "father"):
            if fam.get(rel):
                members.append(_member(fam[rel], rel))
        for r in fam.get("relatives") or []:
            members.append(_member(r, r.get("relation", "other") if isinstance(r, dict) else "other"))
        return cls(proband=p.get("sample"), sex=_sex(p.get("sex")), affected=_flag(p.get("affected")) is not False,
                   hpo=_terms(d.get("phenotypes")), excluded_hpo=_terms(d.get("excluded_phenotypes")),
                   members=members, parentage=d.get("parentage", "auto"))

    @classmethod
    def from_file(cls, path) -> "Case":
        text = Path(path).read_text()
        d = json.loads(text) if str(path).endswith(".json") else yaml.safe_load(text)
        if not isinstance(d, dict):
            raise ValueError(f"{path}: a case file is a mapping, see varanno/case.py")
        if "phenotypicFeatures" in d:          # a GA4GH phenopacket
            return cls.from_phenopacket(d)
        return cls.from_dict(d)

    @classmethod
    def from_phenopacket(cls, p: dict) -> "Case":
        feats = p.get("phenotypicFeatures") or []
        sex = {"MALE": "male", "FEMALE": "female"}.get((p.get("subject") or {}).get("sex", ""))
        return cls(sex=sex, hpo=[f["type"]["id"] for f in feats if not f.get("excluded")],
                   excluded_hpo=[f["type"]["id"] for f in feats if f.get("excluded")])

    @classmethod
    def from_ped(cls, path, proband: Optional[str] = None, hpo: Optional[list[str]] = None) -> "Case":
        """Six-column PED file: family, individual, father, mother, sex (1
        male, 2 female), phenotype (1 unaffected, 2 affected). Individual ids
        are the VCF sample names. The proband is the one named, or the only
        affected individual with both parents in the file."""
        rows = {}
        for line in Path(path).read_text().splitlines():
            f = line.split()
            if len(f) < 6 or line.startswith("#"):
                continue
            rows[f[1]] = {"father": None if f[2] in ("0", ".") else f[2], "mother": None if f[3] in ("0", ".") else f[3],
                          "sex": _sex(f[4]), "affected": {"2": True, "1": False}.get(f[5])}
        if proband is None:
            cand = [i for i, r in rows.items() if r["affected"] and r["father"] in rows and r["mother"] in rows] \
                or [i for i, r in rows.items() if r["affected"]]
            if len(cand) != 1:
                raise ValueError(f"{path}: cannot tell who the proband is ({cand or 'no affected individual'}); name the proband")
            proband = cand[0]
        if proband not in rows:
            raise ValueError(f"{path}: proband {proband!r} is not in the pedigree")
        me = rows[proband]
        members = []
        for i, r in rows.items():
            if i == proband:
                continue
            if i == me["mother"]:
                rel = "mother"
            elif i == me["father"]:
                rel = "father"
            elif (r["mother"] and r["mother"] == me["mother"]) and (r["father"] and r["father"] == me["father"]):
                rel = "sibling"
            elif proband in (r["mother"], r["father"]):
                rel = "child"
            else:
                rel = "other"
            members.append(Member(i, rel, r["affected"], r["sex"]))
        return cls(proband=proband, sex=me["sex"], affected=me["affected"] is not False, hpo=list(hpo or []), members=members)


def _sex(v) -> Optional[str]:
    return _SEX.get(str(v).strip().lower()) if v is not None else None


def _terms(v) -> list[str]:
    out = []
    for t in v or []:
        if isinstance(t, dict):
            t = t.get("id") or (t.get("type") or {}).get("id")
        t = str(t).split("#")[0].split()[0].strip() if t else ""
        if t:
            out.append(t)
    return out


def _member(d, relation: str) -> Member:
    if isinstance(d, str):
        d = {"sample": d}
    a = d.get("affected")
    return Member(d.get("sample"), relation, _flag(a), _sex(d.get("sex")))


def _flag(v) -> Optional[bool]:
    """yes/no as YAML, JSON or free text gives it; None when not stated."""
    if v is None or isinstance(v, bool):
        return v
    t = str(v).strip().lower()
    if t in ("yes", "y", "true", "1", "2", "affected"):
        return True
    if t in ("no", "n", "false", "0", "unaffected"):
        return False
    if t in ("", "unknown", "na", "-9", "."):
        return None
    raise ValueError(f"cannot read {v!r} as affected yes or no")
