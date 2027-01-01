"""Built-in gene lists of widely sold tumour profiling and inherited cancer tests.

The lists are data (panels.yaml), each with the public regulatory document it
was read from. They restrict a report to the genes a given test covers; they
do not reproduce the maker's assay, bait design or reporting rules.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import yaml

_FILE = Path(__file__).with_name("panels.yaml")


@lru_cache(maxsize=1)
def _load() -> dict:
    return yaml.safe_load(_FILE.read_text(encoding="utf-8"))


def about() -> str:
    return _load()["about"]


def panels() -> list[dict]:
    return _load()["panels"]


def get(panel_id: str) -> dict:
    """The panel with this id (case and punctuation ignored); KeyError names the ids that exist."""
    key = "".join(c for c in panel_id.lower() if c.isalnum())
    for p in panels():
        if "".join(c for c in p["id"] if c.isalnum()) == key:
            return p
    raise KeyError(f"no built-in panel {panel_id!r}; built in: {', '.join(p['id'] for p in panels())}")


def resolve(panel: str) -> tuple[list[str], str, dict | None]:
    """(genes, name, source) for --panel: a file of gene symbols if one exists at that path, otherwise a built-in id."""
    if Path(panel).is_file():
        from .report import read_panel
        return read_panel(panel), Path(panel).stem, None
    p = get(panel)
    return [g.upper() for g in p["genes"]], f"{p['name']} gene list", p["source"] | {"id": p["id"], "maker": p["maker"]}
