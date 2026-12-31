"""Source registry with licence tags and build profiles."""
from __future__ import annotations

from dataclasses import dataclass
from importlib import resources
from pathlib import Path

import yaml

PROFILES = ("commercial", "research")


@dataclass(frozen=True)
class Source:
    name: str
    layer: str
    licence: str
    commercial_use: str  # "yes" | "no" | "confirm"
    url: str
    reviewed: str

    def allowed(self, profile: str) -> bool:
        if profile not in PROFILES:
            raise ValueError(f"unknown profile {profile!r}; expected one of {PROFILES}")
        if profile == "commercial":
            # "confirm" is deliberately treated as not allowed.
            return self.commercial_use == "yes"
        return True


def load_registry(path: str | Path | None = None) -> dict[str, Source]:
    if path is None:
        text = resources.files("varanno").joinpath("sources.yaml").read_text()
    else:
        text = Path(path).read_text()
    raw = yaml.safe_load(text)["sources"]
    out: dict[str, Source] = {}
    for name, d in raw.items():
        cu = str(d["commercial_use"]).lower()
        if cu not in ("yes", "no", "confirm"):
            raise ValueError(f"{name}: commercial_use must be yes/no/confirm, got {cu!r}")
        out[name] = Source(name, d["layer"], d["licence"], cu, d["url"], str(d["reviewed"]))
    return out
