"""Ingest gnomAD's mitochondrial sites file (v3.1, chrM) into a bundle.

The nuclear gnomAD files have no mitochondrial calls; this one file holds
them for 56,434 genomes. A mitochondrial variant is carried by all copies
in a cell (homoplasmic) or by some (heteroplasmic), so the file counts the
two apart. Kept per variant: the number of people assessed, how many carry
it homoplasmic and heteroplasmic, the two frequencies, the highest
heteroplasmy seen and gnomAD's own site filter. Mitochondrial DNA is
inherited down the maternal line without mixing, so a variant can be rare
overall yet carried by most of one lineage (haplogroup); gnomAD's highest
per-lineage frequency, and which lineage it is, are kept for that.

The in-silico scores that gnomAD copies into this file from other tools are
not carried: their terms of use were not checked.
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from ..bundle import write_manifest
from ..normalize import norm_chrom
from ..registry import load_registry

INTS = {"AN": "an", "AC_hom": "ac_hom", "AC_het": "ac_het"}
FLOATS = {"AF_hom": "af_hom", "AF_het": "af_het", "max_hl": "max_hl", "faf_hapmax_hom": "faf_hapmax_hom"}
# gnomAD's order of the maternal lineages (haplogroups) in its per-lineage lists
HAPLOGROUPS = ["A", "B", "C", "D", "E", "F", "G", "H", "HV", "I", "J", "K", "L0", "L1", "L2", "L3", "L4", "L5", "M", "N", "P", "R",
               "T", "U", "V", "W", "X", "Y", "Z"]
SCHEMA = pa.schema(
    [("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string()), ("filter", pa.string())]
    + [(v, pa.int32()) for v in INTS.values()] + [(v, pa.float32()) for v in FLOATS.values()] + [("hapmax", pa.string())])


def ingest(vcf_path, bundle_root, version: str = "v3.1") -> dict:
    rows = []
    opener = gzip.open if str(vcf_path).endswith(("gz", "bgz")) else open
    with opener(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if len(f) < 8 or norm_chrom(f[0]) != "MT":
                continue
            row = {"chrom": "MT", "pos": int(f[1]), "ref": f[3].upper(), "alt": f[4].upper(), "filter": f[6]}
            for item in f[7].split(";"):
                k, _, v = item.partition("=")
                if k in INTS:
                    row[INTS[k]] = int(v)
                elif k in FLOATS:
                    row[FLOATS[k]] = float(v)
                elif k == "hap_faf_hom":
                    # which lineage the highest filtering frequency (gnomAD's cautious lower estimate) belongs to
                    faf = [float(x) for x in v.split("|")]
                    if len(faf) == len(HAPLOGROUPS) and max(faf) > 0:
                        row["hapmax"] = HAPLOGROUPS[faf.index(max(faf))]
            rows.append(row)
    folder = Path(bundle_root) / "gnomad_mito" / version
    folder.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows, schema=SCHEMA), folder / "data.parquet", compression="zstd")
    return write_manifest(folder, load_registry()["gnomad_mito"], version, vcf_path, len(rows), {"key": "variant"})
