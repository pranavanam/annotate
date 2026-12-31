#!/usr/bin/env python
"""Score variants for splicing change with OpenSpliceAI (stand-alone tool).

This script is kept OUTSIDE the varanno package on purpose. It imports
OpenSpliceAI, which is GPL-3.0, and runs in its own Python environment:

    python -m venv splice-env
    splice-env/bin/pip install torch --index-url https://download.pytorch.org/whl/cpu
    splice-env/bin/pip install openspliceai pyfaidx pyarrow
    # weights: models/openspliceai-mane/<flank>nt/*.pt in the OpenSpliceAI repository

    splice-env/bin/python tools/splice_openspliceai.py \
        --variants variants.parquet --models models_dir --flank 10000 \
        --genome GRCh38.fa --genemodels bundles/genemodels/<v>/data.parquet --out scores.parquet

Input: Parquet with chrom, pos, ref, alt (GRCh38, as in varanno).
Output: the same keys plus ds_ag, ds_al, ds_dg, ds_dl (acceptor/donor gain/loss,
0 to 1, largest change within 50 bases of the variant) and ds_max.
Only variants inside a MANE Select transcript are scored, on its strand, with
sequence outside the transcript masked, as SpliceAI does. varanno reads the
output with `varanno ingest splice`.
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from pyfaidx import Fasta

from openspliceai.train_base.openspliceai import SpliceAI

ARCH = {80: ([11] * 4, [1] * 4), 400: ([11] * 8, [1] * 4 + [4] * 4),
        2000: ([11] * 8 + [21] * 4, [1] * 4 + [4] * 4 + [10] * 4),
        10000: ([11] * 8 + [21] * 4 + [41] * 4, [1] * 4 + [4] * 4 + [10] * 4 + [25] * 4)}
DIST = 50
COV = 2 * DIST + 1
_IDX = np.zeros(256, dtype=np.int64)
for _i, _b in enumerate("ACGT", 1):
    _IDX[ord(_b)] = _i
_MAP = np.array([[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=np.float32)


def one_hot(seq: str) -> np.ndarray:
    return _MAP[_IDX[np.frombuffer(seq.upper().encode("latin-1"), dtype=np.uint8)]]


def load_models(folder, flank):
    W, AR = (np.asarray(x) for x in ARCH[flank])
    out = []
    for f in sorted(glob.glob(os.path.join(folder, f"*{flank}nt*.pt"))):
        m = SpliceAI(32, W, AR)
        m.load_state_dict(torch.load(f, map_location="cpu"))
        out.append(m.eval())
    if not out:
        sys.exit(f"no *{flank}nt*.pt models in {folder}")
    return out


def transcripts(path):
    t = pq.read_table(path, columns=["chrom", "strand", "tx_start", "tx_end"]).to_pylist()
    by = {}
    for r in t:
        by.setdefault(r["chrom"], []).append((r["tx_start"], r["tx_end"], r["strand"]))
    return by


def windows(fa, chrom, pos, ref, alt, tx, flank):
    """Reference and alternate sequence windows centred on the variant, or None."""
    wid = flank + COV
    start = pos - wid // 2                      # 1-based first base of the window
    if start < 1:
        return None
    seq = str(fa[chrom][start - 1:start - 1 + wid]).upper()
    if len(seq) != wid or seq[wid // 2:wid // 2 + len(ref)] != ref:
        return None
    s, e, strand = tx
    left, right = max(s - start, 0), max(start + wid - 1 - e, 0)   # bases outside the transcript
    x_ref = "N" * left + seq[left:wid - right] + "N" * right
    x_alt = x_ref[:wid // 2] + alt + x_ref[wid // 2 + len(ref):]
    return x_ref, x_alt, strand


def predict(models, seqs, strand):
    x = torch.from_numpy(np.stack([one_hot(s) for s in seqs])).permute(0, 2, 1)
    if strand == "-":
        x = torch.flip(x, dims=[1, 2])
    with torch.no_grad():
        y = torch.stack([m(x) for m in models]).mean(0).permute(0, 2, 1)
    if strand == "-":
        y = torch.flip(y, dims=[1])
    return y.numpy()


def delta(y_ref, y_alt, ref_len, alt_len):
    """Align alternate scores to reference coordinates and take the largest changes."""
    c = COV // 2
    if ref_len > 1 and alt_len == 1:            # deletion: no prediction for the removed bases
        y_alt = np.concatenate([y_alt[:c + 1], np.zeros((ref_len - 1, 3), y_alt.dtype), y_alt[c + 1:]])
    elif ref_len == 1 and alt_len > 1:          # insertion: keep the strongest inserted position
        y_alt = np.concatenate([y_alt[:c], y_alt[c:c + alt_len].max(0, keepdims=True), y_alt[c + alt_len:]])
    n = min(len(y_ref), len(y_alt), COV)
    d = y_alt[:n] - y_ref[:n]
    return float(d[:, 1].max()), float((-d[:, 1]).max()), float(d[:, 2].max()), float((-d[:, 2]).max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", required=True)
    ap.add_argument("--models", required=True)
    ap.add_argument("--flank", type=int, default=10000, choices=sorted(ARCH))
    ap.add_argument("--genome", required=True)
    ap.add_argument("--genemodels", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--threads", type=int, default=0)
    a = ap.parse_args()
    if a.threads:
        torch.set_num_threads(a.threads)
    models, fa, tx = load_models(a.models, a.flank), Fasta(a.genome), transcripts(a.genemodels)
    v = pq.read_table(a.variants, columns=["chrom", "pos", "ref", "alt"]).to_pylist()
    wid = a.flank + COV
    crop = lambda y, extra=0: y[wid // 2 - COV // 2 - a.flank // 2: wid // 2 - COV // 2 - a.flank // 2 + COV + extra]
    out, skipped, t0 = [], 0, time.time()
    pending = {"+": [], "-": []}

    def flush(strand):
        items = pending[strand]
        if not items:
            return
        # reference and same-length alternates go in one batch; other lengths one at a time
        same = [it for it in items if len(it[2]) == len(it[1])]
        if same:
            y = predict(models, [it[1] for it in same] + [it[2] for it in same], strand)
            for k, it in enumerate(same):
                out.append(it[0] | dict(zip(("ds_ag", "ds_al", "ds_dg", "ds_dl"), delta(y[k], y[len(same) + k], it[3], it[4]))))
        for it in items:
            if len(it[2]) != len(it[1]):
                y_ref = predict(models, [it[1]], strand)[0]
                y_alt = predict(models, [it[2]], strand)[0]
                out.append(it[0] | dict(zip(("ds_ag", "ds_al", "ds_dg", "ds_dl"), delta(y_ref, y_alt, it[3], it[4]))))
        pending[strand] = []

    for n, r in enumerate(v):
        ref, alt = r["ref"], r["alt"]
        hit = next((t for t in tx.get(r["chrom"], []) if t[0] <= r["pos"] <= t[1]), None)
        simple = set(ref + alt) <= set("ACGT") and (len(ref) == 1 or len(alt) == 1 or len(ref) == len(alt)) and 0 < len(ref) <= 2 * DIST and alt
        w = windows(fa, r["chrom"], r["pos"], ref, alt, hit, a.flank) if hit and simple else None
        if w is None:
            skipped += 1
            continue
        pending[w[2]].append((r, w[0], w[1], len(ref), len(alt)))
        if len(pending[w[2]]) >= a.batch:
            flush(w[2])
        if n and n % 2000 == 0:
            print(f"{n}/{len(v)} {n / (time.time() - t0):.1f}/s", file=sys.stderr, flush=True)
    flush("+"); flush("-")
    for r in out:
        r["ds_max"] = max(r["ds_ag"], r["ds_al"], r["ds_dg"], r["ds_dl"])
    schema = pa.schema([("chrom", pa.string()), ("pos", pa.int32()), ("ref", pa.string()), ("alt", pa.string())]
                       + [(k, pa.float32()) for k in ("ds_ag", "ds_al", "ds_dg", "ds_dl", "ds_max")])
    pq.write_table(pa.Table.from_pylist(out, schema=schema), a.out, compression="zstd",)
    print(f"scored {len(out)}, skipped {skipped} (outside a transcript, complex allele or reference mismatch), "
          f"{len(models)} model(s), flank {a.flank}, {time.time() - t0:.0f} s", file=sys.stderr)


if __name__ == "__main__":
    main()
