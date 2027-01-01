"""How many ClinVar look-ups left-alignment rescues.

ClinVar insertions and deletions are rewritten at their right-most position,
as some callers and hand-made files write them, and run through annotation
with the reference near exons, with the genome, and (as the old behaviour)
with the shifted spelling looked up as written.

usage: leftalign_rescue.py CLINVAR.parquet GENOME.fa BUNDLES [N]
"""
import json, sys, tempfile
from pathlib import Path
import duckdb
from varanno.annotate import annotate
from varanno.reference import Genome
import pyarrow.parquet as pq

clinvar, fasta, bundles = sys.argv[1:4]
n = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
g = Genome(fasta)
rows = duckdb.sql(f"select chrom,pos,ref,alt from read_parquet('{clinvar}') where length(ref)<>length(alt) and (length(ref)=1 or length(alt)=1) and length(ref)+length(alt)<=30 using sample {n} rows (reservoir, 5)").fetchall()


def right_shift(c, pos, ref, alt):
    """Right-most spelling, still anchored on the base before."""
    seq = ref[1:] or alt[1:]
    start, moved = pos + 1, 0                     # first base of the deleted run, or the base after the insertion point
    dele = len(ref) > len(alt)
    while moved < 200:
        nxt = g.base(c, start + len(seq)) if dele else g.base(c, start)
        if not nxt or nxt != seq[0]:
            break
        seq, start, moved = seq[1:] + nxt, start + 1, moved + 1
    anchor = g.base(c, start - 1)
    return (c, start - 1, anchor + seq, anchor) if dele else (c, start - 1, anchor, anchor + seq), moved


shifted = []
for c, pos, ref, alt in rows:
    v, moved = right_shift(c, pos, ref, alt)
    if moved:
        shifted.append(v)
tmp = Path(tempfile.mkdtemp())
vcf = tmp / "shifted.vcf"
vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n" for c, p, r, a in shifted))
res = {"clinvar_indels_sampled": len(rows), "can_be_written_further_right": len(shifted)}
for label, genome in (("near_exons_only", None), ("with_genome", fasta)):
    out = tmp / f"{label}.parquet"
    run = annotate(vcf, bundles, out, "research", genome=genome)
    t = pq.read_table(out, columns=["clinvar_variation_id"])
    res[label] = {"found_in_clinvar": t.num_rows - t.column(0).null_count, "moved": run["indels_moved_to_their_left_most_position"]}
print(json.dumps(res, indent=1))
