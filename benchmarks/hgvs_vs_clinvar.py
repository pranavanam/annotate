"""Compare our HGVS names with the names ClinVar prints.

usage: hgvs_vs_clinvar.py GENEMODELS.parquet CLINVAR_BUNDLE.parquet NAMES.tsv
NAMES.tsv holds VariationID and VariationName, tab separated, taken from the
ClinVar VCV XML release the bundle was built from.
"""
import duckdb, re, sys, html
GM, CLINVAR, NAMES = sys.argv[1:4]
from collections import Counter
from varanno.consequence import GeneModels
gm=GeneModels.load(GM)
rows=duckdb.sql("""select c.chrom,c.pos,c.ref,c.alt,n.name from read_parquet('""" + CLINVAR + """') c
 join read_csv('""" + NAMES + """', delim='\t', header=false, columns={'vid':'VARCHAR','name':'VARCHAR'}, quote='') n on c.variation_id=n.vid
 where n.name like 'NM_%' using sample 300000 rows (reservoir, 11)""").fetchall()
t=Counter(); bad=Counter(); ex={}
for ch,pos,ref,alt,name in rows:
    name=html.unescape(name)
    m=re.match(r"(NM_[\d.]+)\(([^)]+)\):(c\.[^ ]+)(?: \((p\.[^)]+)\))?$", name)
    if not m: t['name not parsed']+=1; continue
    nm,gene,cn,pn=m.groups()
    c=gm.annotate(ch,pos,ref,alt)
    cn=re.sub(r"(del|dup)[ACGT]+$", r"\1", cn)
    if '[' in cn: t['repeat notation in ClinVar']+=1; continue
    if c.gene!=gene: t['different gene']+=1; continue
    kind = 'snv' if len(ref)==len(alt)==1 else 'indel'
    tx = 'no RefSeq pairing' if not c.refseq else 'same transcript and version' if c.refseq==nm else 'same transcript, other version' if c.refseq.split('.')[0]==nm.split('.')[0] else 'other transcript'
    t[('transcript', tx)]+=1
    if c.hgvs_c is not None and '[' not in cn: t[('c by transcript', tx, 'same' if c.hgvs_c==re.sub(r"(del|dup)[ACGT]+$", r"\\1", cn) else 'diff')]+=1
    if c.hgvs_c is None: t[(kind,'c none')]+=1
    elif c.hgvs_c==cn: t[(kind,'c same')]+=1
    else:
        offs=[int(x) for x in re.findall(r"[+-](\d+)", cn[3:])]
        deep = 'deep intron' if offs and max(offs)>55 else 'near'
        t[(kind,'c diff',deep)]+=1
        if len(ex)<45 and deep=='near' and len(ref)<30: ex[(cn,c.hgvs_c)]=(ch,pos,ref,alt,name.split(':')[0])
    if pn and c.hgvs_c==cn:
        if pn.endswith('fs') and c.hgvs_p and re.sub(r"[A-Z][a-z][a-z]fsTer.*$","fs",c.hgvs_p)==pn: t[(kind,'p same (short fs form)')]+=1
        elif c.hgvs_p==pn: t[(kind,'p same')]+=1
        elif c.hgvs_p is None: t[(kind,'p none', c.consequence)]+=1
        else:
            t[(kind,'p diff')]+=1
            if len(bad)<25: bad[(pn,c.hgvs_p,cn)]+=1
for k,v in sorted(t.items(), key=lambda x:str(x)): print(k,v)
print("p diffs:"); [print(' ',k) for k in bad]
print("c diffs (near):"); [print(' ',k,v) for k,v in list(ex.items())[:40]]
