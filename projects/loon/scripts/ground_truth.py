#!/usr/bin/env python3
"""ONE definitive ground-truth dump. Run on ron in project root.
Everything comes from the actual tables + canonical metadata. No summaries, no memory.
Paste the whole output — this becomes the single reference we rebuild from."""
import re, subprocess, os
def norm(s):
    m=re.search(r'TV\d{5,6}',str(s).upper()); return m.group(0) if m else None

def table_stats(qza):
    if not os.path.exists(qza): return None
    subprocess.run(['qiime','tools','export','--input-path',qza,'--output-path','/tmp/gt'],capture_output=True)
    subprocess.run(['biom','convert','-i','/tmp/gt/feature-table.biom','-o','/tmp/gt/ft.tsv','--to-tsv'],capture_output=True)
    L=open('/tmp/gt/ft.tsv').read().splitlines()
    nasv=len(L)-2
    reads=sum(float(v) for l in L[2:] for v in l.split('\t')[1:])
    hdr=L[1].split('\t')
    perbird={}
    for l in L[2:]:
        f=l.split('\t')
        for h,v in zip(hdr[1:],f[1:]):
            b=norm(h)
            if b: perbird[b]=perbird.get(b,0)+float(v)
    subprocess.run(['rm','-rf','/tmp/gt'])
    return nasv,int(reads),perbird

# canonical grouping
grp={}
f='metadata/metadata_16S_ageclass.tsv'
h=open(f).readline().rstrip('\n').split('\t'); ci={k:i for i,k in enumerate(h)}
for l in open(f).read().splitlines()[1:]:
    c=l.split('\t'); tv=norm(c[ci['TV']])
    if tv: grp[tv]={col:(c[ci[col]] if col in ci and ci[col]<len(c) else '') 
                    for col in ['Disease_vs_Trauma','EcoSeason','COD_category','AgeClass','Sex']}
from collections import Counter
print("="*68)
print("GROUND TRUTH DUMP —", subprocess.run(['date'],capture_output=True,text=True).stdout.strip())
print("="*68)
print(f"\n## GROUPING METADATA (metadata_16S_ageclass.tsv): {len(grp)} birds")
print("  DvT:", dict(Counter(g['Disease_vs_Trauma'] for g in grp.values())))
print("  EcoSeason:", dict(Counter(g['EcoSeason'] for g in grp.values())))
print("  COD_category (disease only):",
      dict(Counter(g['COD_category'] for g in grp.values() if 'disease' in g['Disease_vs_Trauma'].lower())))
# bycatch check
bycatch=['TV220031','TV230063','TV240057','TV250063','TV250064']
print("\n  BYCATCH-5 grouping (should all be Trauma):")
for b in bycatch:
    print(f"    {b}: DvT={grp.get(b,{}).get('Disease_vs_Trauma','MISSING')} Eco={grp.get(b,{}).get('EcoSeason','?')}")

print("\n## CANONICAL TABLES (actual counts)")
for name,qza in [
    ('16S noControls','qiime2/dada2/table_16S_noControls.qza'),
    ('16S rarefied (diversity)','qiime2/diversity/core_metrics_16S/rarefied_table.qza'),
    ('18S excl_Aves','results/18S/all/tables/table_filtered_excl_Aves.qza'),
    ('MiFish PREY decontam','qiime2/MiFish/all/dada2/table_MiFish_PREY_decontam_2026-07-10.qza'),
    ('cytB PREY decontam','qiime2/cytb/all/dada2/table_cytB_PREY_decontam_2026-07-10.qza'),
]:
    r=table_stats(qza)
    if not r: print(f"  {name}: MISSING ({qza})"); continue
    nasv,reads,pb=r
    dvt=dict(Counter(grp.get(b,{}).get('Disease_vs_Trauma','?') for b in pb))
    line=f"  {name}: {nasv} ASVs, {reads:,} reads, {len(pb)} birds | DvT {dvt}"
    print(line)
    # for diet markers, show usable cohorts at floors
    if 'MiFish' in name:
        for fl in [100]:
            u={b for b,v in pb.items() if v>=fl}
            print(f"      >={fl} reads: {len(u)} birds | DvT {dict(Counter(grp.get(b,{}).get('Disease_vs_Trauma','?') for b in u))}")
    if 'cytB' in name:
        for fl in [50]:
            u={b for b,v in pb.items() if v>=fl}
            print(f"      >={fl} reads: {len(u)} birds | DvT {dict(Counter(grp.get(b,{}).get('Disease_vs_Trauma','?') for b in u))}")
print("\n(END — this is ground truth. Rebuild all docs from THIS.)")
