#!/usr/bin/env bash
# ==========================================================================
# redo_taxonomy_stages.sh  --  re-run ONLY the taxonomy-dependent stages
# with the PINNED refined taxonomy, GUARDED against the validated ~6%.
# Writes to a new dir. Touches nothing else.
# ==========================================================================
set -uo pipefail

# ---- PINNED inputs (NO auto-discovery, NO head -1) ----
T_ALL=qiime2/dada2/table_16S.qza
TAX=qiime2/16S/all/blast_refine/refined_taxonomy_16S.qza
DVT_DECON=analysis_overnight_2026-06-19_2106/dvt_decontam.qza   # valid table from overnight
META=metadata/qiime/metadata_16S_cod.tsv

STAMP=$(date +%Y-%m-%d_%H%M)
OUT="analysis_taxfix_${STAMP}"; mkdir -p "$OUT"
exec > >(tee -a "$OUT/run.log") 2>&1
echo "=== taxonomy-fix rerun $(date) ==="
echo "taxonomy (PINNED): $TAX"
echo "output: $OUT"

for f in "$T_ALL" "$TAX" "$META"; do [ -e "$f" ] || { echo "MISSING: $f -- abort"; exit 1; }; done

# ---- TAXONOMY GUARD: validated ~5.96% Unassigned; abort if >15% ----
echo; echo "=== TAXONOMY GUARD (validated ~5.96% Unassigned) ==="
GUARD=$(python3 - "$T_ALL" "$TAX" <<'PY'
import sys,subprocess,tempfile,os,biom,pandas as pd
tab,tax=sys.argv[1],sys.argv[2]
d1=tempfile.mkdtemp(); d2=tempfile.mkdtemp()
subprocess.run(["qiime","tools","export","--input-path",tab,"--output-path",d1],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
subprocess.run(["qiime","tools","export","--input-path",tax,"--output-path",d2],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
t=biom.load_table(os.path.join(d1,"feature-table.biom"))
ab=dict(zip(t.ids('observation'),t.sum('observation'))); tot=sum(ab.values())
tx=pd.read_csv(os.path.join(d2,"taxonomy.tsv"),sep="\t").set_index("Feature ID")["Taxon"]
un=sum(v for f,v in ab.items() if (f not in tx.index) or str(tx.get(f,"")).strip()=="" or str(tx.get(f,"")).startswith("Unassigned"))
print("%.2f"%(un/tot*100))
PY
)
echo "  Unassigned = ${GUARD}%"
awk "BEGIN{exit !($GUARD>15)}" && { echo "  *** ABORT: ${GUARD}% Unassigned > 15% -- NOT the refined taxonomy. Stopping. ***"; exit 3; }
echo "  GUARD PASSED (matches validated ~6%)."

# ---- read-fate (corrected) ----
echo; echo "=== READ-FATE (refined taxonomy) ==="
python3 - "$T_ALL" "$TAX" "$OUT" <<'PY' || echo "  read-fate FAILED (see log)"
import sys,subprocess,tempfile,os,biom,numpy as np,pandas as pd
tab,tax,out=sys.argv[1],sys.argv[2],sys.argv[3]
d1=tempfile.mkdtemp(); d2=tempfile.mkdtemp()
subprocess.run(["qiime","tools","export","--input-path",tab,"--output-path",d1],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
subprocess.run(["qiime","tools","export","--input-path",tax,"--output-path",d2],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
t=biom.load_table(os.path.join(d1,"feature-table.biom"))
tx=pd.read_csv(os.path.join(d2,"taxonomy.tsv"),sep="\t").set_index("Feature ID")["Taxon"]
def cat(s):
    s=str(s)
    if "Mitochondria" in s: return "Mitochondria"
    if "Chloroplast" in s:  return "Chloroplast"
    if s.strip()=="" or s.startswith("Unassigned"): return "Unassigned"
    if "Archaea" in s:   return "Archaea"
    if "Bacteria" in s:  return "Bacteria"
    if "Eukaryota" in s: return "Eukaryota(host/other)"
    return "Other"
obs=list(t.ids('observation')); samples=list(t.ids('sample')); arr=t.matrix_data.toarray()
agg={}
for oi,o in enumerate(obs):
    c=cat(tx.get(o,"")); agg.setdefault(c,np.zeros(len(samples))); agg[c]+=arr[oi]
res=pd.DataFrame(agg,index=samples); res["TOTAL"]=res.sum(axis=1)
res.round(0).astype(int).to_csv(os.path.join(out,"readfate_per_sample.tsv"),sep="\t")
overall=res.drop(columns="TOTAL").sum(axis=0).sort_values(ascending=False)
pct=(overall/overall.sum()*100).round(2)
out_df=pd.DataFrame({"reads":overall.astype(int),"pct_%":pct})
out_df.to_csv(os.path.join(out,"readfate_overall.tsv"),sep="\t")
print(out_df.to_string())
b=int(overall.get("Bacteria",0))
print(f"\nBacteria total = {b:,}")
print("INTERPRET: Bacteria >> 134k -> bacteria_all over-filtered/broken (healthy table is real data).")
print("           Bacteria ~ 134k -> low bacterial biomass is genuinely real.")
PY

# ---- ANCOM-BC genus (corrected) on the VALID decontaminated table ----
if [ -e "$DVT_DECON" ]; then
echo; echo "=== ANCOM-BC disease (refined taxonomy, decontaminated table) ==="
qiime taxa collapse --i-table "$DVT_DECON" --i-taxonomy "$TAX" --p-level 6 \
  --o-collapsed-table "$OUT/dvt_decon_L6.qza" >/dev/null 2>&1
qiime composition ancombc --i-table "$OUT/dvt_decon_L6.qza" --m-metadata-file "$META" \
  --p-formula 'Group' --o-differentials "$OUT/ancombc.qza" >/dev/null 2>&1 \
  && { qiime tools export --input-path "$OUT/ancombc.qza" --output-path "$OUT/ancombc_export" >/dev/null 2>&1; \
       echo "  done -> $OUT/ancombc_export/  (review q_val_slice.csv: which genera q<0.05?)"; } \
  || echo "  ANCOM-BC failed (check Group levels / n) -- skipping"
else
  echo "  ($DVT_DECON not found -- skipping ANCOM-BC)"
fi

echo; echo "=== done $(date) ==="
echo "Review: $OUT/readfate_overall.tsv  and  $OUT/ancombc_export/q_val_slice.csv"
