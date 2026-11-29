#!/usr/bin/env bash
# ==========================================================================
# overnight_review.sh  --  SAFE overnight compute job for loon 16S decontam
#
# Computes the decision package; does NOT commit any final answer.
# - writes ONLY to a new timestamped dir (analysis_overnight_<stamp>/)
# - touches NOTHING canonical and nothing in the archive
# - GUARD: refuses to run on a low-depth (wrong) table
# - resilient: a failure in a late stage will not destroy earlier results
# - fails LOUD: worst case is "partial/nothing computed", never corruption
#
# Run from the loon_project root, inside the qiime2-amplicon-2024.5 env.
#   bash overnight_review.sh --preflight     # 10-sec check only, then exit
#   bash overnight_review.sh                 # full run
# ==========================================================================

set -uo pipefail   # NOT -e: we handle errors per-stage so one failure != total loss

STAMP=$(date +%Y-%m-%d_%H%M)
OUT="analysis_overnight_${STAMP}"
mkdir -p "$OUT"
LOG="$OUT/run.log"
exec > >(tee -a "$LOG") 2>&1
echo "=== overnight review started $(date) ==="
echo "output dir: $OUT   (nothing outside this dir is modified)"

PREFLIGHT_ONLY=0
[ "${1:-}" = "--preflight" ] && PREFLIGHT_ONLY=1

# ---- canonical HEALTHY inputs only -------------------------------------
T_ALL=qiime2/dada2/table_16S.qza                    # incl. controls (for decontam)
T_DVT=qiime2/dada2/table_16S_DvT_noUnassigned.qza   # healthy DvT analysis table
TREE=qiime2/diversity/rooted-tree_16S.qza
META=metadata/qiime/metadata_16S_cod.tsv            # has Group + long IDs

# ---- PREFLIGHT ----------------------------------------------------------
echo; echo "=== PREFLIGHT ==="
fail=0
chk(){ if [ -e "$1" ]; then echo "  OK        $1"; else echo "  MISSING   $1"; fail=1; fi; }
chk "$T_ALL"; chk "$T_DVT"; chk "$TREE"; chk "$META"

# auto-discover the 16S taxonomy artifact
TAX=$(find qiime2 -iname '*taxonomy*.qza' 2>/dev/null | grep -i '16s' | head -1)
[ -z "$TAX" ] && TAX=$(find qiime2 -iname '*taxonomy*.qza' 2>/dev/null | head -1)
if [ -n "$TAX" ] && [ -e "$TAX" ]; then echo "  OK        taxonomy: $TAX"; else
  echo "  NOTE      no taxonomy .qza found -> read-fate + ANCOM-BC will be skipped"; TAX=""; fi

# decontam availability
if Rscript -e 'quit(status=!requireNamespace("decontam",quietly=TRUE))' 2>/dev/null; then
  echo "  OK        R package 'decontam' available"; HAVE_DECONTAM=1
else
  echo "  NOTE      'decontam' not installed -> decontam + provisional re-tests skipped"; HAVE_DECONTAM=0
fi

# HEALTHY-TABLE GUARD -- refuse to proceed on a low-depth table
GUARD=$(python3 - "$T_DVT" <<'PY'
import sys,subprocess,tempfile,os
try:
    import biom,numpy as np
    q=sys.argv[1]; d=tempfile.mkdtemp()
    subprocess.run(["qiime","tools","export","--input-path",q,"--output-path",d],
                   check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    t=biom.load_table(os.path.join(d,"feature-table.biom")); s=t.sum('sample')
    print(f"OK {int(np.median(s))} {len(s)}")
except Exception as e:
    print(f"ERR {e}")
PY
)
echo "  guard: DvT table median/samples -> $GUARD"
med=$(echo "$GUARD" | awk '{print $2}')
if ! echo "$GUARD" | grep -q '^OK'; then echo "  GUARD could not read table -> stopping."; exit 2; fi
if [ "$med" -lt 10000 ]; then
  echo "  *** ABORT: median depth $med < 10000 -> this is the WRONG (low-depth) table. Refusing. ***"; exit 3; fi
echo "  GUARD PASSED: healthy table confirmed (median $med)."

if [ "$fail" -ne 0 ]; then echo; echo "PREFLIGHT FAILED (missing core inputs). Nothing computed."; exit 1; fi
echo "PREFLIGHT PASSED."
[ "$PREFLIGHT_ONLY" -eq 1 ] && { echo "(--preflight only; exiting before compute.)"; exit 0; }

# ---- STAGE B: read-fate accounting -------------------------------------
if [ -n "$TAX" ]; then
echo; echo "=== STAGE B: read-fate accounting (table_16S, all samples) ==="
python3 - "$T_ALL" "$TAX" "$OUT" <<'PY' || echo "  STAGE B FAILED (see log) -- continuing"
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
obs=list(t.ids('observation')); samples=list(t.ids('sample'))
arr=t.matrix_data.toarray()  # obs x sample
agg={}
for oi,o in enumerate(obs):
    c=cat(tx.get(o,""))
    agg.setdefault(c,np.zeros(len(samples)))
    agg[c]+=arr[oi]
res=pd.DataFrame(agg,index=samples); res["TOTAL"]=res.sum(axis=1)
res.round(0).astype(int).to_csv(os.path.join(out,"readfate_per_sample.tsv"),sep="\t")
overall=res.drop(columns="TOTAL").sum(axis=0).sort_values(ascending=False)
pct=(overall/overall.sum()*100).round(2)
summ=pd.DataFrame({"reads":overall.astype(int),"pct_%":pct})
summ.to_csv(os.path.join(out,"readfate_overall.tsv"),sep="\t")
print(summ.to_string())
b=int(overall.get("Bacteria",0))
print(f"\nBacteria total = {b:,}")
print("INTERPRET: if Bacteria >> ~130k, the bacteria_all table is OVER-FILTERED (broken).")
print("           if Bacteria ~ 130k, the low bacterial depth is REAL (host/mito dominate).")
PY
fi

# ---- STAGE C: decontam diagnostics -------------------------------------
if [ "$HAVE_DECONTAM" -eq 1 ]; then
echo; echo "=== STAGE C: decontam (prevalence) -- controls = NTC/XB ==="
qiime tools export --input-path "$T_ALL" --output-path "$OUT/_tall" >/dev/null 2>&1
biom convert -i "$OUT/_tall/feature-table.biom" -o "$OUT/_tall/ft.tsv" --to-tsv >/dev/null 2>&1
Rscript - "$OUT" <<'RS' || echo "  STAGE C FAILED (see log) -- continuing"
suppressMessages(library(decontam))
out<-commandArgs(trailingOnly=TRUE)[1]
ft<-read.delim(file.path(out,"_tall","ft.tsv"),skip=1,row.names=1,check.names=FALSE)
samples<-colnames(ft)
neg<- grepl("NTC|XB", samples, ignore.case=TRUE) & !grepl("PAC", samples, ignore.case=TRUE)
cat("negative-control samples detected:\n"); print(samples[neg])
if(sum(neg)==0){ cat("NO NTC/XB controls found by pattern -> skipping decontam.\n"); quit(status=0) }
mat<-t(as.matrix(ft)); mode(mat)<-"numeric"
for(thr in c(0.1,0.5)){
  res<-isContaminant(mat, method="prevalence", neg=neg, threshold=thr)
  con<-rownames(res)[which(res$contaminant %in% TRUE)]
  writeLines(con, file.path(out, sprintf("decontam_contaminants_thr%.1f.txt",thr)))
  cat(sprintf("threshold %.1f: %d features flagged as contaminants\n", thr, length(con)))
}
RS
# join the thr0.5 list to taxonomy for easy review
if [ -n "$TAX" ] && [ -s "$OUT/decontam_contaminants_thr0.5.txt" ]; then
python3 - "$OUT/decontam_contaminants_thr0.5.txt" "$TAX" "$T_ALL" "$OUT" <<'PY' || echo "  (taxonomy join skipped)"
import sys,subprocess,tempfile,os,biom,pandas as pd
con,tax,tab,out=sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4]
ids=[l.strip() for l in open(con) if l.strip()]
d2=tempfile.mkdtemp(); d1=tempfile.mkdtemp()
subprocess.run(["qiime","tools","export","--input-path",tax,"--output-path",d2],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
subprocess.run(["qiime","tools","export","--input-path",tab,"--output-path",d1],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
tx=pd.read_csv(os.path.join(d2,"taxonomy.tsv"),sep="\t").set_index("Feature ID")["Taxon"]
t=biom.load_table(os.path.join(d1,"feature-table.biom")); tot=t.sum('observation')
totd=dict(zip(t.ids('observation'),tot))
rows=[(i, int(totd.get(i,0)), tx.get(i,"")) for i in ids]
df=pd.DataFrame(rows,columns=["feature","total_reads","taxon"]).sort_values("total_reads",ascending=False)
df.to_csv(os.path.join(out,"decontam_thr0.5_with_taxonomy.tsv"),sep="\t",index=False)
print("\nTop flagged contaminants by abundance (thr 0.5):")
print(df.head(15).to_string(index=False))
PY
fi
fi

# ---- STAGE D: PROVISIONAL re-tests on decontaminated healthy table ------
CON="$OUT/decontam_contaminants_thr0.5.txt"
if [ -s "$CON" ]; then
echo; echo "=== STAGE D (PROVISIONAL): remove flagged ASVs (thr0.5), re-test at depth 8000 ==="
printf "feature-id\n" > "$OUT/_excl.tsv"; cat "$CON" >> "$OUT/_excl.tsv"
qiime feature-table filter-features --i-table "$T_DVT" \
  --m-metadata-file "$OUT/_excl.tsv" --p-exclude-ids \
  --o-filtered-table "$OUT/dvt_decontam.qza" >/dev/null 2>&1 \
  && echo "  built decontaminated DvT table" || echo "  filter-features FAILED -- skipping D"

if [ -e "$OUT/dvt_decontam.qza" ]; then
  qiime diversity core-metrics-phylogenetic --i-table "$OUT/dvt_decontam.qza" \
    --i-phylogeny "$TREE" --p-sampling-depth 8000 --m-metadata-file "$META" \
    --output-dir "$OUT/dvt_decontam_cm8000" >/dev/null 2>&1 \
    && echo "  core-metrics done" || echo "  core-metrics FAILED -- skipping PERMANOVA"

  if [ -d "$OUT/dvt_decontam_cm8000" ]; then
    echo "  --- PROVISIONAL disease PERMANOVA (decontaminated, depth 8000) ---"
    for M in jaccard bray_curtis unweighted_unifrac weighted_unifrac; do
      qiime tools export --input-path "$OUT/dvt_decontam_cm8000/${M}_distance_matrix.qza" \
        --output-path "$OUT/_dm_$M" >/dev/null 2>&1
      python3 - "$OUT/_dm_$M/distance-matrix.tsv" "$META" "$M" <<'PY' || echo "    $M: failed"
import sys,pandas as pd
from skbio import DistanceMatrix
from skbio.stats.distance import permanova
dm=DistanceMatrix.read(sys.argv[1]); m=pd.read_csv(sys.argv[2],sep="\t",index_col=0)
m=m[~m.index.astype(str).str.startswith("#")]
g=m.reindex(dm.ids)["Group"]
r=permanova(dm,g,permutations=999)
print("    %s: n=%d F=%.3f p=%.3f"%(sys.argv[3],int(r["sample size"]),r["test statistic"],r["p-value"]))
PY
    done
  fi
fi
else
  echo; echo "=== STAGE D skipped (no decontam list) ==="
fi

# ---- STAGE E: ANCOM-BC PROVISIONAL (disease, decontaminated genus table)-
if [ -n "$TAX" ] && [ -e "$OUT/dvt_decontam.qza" ]; then
echo; echo "=== STAGE E (PROVISIONAL): ANCOM-BC disease on decontaminated table ==="
qiime taxa collapse --i-table "$OUT/dvt_decontam.qza" --i-taxonomy "$TAX" \
  --p-level 6 --o-collapsed-table "$OUT/dvt_decontam_L6.qza" >/dev/null 2>&1
qiime composition ancombc --i-table "$OUT/dvt_decontam_L6.qza" \
  --m-metadata-file "$META" --p-formula 'Group' \
  --o-differentials "$OUT/ancombc_decontam.qza" >/dev/null 2>&1 \
  && { qiime tools export --input-path "$OUT/ancombc_decontam.qza" --output-path "$OUT/ancombc_export" >/dev/null 2>&1; echo "  ANCOM-BC done -> $OUT/ancombc_export/ (review q_val_slice.csv)"; } \
  || echo "  ANCOM-BC FAILED (check Group levels / min sample size) -- skipping"
fi

# ---- SUMMARY ------------------------------------------------------------
echo; echo "=== writing SUMMARY ==="
{
  echo "OVERNIGHT REVIEW SUMMARY   $(date)"
  echo "output dir: $OUT"
  echo
  echo "[1] READ-FATE (does Bacteria ~ 2M or ~130k?)"
  [ -f "$OUT/readfate_overall.tsv" ] && cat "$OUT/readfate_overall.tsv" || echo "  (skipped)"
  echo
  echo "[2] DECONTAM flagged counts:"
  for f in "$OUT"/decontam_contaminants_thr*.txt; do [ -e "$f" ] && echo "  $(basename "$f"): $(wc -l < "$f") features"; done
  [ -f "$OUT/decontam_thr0.5_with_taxonomy.tsv" ] && { echo "  -> review: $OUT/decontam_thr0.5_with_taxonomy.tsv"; }
  echo
  echo "[3] PROVISIONAL disease PERMANOVA (decontaminated, depth 8000): see run.log STAGE D"
  echo "[4] PROVISIONAL ANCOM-BC: see $OUT/ancombc_export/q_val_slice.csv"
  echo
  echo "MORNING REVIEW CHECKLIST:"
  echo "  a. read-fate: is bacteria_all broken or is low biomass real?"
  echo "  b. decontam list: are Enterococcus/Escherichia/Hafnia actually flagged? (col 'taxon')"
  echo "  c. provisional PERMANOVA: did disease hold at real depth after removing ONLY flagged ASVs?"
  echo "  d. NOTHING here is committed to the manuscript -- decide after you review."
} > "$OUT/SUMMARY.txt"
cat "$OUT/SUMMARY.txt"
echo; echo "=== overnight review finished $(date) ==="
