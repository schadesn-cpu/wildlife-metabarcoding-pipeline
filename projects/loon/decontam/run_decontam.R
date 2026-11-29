suppressMessages({library(decontam); library(phyloseq)})
setwd("decontam_check_2026")

# read ASV x sample table (skip biom comment line)
raw <- read.delim("asv_table.tsv", skip=1, row.names=1, check.names=FALSE)
mat <- as.matrix(raw)                      # ASVs x samples
otu <- otu_table(mat, taxa_are_rows=TRUE)

# mark negative controls (extraction blank + NTC). PAC is positive -> NOT a control.
samps <- colnames(mat)
is.neg <- grepl("^XB-16S|^NTC-16S", samps)
sd <- data.frame(row.names=samps, is.neg=is.neg)
ps <- phyloseq(otu, sample_data(sd))

cat("Negative controls used:", samps[is.neg], "\n")
cat("Total ASVs:", ntaxa(ps), " samples:", nsamples(ps), "\n\n")

# prevalence method, default threshold 0.1, then the stricter 0.5
for (thr in c(0.1, 0.5)) {
  res <- isContaminant(ps, method="prevalence", neg="is.neg", threshold=thr)
  n <- sum(res$contaminant, na.rm=TRUE)
  cat(sprintf("threshold=%.1f -> %d contaminant ASVs flagged\n", thr, n))
  write.csv(res[order(-res$contaminant),], sprintf("decontam_result_thr%.1f.csv", thr))
}

# detail at default threshold
res <- isContaminant(ps, method="prevalence", neg="is.neg", threshold=0.1)
flagged <- rownames(res)[which(res$contaminant)]
cat("\nFlagged ASV IDs (thr 0.1):\n"); print(flagged)
writeLines(flagged, "flagged_asv_ids.txt")
cat("\nDone. Review decontam_result_thr0.1.csv\n")
