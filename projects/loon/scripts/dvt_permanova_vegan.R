#!/usr/bin/env Rscript
# dvt_permanova_vegan.R -- primary DvT PERMANOVA for all 4 metrics in vegan,
# matching the manuscript methods (adonis2). Reports pseudo-F, R2, raw p,
# BH-FDR q across the 4 metrics, and PERMDISP (betadisper/permutest) p.
suppressMessages(library(vegan))
args <- commandArgs(trailingOnly=TRUE)
md_path <- args[1]; gcol <- args[2]; dm_specs <- args[-(1:2)]

md <- read.table(md_path, header=TRUE, row.names=1, sep="\t",
                 check.names=FALSE, comment.char="", quote="")
md <- md[rownames(md) != "#q2:types", , drop=FALSE]

res <- data.frame()
for (spec in dm_specs) {
  parts <- strsplit(spec, ":", fixed=TRUE)[[1]]
  label <- parts[1]; path <- paste(parts[-1], collapse=":")
  M <- as.matrix(read.table(path, header=TRUE, row.names=1, sep="\t", check.names=FALSE))
  ids <- intersect(rownames(M), rownames(md))
  M <- M[ids, ids]; D <- as.dist(M)
  g <- factor(md[ids, gcol])
  set.seed(42)
  a <- adonis2(D ~ g, permutations=999, by="terms")
  set.seed(42)
  bd <- betadisper(D, g)
  pt <- permutest(bd, permutations=999)
  res <- rbind(res, data.frame(
    metric=label, n=length(ids),
    pseudoF=a$F[1], R2=a$R2[1], p=a$`Pr(>F)`[1],
    permdisp_p=pt$tab$`Pr(>F)`[1]))
}
res$q_BH <- p.adjust(res$p, method="BH")
res <- res[, c("metric","n","pseudoF","R2","p","q_BH","permdisp_p")]
res[,3:7] <- round(res[,3:7], 4)
cat("=== DvT PERMANOVA (vegan adonis2, 999 perms, seed=42) ===\n")
print(res, row.names=FALSE)
write.table(res, "analysis_DvT_2026-07-08/outliers/dvt_permanova_vegan.tsv",
            sep="\t", quote=FALSE, row.names=FALSE)
cat("\nq_BH = Benjamini-Hochberg across the metrics; PERMDISP = betadisper+permutest\n")
