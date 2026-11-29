#!/usr/bin/env Rscript
# Additive PERMANOVA: community ~ CadaverBin + EcoSeason, by="terms"
# Tests whether EcoSeason explains gut variation AFTER accounting for decomposition (CadaverBin).
# Order matters with by="terms": CadaverBin entered first, EcoSeason tested on the residual.
suppressMessages(library(vegan))
args <- commandArgs(trailingOnly=TRUE)
dm_path <- args[1]; md_path <- args[2]
term2  <- ifelse(length(args) >= 3, args[3], "CadaverBin")  # confound term (entered first)

D <- as.dist(as.matrix(read.table(dm_path, header=TRUE, row.names=1, sep="\t", check.names=FALSE)))
md <- read.table(md_path, header=TRUE, row.names=1, sep="\t", check.names=FALSE,
                 comment.char="", quote="")
md <- md[rownames(md)!="#q2:types",, drop=FALSE]

# align to distance matrix ids, drop rows with blank in either term
ids <- labels(D)
md <- md[ids,, drop=FALSE]
keep <- !is.na(md[[term2]]) & md[[term2]]!="" & !is.na(md$EcoSeason) & md$EcoSeason!=""
md <- md[keep,, drop=FALSE]
D  <- as.dist(as.matrix(D)[rownames(md), rownames(md)])

md[[term2]]   <- factor(md[[term2]])
md$EcoSeason  <- factor(md$EcoSeason)
cat(sprintf("n = %d after dropping blanks\n", nrow(md)))
cat(sprintf("%s levels: %s\n", term2, paste(levels(md[[term2]]), collapse=", ")))
cat(sprintf("EcoSeason levels: %s\n\n", paste(levels(md$EcoSeason), collapse=", ")))

set.seed(42)
cat(sprintf("=== additive: community ~ %s + EcoSeason (by='terms', 999 perms) ===\n", term2))
f <- as.formula(sprintf("D ~ %s + EcoSeason", term2))
print(adonis2(f, data=md, by="terms", permutations=999))

cat("\n=== reverse order: community ~ EcoSeason + ", term2, " (season first) ===\n", sep="")
f2 <- as.formula(sprintf("D ~ EcoSeason + %s", term2))
set.seed(42)
print(adonis2(f2, data=md, by="terms", permutations=999))
