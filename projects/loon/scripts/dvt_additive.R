#!/usr/bin/env Rscript
# Additive PERMANOVA: community ~ DvT + EcoSeason, by="terms" (matches manuscript methods)
suppressMessages(library(vegan))
args <- commandArgs(trailingOnly=TRUE)
dm_path <- args[1]; md_path <- args[2]
D <- as.dist(as.matrix(read.table(dm_path, header=TRUE, row.names=1, sep="\t", check.names=FALSE)))
md <- read.table(md_path, header=TRUE, row.names=1, sep="\t", check.names=FALSE,
                 comment.char="", quote="")
md <- md[md[[1]]!="categorical" & rownames(md)!="#q2:types",, drop=FALSE]
ids <- labels(D); md <- md[ids,, drop=FALSE]
md$DvT <- factor(md$DvT); md$EcoSeason <- factor(md$EcoSeason)
set.seed(42)
cat("=== additive: community ~ DvT + EcoSeason (by='terms', 999 perms) ===\n")
print(adonis2(D ~ DvT + EcoSeason, data=md, by="terms", permutations=999))
cat("\n=== within-season permutations (DvT effect conditioned on Season) ===\n")
set.seed(42)
h <- how(nperm=999, blocks=md$EcoSeason)
print(adonis2(D ~ DvT, data=md, permutations=h))
