# Usage (from the repository root): Rscript analysis/R/02_richness_mixed_models.R  (after 01_microbiome.R)  ->  results/microbiome_richness_mixed_models.csv
# Mixed-model confirmation of the control richness trends (sample values, genotype as random intercept, Kenward-Roger), on the re-computed richness
suppressMessages({library(lme4); library(lmerTest)}); r <- read.csv("results/microbiome_richness.csv"); RANK <- c(G1 = 0, G2 = 0, G3 = 1, G4 = 1, G5 = 2, G6 = 3, G7 = 3, G8 = 4, G9 = 5, G10 = 6)
out <- do.call(rbind, lapply(c("16S", "nosZ", "acdS", "ITS"), function(m) { a <- r[r$marker == m & r$Treatment == "control", ]; a$rank <- RANK[a$Genotype]
  co <- coef(summary(lmer(log(richness) ~ rank + (1 | Genotype), data = a), ddf = "Kenward-Roger"))["rank", ]; data.frame(marker = m, n = nrow(a), slope_log = co[1], P = co[5]) }))
out$P_BH <- p.adjust(out$P, "BH"); write.csv(out, "results/microbiome_richness_mixed_models.csv", row.names = FALSE); print(out, digits = 3, row.names = FALSE)
