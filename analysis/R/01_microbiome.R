#!/usr/bin/env Rscript
# Rhizosphere microbiome of the control and flooding samples: variance partition, flooding shift of each genotype and richness, per marker.
# Input: phyloseq objects in data/sequences/ (16S, ITS, nosZ, acdS). Output: results/microbiome_*.csv.
# Usage (from the repository root): Rscript analysis/R/01_microbiome.R
# Steps per marker: (1) control and flooding rhizosphere samples of the ten genotypes with at least 1,000 reads; (2) counts summed to genus,
# relative abundance, Bray-Curtis; (3) sequential variance partition (vegan::adonis2 for the shares; own code as a second computation);
# (4) flooding tested by permuting pots within genotype (9,999 permutations); class terms tested exactly over all 3,150 regroupings of the
# genotypes into classes of the observed sizes; (5) class effect within each treatment; (6) shift of each genotype (distance between its
# control and flooding centroids); (7) richness as the expected number of ASVs at a common depth (vegan::rarefy, analytic, no random draw).
suppressMessages({library(phyloseq); library(vegan)}); set.seed(20261206)
args <- commandArgs(trailingOnly = TRUE); IN <- if (length(args)) args[1] else "data/sequences"
FILES <- c(`16S` = "ps_16s.rds", ITS = "ps_its.rds", nosZ = "ps_nosz.rds", acdS = "ps_acdS.rds"); DEPTH_ALPHA <- c(`16S` = 10000, ITS = 5000, nosZ = 2000, acdS = 2000)
GEN <- paste0("G", 1:10); RANK <- c(0, 0, 1, 1, 2, 3, 3, 4, 5, 6); names(RANK) <- GEN                      # seven classes, wild to modern
gower <- function(D) { A <- -0.5 * D^2; n <- nrow(A); J <- diag(n) - matrix(1 / n, n, n); J %*% A %*% J }
ssq <- function(X, G) { Q <- qr.Q(qr(cbind(1, X))); sum(Q * (G %*% Q)) }                                  # trace(H G); the intercept adds nothing because G is centred
# all 3,150 regroupings: three unordered pairs out of ten genotypes, the other four alone
PART <- list(); cb <- combn(10, 2)
for (i in seq_len(ncol(cb))) { r1 <- setdiff(1:10, cb[, i]); c2 <- combn(r1, 2); c2 <- c2[, c2[1, ] > cb[1, i], drop = FALSE]
  for (j in seq_len(ncol(c2))) { r2 <- setdiff(r1, c2[, j]); c3 <- combn(r2, 2); c3 <- c3[, c3[1, ] > c2[1, j], drop = FALSE]
    for (k in seq_len(ncol(c3))) { g <- integer(10); g[cb[, i]] <- 1; g[c2[, j]] <- 2; g[c3[, k]] <- 3; g[g == 0] <- 4:7; PART[[length(PART) + 1]] <- g } } }
stopifnot(length(PART) == 3150)
OBS <- c(1, 1, 2, 2, 4, 3, 3, 5, 6, 7)                                                                    # the real grouping (G1,G2 | G3,G4 | G6,G7 | G5 | G8 | G9 | G10)
res <- list(); shift <- data.frame(Genotype = GEN, rank = RANK); rich <- list(); counts <- list()
for (m in names(FILES)) {
  ps <- readRDS(file.path(IN, FILES[[m]])); otu <- as(slot(ps, "otu_table"), "matrix"); if (!isTRUE(slot(slot(ps, "otu_table"), "taxa_are_rows"))) otu <- t(otu)
  sd <- as.data.frame(as(slot(ps, "sam_data"), "data.frame")); tr <- tolower(gsub("[^A-Za-z]", "", as.character(sd$Treatment))); geno <- as.character(sd$Genotype)
  use <- tr %in% c("control", "flooding") & geno %in% GEN; reads <- colSums(otu)
  keep <- use & reads >= 1000; cat(sprintf("\n%s: %d control and flooding samples, %d with >= 1,000 reads (dropped: %s)\n", m, sum(use), sum(keep), paste(colnames(otu)[use & !keep], collapse = ", ")))
  o <- otu[, keep]; g <- factor(geno[keep], GEN); fl <- factor(tr[keep], c("control", "flooding")); gi <- as.integer(g)
  counts[[m]] <- as.data.frame(table(Genotype = g, Treatment = fl)); counts[[m]]$marker <- m
  tx <- as(slot(ps, "tax_table"), "matrix")[rownames(o), , drop = FALSE]; gen <- ifelse(is.na(tx[, "Genus"]) | tx[, "Genus"] == "", paste0("Unclassified_", tx[, "Family"]), tx[, "Genus"])
  og <- rowsum(o, gen); og <- og[rowSums(og) > 0, ]; rel <- sweep(og, 2, colSums(og), "/"); D <- as.matrix(vegdist(t(rel), method = "bray")); G <- gower(D); tot <- sum(diag(G))
  Fm <- model.matrix(~ fl)[, -1, drop = FALSE]
  terms <- function(grp) { cl <- factor(grp[gi]); C <- model.matrix(~ cl)[, -1, drop = FALSE]; CF <- C * as.vector(Fm); s1 <- ssq(Fm, G); s2 <- ssq(cbind(Fm, C), G); s3 <- ssq(cbind(Fm, C, CF), G); c(flooding = s1, class = s2 - s1, inter = s3 - s2) / tot }
  ob <- terms(OBS); al <- t(sapply(PART, terms))
  ad <- adonis2(as.dist(D) ~ fl + factor(OBS[gi]) + fl:factor(OBS[gi]), by = "terms", permutations = 0)                          # independent computation of the shares
  stopifnot(max(abs(ad$R2[1:3] - ob)) < 1e-8)
  pf <- { s0 <- ssq(Fm, G); n <- 9999; hit <- 0; for (b in 1:n) { f2 <- fl; for (gg in GEN) { ix <- which(g == gg); f2[ix] <- sample(fl[ix]) }; hit <- hit + (ssq(model.matrix(~ f2)[, -1, drop = FALSE], G) >= s0 - 1e-12) }; (hit + 1) / (n + 1) }
  simple <- sapply(c("control", "flooding"), function(t) { ix <- which(fl == t); Gt <- gower(D[ix, ix]); f <- function(grp) { cl <- factor(grp[gi[ix]]); ssq(model.matrix(~ cl)[, -1, drop = FALSE], Gt) / sum(diag(Gt)) }; o1 <- f(OBS); c(o1, mean(sapply(PART, f) >= o1 - 1e-12)) })
  res[[m]] <- data.frame(marker = m, n = sum(keep), genera = nrow(og), flooding_R2 = ob[1], flooding_P_within_genotype = pf, class_R2 = ob[2], class_P_exact = mean(al[, 2] >= ob[2] - 1e-12),
                         class_x_flooding_R2 = ob[3], class_x_flooding_P_exact = mean(al[, 3] >= ob[3] - 1e-12), class_total_R2 = ob[2] + ob[3], class_total_P_exact = mean(al[, 2] + al[, 3] >= ob[2] + ob[3] - 1e-12),
                         class_in_control_R2 = simple[1, 1], class_in_control_P_exact = simple[2, 1], class_in_flooding_R2 = simple[1, 2], class_in_flooding_P_exact = simple[2, 2])
  D2 <- D^2; shift[[m]] <- sapply(GEN, function(gg) { a <- which(g == gg & fl == "control"); b <- which(g == gg & fl == "flooding"); sqrt(max(mean(D2[a, b]) - 0.5 * sum(D2[a, a]) / length(a)^2 - 0.5 * sum(D2[b, b]) / length(b)^2, 0)) })
  ka <- use & reads >= DEPTH_ALPHA[[m]]; oa <- otu[, ka]; depth <- min(colSums(oa)); er <- as.numeric(rarefy(t(oa), depth))
  rich[[m]] <- data.frame(marker = m, sample = colnames(oa), Genotype = geno[ka], Treatment = tr[ka], reads = colSums(oa), depth = depth, richness = er)
  cat(sprintf("   richness: %d samples with >= %d reads, expected richness at %d reads\n", sum(ka), DEPTH_ALPHA[[m]], depth))
}
R <- do.call(rbind, res); write.csv(R, "results/microbiome_variance_partition.csv", row.names = FALSE); write.csv(shift, "results/microbiome_shift.csv", row.names = FALSE)
write.csv(do.call(rbind, rich), "results/microbiome_richness.csv", row.names = FALSE); write.csv(do.call(rbind, counts), "results/microbiome_sample_counts.csv", row.names = FALSE)
print(format(R, digits = 3), row.names = FALSE)
