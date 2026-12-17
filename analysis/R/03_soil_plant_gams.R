#!/usr/bin/env Rscript
# GAMs along the domestication ranking for every curve of Figs. 2 and 3: y ~ s(ranking, k = 3) + genotype random effect (REML), one model per variable and treatment.
# P: test of the smooth. R2: share of the variance among genotype means that the smooth explains (the genotype random effect is not counted as explained).
# Usage (from the repository root): Rscript analysis/R/03_soil_plant_gams.R  ->  results/soil_plant_gam_predictions.csv, results/soil_plant_gam_stats.csv
suppressMessages(library(mgcv)); rk <- read.csv("data/genotypes.csv"); rk <- data.frame(Genotype = rk$genotype, rank = rk$domestication_rank)
soil <- read.csv("data/soil_data.csv", row.names = 1, check.names = TRUE); soil <- soil[soil$Class. != "Bulk", ]; soil$Treatment <- sub("DualStress", "Dual stress", soil$Treatment)
plant <- read.csv("data/plant_data.csv", row.names = 1); plant <- plant[trimws(plant$Class) != "Bulk", ]; plant$Treatment <- sub("FloodingHerbivory", "Dual stress", plant$Treatment)
VARS <- list(Fe = list(soil, "Iron.Fe."), Mn = list(soil, "Manganese.Mn.."), NH4 = list(soil, "Ammonium.Nitrogen"), NO3 = list(soil, "Nitrate.Nitrogen.NO3N."), SPAD = list(plant, "SPAD"), Biomass = list(plant, "Dry.Biomass"))
grid <- data.frame(rank = seq(-0.6, 6.4, length.out = 71)); pr <- list(); st <- list()      # slightly beyond 0-6 because genotypes are drawn around their class position
for (v in names(VARS)) for (t in c("Control", "Flooding", "Dual stress")) {
  x <- merge(VARS[[v]][[1]], rk); x <- x[x$Treatment == t, ]; x$y <- x[[VARS[[v]][[2]]]]; x <- x[!is.na(x$y), ]; if (!nrow(x)) next; x$Genotype <- factor(x$Genotype)
  g <- gam(y ~ s(rank, k = 3) + s(Genotype, bs = "re"), data = x, method = "REML"); sm <- summary(g)$s.table
  p <- predict(g, cbind(grid, Genotype = x$Genotype[1]), exclude = "s(Genotype)", se.fit = TRUE)
  gmn <- tapply(x$y, x$Genotype, mean); grk <- rk$rank[match(names(gmn), rk$Genotype)]; fit <- predict(g, data.frame(rank = grk, Genotype = x$Genotype[1]), exclude = "s(Genotype)")
  r2 <- max(0, 1 - sum((gmn - fit)^2) / sum((gmn - mean(gmn))^2))
  pr[[paste(v, t)]] <- data.frame(variable = v, Treatment = t, rank = grid$rank, fit = p$fit, lo = p$fit - 1.96 * p$se.fit, hi = p$fit + 1.96 * p$se.fit)
  st[[paste(v, t)]] <- data.frame(variable = v, Treatment = t, n_pots = nrow(x), n_genotypes = length(gmn), edf = sm[1, "edf"], P = sm[1, "p-value"], R2 = r2) }
S <- do.call(rbind, st); write.csv(do.call(rbind, pr), "results/soil_plant_gam_predictions.csv", row.names = FALSE); write.csv(S, "results/soil_plant_gam_stats.csv", row.names = FALSE); print(S, digits = 2, row.names = FALSE)
