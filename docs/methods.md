# Methods

## Experiment

Ten *Zea* genotypes in seven domestication classes (`data/genotypes.csv`) were grown in pots of field soil in a full factorial of flooding (drained or flooded) and leaf herbivory by fall armyworm larvae (none or present). The analyses in this repository use the drained (control) and flooded pots. Herbivory had no detectable effect on soil chemistry, leaf chlorophyll or the rhizosphere community (P ≥ 0.05). There were 4–6 pots per genotype and treatment, and 4–5 for soil chemistry. All measurements were taken once, at the end of the flooding period.

## Soil chemistry and leaf chlorophyll

**Gradient tests.** For each variable and treatment, the ten genotype means are correlated with domestication rank (Spearman). The ranking has ties, because two genotypes share each of three classes. The two-sided P value is therefore the share of all 3,628,800 orderings of the ten values whose |ρ| is at least as large as the observed one (`analysis/python/01_exact_spearman_soil_plant.py`).

**Smooth trends.** The lines in Figures 2 and 3 are generalised additive models of pot values, `y ~ s(rank, k = 3) + s(Genotype, bs = "re")`, fitted by REML (`analysis/R/03_soil_plant_gams.R`).

## Rhizosphere microbiome

Script: `analysis/R/01_microbiome.R`. For each marker:

1. **Samples.** Control and flooding rhizosphere samples of the ten genotypes with at least 1,000 reads are kept.
2. **Community composition.** ASV counts are summed to genus (unclassified ASVs to "Unclassified_" plus family), converted to relative abundance and compared by Bray–Curtis dissimilarity.
3. **Variance partition.** Sequential PERMANOVA with the terms flooding, class and their interaction. The shares are computed twice, by `vegan::adonis2` and by direct projection, and must agree.
4. **Tests.**
   - Flooding is tested by permuting samples within genotype (9,999 permutations).
   - Class terms are tested exactly, against all 3,150 ways of regrouping the ten genotypes into classes of the observed sizes. Domestication is a property of the genotype, so samples are never permuted freely between classes.
   - The class effect is also tested within each treatment.
5. **Flooding shift.** For each genotype, the Bray–Curtis distance between the centroid of its control samples and that of its flooding samples.
6. **Richness.** The expected number of ASVs at a common sequencing depth (analytic rarefaction, `vegan::rarefy`, no random subsampling). Samples are kept if they reach the marker's minimum depth: 10,000 reads for 16S, 5,000 for ITS and 2,000 for *nosZ* and *acdS*.

**Gradient tests.** The flooding shift and the control richness are tested against domestication rank with the exact Spearman test above (`analysis/python/02_exact_spearman_microbiome.py`).

**Mixed models.** The richness trends are confirmed on sample values with a linear mixed model, `log(richness) ~ rank + (1 | Genotype)`, using Kenward–Roger degrees of freedom and Benjamini–Hochberg correction across markers (`analysis/R/02_richness_mixed_models.R`).

## Figures

`analysis/python/03_figures.py` draws Figures 2–4 at their printed size from the tables in `results/`. Figure 1 was drawn in BioRender.
