<h1 align="center">HydroStress</h1>

<p align="center">
  <b>Flooding, domestication and the redox system of the maize rhizosphere</b><br>
  Soil redox chemistry, leaf chlorophyll and rhizosphere microbiome of ten <i>Zea</i> genotypes, from wild teosinte to a modern hybrid
</p>

<p align="center">
  <img alt="R" src="https://img.shields.io/badge/R-%E2%89%A5%204.3-1F5A4E">
  <img alt="Python" src="https://img.shields.io/badge/Python-%E2%89%A5%203.10-3F8F78">
  <img alt="Data" src="https://img.shields.io/badge/data-preliminary%20experiment-CDBB6A">
  <img alt="Licence" src="https://img.shields.io/badge/licence-all%20rights%20reserved-9C3B26">
</p>

---

## Overview

Waterlogging drives soil from oxic to reducing conditions within days. Microbial respiration then uses nitrate, Mn and Fe oxides in turn as electron acceptors, and the root is exposed to hypoxia, reduced metals and, after drainage, a burst of reactive oxygen species. Whether domestication changed how the maize holobiont copes with this sequence is not known.

This repository holds the data, code and figures of a mesocosm experiment that asked two questions:

1. Which components of the soil–plant–microbiome system differ along the maize domestication gradient?
2. Which of them respond differently to flooding?

Every number below is computed by the scripts in [`analysis/`](analysis) from the files in [`data/`](data). Running them reproduces the tables in [`results/`](results) and the figures in [`figures/`](figures).

## Experimental design

Ten genotypes in seven domestication classes were grown in pots of field soil, either drained (control) or flooded. There were 4–6 pots per genotype and treatment, and 4–5 for soil chemistry. Plants, rhizosphere soil and leaf chlorophyll were sampled once, at the end of the flooding period.

<p align="center">
  <img src="figures/Fig1_experimental_design.png" width="92%" alt="Design of the experiment: ten genotypes in seven classes, drained or flooded">
</p>
<p align="center"><sub><b>Figure 1 | Design of the experiment.</b> <b>a</b>, Ten genotypes in seven classes along the domestication and breeding gradient. <b>b</b>, Treatments. Created in BioRender. Ghotbi, M. (2026) https://BioRender.com/6ks0ppz.</sub></p>

| Code | Accession | Name | Taxon | Class | Rank |
|:---:|:---|:---|:---|:---|:---:|
| G1 | Ames 21809 | I.A. 29 | *Z. mays* ssp. *parviglumis* | Wild progenitor | 0 |
| G2 | Ames 21789 | I.A. 8 | *Z. mays* ssp. *parviglumis* | Wild progenitor | 0 |
| G3 | PI 615697 | Iltis 30919 | *Z. nicaraguensis* | Wild relative | 1 |
| G4 | PI 566673 | Maicillo | *Z. mays* ssp. *mexicana* | Wild relative | 1 |
| G5 | PI 484099 | Michoacán 351 | *Z. mays* ssp. *mays* | Mexican landrace | 2 |
| G6 | PI 218175 | Moencopi Pueblo | *Z. mays* ssp. *mays* | American landrace | 3 |
| G7 | PI 414182 | A Native Texas Dent | *Z. mays* ssp. *mays* | American landrace | 3 |
| G8 | Ames 30533 | MR19 (Santo Domingo) | *Z. mays* ssp. *mays* | Inbred landrace | 4 |
| G9 | PI 601321 | PHJ40 | *Z. mays* ssp. *mays* | Modern inbred | 5 |
| G10 | DKC68-24 | DKC68-24 (DEKALB, Bayer) | *Z. mays* ssp. *mays* | Conventional hybrid | 6 |

Accessions G1–G9 come from the USDA National Plant Germplasm System. The same table is in [`data/genotypes.csv`](data/genotypes.csv).

> The experiment was a full factorial that also included leaf herbivory by fall armyworm (*Spodoptera frugiperda*) larvae, alone and combined with flooding. Herbivory had no detectable effect on soil chemistry, leaf chlorophyll or the rhizosphere community (P ≥ 0.05). The analyses here therefore use the control and flooding treatments; the data files contain all four.

## Main results

### Soil redox chemistry

- **Under control, rhizosphere nitrate declined and ammonium rose from wild to modern genotypes.**
  - Nitrate: ρ = −0.82, P = 0.006.
  - Ammonium: ρ = +0.74, P = 0.018.
  - Extractable Fe and Mn showed no trend along the gradient.
- **Flooding produced the same reductive shift in every genotype** (all P < 0.001):
  - extractable Fe rose by 47% and Mn about four-fold;
  - NH₄–N rose by 73% and NO₃–N fell by 65%.

<p align="center">
  <img src="figures/Fig2_soil_redox.png" width="96%" alt="Extractable Fe, Mn, ammonium and nitrate along the domestication gradient">
</p>
<p align="center"><sub><b>Figure 2 | Rhizosphere redox chemistry along the domestication gradient.</b> Extractable Fe (<b>a</b>), Mn (<b>b</b>), NH₄–N (<b>c</b>) and NO₃–N (<b>d</b>), in mg kg⁻¹. Black open circles, control; blue filled circles, flooding. Small dots are pots; symbols are genotype means ± s.e.m. Lines and bands are generalised additive models with 95% confidence intervals, solid where the trend is significant. ρ is the exact Spearman correlation of genotype means with domestication rank (n = 10). Tiles show the domestication class, coloured as in Figure 1.</sub></p>

### Leaf chlorophyll

- **Under control, leaf chlorophyll (SPAD) declined from wild to modern genotypes,** by about 9% per domestication class (P < 0.001). The trend held when any one genotype was left out.
- **Flooding lowered SPAD by 18%,** but this penalty did not separate the domestication classes.

<p align="center">
  <img src="figures/Fig3_leaf_chlorophyll.png" width="58%" alt="Leaf chlorophyll index along the domestication gradient">
</p>
<p align="center"><sub><b>Figure 3 | Leaf chlorophyll declines along the domestication gradient.</b> SPAD index of the ten genotypes, ordered from wild to modern. WP, wild progenitor; WR, wild relative; ML, Mexican landrace; AL, American landrace; IL, inbred landrace; MI, modern inbred; CH, conventional hybrid. Symbols as in Figure 2.</sub></p>

### Rhizosphere microbiome

- **Richness under control followed the domestication ranking, but in opposite directions:**
  - modern lines hosted more bacterial amplicon variants (ρ = +0.86, P = 0.003);
  - they hosted fewer variants of the redox-related genes *nosZ* (ρ = −0.79, P = 0.009) and *acdS* (ρ = −0.65, P = 0.045).

  This points to a selective narrowing of these functional guilds, not a general loss of diversity.
- **Flooding was the strongest factor,** explaining 26% of bacterial and 6% of fungal community variation.
- **Domestication class mattered under control.** Class and its interaction with flooding explained a further 18% (bacteria) and 15% (fungi). The class effect was present under control and not detectable under flooding.
- **Flooding displaced the bacterial community of modern lines about twice as far as that of wild lines.** The Bray–Curtis distance between control and flooding centroids was 0.18–0.19 in modern lines, against 0.08–0.10 in wild lines (ρ = +0.87, P = 0.002).

<p align="center">
  <img src="figures/Fig4_rhizosphere_microbiome.png" width="96%" alt="Richness, variance partition and flooding shift of the rhizosphere microbiome">
</p>
<p align="center"><sub><b>Figure 4 | Domestication shapes the rhizosphere microbiome, its redox-related guilds and its resistance to flooding.</b> <b>a–c</b>, Richness under control, as the expected number of amplicon sequence variants at equal sequencing depth, for the 16S community (<b>a</b>), <i>nosZ</i> (<b>b</b>) and <i>acdS</i> (<b>c</b>). <b>d</b>, Community variation explained by each factor (sequential PERMANOVA, genus-level Bray–Curtis dissimilarity). Class terms are tested exactly over all 3,150 regroupings of the genotypes into classes; flooding is tested by permuting samples within genotype. Hatched bars, P ≥ 0.05. <b>e</b>, Shift of the 16S community of each genotype under flooding.</sub></p>

### What these data cannot show

- **Recovery:** plants and soil were sampled once, at the end of flooding, so recovery after drainage was not measured.
- **Cause and effect:** every pot contained a living microbiome, so no effect can be attributed to the microbiome itself.
- **Absolute abundances:** community data are relative abundances, and amplicon variants give neither the abundance nor the expression of a gene.
- **Oxidation states:** extractable Fe and Mn are totals and do not give the oxidation state.

## Statistical approach

Domestication is a property of the genotype, not of the pot, so the genotype is the unit for every test of the gradient.

- **Correlations with domestication rank** use the ten genotype means. P values are exact, from all 3,628,800 orderings of the ten values, because the ranking has ties.
- **Class effects** in community composition are tested by regrouping genotypes, not pots: all 3,150 ways of forming classes of the observed sizes.
- **Flooding effects** are tested by permuting samples within genotype.
- **Mixed models** on sample values, with genotype as a random effect, confirm the richness trends: P = 0.019, 0.002 and 0.013, all below 0.05 after Benjamini–Hochberg correction.
- **Smooth trends** in Figures 2 and 3 are generalised additive models of pot values, with genotype as a random effect.

More detail is in [`docs/methods.md`](docs/methods.md).

## Repository structure

```
HydroStress/
├── data/
│   ├── genotypes.csv            accessions, taxa, classes and domestication rank
│   ├── soil_data.csv            rhizosphere soil chemistry, one row per pot
│   ├── plant_data.csv           SPAD and shoot dry biomass, one row per plant
│   ├── voc_data.csv             leaf volatile organic compounds, one row per plant
│   └── sequences/               phyloseq objects: 16S, ITS, nosZ, acdS amplicons
├── analysis/
│   ├── R/                       community statistics, mixed models, GAMs
│   └── python/                  exact rank tests and figures
├── results/                     tables written by the analysis scripts
├── figures/                     Figures 1–4 (PNG and PDF)
└── docs/
    ├── data_dictionary.md       every column of every data file
    └── methods.md               sampling, sequencing and statistics
```

## Reproducing the analysis

Run from the repository root, in this order:

```bash
Rscript analysis/R/01_microbiome.R                      # variance partition, flooding shift, richness
Rscript analysis/R/02_richness_mixed_models.R           # mixed-model check of the richness trends
Rscript analysis/R/03_soil_plant_gams.R                 # GAMs for soil chemistry and SPAD
python  analysis/python/01_exact_spearman_soil_plant.py # exact rank tests, Figures 2 and 3
python  analysis/python/02_exact_spearman_microbiome.py # exact rank tests, Figure 4
python  analysis/python/03_figures.py                   # Figures 2-4
```

| Language | Version | Packages |
|:---|:---|:---|
| R | ≥ 4.3 | phyloseq (Bioconductor), vegan, mgcv, lme4, lmerTest |
| Python | ≥ 3.10 | numpy, pandas, scipy, matplotlib |

Script `01_microbiome.R` runs 9,999 permutations per marker and takes a few minutes. The exact rank tests build a table of 3.6 million orderings and need about 300 MB of memory. Permutation P values use fixed random seeds, so results are identical between runs.

## Exploratory data

The data set also contains leaf volatile organic compounds (`voc_data.csv`), measured by SPME–GC–MS. Microbial co-occurrence networks and a multi-block integration (DIABLO) were explored in earlier versions of this repository. These analyses suggested hypotheses but are not presented as results. In particular, the networks were built from groups with different sample numbers, and network size depends on sample number.

## Related work

The spike-in normalisation used for absolute quantification in follow-up work is implemented in the Bioconductor package [DspikeIn](https://github.com/mghotbi/DspikeIn). Redox recovery indices are implemented in the CRAN package [HRRI](https://cran.r-project.org/package=HRRI).

## Citation

Ghotbi, M. *et al.* HydroStress: flooding, domestication and the redox system of the maize rhizosphere. Unpublished data, https://github.com/mghotbi/HydroStress (2026).

Machine-readable citation metadata are in [`CITATION.cff`](CITATION.cff).

## Licence

Copyright © 2025–2026 Mitra Ghotbi. All rights reserved. The data and code may be viewed and run to check the results shown here. Any other use, including reuse in publications, requires written permission (see [`LICENSE`](LICENSE)).

## Contact

**Mitra Ghotbi**, Botanical Institute and Institute of Plant Nutrition and Soil Science, Kiel University, Germany
ORCID [0000-0001-9185-9993](https://orcid.org/0000-0001-9185-9993)
