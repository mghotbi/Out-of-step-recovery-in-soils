# Data dictionary

All tables are comma-separated, UTF-8, with a header row. The first, unnamed column of `soil_data.csv`, `plant_data.csv` and `voc_data.csv` is a row index.

## Shared columns

| Column | Meaning |
|:---|:---|
| `Genotype` | Genotype code, G1–G10 (see `genotypes.csv`) |
| `Treatment` | `Control`, `Flooding`, `Herbivory` or the combination of flooding and herbivory (`DualStress` in soil data, `FloodingHerbivory` in plant data) |
| Class (`Class.`, `Class`, `Domestication`) | Domestication class as recorded in the experiment: `Wild Progenitor`, `Wild` (= wild relative), `Mexican landrace`, `American landrace`, `Inbred landrace`, `InbredModern` (= modern inbred), `Conventional hybrid`; `Bulk` marks unplanted soil |

## `genotypes.csv`

| Column | Meaning |
|:---|:---|
| `genotype` | Code used in all other files |
| `accession` | USDA National Plant Germplasm System accession, or the commercial product name |
| `name` | Accession name or donor identifier |
| `taxon` | Taxon |
| `class` | Domestication class |
| `domestication_rank` | Order of the classes from wild (0) to modern (6), used in all gradient tests |
| `source` | Seed source |

## `soil_data.csv` – rhizosphere soil chemistry (one row per pot)

| Column | Meaning | Unit |
|:---|:---|:---|
| `Name` | Accession name | |
| `Rep` | Replicate pot | |
| `Soil.pH` | pH | |
| `Phosphorous.P.`, `Potassium..K.`, `Calcium..Ca.`, `Magnesium.Mg.`, `Sulfur.S.`, `Boron.B.`, `Copper.Cu.`, `Iron.Fe.`, `Manganese.Mn..`, `Zinc.Zn.`, `Sodium.Na.` | Extractable nutrients | mg kg⁻¹ |
| `Nitrate.Nitrogen.NO3N.` | Nitrate-N | mg kg⁻¹ |
| `Ammonium.Nitrogen` | Ammonium-N | mg kg⁻¹ |
| `Organic.Matter` | Soil organic matter | % |
| `Estimated.N.Release` | Estimated nitrogen release, as reported by the soil-testing laboratory | lb N acre⁻¹ |
| `CEC` | Cation exchange capacity | meq 100 g⁻¹ |

## `plant_data.csv` – plant performance (one row per plant)

| Column | Meaning | Unit |
|:---|:---|:---|
| `SPAD` | Leaf chlorophyll index (SPAD meter) | SPAD units |
| `Dry.Biomass` | Shoot dry biomass | g |
| `Replicate` | Replicate pot | |

## `voc_data.csv` – leaf volatile organic compounds (one row per plant)

| Column | Meaning |
|:---|:---|
| `Name`, `Domestication`, `Genotype` | Accession, class and genotype code |
| `Flooding` | `Flooded` or `Not_Flooded` |
| `Herbivory` | `Herbivory` or `No` |
| `Treatment_Combination` | `Control`, `Flooding`, `Herbivory` or `DualStress` |
| `SampleID` | Genotype_treatment_replicate |
| `Biomass`, `Height` | Plant biomass and height at sampling |
| `Cyclopentanone` … `transGeranylgeraniol` | Peak areas of individual compounds (SPME–GC–MS) |
| `Total_VOCs` | Sum of all compound peak areas |

## `sequences/` – amplicon data

Four phyloseq objects (R, `readRDS`), one per marker: `ps_16s.rds` (bacteria and archaea, 16S rRNA gene), `ps_its.rds` (fungi, ITS), `ps_nosz.rds` (N₂O reductase gene *nosZ*) and `ps_acdS.rds` (ACC deaminase gene *acdS*). Each holds an ASV count table, a taxonomy table and sample data with `Genotype` and `Treatment`.
