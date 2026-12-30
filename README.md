# Data and R code: *Silene vulgaris* and *Veronica beccabunga* in floating hydroponics

Data, R scripts and complete statistical results for the manuscript:

> **Comparative agronomic and quality assessment of *Silene vulgaris* (Moench) Garcke and *Veronica beccabunga* L. grown in floating hydroponics as alternative salad crops**
> Stefania Truschi¹, Alfonso Crisci², Piero Bruschi¹, Lorenzo Marini¹, Ada Baldi¹ and Anna Lenzi¹
>
> ¹ Department of Agriculture, Food, Environment and Forestry (DAGRI), University of Florence, Piazzale delle Cascine 18, 50144 Florence, Italy
> ² Institute of BioEconomy (IBE), National Research Council of Italy (CNR), Via Madonna del Piano 10, 50019 Sesto Fiorentino, Italy

Correspondence: Piero Bruschi, piero.bruschi@unifi.it

## Experiment

Two wild edible plants were grown to the baby leaf stage (6 weeks) in a floating system, in a growth chamber, under full-strength (**H**) and half-strength (**H/2**) Hoagland solution. The design is a 2 × 2 factorial (species × nutrient solution) with five tanks per combination; the tank is the biological replicate and the experimental unit.

| Data set | Observations | Per species × solution group |
|---|---|---|
| Growth | 60 plants | 15 plants, 3 in each of 5 replicates |
| Yield | 20 replicates | 5 replicates |
| Chemical composition | 18 pooled leaf samples | 5 for H, 4 for H/2 |

One outlier sample per species (H/2, replicate 6), with anomalously high trace-element concentrations probably due to contamination, was excluded and is not in the chemical data.

## Contents

```
data/
  Dati_Silene_Veronica4R_new.xlsx   data file read by the scripts (sheets: morpho, chem, rese)
  growth.csv                        copy of sheet "morpho"
  chemical.csv                      copy of sheet "chem"
  yield.csv                         copy of sheet "rese"
script/
  run_all.R                         runs the whole analysis
  00_functions.R                    data loading and statistical functions
  01_univariate.R                   ANOVA, Welch and Games-Howell tests, Tables 1a-7
  02_pca.R                          principal component analysis, Figures 2 and 3
  03_plsda.R                        PLS-DA and VIP scores, Figure 4
  04_figures.R                      Figure 1
output/
  Tables_manuscript.xlsx            Tables 1a-7 of the manuscript, one per sheet
  Statistics_Silene_Veronica.xlsx   complete statistics (see below)
  Figure1-Figure4 (.png)            figures as drawn by the scripts, 600 dpi
  sessionInfo.txt                   R version and packages used
```

## Variables

Column names are those of the original data file. Concentrations are on a fresh weight (FW) basis.

**All sheets**

| Column | Meaning |
|---|---|
| `species` | *S. vulgaris* or *V. beccabunga* |
| `plate` | Tank = biological replicate. Odd numbers are H, even numbers are H/2; numbering restarts in each species |
| `terrain` | Nutrient solution: `H` full strength, `H/2` half strength |
| `treitment` / `traitment` | Label joining species and solution (not used by the scripts) |

**Growth: `morpho` / `growth.csv`** (one row per plant)

| Column | Meaning | Unit |
|---|---|---|
| `plants` | Plant within the replicate (1-3) | |
| `leaf_number` | Leaves per plant | n |
| `height_plant` | Plant height | cm |
| `leaf_area` | Leaf area per plant | cm² |
| `fresh_weight`, `dry_weight` | Fresh and dry weight per plant | g |
| `dry_weight_perc` | Dry matter: dry weight / fresh weight × 100 | % |
| `SPAD` | Relative chlorophyll content | SPAD units |
| `SLA` | Specific leaf area: leaf area / dry weight | m² kg⁻¹ |

**Yield: `rese` / `yield.csv`** (one row per replicate)

| Column | Meaning | Unit |
|---|---|---|
| `harvest` | Yield | kg m⁻² |

**Chemical composition: `chem` / `chemical.csv`** (one row per pooled sample)

| Column | Meaning | Unit |
|---|---|---|
| `name_specie`, `soluzione`, `trattamento` | Species, solution and treatment labels (not used by the scripts) | |
| `hum` | Moisture content (not used by the scripts) | % |
| `phenols` | Total phenolics, gallic acid equivalents | mg GAE kg⁻¹ |
| `flav` | Total flavonoids, quercetin equivalents | mg QE kg⁻¹ |
| `proteins` | Proteins (N × 6.25) | g 100 g⁻¹ |
| `nitrats` | Nitrate | mg kg⁻¹ |
| `carotenoids` | Total carotenoids | mg kg⁻¹ |
| `chlorofill_A`, `chlorofill_B` | Chlorophyll *a* and *b* | mg kg⁻¹ |
| `chlorofill_tot` | Total chlorophyll, as given in the source data | mg kg⁻¹ |
| `sugars` | Soluble sugars | g kg⁻¹ |
| `ca`, `k`, `mg`, `na`, `p` | Major minerals | mg kg⁻¹ |
| `cu`, `fe`, `mn`, `mo`, `zn` | Trace elements | mg kg⁻¹ |
| `Vit C`, `VitB1`, `VitB2`, `VitB3`, `VitB9` | Vitamins | mg kg⁻¹ |

> **Vitamin B3 in *S. vulgaris*.** The value 1.6 stands for "< 1.6 mg kg⁻¹" (below the limit of the method) in all samples of this species. It is not a measurement: the scripts treat it as missing.

> **Total chlorophyll.** `chlorofill_tot` is slightly higher than the sum of `chlorofill_A` and `chlorofill_B`. The scripts use the column as it is.

## Complete statistics

`output/Statistics_Silene_Veronica.xlsx` holds the results that are only summarised in the manuscript:

| Sheet | Contents |
|---|---|
| `Univariate+assumptions` | For each variable: mean, SD, n and letters of the four groups; Δ% of H/2 vs. H; Welch and two-way ANOVA p-values; Shapiro-Wilk (residuals) and Brown-Forsythe p-values |
| `PCA summary` | Variance explained, and tests on the scores of the first two components |
| `PCA loadings` | Loadings of all variables on PC1 and PC2 |
| `PLS-DA VIP` | Model performance (R²Y, Q², accuracy, permutation p) and VIP scores of all variables |

Letters come from the Games-Howell post-hoc test on the four groups (family-wise α = 0.05). Groups sharing a letter do not differ significantly, and letters are assigned from the highest mean ("a") downwards. For growth, means and SDs are computed on 15 plants, and tests on the means of the five replicates. In group names, S is *S. vulgaris* and V is *V. beccabunga*.

## How to reproduce the results

1. Install [R](https://www.r-project.org/). The archived results were obtained with R 4.6.1.
2. Install the packages:
   ```r
   install.packages(c("readxl", "car", "multcompView", "openxlsx", "ggplot2", "ggrepel", "patchwork"))
   ```
3. From the root folder of the repository, run:
   ```
   Rscript script/run_all.R
   ```
   or, in R, `setwd()` to that folder and `source("script/run_all.R", encoding = "UTF-8")`.

The run takes less than a minute and rewrites the files in `output/`. Package versions are in `output/sessionInfo.txt`. The figures in the manuscript show the same data and may differ from these in graphic style only.

## Citation

Please cite the archived version of this repository that you use, with the DOI shown on its Zenodo page:

> Crisci, A., Truschi, S., and Marini, L. (2026). *Data and R code for: Comparative agronomic and quality assessment of Silene vulgaris (Moench) Garcke and Veronica beccabunga L. grown in floating hydroponics as alternative salad crops*. Zenodo.

The first version (v0.1.0) is https://doi.org/10.5281/zenodo.25059500.

## License

[Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). See `LICENSE`.

## Funding

PNRR CN2 AGRITECH, Spoke 7, WP 7.2.2, "Promotion of wood and non-timber forest products, foods, and non-food chains (ecosystem services)".

## Use of generative AI

Claude (Anthropic) was used to support the preparation of the scripts and of this documentation. The authors take full responsibility for the content.
