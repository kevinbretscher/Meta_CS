# Common microbial signatures of soil suppressiveness to fungal root diseases

Code and data for a meta-analysis of 16S rRNA gene amplicon data from rhizospheres of disease-suppressive and disease-conducive soils. The analysis covers 13 studies and 9 crops.

> **Xinya Pan\***, **Kevin M. Bretscher\***, Ruth Gomez-Exposito, Irene de Bruijn, Joeke Postma, Xiaogang Li, Youn-Sig Kwak, Jos M. Raaijmakers<sup>#</sup>, Victor J. Carrion<sup>#</sup>
>
> \* These authors contributed equally · <sup>#</sup> Corresponding authors: Victor J. Carrion ([vcarrion@uma.es](mailto:vcarrion@uma.es)), Jos M. Raaijmakers ([j.raaijmakers@nioo.knaw.nl](mailto:j.raaijmakers@nioo.knaw.nl))
>
> DOI: *to be added*

---

## Overview

Soil-borne fungal pathogens cause large crop and economic losses worldwide. Disease-suppressive soils protect plants against these pathogens through interactions with members of the soil and root microbiomes. Many studies have described the taxa and functions involved in individual pathosystems. This project asks whether **common microbial signatures of suppressiveness** exist across different pathosystems.

What we did:

1. **Compiled and harmonized** 308 rhizosphere 16S rRNA amplicon samples (149 suppressive, 159 conducive) from 13 studies on 9 crops and several fungal pathogens (*Fusarium*, *Rhizoctonia*, *Bipolaris*, *Ganoderma*, *Aspergillus*).
2. **Defined the core microbiome** of suppressive (S) and conducive (C) soils and tested for taxa that were differentially abundant across studies.
3. **Trained machine-learning classifiers** on the core microbiome to predict whether a soil is suppressive or conducive, and ranked the predictive taxa with SHAP and permutation importance.
4. **Linked putative protective OTUs to reference genomes**, using phylogenies and VSEARCH, and mined those genomes for biosynthetic gene clusters (BGCs).

Key findings:

- **Bacillaceae, Sphingomonadaceae and Chitinophagaceae** are consistently associated with suppressive soils across studies.
- Classifiers (best ROC-AUC ≈ 0.96) point to *Bacillus*, *Chitinophaga* and *Pseudomonas* as predictors of suppressiveness. They also point to less-studied genera such as *Sphingomonas*, *Hyphomicrobium* and *Gaiella*.
- The closest reference genomes carry known and uncharacterized BGCs, including clusters for **siderophores, ectoine and thiopeptides**. These are candidates for experimental validation.

---

## Dataset at a glance

| Study | Crop | Pathogen | Country | 16S region | Accession | Samples |
|---|---|---|---|---|---|---:|
| [Gómez Expósito et al., 2017](https://doi.org/10.18174/412539) | Sugar beet | *Rhizoctonia solani* AG2-2IIIB | Netherlands | V4 | provided by authors | 40 |
| [Ossowicki et al., 2020](https://doi.org/10.1098/rspb.2019.2527) | Wheat | *Fusarium culmorum* | Netherlands & Germany | V3–V4 | ENA PRJEB34717 | 36 |
| [Abreu et al., 2024](https://doi.org/10.1186/s40793-023-00529-2) | Wheat | *Bipolaris sorokiniana* | Brazil | V4 | ENA PRJEB62483 | 24 |
| [Yin et al., 2021](https://doi.org/10.1186/s40168-020-00997-5) | Wheat | *Rhizoctonia solani* AG8 | USA | V1–V3 | PRJNA578725 | 52 |
| [Ding et al., 2021](https://doi.org/10.1007/s00284-020-02318-3) | Tobacco | *Fusarium* | China | V3–V4 | PRJNA603213 | 18 |
| [Zhou et al., 2019](https://doi.org/10.1186/s12866-019-1531-6) | Banana | *F. oxysporum* f. sp. *cubense* | China | V3–V4 | PRJNA432446 | 18 |
| [Shen et al., 2022](https://doi.org/10.34133/2022/9818073) | Banana | *F. oxysporum* f. sp. *cubense* | China | V4 | PRJNA627608 | 36 |
| [Goh et al., 2020](https://doi.org/10.3390/biology9120424) | Oil palm | *Ganoderma boninense* | Malaysia | V3–V4 | PRJNA649668 | 19 |
| [Cha et al., 2015](https://doi.org/10.1038/ismej.2015.95) | Strawberry | *F. oxysporum* f. sp. *fragariae* | South Korea | V1–V3 | provided by authors | 9 |
| [Li et al., 2015](https://doi.org/10.1007/s00374-015-1038-8) | Cotton | *F. oxysporum* f. sp. *vasinfectum* | China | V4 | provided by authors | 12 |
| [Luo et al., 2024](https://doi.org/10.1093/ismejo/wrae071) | Peanut | *Aspergillus flavus*, *A. niger* | China | V3–V4 | PRJNA989386 | 16 |
| [Yang et al., 2023](https://doi.org/10.3390/microorganisms11061576) | Cucumber | *F. oxysporum* f. sp. *cucumerinum* | China | V3–V4 | PRJNA921884 | 12 |
| [Wen et al., 2023](https://doi.org/10.1111/nph.18886) | Cucumber | *F. oxysporum* f. sp. *cucumerinum* | China | V4 | GSA PRJCA010283 | 16 |
| **Total** | **9 crops** | | | | | **308** (149 S / 159 C) |

Per-sample details, including run accession, primers and S/C label, are in [`metadata.csv`](metadata.csv). Supplementary Table S1 has more on each study design, plus the datasets that were considered but could not be included.

---


### `metadata.csv` columns

| Column | Description |
|---|---|
| `sample-id` | Run accession or sample identifier |
| `Source` | Origin of the data (`SRA`, `BIG/GSA`, `Comm` = provided by authors) |
| `Region` | 16S rRNA hypervariable region sequenced |
| `C_S` | Soil type: `C` = conducive, `S` = suppressive |
| `B_R` | Compartment (`R` = rhizosphere) |
| `Pathogen_Genus`, `Pathogen_Species` | Target fungal pathogen |
| `Crop` | Host plant |
| `Study`, `Study_figures` | Study/BioProject identifier and label used in figures |
| `Location` | Country / region |
| `Merged` | Whether paired-end reads were merged |
| `Include` | Sample retained in the analysis (`Y`) |
| `Sample_name_paper`, `Primer_name`, `5'-Primer_seq-3'` | Original sample name and primer information |

> Note: the file is not UTF-8 encoded. In Python, read it with `pd.read_csv("metadata.csv", encoding="latin-1", skiprows=[1])`.

---

### 1. Diversity and community composition (`R_scripts/`)

| Script | Purpose |
|---|---|
| `Alpha_CS.R` | Repeated rarefaction; observed richness and Shannon diversity of S vs. C soils, overall and per study |
| `Beta_diversity_CS.R` | CSS normalization (metagenomeSeq), Bray–Curtis PCoA/CAP and PERMANOVA (`adonis2`) for soil type, study, crop, pathogen and 16S region at OTU, genus, family and order level. Also re-tests after removing core taxa |
| `Core_microbiome_final_SC.R` | Prevalence/abundance-based core microbiome of S and C soils at family and genus level, with Euler diagrams of shared and unique core taxa. Exports the core tables (Tables S2–S7) |

### 2. Differential abundance and shared signatures

| Script | Purpose |
|---|---|
| `count_OTUs_taxa.R` | Combines per-study enriched/depleted OTUs from ANCOM-BC and metagenomeSeq. Counts the number of OTUs and studies per genus and family (Tables S8–S14) and compares the two methods |

### 3. Phylogenetic placement of candidate taxa

| Script | Purpose |
|---|---|
| `download_16S.R` | Fetches 16S rRNA sequences of significant OTUs from GenBank with `rentrez`, using SILVA accessions |
| `make_alignment&tree.R` | Combines OTU, type-strain (DSMZ) and outgroup sequences for *Bacillus*, *Chitinophaga* and *Sphingomonas*. Alignment with MUSCLE, ML tree with IQ-TREE 2 (commands in the script), plotting with ggtree |
| `tree.R` | Compares 16S trees with genome-based phylogenies (PhyloPhlAn) |
| `assess_phylogenetic_signals.R` | Tests phylogenetic signal of enrichment/depletion (Pagel's λ, `phytools`) across core significant OTUs |
| `check_vsearch.R` | Parses VSEARCH hits of OTUs against reference genomes and annotates them as enriched/depleted (Table S15) |

The closest reference genomes were then run through BGC prediction (Table S16).

### 4. Machine learning (`Machine learning/`)

Feature tables are relative abundances of core taxa in the 308 rhizosphere samples, at five ranks: phylum, class, order, family and genus. The labels are `C`/`S`.

| Script | Purpose |
|---|---|
| `bechmark_models.py` | Genus-level benchmark of Random Forest, Extra Trees, XGBoost, LightGBM, Logistic Regression and Linear SVC. Hyperparameters are tuned with `RandomizedSearchCV` (1,000 iterations) and 3-fold stratified CV, seed 1998 |
| `bechmark_models_multilevel.py` | Repeats the benchmark at every taxonomic rank (100 iterations). Saves the best models, per-rank and master leaderboards, and accuracy/AUC bar plots |
| `Shap_permutation_ranking.py` | Consensus feature ranking from SHAP (TreeExplainer) and permutation importance (balanced accuracy, 100 repeats) for the tree-based models (Table S18) |


## Citation

If you use this code or data, please cite:

```bibtex
@article{pan_bretscher_suppressive_soils,
  title   = {Common microbial signatures of soil suppressiveness to fungal root diseases},
  author  = {Pan, Xinya and Bretscher, Kevin M. and Gomez-Exposito, Ruth and de Bruijn, Irene and
             Postma, Joeke and Li, Xiaogang and Kwak, Youn-Sig and Raaijmakers, Jos M. and
             Carrion, Victor J.},
  journal = {TBA},
  year    = {TBA},
  doi     = {TBA}
}
```

Please also cite the original studies whose data were re-analysed (listed in Supplementary Table S1).

---

## Affiliations

1. Department of Microbial Ecology, Netherlands Institute of Ecology (NIOO-KNAW), Wageningen, Netherlands
2. Institute of Biology, Leiden University, Leiden, Netherlands
3. Departamento de Microbiología, Facultad de Ciencias, Universidad de Málaga, Málaga, Spain
4. Departamento de Protección de Cultivos, Instituto de Hortofruticultura Subtropical y Mediterránea "La Mayora", IHSM-UMA-CSIC, Málaga, Spain
5. Biointeractions and Plant Health, Wageningen University and Research, Wageningen, Netherlands
6. State Key Laboratory of Tree Genetics and Breeding, Nanjing Forestry University, Nanjing, China
7. Department of Plant Medicine and Institute of Agriculture and Life Science, Gyeongsang National University, Jinju, Republic of Korea
8. Agriculture and Food, Urrbrae, Australia
9. HAS green academy, 's-Hertogenbosch, The Netherlands

## Contact

Questions about the code: open an [issue](https://github.com/kevinbretscher/Meta_CS/issues). Questions about the study: contact the corresponding authors.
