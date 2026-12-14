# OraCol

Summarise, detect and categorise Oral Colonisation of bacteria in the gut. 

OraCol finds which species in a metagenomic species table are oral bacteria, using one of four
curated oral taxa reference databases, and returns per-species and per-sample summaries: relative abundance,
prevalence, centred log-ratio (CLR) values, richness and Shannon diversity.

## Installation

R version 4.5.0. 

```r
install.packages("remotes")
remotes::install_github("Cong34/OraCol")
```

## Quick start

```r
library(OraCol)

# Example table: 
example_data <- system.file("extdata", "sampling_data.csv", package = "OraCol")
species_table <- read.csv(example_data, row.names = 1, check.names = FALSE)

OraCol_res <- OraCol(species_table, oral_definition = "HOMD")

# The main results of OraCol: 
OraCol_res$Summary_table_samples   # one row per sample
OraCol_res$Summary_table_species   # one row per oral species

# It also currently output supplementary data, check OraCol_res other output. 
```

## Input

- A matrix or data.frame of **species-level** abundances. Counts, proportions and percentages
  all give the same results. (Also accept NCBI ID as input)
- Relative abundances below `detection_threshold` (default 0.001%) count as not detected and are
  set to 0, so a raw table and an already-filtered table give the same results. Use
  `detection_threshold = 0` to keep every value.

Species names are matched to NCBI taxonomy IDs offline, using the chosen oral database (current
and old names) and OraCol's own list of names and IDs (`?NCBI_lookup`), so no internet connection
is needed. A name found in neither counts as not oral; these names are shown in `$matching` with
`NCBI_ID = NA`.

## Oral definitions

| `oral_definition` | Oral taxa list | Reference |
|---|---|---|
| `"HOMD"` | Human Oral Microbiome Database | Chen et al. 2010 |
| `"eHOMD"` | expanded HOMD (Add Nasal) | Escapa et al. 2018 |
| `"OES"` | Oral Enrichment Score at 1% | Manghi et al. 2025 |
| `"mBodyMap"` | mBodyMap_Oral Healthy | Jin et al. 2022 |
| `"CORE"` | CORE oral database | Chen et al. 2010 |
| `"Zhu"` | Human Oral Genome Database | Zhu et al. 2022 |
| `"HROM"` | Oral Enrichment Score at 1% | Cha et al. 2025 |
| `"OGC"` | Oral Gene catalog | Le Chatelier et al. 2025 (zenodo) |

## Oral combination database: 
| `oral_definition` | Curation methods |
|---|---|
| `"eHOMD_OES"` | 	Combination of eHOMD and OES |
| `"eHOMD_OES_oral"` | 	Combination of eHOMD and OES remove all generalists |
| `"eHOMD_OES_oropharyngeal"` | Combination of eHOMD and OES remove all gut generalists |

## More Details: 
| Oral_db | DB size | Samples size | Sampling method | Species definition | Status |
|---|---|---|---|---|---|
| HOMD | 340 taxa | 33k 16S RNA clone | Full length 16S + culture isolates | 98.5% 16S identity | Healthy and diseases |
| eHOMD | 404 taxa | 44k 16S RNA clone | Full length 16S + culture isolates| 98.5% 16S identity | Healthy and diseases |
| OES | 305 taxa | 857 metagenomic sample | Shotgun | 1% threshold prevalence | Healthy and diseases |
| mBodyMap | 351 taxa | 8077 samples | 16S + Shotgun | NCBI taxonomy (>=2 samples + 0.01% RA) | Healthy |
| CORE | 366 taxa | 3131 GenBank 16S sequences from 9 Oral surveys | 16S rDNA | 98% 16S identity | Healthy and diseases |
| Zhu | 246 taxa | ~4,100 Saliva shotgun samples from China | Shotgun | ≥95% ANI over ≥30% coverage = 1 SGB | Healthy and diseases |
| HROM | 453 taxa | 7,956 public shotgun samples from 21 countries | Shotgun | ≥95% ANI over ≥30% coverage = 1 species | Healthy and diseases |
| OGC | 354 taxa | Genes from 1,505 HOMD genomes, fungal genomes and 689 assembled oral metagenomes | Gene catalog | if >50% of genes match a genome at ≥95%. | Healthy and disease |

The databases ship with the package, so you can look at exactly which taxa each one contains:

```r
data("Oral_db", package = "OraCol")
names(Oral_db)       # For example: "OES" "mBodyMap" "HOMD" "eHOMD"
?Oral_db             # description of the columns
```

## Output

`OraCol()` returns a list:

| Element | Contents |
|---|---|
| `species_table_oral` | Relative abundance of the oral species in each sample |
| `species_table_oral_CLR` | Center Log ratio values of the oral species |
| `Summary_table_species` | Summary of species: relative abundance, prevalence, number of samples detected, and CLR |
| `Summary_table_samples` | Summary of sample: oral relative abundance, oral CLR sum, richness and Shannon diversity. Samples with no oral species are left out by default |
| `matching` | Every input species, its NCBI ID (`NA` if not found) and whether it counted as oral |
| `no_oral_samples` | Samples with no oral species detected, with the same columns as `Summary_table_samples` |

Samples with no oral species detected are removed from `Summary_table_samples` by default.
In those samples every oral species is zero, so the oral CLR values come only from the other
species and carry no oral signal. Use `remove_no_oral = FALSE` to keep them.



## Example: oral samples from the Human Microbiome Project

This example runs OraCol on the HMP_2012 dataset from
[curatedMetagenomicData](https://bioconductor.org/packages/curatedMetagenomicData)

```r
library(OraCol)
library(curatedMetagenomicData)

# Species relative abundance of HMP_2012 (downloaded the first time, then stored on your computer)
cmd <- curatedMetagenomicData(pattern = "2021-03-31.HMP_2012.relative_abundance",
                                                 counts = TRUE, dryrun = FALSE)
# Count table: 
count_table <- assay(cmd$`2021-03-31.HMP_2012.relative_abundance`)
species_table <- species_table[rowSums(species_table) > 0, ]  

# Optional: shorten the labels (OraCol already do this)
# rownames(species_table) <- sub(".*s__", "", rownames(species_table))

HMP_res <- OraCol(species_table, oral_definition = "HOMD")

head(HMP_res$Summary_table_samples)   # per sample: oral share, richness and diversity
head(HMP_res$Summary_table_species)   # per species: sort by prevalence
```






## License

MIT © Cong Pham
