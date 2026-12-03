#' Oral reference databases used by OraCol
#'
#' The eleven oral definitions that [OraCol()] can use: eight oral databases (`HOMD`,
#' `eHOMD`, `OES`, `mBodyMap`, `CORE`, `Zhu`, `HROM`, `OGC`) and three that combine eHOMD and
#' OES (`eHOMD_OES`, `eHOMD_OES_oral`, `eHOMD_OES_oropharyngeal`). Each one lists the
#' species that the database considers oral, with their NCBI taxonomy IDs. Only species
#' are kept: taxa that a database could only place at genus level or higher are left out.
#' `HOMD` is the default.
#'
#' @format A named list of eleven data frames, one per database, each with one row per
#' species and these columns:
#' * `Source_ID`: the database's own ID for the taxon (HMT number, 16S accession, SGB,
#'   genome or MSP; `NA` if the database has none).
#' * `NCBI_ID`: NCBI taxonomy ID. [OraCol()] calls a species oral when its NCBI ID is here.
#' * `Taxa`: the current NCBI name of that ID. [OraCol()] uses it to name the oral species
#'   in its results.
#' * `Rank`: the NCBI rank, `species` or `species group`.
#' * `NCBI_classification`: the NCBI lineage, written `d__;p__;c__;o__;f__;g__;s__`.
#' * `Original_name`: the name the database itself used. When several of its names point to
#'   the same NCBI species, they are all kept, separated by `;`.
#'
#' @details
#' **HOMD**: Human Oral Microbiome Database (Chen et al. 2010)
#'
#' * DB size: 300 species
#' * Samples size: 33k 16S RNA clone
#' * Sequencing method: Full length 16S
#' * Species definition: 98.5% 16S identity
#'
#' **eHOMD**: expanded HOMD (Add Nasal) (Escapa et al. 2018)
#'
#' * DB size: 380 species
#' * Samples size: 44k 16S RNA clone
#' * Sequencing method: Full length 16S
#' * Species definition: 98.5% 16S identity
#'
#' **OES**: Oral Enrichment Score at 1% (Manghi, 2025)
#'
#' * DB size: 305 species
#' * Samples size: 857 metagenomic sample
#' * Sequencing method: Shotgun
#' * Species definition: 1% threshold prevalence
#'
#' **mBodyMap**: mBodyMap_Oral Healthy (Jin et al. 2022)
#'
#' * DB size: 349 species
#' * Samples size: 8077 samples
#' * Sequencing method: 16S + Shotgun
#' * Species definition: NCBI taxonomy (>=2 samples + 0.01% RA)
#'
#' **CORE**: phylogenetically curated 16S database of the core oral microbiome
#' (Griffen et al. 2011)
#'
#' * DB size: 366 species
#' * Sequencing method: Full length 16S
#' * Species definition: curated 16S clades. A clade that cannot separate several species
#'   (for example *Streptococcus mitis pneumoniae infantis oralis*) counts for each of them.
#'
#' **Zhu**: oral metagenome-assembled genomes (Zhu et al. 2022)
#'
#' * DB size: 246 species (the named NCBI species among its 3,589 species-level genome bins)
#' * Samples size: 4,154 oral metagenomes, 56,213 genomes
#' * Sequencing method: Shotgun
#' * Species definition: species-level genome bins (95% average nucleotide identity), named
#'   with the authors' NCBI classification
#'
#' **HROM**: Human Reference Oral Microbiome (bioRxiv preprint, 2025)
#'
#' * DB size: 453 species
#' * Sequencing method: Shotgun (metagenome-assembled genomes plus isolate genomes)
#' * Species definition: GTDB species, translated to NCBI names
#'
#' **OGC**: Oral Gene Catalog, hs_8.4_oral (8.4 million genes, 853 metagenomic species)
#'
#' * DB size: 354 species
#' * Samples size: 689 oral metagenomes, plus genomes from HOMD
#' * Sequencing method: Shotgun
#' * Species definition: metagenomic species pan-genomes (MSPs) named with GTDB r232,
#'   translated to NCBI names
#'
#' **Combined eHOMD + OES databases**
#'
#' In addition, for more precise detection, eHOMD and OES are combined into one database
#' (`eHOMD_OES`) with two curated versions: `eHOMD_OES_oral` for mainly oral microbes, and
#' `eHOMD_OES_oropharyngeal` for microbes of the mouth and nasal passages. The curated
#' versions remove "generalists": species that are common at several body sites but whose
#' main niche is somewhere else (see **How generalists were found** below).
#'
#' **eHOMD_OES**: eHOMD and OES combined
#'
#' * DB size: 497 species
#' * Built from: merging OES and eHOMD.
#' * Status: Healthy and diseases
#'
#' **eHOMD_OES_oral**: mainly oral microbes
#'
#' * DB size: 476 species
#' * Built from: `eHOMD_OES` minus the 21 generalists whose main niche is not the mouth
#' * Status: Healthy and diseases
#'
#' **eHOMD_OES_oropharyngeal**: microbes of the mouth and nasal passages
#'
#' * DB size: 489 species
#' * Built from: `eHOMD_OES` minus the 8 generalists whose main niche is the gut.
#' * Status: Healthy and diseases
#'
#' **How generalists were found**
#'
#' Every eHOMD and OES species was checked in curatedMetagenomicData (CMD),
#' using all its samples from five body sites: oral cavity (857), gut (21,030), nasal cavity
#' (93), skin (504) and vagina (96). Milk was left out because it has only 8 samples.
#'
#' * Detection threshold: relative abundance above 0.1% in a sample.
#' * Prevalence of generalists: prevalence of at least 1% at 3 or more of the 5 body sites.
#' * Niche: the body site where its prevalence is highest.
#'
#' @source The references for each database are given under Details. NCBI IDs, names and
#' lineages come from the NCBI Taxonomy database. Generalists were found with
#' curatedMetagenomicData.
#'
#' @examples
#' data("Oral_db", package = "OraCol")
#' names(Oral_db)
#' sapply(Oral_db, nrow)   # number of species in each database
#' head(Oral_db$HOMD)
#'
"Oral_db"


#' OraCol's list of taxon names and their NCBI taxonomy IDs
#'
#' [OraCol()] uses this list to turn the species names of a table into NCBI taxonomy IDs,
#' which it then compares with the IDs of the chosen oral database ([Oral_db]). Because the
#' list ships with the package, no internet connection is needed. It was built with the
#' script `data-raw/make_NCBI_lookup.R` in the package's GitHub repository.
#'
#' @format A data frame with one row per name and these columns:
#' * `name`: the taxon name, cleaned the same way as `OraCol()` cleans row names
#'   (lineage and `s__` prefix removed, underscores replaced by spaces).
#' * `ncbi_id`: its NCBI taxonomy ID, or `NA` if NCBI did not recognise the name.
#' * `ncbi_name`: the current NCBI scientific name for that ID. It differs from `name` when
#'   the taxon has been renamed.
#' * `rank`: the NCBI rank, for example `species` or `genus`.
#' * `source`: where the name came from:
#'   * `TaxSEA name list`: TaxSEA's names. Only the names were used; their IDs come from NCBI.
#'   * `curatedMetagenomicData`: every species in its tables (all studies and body sites),
#'     under both its MetaPhlAn name and its current NCBI name. The IDs come from NCBI.
#'   * `Oral_db <database>`: a species name from that oral database that was not yet in the
#'     list, with the database's NCBI ID.
#'   * A name that NCBI did not recognise but an oral database did is marked
#'     `(ID from Oral_db <database>)`.
#'
#' @source NCBI Taxonomy, queried with the NCBI Datasets and E-utilities services.
#'
#' @examples
#' data("NCBI_lookup", package = "OraCol")
#' nrow(NCBI_lookup)
#' head(NCBI_lookup[!is.na(NCBI_lookup$ncbi_id), ])
"NCBI_lookup"

# Oral_db and NCBI_lookup are loaded with data() inside OraCol(). This line only tells R's
# package checker that the names are expected, so it does not report them as undefined.
utils::globalVariables(c("Oral_db", "NCBI_lookup"))
