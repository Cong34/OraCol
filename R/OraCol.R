##############################################################################################
# OraCol.R
#
# A standalone R script that estimates how much oral bacteria is present in any
# gut-metagenomic sample set. One function, one taxa table in, one list of results out.
#
#   Steps: 1. Species names -> NCBI IDs, with OraCol's NCBI name list (NCBI_lookup)
#          2. Compare the IDs with the NCBI IDs of the chosen oral database (Oral_db)
#          3. Relative abundance and detection threshold
#          4. Keep the oral species only, under their taxonomic (NCBI) names
#          5. Summarise per species and per sample
#
#   Output (a named list):
#     $species_table_oral      Relative abundance table (proportions, 0-1) of oral species only,
#                              one row per species, named with its NCBI name. Abundances are
#                              relative to the WHOLE community, so column sums = fraction of
#                              each gut sample that is oral.
#     $species_table_oral_CLR  CLR values of oral species, calculated over the whole community
#                              with clr_method "full" (standard CLR, the default) or "trimmed"
#                              (each sample centred on its own 20 most abundant detected taxa).
#     $Summary_table_species   One row per oral species: mean / median / SD / sum of relative
#                              abundance, prevalence, mean and median CLR.
#     $Summary_table_samples   One row per sample: oral relative abundance sum, oral CLR sum and
#                              mean, oral richness + Shannon, whole-community richness + Shannon.
#                              remove_no_oral = TRUE leaves out samples with no oral species.
#     $matching                Every input row: its NCBI ID, whether it counted as oral and the
#                              name it has in the oral tables.
#     $no_oral_samples         Samples with no oral species detected (same columns as above).
#     $clr_method              The CLR method used: "full" or "trimmed".
# Dependencies: none beyond R itself (stats and utils ship with R).
##############################################################################################
###################### Main function #########################################################
#' Summarise oral bacteria in a metagenomic species table
#'
#' Finds which species in a species table are oral bacteria, using one of eleven oral
#' reference databases, and returns per-species and per-sample summaries: relative
#' abundance, prevalence, centred log-ratio (CLR) values, richness and Shannon diversity.
#'
#' @param species_table A matrix or data.frame of species-level abundances (counts,
#'   proportions or percentages). Row names are species names or NCBI taxonomy IDs;
#'   column names are sample names.
#' @param oral_definition The oral database to use: `"HOMD"` (default), `"eHOMD"`, `"OES"`,
#'   `"mBodyMap"`, `"CORE"`, `"Zhu"`, `"HROM"`, `"OGC"`, or one of the combined eHOMD + OES
#'   databases: `"eHOMD_OES"`, `"eHOMD_OES_oral"` or `"eHOMD_OES_oropharyngeal"`. See the
#'   section **Oral definitions**.
#' @param taxa_are_rows `TRUE` (default) if species are rows and samples are columns.
#'   Use `FALSE` if it is the other way round.
#' @param detection_threshold Lowest relative abundance at which a species is considered
#'   detected in the sample. The default `0.001` means 0.001%. Must be above 0, because half
#'   of it is also the pseudocount for the CLR values.
#' @param remove_no_oral `FALSE` (default) keeps samples with no oral species detected in
#'   `Summary_table_samples`. `TRUE` leaves them out. Either way, they are also listed in
#'   `no_oral_samples`.
#' @param clr_method How the CLR values are centred: `"full"` (default) is the standard CLR,
#'   centred on all taxa in the table; `"trimmed"` centres each sample on its own 20 most
#'   abundant detected taxa. See the section **CLR values**.
#'
#' @details
#' OraCol works in five steps:
#'
#' 1. **Species names to NCBI IDs.** Each row name is cleaned (lineage and `s__` prefix
#'    removed, underscores read as spaces, capitals and punctuation ignored) and looked up in
#'    OraCol's NCBI name list ([NCBI_lookup]), so no internet connection is needed. Row names
#'    that are only digits are read as NCBI IDs already. Rows that get the same NCBI ID, such
#'    as `Streptococcus_mitis` and `Streptococcus mitis`, or an old and a new name of one
#'    species, are added together so the species is counted once.
#' 2. **Compare with the oral database.** A species is oral when its NCBI ID is in the
#'    chosen oral database ([Oral_db]). A name that is not in [NCBI_lookup] gets no ID and
#'    counts as not oral.
#' 3. **Relative abundance.** Each sample is converted to relative abundance. Values below
#'    `detection_threshold` are set to 0, and the sample is rescaled to add up to 1 again.
#' 4. **Oral species only.** The oral species are kept and named with their current NCBI
#'    name from the oral database (its `Taxa` column), whatever name or ID the input used.
#' 5. **Summaries** per species and per sample (see **Value**).
#'
#' The CLR values of step 4 are explained in the section **CLR values**.
#'
#' In a sample with no oral species detected, every oral species gets the same negative CLR
#' value, the value of a zero in that sample. It reflects only the rest of the community, so
#' it carries no oral signal. Such samples are listed in `no_oral_samples`, and
#' `remove_no_oral = TRUE` also leaves them out of `Summary_table_samples`. They always stay
#' in `species_table_oral`, `species_table_oral_CLR` and the prevalence values in
#' `Summary_table_species`.
#'
#' @section CLR values:
#' OraCol offers two centred log-ratio (CLR) methods, chosen with `clr_method`. Both are
#' calculated over the whole community (every taxon in the table, after the detection
#' threshold and after rows with the same NCBI ID are added together) and only then subset to
#' the oral species. Both handle zeros the same way: half the detection threshold, as a
#' proportion, is added to every relative abundance before the log (the default 0.001% gives
#' 0.000005). They differ only in the centre, the value subtracted from every log abundance
#' of a sample:
#'
#' * `"full"` (default): the standard CLR. The centre is the mean log abundance of every
#'   taxon in the table, zeros included. In each sample, the CLR values of the whole
#'   community add up to 0; the oral values alone do not. Because absent taxa count, the
#'   values depend on which taxa the table lists: a sample in which many taxa are absent
#'   (as in low-diversity guts) gets a lower centre, and so higher CLR values for the taxa
#'   it does have.
#' * `"trimmed"`: trimmed CLR. The centre is the mean log abundance of the sample's own 20
#'   most abundant detected taxa (all of them if fewer than 20 are detected). It is not a
#'   trimmed mean (which would drop the highest and lowest values): the reference is simply
#'   each sample's top 20 detected taxa. Zeros and rarer taxa never enter the centre, so a
#'   sample that loses rare species does not get higher oral CLR values for that reason
#'   alone, and its values do not depend on the other samples or on absent taxa. They are
#'   not comparable with the standard CLR of other tools.
#'
#' The method used is returned in `clr_method`. The CLR columns of `Summary_table_species`
#' and `Summary_table_samples` use the same method.
#'
#' @section Oral definitions:
#' * `"HOMD"`: Human Oral Microbiome Database (Chen et al. 2010). 300 species.
#' * `"eHOMD"`: expanded HOMD, which adds nasal and upper-airway taxa (Escapa et al. 2018).
#'   380 species.
#' * `"OES"`: Oral Enrichment Score at 1% (Manghi 2025). 305 species.
#' * `"mBodyMap"`: mBodyMap, oral sites of healthy people only (Jin et al. 2022). 349 species.
#' * `"CORE"`: curated 16S database of the core oral microbiome (Griffen et al. 2011).
#'   366 species.
#' * `"Zhu"`: oral metagenome-assembled genomes (Zhu et al. 2022). 246 species.
#' * `"HROM"`: Human Reference Oral Microbiome genome catalogue (bioRxiv preprint, 2025).
#'   453 species.
#' * `"OGC"`: Oral Gene Catalog of 853 metagenomic species (hs_8.4_oral). 354 species.
#' * `"eHOMD_OES"`: eHOMD and OES combined. 497 species.
#' * `"eHOMD_OES_oral"`: `eHOMD_OES` for mainly oral microbes. 476 species, removes 21
#'   generalists.
#' * `"eHOMD_OES_oropharyngeal"`: `eHOMD_OES` for microbes of the mouth and nasal passages.
#'   489 species, removes 8 gut-specific generalists.
#'
#' [Oral_db] gives more details on each database and how the combined ones were built.
#'
#' @return A list with seven elements:
#' * `species_table_oral`: relative abundance (0 to 1) of the oral species in each sample,
#'   one row per species, named with its current NCBI name.
#' * `species_table_oral_CLR`: CLR values of the oral species, with the same rows,
#'   calculated with the method in `clr_method`.
#' * `Summary_table_species`: one row per oral species, sorted by prevalence.
#' * `Summary_table_samples`: one row per sample, with the oral relative abundance,
#'   richness and Shannon diversity. With `remove_no_oral = TRUE`, samples with no oral
#'   species detected are left out.
#' * `matching`: every input row, its NCBI ID (`NA` if none was found), whether it counted
#'   as oral and, if so, its name in the results (`oral_name`).
#' * `no_oral_samples`: the samples with no oral species detected, with the same columns
#'   as `Summary_table_samples`. Empty if every sample has oral species.
#' * `clr_method`: the CLR method used, `"full"` or `"trimmed"`.
#'
#' @examples
#' # Example table shipped with the package: 420 species x 40 samples
#' f <- system.file("extdata", "sampling_data.csv", package = "OraCol")
#' species_table <- read.csv(f, row.names = 1, check.names = FALSE)
#'
#' res <- OraCol(species_table, oral_definition = "HOMD")
#' head(res$Summary_table_samples)
#' head(res$Summary_table_species)
#'
#' @importFrom stats median sd
#' @export
OraCol <- function(species_table = NULL,
                   oral_definition = c("HOMD", "eHOMD", "OES", "mBodyMap",
                                       "CORE", "Zhu", "HROM", "OGC",
                                       "eHOMD_OES", "eHOMD_OES_oral", "eHOMD_OES_oropharyngeal"),
                   taxa_are_rows = TRUE,
                   detection_threshold = 0.001,
                   remove_no_oral = FALSE,
                   clr_method = c("full", "trimmed")) {
  # First Define the Oral definition and the CLR method:
  oral_definition <- match.arg(oral_definition)
  clr_method      <- match.arg(clr_method)
  # Load the oral databases and the NCBI name list that ship in the package's data/ folder.
  utils::data("Oral_db", package = "OraCol", envir = environment())
  utils::data("NCBI_lookup", package = "OraCol", envir = environment())
  Oral_taxa <- Oral_db[[oral_definition]]
  message("Using oral definition: ", oral_definition, " | CLR method: ", clr_method)

  # Check basic conditions:
  if (is.null(species_table)) stop("`species_table` is required.")
  if (!is.matrix(species_table) && !is.data.frame(species_table))
    stop("`species_table` must be a matrix")

  # Turn the input into matrix:
  species_table <- as.matrix(species_table)
  if (!is.numeric(species_table))
    stop("`species_table` has non-numeric columns. Move species names into row names first.")

  # Put species in rows and samples in columns from here on.
  if (!taxa_are_rows) species_table <- t(species_table)

  if (is.null(rownames(species_table)) || is.null(colnames(species_table)))
    stop("`species_table` needs species names and sample names (row and column names). ")
  if (anyNA(species_table))
    stop("`species_table` contains NA values.")
  if (any(species_table < 0))
    stop("`species_table` contains negative values.")
  if (!is.numeric(detection_threshold) || length(detection_threshold) != 1 ||
      is.na(detection_threshold) || detection_threshold <= 0 || detection_threshold >= 100)
    stop("`detection_threshold` must be above 0% and below 100%.")
  if (!is.logical(remove_no_oral) || length(remove_no_oral) != 1 || is.na(remove_no_oral))
    stop("`remove_no_oral` must be TRUE or FALSE.")

  # Remove 0 columns, Samples with no bacteria detected.
  empty <- colSums(species_table) == 0
  if (any(empty)) {
    warning(sum(empty), " sample(s) with zero total abundance removed: ",
            paste(colnames(species_table)[empty], collapse = ", "))
    species_table <- species_table[, !empty, drop = FALSE]
  }
  if (ncol(species_table) == 0) stop("All samples have zero total abundance.")

  ###############################################################################
  ############## 1. Convert the species names into NCBI IDs #####################
  ###############################################################################
  species_table_taxa <- rownames(species_table)

  ### Clean up rownames: "k__Bacteria|...|s__Genus_species" -> "Genus species"
  cleaned_taxa_name <- sub(".*\\|", "", species_table_taxa)
  cleaned_taxa_name <- sub("^[a-z]__", "", cleaned_taxa_name)
  cleaned_taxa_name <- trimws(gsub("[_ ]+", " ", cleaned_taxa_name))

  # Names are compared ignoring capitals and punctuation:
  name_key <- function(x) tolower(trimws(gsub("[^A-Za-z0-9]+", " ", x)))

  # Every name is looked up in OraCol's NCBI name list (NCBI_lookup), so no internet is
  # needed. Row names that are only digits are NCBI IDs already.
  species_ids <- NCBI_lookup$ncbi_id[match(name_key(cleaned_taxa_name), name_key(NCBI_lookup$name))]
  is_id <- grepl("^[0-9]+$", species_table_taxa)
  species_ids[is_id] <- species_table_taxa[is_id]
  if (anyNA(species_ids))
    message(sum(is.na(species_ids)), " of ", length(species_ids), " row name(s) are not in OraCol's ",
            "NCBI name list and count as not oral (NCBI_ID is NA in $matching).")

  ###############################################################################
  ############## 2. Compare with the NCBI IDs of the oral database ##############
  ###############################################################################
  is_oral <- !is.na(species_ids) & species_ids %in% Oral_taxa$NCBI_ID
  if (!any(is_oral)) {
    stop("No taxa in `species_table` matched the oral definition. ")}

  # Matching dataframe for rechecking: every input row, its NCBI ID, whether it is oral and
  # the name it gets in the results (the oral database's current NCBI name for that ID).
  matching <- data.frame(input_name = species_table_taxa,
                         NCBI_ID    = species_ids,
                         is_oral    = is_oral,
                         oral_name  = Oral_taxa$Taxa[match(species_ids, Oral_taxa$NCBI_ID)],
                         stringsAsFactors = FALSE)

  # Rows with the same NCBI ID are one species (for example "Streptococcus_mitis" and
  # "Streptococcus mitis", or an old and a new name), so their abundances are added together
  # and the species is counted once. Rows without an NCBI ID are kept apart.
  same_taxon <- ifelse(is.na(species_ids), paste0("no_ID_", seq_along(species_ids)), species_ids)
  if (anyDuplicated(same_taxon)) {
    shared <- same_taxon %in% same_taxon[duplicated(same_taxon)]
    message(sum(shared), " rows share an NCBI ID with another row and were added together: ",
            paste(species_table_taxa[shared], collapse = ", "))
    species_table <- rowsum(species_table, same_taxon, reorder = FALSE)
    species_ids   <- species_ids[!duplicated(same_taxon)]
    is_oral       <- is_oral[!duplicated(same_taxon)]
  }

  ###############################################################################
  ############## 3. Calculating Relative abundance (RA) ##########################
  ###############################################################################
  rel_ab <- sweep(species_table, 2, colSums(species_table), "/")

  # Setting up Detection threshold AFTER RA is calculated.
  # It is then re-scaled up to 1 again.
  below_threshold <- rel_ab > 0 & rel_ab < detection_threshold / 100
  if (any(below_threshold)) {
    rel_ab[below_threshold] <- 0
    if (any(colSums(rel_ab) == 0))
      stop("`detection_threshold` is so high that some samples have nothing left.")
    rel_ab <- sweep(rel_ab, 2, colSums(rel_ab), "/")
  }

  ###############################################################################
  ############## 4. Oral species only, under their taxonomic names #############
  ###############################################################################
  # Each oral species is named with the oral database's name for its NCBI ID (the current
  # NCBI name), whatever name or ID the input table used.
  oral_names <- Oral_taxa$Taxa[match(species_ids[is_oral], Oral_taxa$NCBI_ID)]

  # Build the Oral only table:
  species_table_oral <- rel_ab[is_oral, , drop = FALSE]
  rownames(species_table_oral) <- oral_names

  ############## CLR transform the whole community, then keep the oral rows: ####
  # Zeros: half the detection threshold, as a proportion (0.001% -> 0.000005), is added to
  # every relative abundance before the log. It stays the same whichever samples are in the table.
  pseudocount <- detection_threshold / 100 / 2
  log_ab <- log(rel_ab + pseudocount)

  # The centre subtracted in each sample depends on clr_method:
  #   "full"    : mean log abundance of every taxon in the table (standard CLR), so the CLR
  #               values of the whole community add up to 0 in each sample.
  #   "trimmed" : mean log abundance of the sample's own 20 most abundant detected taxa (all
  #               of them if fewer than 20 are detected), so zeros never enter the centre.
  if (clr_method == "full") {
    clr_centre <- colMeans(log_ab)
  } else {
    clr_centre <- sapply(seq_len(ncol(rel_ab)), function(j) {
      x   <- rel_ab[, j]
      top <- order(x, decreasing = TRUE)[seq_len(min(20, sum(x > 0)))]
      mean(log_ab[top, j])
    })
  }
  clr_all_taxa <- sweep(log_ab, 2, clr_centre, "-")

  # Build the Oral centered log transformed table
  species_table_oral_CLR <- clr_all_taxa[is_oral, , drop = FALSE]
  rownames(species_table_oral_CLR) <- oral_names

  ###############################################################################
  ############## 5. Summaries ####################################################
  ###############################################################################
  # Making a summary table for species:
  #         + Species       : species name (current NCBI name)
  #         + NCBI_ID       : NCBI taxonomy ID
  #         + Mean_RA       : Average relative abundance across samples
  #         + Median_RA     : Middle value.
  #         + SD_RA         : How much abundance varies between samples
  #         + Sum_RA        : Relative abundance added up across all samples
  #         + Prevalence    : Fraction of samples where it was detected
  #         + N_samples_detected: Number of samples where it was detected
  #         + Mean_CLR      : Mean CLR value
  #         + Median_CLR    : Middle CLR value
  present <- species_table_oral > 0 # species detected (abundance above 0)

  Summary_table_species <- data.frame(
    Species        = oral_names,
    NCBI_ID        = species_ids[is_oral],
    Mean_RA        = rowMeans(species_table_oral),
    Median_RA      = apply(species_table_oral, 1, median),
    SD_RA          = apply(species_table_oral, 1, sd),
    Sum_RA         = rowSums(species_table_oral),
    Prevalence     = rowMeans(present),
    N_samples_detected = rowSums(present),
    Mean_CLR       = rowMeans(species_table_oral_CLR),
    Median_CLR     = apply(species_table_oral_CLR, 1, median),
    row.names = NULL, stringsAsFactors = FALSE
  )
  Summary_table_species <- Summary_table_species[order(-Summary_table_species$Prevalence), ]
  rownames(Summary_table_species) <- NULL

  # Making a summary table for samples:
  #         + Samples       : Samples name
  #         + Oral_RA_sum   : total relative abundance of Oral bacteria (proportion, 0-1)
  #         + Oral_CLR_sum  : Oral CLR value sums
  #         + Oral_CLR_mean : Average oral CLR value
  #         + Oral_richness : Number of oral species detected in the sample
  #         + Oral_shannon  : Shannon diversity of the oral species only
  #         + Total_richness: Number of species detected in the whole community
  #         + Total_shannon : Shannon diversity of the whole community

  # Ai generated Shannon diversity function: benchmark against VEGAN with great precision.
  shannon <- function(x) {
    x <- x[x > 0]                          # drop absent species
    if (length(x) == 0) return(NA_real_)   # nothing detected -> NA
    p <- x / sum(x)                        # rescale so they add to 1
    -sum(p * log(p))                       # Shannon formula
  }
  Oral_shannon = apply(species_table_oral, 2, shannon)

  Summary_table_samples <- data.frame(
    Sample            = colnames(species_table_oral),
    Oral_RA_sum       = colSums(species_table_oral),
    Oral_CLR_sum      = colSums(species_table_oral_CLR),
    Oral_CLR_mean     = colMeans(species_table_oral_CLR),
    Oral_richness     = colSums(species_table_oral > 0),
    Oral_shannon      = Oral_shannon,
    Total_richness    = colSums(rel_ab > 0),
    Total_shannon     = apply(rel_ab, 2, shannon),
    row.names = NULL, stringsAsFactors = FALSE
  )

  # Samples with no oral species detected: their oral CLR values only reflect the rest of
  # the community (every oral zero gets the same small negative CLR). They are always listed
  # in $no_oral_samples, and remove_no_oral = TRUE also moves them out of the sample summary.
  no_oral <- Summary_table_samples$Oral_richness == 0
  no_oral_samples <- Summary_table_samples[no_oral, , drop = FALSE]
  rownames(no_oral_samples) <- NULL
  if (any(no_oral)) {
    if (remove_no_oral) {
      message(sum(no_oral), " sample(s) with no oral species detected were removed from ",
              "$Summary_table_samples and listed in $no_oral_samples.")
      Summary_table_samples <- Summary_table_samples[!no_oral, , drop = FALSE]
      rownames(Summary_table_samples) <- NULL
      if (nrow(Summary_table_samples) == 0)
        warning("No sample has any oral species detected, so $Summary_table_samples is empty.")
    } else {
      message(sum(no_oral), " sample(s) have no oral species detected (listed in $no_oral_samples).")
    }
  }

  results_object = list("species_table_oral" = species_table_oral,
                        "species_table_oral_CLR" = species_table_oral_CLR,
                        "Summary_table_species" = Summary_table_species,
                        "Summary_table_samples" = Summary_table_samples,
                        "matching" = matching,
                        "no_oral_samples" = no_oral_samples,
                        "clr_method" = clr_method)
  return(results_object)
}

