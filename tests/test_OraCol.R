##############################################################################################
# tests/test_OraCol.R
#
# Checks that OraCol() still gives the right answers. Base R only, no extra packages.
#
# How to run (in RStudio, with the OraCol project open):
#   1. Ctrl+Shift+B                      install the current code
#   2. source("tests/test_OraCol.R")
#
# Each check prints PASS or FAIL. If any check fails, the file ends with an error, so
# devtools::check() and R CMD check (which run every file in tests/) report it too.
##############################################################################################


###################### Helpers ###############################################################
failed <- 0

# check("what should be true", test): prints PASS or FAIL. A test that crashes counts as a
# FAIL and its error is printed. `<<-` adds to the `failed` counter outside the function.
check <- function(description, test) {
  ok <- tryCatch(isTRUE(test), error = function(e) { cat("        error:", conditionMessage(e), "\n"); FALSE })
  cat(if (ok) "  PASS  " else "  FAIL  ", description, "\n", sep = "")
  if (!ok) failed <<- failed + 1
}
same     <- function(a, b) isTRUE(all.equal(a, b))                        # equal, allowing tiny rounding
run      <- function(...) suppressMessages(OraCol::OraCol(...))           # the package's OraCol, quietly
error_of <- function(code) tryCatch({ code; "" }, error = conditionMessage)   # its error message


###################### 1. Databases ##########################################################
cat("\n== 1. Databases ==\n")
data("Oral_db", package = "OraCol")
data("NCBI_lookup", package = "OraCol")

# The oral definitions OraCol() offers (its oral_definition choices).
definitions <- c("HOMD", "eHOMD", "OES", "mBodyMap", "CORE", "Zhu", "HROM", "OGC",
                 "eHOMD_OES", "eHOMD_OES_oral", "eHOMD_OES_oropharyngeal")
check("Oral_db has the eleven oral definitions",
      all(definitions %in% names(Oral_db)))
check("every oral database has the columns OraCol() uses: NCBI_ID, Taxa",
      all(sapply(Oral_db, function(d) all(c("NCBI_ID", "Taxa") %in% names(d)))))
# OraCol() names each oral species with its Taxa, so a database needs one row per ID and name.
check("every oral database has each NCBI ID and each name only once",
      all(sapply(Oral_db, function(d) !anyDuplicated(d$NCBI_ID) && !anyDuplicated(d$Taxa))))
check("NCBI_lookup has the columns OraCol() uses: name, ncbi_id",
      all(c("name", "ncbi_id") %in% names(NCBI_lookup)))

if (failed > 0)
  stop("The databases in data/ are missing or incomplete, so the other tests were skipped.")


###################### 2. Calculations checked against hand-worked answers ###################
cat("\n== 2. Calculations ==\n")
# Toy table: 4 species x 3 samples. matrix() fills one column (= one sample) at a time.
# Species 1-2 are oral in HOMD (the default); species 3-4 are not.
toy <- matrix(c(10,  30,  60,   0,     # S1, total 100
                25,  25,  25,  25,     # S2, total 100
                 0, 100,   0, 100),    # S3, total 200
              nrow = 4,
              dimnames = list(c("Streptococcus_mitis", "Rothia_mucilaginosa",
                                "Bacteroides_uniformis", "Faecalibacterium_prausnitzii"),
                              c("S1", "S2", "S3")))
res <- run(toy)
smp <- res$Summary_table_samples
spp <- res$Summary_table_species

# Relative abundance = each value / its sample's total:
#                                       S1     S2     S3
#   Streptococcus_mitis          (oral) 0.10   0.25   0
#   Rothia_mucilaginosa          (oral) 0.30   0.25   0.50
#   Bacteroides_uniformis               0.60   0.25   0
#   Faecalibacterium_prausnitzii        0      0.25   0.50
check("oral share per sample = 0.1 + 0.3, 0.25 + 0.25, 0 + 0.5",
      same(smp$Oral_RA_sum, c(0.4, 0.5, 0.5)))
check("oral richness = 2, 2, 1 and total richness = 3, 4, 2",
      same(smp$Oral_richness, c(2, 2, 1)) && same(smp$Total_richness, c(3, 4, 2)))

# Shannon = -sum(p * log(p)), with p rescaled to add up to 1.
#   Oral S1: 0.1 and 0.3 -> 0.25 and 0.75.  S2: two equal -> log(2).  S3: one species -> 0.
check("oral and total Shannon diversity",
      same(smp$Oral_shannon, c(-(0.25 * log(0.25) + 0.75 * log(0.75)), log(2), 0)) &&
        same(smp$Total_shannon, c(-(0.1 * log(0.1) + 0.3 * log(0.3) + 0.6 * log(0.6)), log(4), log(2))))

# Rothia: 0.30, 0.25, 0.50 (3 of 3 samples). S. mitis: 0.10, 0.25, 0 (2 of 3), so Rothia is first.
# Oral species are named with their NCBI name from the oral database (spaces, not underscores).
check("species summary: order, prevalence and samples detected",
      identical(spp$Species, c("Rothia mucilaginosa", "Streptococcus mitis")) &&
        same(spp$Prevalence, c(1, 2 / 3)) && same(spp$N_samples_detected, c(3, 2)))
check("species summary: mean, median, sum and SD of relative abundance",
      same(spp$Mean_RA, c(0.35, 0.35 / 3)) && same(spp$Median_RA, c(0.30, 0.10)) &&
        same(spp$Sum_RA, c(1.05, 0.35)) &&
        same(spp$SD_RA, c(sd(c(0.30, 0.25, 0.50)), sd(c(0.10, 0.25, 0)))))

# ---- CLR, two methods ----
# Both take log(relative abundance + pseudocount) over all 4 species, then keep the oral rows.
# Pseudocount = half the detection threshold = 0.001 / 100 / 2. Only the centre differs.
pc     <- 0.001 / 100 / 2
toy_ra <- cbind(S1 = c(0.10, 0.30, 0.60, 0), S2 = c(0.25, 0.25, 0.25, 0.25), S3 = c(0, 0.50, 0, 0.50))
# "full" (default): the centre is the mean log of EVERY species in the table, zeros included.
clr_full    <- function(x) log(x + pc) - mean(log(x + pc))
# "trimmed": the centre is the mean log of the sample's 20 most abundant DETECTED species.
# Every toy sample has fewer than 20, so it is the mean over its detected species.
clr_trimmed <- function(x) log(x + pc) - mean(log(x[x > 0] + pc))
oral_rows   <- function(m) {                  # keep rows 1-2 (the oral species), named as OraCol names them
  m <- m[1:2, , drop = FALSE]
  rownames(m) <- c("Streptococcus mitis", "Rothia mucilaginosa")
  m
}
expected_clr  <- oral_rows(apply(toy_ra, 2, clr_full))
expected_trim <- oral_rows(apply(toy_ra, 2, clr_trimmed))
res_trim      <- run(toy, clr_method = "trimmed")

check("full CLR by default (whole-community CLR, then the oral rows)",
      same(res$species_table_oral_CLR, expected_clr))
check("trimmed CLR with clr_method = \"trimmed\"",
      same(res_trim$species_table_oral_CLR, expected_trim))
check("oral CLR sum and mean per sample, and mean CLR per species",
      same(smp$Oral_CLR_sum, unname(colSums(expected_clr))) &&
        same(smp$Oral_CLR_mean, unname(colMeans(expected_clr))) &&
        same(spp$Mean_CLR, unname(rowMeans(expected_clr))[2:1]))
check("the CLR method used is returned in clr_method",
      identical(res$clr_method, "full") && identical(res_trim$clr_method, "trimmed"))

# Full CLR: in each sample, the values of the whole community add up to 0. With only the two
# oral species in the table, the oral table is the whole community. (In the 4-species toy,
# the oral values alone are not expected to add up to 0.)
check("full CLR: the whole community's values add up to 0 in each sample",
      all(abs(colSums(run(toy[1:2, ])$species_table_oral_CLR)) < 1e-10))

# Species that are absent everywhere are still part of the table: full CLR counts their zeros
# (they lower the centre), trimmed CLR ignores them (the problem it was made for).
padded <- rbind(toy, matrix(0, 10, 3, dimnames = list(paste0("Absent_sp_", 1:10), colnames(toy))))
check("full CLR: species absent everywhere count in the centre",
      same(run(padded)$species_table_oral_CLR,
           oral_rows(apply(rbind(toy_ra, matrix(0, 10, 3)), 2, clr_full))))
check("trimmed CLR: adding species that are absent everywhere does not change it",
      same(run(padded, clr_method = "trimmed")$species_table_oral_CLR, res_trim$species_table_oral_CLR))

# Trimmed CLR with 25 species in one sample: the centre uses only the 20 most abundant (25 to 6).
big <- matrix(c(25, 1, 24:2), ncol = 1,
              dimnames = list(c("Streptococcus_mitis", "Rothia_mucilaginosa", paste0("Other_sp_", 1:23)), "S1"))
ra_big <- big[, 1] / sum(big)
centre <- mean(log(sort(ra_big, decreasing = TRUE)[1:20] + pc))
check("trimmed CLR: with more than 20 species detected, the centre uses the 20 most abundant",
      same(unname(run(big, clr_method = "trimmed")$species_table_oral_CLR[, 1]),
           unname(log(ra_big[1:2] + pc) - centre)))


###################### 3. Input formats and errors ###########################################
cat("\n== 3. Input formats and errors ==\n")
proportions <- sweep(toy, 2, colSums(toy), "/")
check("a data.frame gives the same results as a matrix", same(run(as.data.frame(toy)), res))
check("proportions and percentages give the same results as counts",
      same(run(proportions), res) && same(run(100 * proportions), res))
check("samples in rows with taxa_are_rows = FALSE gives the same results",
      same(run(t(toy), taxa_are_rows = FALSE), res))

toy_empty <- cbind(toy, S4 = 0)
check("an all-zero sample is removed, with a warning naming it",
      grepl("S4", tryCatch(run(toy_empty), warning = conditionMessage)) &&
        same(suppressWarnings(run(toy_empty)), res))

toy_na  <- toy; toy_na[1, 1]  <- NA
toy_neg <- toy; toy_neg[1, 1] <- -1
check("no table -> error",                       grepl("required", error_of(run(NULL))))
check("not a table -> error",                    grepl("must be a matrix", error_of(run(1:10))))
check("species names in a text column -> error",
      grepl("non-numeric", error_of(run(data.frame(Species = rownames(toy), toy)))))
check("no row or column names -> error",         grepl("names", error_of(run(unname(toy)))))
check("NA values -> error",                      grepl("NA values", error_of(run(toy_na))))
check("negative values -> error",                grepl("negative", error_of(run(toy_neg))))
check("every sample empty -> error",             grepl("All samples", error_of(suppressWarnings(run(toy * 0)))))
check("unknown oral_definition -> error",        grepl("should be one of", error_of(run(toy, oral_definition = "XYZ"))))
check("unknown clr_method -> error",             grepl("should be one of", error_of(run(toy, clr_method = "median"))))
check("no oral species at all -> error",         grepl("No taxa", error_of(run(toy[3:4, ]))))


###################### 4. Detection threshold ################################################
cat("\n== 4. Detection threshold ==\n")
# S. mitis in S2 is 5 of 1,000,000 = 0.0005%, below the default threshold of 0.001%.
low <- matrix(c(100000, 300000, 600000,      0,     # S1, total 1,000,000
                     5, 499995, 250000, 250000),    # S2, total 1,000,000
              nrow = 4, dimnames = list(rownames(toy), c("S1", "S2")))
kept    <- run(low, detection_threshold = 0.0001)$Summary_table_samples
dropped <- run(low)$Summary_table_samples

check("a lower threshold (0.0001%) keeps the low value (S2: oral richness 2, oral share 0.5)",
      same(kept$Oral_richness, c(2, 2)) && same(kept$Oral_RA_sum, c(0.4, 0.5)))
# Default: the 5 becomes 0 and S2 is rescaled to the 999,995 that remain.
check("the default threshold drops it (S2: oral richness 1, oral share 499995/999995)",
      same(dropped$Oral_richness, c(2, 1)) && same(dropped$Oral_RA_sum, c(0.4, 499995 / 999995)))

filtered <- low
filtered["Streptococcus_mitis", "S2"] <- 0
check("a raw table and an already-filtered table give the same results", same(run(filtered), run(low)))
check("a negative threshold -> error", grepl("detection_threshold", error_of(run(toy, detection_threshold = -1))))
check("a threshold of 0 -> error",     grepl("detection_threshold", error_of(run(toy, detection_threshold = 0))))
check("a threshold that removes everything -> error", grepl("nothing left", error_of(run(toy, detection_threshold = 99))))


###################### 5. Name matching ######################################################
cat("\n== 5. Name matching ==\n")
# NCBI IDs of the 4 toy species. Every name gets its ID from OraCol's NCBI name list
# (NCBI_lookup); the IDs are then compared with the oral database.
toy_ids <- c("28037", "43675", "820", "853")
ids_for <- function(names, definition = "HOMD") {
  m <- toy
  rownames(m) <- names
  run(m, oral_definition = definition)$matching
}
check("every name gets its NCBI ID from NCBI_lookup",
      identical(res$matching$NCBI_ID, toy_ids))
check("spaces, s__ prefixes, full lineages and capital letters do not matter",
      identical(ids_for(c("Streptococcus mitis", "s__Rothia_mucilaginosa",
                          "k__Bacteria|g__Bacteroides|s__Bacteroides_uniformis",
                          "FAECALIBACTERIUM PRAUSNITZII"))$NCBI_ID, toy_ids))
toy_as_ids <- toy
rownames(toy_as_ids) <- toy_ids
check("NCBI IDs as row names give the same results as species names",
      same(run(toy_as_ids)$Summary_table_samples, smp))
check("oral species get their NCBI name in the results, whether the input used IDs or names",
      identical(rownames(run(toy_as_ids)$species_table_oral), c("Streptococcus mitis", "Rothia mucilaginosa")) &&
        identical(rownames(res$species_table_oral), c("Streptococcus mitis", "Rothia mucilaginosa")))

# MetaPhlAn writes "Veillonella_sp_T11011_6"; NCBI writes "Veillonella sp. T11011-6".
check("punctuation does not matter (Veillonella_sp_T11011_6 is oral in OES)",
      ids_for(c("Veillonella_sp_T11011_6", rownames(toy)[2:4]), "OES")$is_oral[1])
# Actinomyces odontolyticus is the old name of Schaalia odontolytica (1660), which is in HOMD.
old_name <- ids_for(c("Actinomyces_odontolyticus", rownames(toy)[2:4]))
check("an old species name is matched (Actinomyces odontolyticus -> 1660, oral)",
      old_name$NCBI_ID[1] == "1660" && old_name$is_oral[1])
unknown <- ids_for(c(rownames(toy)[1:3], "GGB1234_SGB5678"))
check("a name in no list gets NCBI_ID NA and counts as not oral",
      is.na(unknown$NCBI_ID[4]) && !unknown$is_oral[4])

# Two spellings of one species have the same NCBI ID, so their rows are added together.
# S1 then has 10 + 10 = 20 S. mitis out of 110.
dup     <- rbind(toy, "Streptococcus mitis" = c(10, 0, 0))
res_dup <- run(dup)
check("rows with the same NCBI ID are added together and the species is counted once",
      identical(rownames(res_dup$species_table_oral), c("Streptococcus mitis", "Rothia mucilaginosa")) &&
        same(unname(res_dup$species_table_oral["Streptococcus mitis", "S1"]), 20 / 110) &&
        same(res_dup$Summary_table_samples$Oral_richness, c(2, 2, 1)) &&
        same(res_dup$Summary_table_samples$Total_richness, c(3, 4, 2)))
check("matching still lists both input rows, with the same NCBI ID",
      nrow(res_dup$matching) == 5 && identical(res_dup$matching$NCBI_ID[c(1, 5)], c("28037", "28037")))


###################### 6. Samples with no oral species ######################################
cat("\n== 6. Samples with no oral species ==\n")
# S4 has only the two non-oral species, so it has no oral signal.
toy_no_oral <- cbind(toy, S4 = c(0, 0, 50, 50))
res_rm   <- run(toy_no_oral, remove_no_oral = TRUE)
res_keep <- run(toy_no_oral)                         # default: remove_no_oral = FALSE

check("remove_no_oral = TRUE removes S4 from Summary_table_samples and lists it in no_oral_samples",
      identical(res_rm$Summary_table_samples$Sample, c("S1", "S2", "S3")) &&
        identical(res_rm$no_oral_samples$Sample, "S4") &&
        identical(names(res_rm$no_oral_samples), names(res_rm$Summary_table_samples)))
check("remove_no_oral = TRUE prints a message saying how many samples were removed",
      any(grepl("1 sample\\(s\\) with no oral",
                withCallingHandlers(
                  { msgs <- character(0); OraCol::OraCol(toy_no_oral, remove_no_oral = TRUE); msgs },
                  message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }))))
check("S4 stays in the species tables, so prevalence still counts it",
      "S4" %in% colnames(res_rm$species_table_oral) &&
        same(res_rm$Summary_table_species$Prevalence, c(3 / 4, 2 / 4)))
check("by default (remove_no_oral = FALSE) S4 stays in Summary_table_samples and is still listed",
      identical(res_keep$Summary_table_samples$Sample, c("S1", "S2", "S3", "S4")) &&
        identical(res_keep$no_oral_samples$Sample, "S4"))
check("no_oral_samples is empty when every sample has oral species",
      nrow(res$no_oral_samples) == 0)
check("remove_no_oral that is not TRUE or FALSE -> error",
      grepl("remove_no_oral", error_of(run(toy, remove_no_oral = "yes"))))


###################### 7. Output structure ###################################################
cat("\n== 7. Output structure ==\n")
check("the result has the 7 expected parts",
      identical(names(res), c("species_table_oral", "species_table_oral_CLR",
                              "Summary_table_species", "Summary_table_samples", "matching",
                              "no_oral_samples", "clr_method")))
check("Summary_table_samples has the expected columns, one row per sample",
      identical(names(smp), c("Sample", "Oral_RA_sum", "Oral_CLR_sum", "Oral_CLR_mean", "Oral_richness",
                              "Oral_shannon", "Total_richness", "Total_shannon")) &&
        identical(smp$Sample, colnames(toy)))
check("Summary_table_species has the expected columns",
      identical(names(spp), c("Species", "NCBI_ID", "Mean_RA", "Median_RA", "SD_RA", "Sum_RA",
                              "Prevalence", "N_samples_detected", "Mean_CLR", "Median_CLR")))
check("matching has one row per input species, in input order, with its oral name",
      identical(names(res$matching), c("input_name", "NCBI_ID", "is_oral", "oral_name")) &&
        identical(res$matching$input_name, rownames(toy)) &&
        identical(res$matching$is_oral, c(TRUE, TRUE, FALSE, FALSE)) &&
        identical(res$matching$oral_name, c("Streptococcus mitis", "Rothia mucilaginosa", NA, NA)))


###################### 8. Example data (inst/extdata/sampling_data.csv) #####################
cat("\n== 8. Example data ==\n")
example <- read.csv(system.file("extdata", "sampling_data.csv", package = "OraCol"),
                    row.names = 1, check.names = FALSE)
res_ex <- run(example)
prev   <- res_ex$Summary_table_species$Prevalence
ra_sum <- res_ex$Summary_table_samples$Oral_RA_sum
# NCBI no longer recognises the name Ruminococcus bicirculans (not oral), so it has no ID.
check("every species gets an NCBI ID, except Ruminococcus bicirculans",
      all(res_ex$matching$input_name[is.na(res_ex$matching$NCBI_ID)] %in% "Ruminococcus_bicirculans"))
check("oral share is between 0 and 1, and prevalence is sorted from high to low",
      all(ra_sum >= 0 & ra_sum <= 1) && all(diff(prev) <= 0))
check("each oral species appears once, even where two input rows share its NCBI ID",
      !anyDuplicated(rownames(res_ex$species_table_oral)) &&
        nrow(res_ex$species_table_oral) == length(unique(res_ex$matching$NCBI_ID[res_ex$matching$is_oral])))
for (definition in definitions)
  check(paste0("runs with oral_definition = \"", definition, "\" and finds oral species"),
        any(run(example, oral_definition = definition)$matching$is_oral))
for (method in c("full", "trimmed"))
  check(paste0("clr_method = \"", method, "\" gives finite CLR values for the example data"),
        all(is.finite(run(example, clr_method = method)$species_table_oral_CLR)))


###################### Summary ###############################################################
if (failed > 0) stop(failed, " check(s) failed - see the FAIL lines above.")
cat("\nAll checks passed.\n")
