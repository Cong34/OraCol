##############################################################################################
# data-raw/make_NCBI_lookup.R
#
# Builds OraCol's offline name list (data/NCBI_lookup.rda) from scratch: every taxon name
# OraCol should recognise, with its NCBI taxonomy ID. The names come from
#   a) TaxSEA's name list,
#   b) every species in curatedMetagenomicData (all studies and body sites, oral or not),
#   c) the species in the oral databases chosen in `oral_dbs` below (data/Oral_db.rda).
# The IDs for a) and b) come from NCBI; c) already has them.
#
# How to run: open the OraCol project (so the working directory is the OraCol folder), then
#   source("data-raw/make_NCBI_lookup.R")
# and reinstall OraCol (Ctrl+Shift+B). It takes 15-30 minutes (longer the first time, while
# curatedMetagenomicData downloads its 122 tables).
#
# Needs the internet and the packages curl, jsonlite, TaxSEA and curatedMetagenomicData
# (OraCol itself needs none of them). If NCBI cannot be reached, nothing is saved.
# The data-raw folder is not part of the installed package (see .Rbuildignore).
##############################################################################################

lookup_file <- "data/NCBI_lookup.rda"            # the list this script writes
oral_dbs    <- c("CORE", "Zhu", "HROM", "OGC", "OES", "HOMD", "eHOMD", "mBodymap")   # oral databases whose species are added in step 5
load("data/Oral_db.rda")                         # gives Oral_db; stops at once if the folder is wrong
stopifnot(all(oral_dbs %in% names(Oral_db)))


###################### 1. Collect the names ##################################################
# a) Every name in TaxSEA's list. Only the names are used (TaxSEA's IDs are GPL-3 licensed);
#    every ID comes from NCBI in step 4.
data("NCBI_ids", package = "TaxSEA")
taxsea_names <- unique(sub("\\.[0-9]+$", "", names(NCBI_ids)))   # drop the ".1", ".2" copies

# b) Every species found in any curatedMetagenomicData table (every study, body site and
#    version), under its MetaPhlAn name (the row name) and its current NCBI name (rowData).
suppressPackageStartupMessages(library(curatedMetagenomicData))
studies <- unique(sampleMetadata$study_name)
message("Reading ", length(studies), " curatedMetagenomicData studies. This takes several minutes.")
cmd_names <- character(0)
for (study in studies) {
  for (tse in suppressMessages(curatedMetagenomicData(paste0(study, ".relative_abundance"),
                                                      dryrun = FALSE))) {
    found     <- rowSums(SummarizedExperiment::assay(tse)) > 0
    cmd_names <- unique(c(cmd_names, rownames(tse)[found],
                          SummarizedExperiment::rowData(tse)$species[found]))
  }
}

taxa <- rbind(data.frame(name = taxsea_names, source = "TaxSEA name list"),
              data.frame(name = cmd_names,    source = "curatedMetagenomicData"))


###################### 2. Clean the names ####################################################
# Names are cleaned and matched exactly as in OraCol().
clean_name <- function(x) {
  x <- sub(".*\\|", "", x)        # "k__Bacteria|...|s__Genus_species" -> "s__Genus_species"
  x <- sub("^[a-z]__", "", x)     # "s__Genus_species" -> "Genus_species"
  trimws(gsub("[_ ]+", " ", x))   # "Genus_species" -> "Genus species"
}
# name_key() ignores capitals and punctuation, so "Genus_species" and "genus species" match.
name_key <- function(x) tolower(trimws(gsub("[^A-Za-z0-9]+", " ", x)))

taxa$name <- clean_name(taxa$name)
# Drop broken, empty and number-only names (OraCol reads numbers as NCBI IDs), then repeats.
taxa <- taxa[!is.na(taxa$name) & nzchar(taxa$name) & !grepl("^[0-9]+$", taxa$name), ]
taxa <- taxa[!duplicated(name_key(taxa$name)), ]
message(nrow(taxa), " names to look up at NCBI.")


###################### 3. Two ways to ask NCBI ##############################################
# ask_ncbi(): NCBI Datasets, 200 names or IDs per request. It also knows old names, e.g.
# "Actinomyces odontolyticus" -> 1660 (Schaalia odontolytica).
# Returns ncbi_id, ncbi_name and rank for each query (NA if NCBI does not know it).
ask_ncbi <- function(queries) {
  or_na <- function(x) if (is.null(x)) NA_character_ else as.character(x)
  blank <- rep(NA_character_, length(queries))
  out   <- data.frame(ncbi_id = blank, ncbi_name = blank, rank = blank)
  for (batch in split(seq_along(queries), ceiling(seq_along(queries) / 200))) {
    body <- jsonlite::toJSON(list(taxons = queries[batch],
                                  returned_content = jsonlite::unbox("METADATA")))
    for (attempt in 1:5) {
      handle <- curl::new_handle(postfields = body)
      curl::handle_setheaders(handle, "Content-Type" = "application/json",
                              "Accept" = "application/json")
      reply <- tryCatch(curl::curl_fetch_memory("https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy",
                                                handle = handle),
                        error = function(e) NULL)
      if (!is.null(reply) && reply$status_code == 200) break
      if (attempt == 5) stop("NCBI did not answer, so nothing was saved. Try again later.")
      message("NCBI did not answer. Trying again in ", 15 * attempt, " seconds.")
      Sys.sleep(15 * attempt)
    }
    nodes  <- jsonlite::fromJSON(rawToChar(reply$content), simplifyVector = FALSE)$taxonomy_nodes
    answer <- do.call(rbind, lapply(nodes, function(node) {
      tax <- node$taxonomy
      data.frame(query = unlist(node$query), ncbi_id = or_na(tax$tax_id),
                 ncbi_name = or_na(tax$organism_name), rank = tolower(or_na(tax$rank)))
    }))
    out[batch, ] <- answer[match(queries[batch], answer$query), c("ncbi_id", "ncbi_name", "rank")]
    Sys.sleep(0.5)   # NCBI allows 5 requests per second
  }
  out
}

# search_ncbi(): NCBI's older search, one name per request. Slower, but more forgiving about
# wording, e.g. "Veillonella sp T11011 6" -> "Veillonella sp. T11011-6".
# Returns the ID only when exactly one taxon matches, otherwise NA.
search_ncbi <- function(name) {
  url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=taxonomy&term=",
                utils::URLencode(name, reserved = TRUE))
  for (attempt in 1:5) {
    xml <- tryCatch(readLines(url, warn = FALSE), error = function(e) NULL, warning = function(w) NULL)
    if (!is.null(xml)) break
    if (attempt == 5) stop("NCBI did not answer, so nothing was saved. Try again later.")
    message("NCBI did not answer. Trying again in ", 5 * attempt, " seconds.")
    Sys.sleep(5 * attempt)
  }
  Sys.sleep(0.35)   # NCBI allows 3 of these searches per second
  ids <- sub(".*<Id>([0-9]+)</Id>.*", "\\1", grep("<Id>", xml, value = TRUE))
  if (length(ids) == 1) ids else NA_character_
}


###################### 4. Look up the names at NCBI (three tries) ###########################
# Try 1: every name.
taxa[c("ncbi_id", "ncbi_name", "rank")] <- ask_ncbi(taxa$name)

# Try 2: MetaPhlAn writes "sp" without the full stop, e.g. "Leptotrichia sp oral taxon 215".
retry <- which(is.na(taxa$ncbi_id) & grepl(" sp ", taxa$name))
taxa[retry, c("ncbi_id", "ncbi_name", "rank")] <- ask_ncbi(sub(" sp ", " sp. ", taxa$name[retry]))

# Try 3: the names still missing, one at a time with the older search. It only returns IDs,
# so ask_ncbi() then adds their NCBI name and rank.
retry <- which(is.na(taxa$ncbi_id))
if (length(retry)) message("Searching ", length(retry), " name(s) one at a time (about ",
                           ceiling(length(retry) * 0.8 / 60), " min).")
taxa$ncbi_id[retry] <- vapply(taxa$name[retry], search_ncbi, character(1))
found <- retry[!is.na(taxa$ncbi_id[retry])]
taxa[found, c("ncbi_name", "rank")] <- ask_ncbi(taxa$ncbi_id[found])[c("ncbi_name", "rank")]


###################### 5. Add the species of the chosen oral databases ######################
# They already have an NCBI ID in Oral_db, so NCBI is not asked. Both the NCBI name (Taxa) and
# the database's own names (Original_name, several separated by ";") are added. Species only.
oral <- do.call(rbind, lapply(oral_dbs, function(db) {
  d <- Oral_db[[db]]
  d <- d[grepl(";s__[^;]+$", d$NCBI_classification), ]   # classification ends at species
  own <- strsplit(d$Original_name, ";")                    # "name A;name B" -> "name A", "name B"
  data.frame(name      = clean_name(c(d$Taxa, unlist(own))),
             ncbi_id   = as.character(c(d$NCBI_ID, rep(d$NCBI_ID, lengths(own)))),
             ncbi_name = c(d$Taxa, rep(d$Taxa, lengths(own))),
             rank      = c(d$Rank, rep(d$Rank, lengths(own))),
             source    = paste("Oral_db", db))
}))
oral <- oral[!is.na(oral$name) & nzchar(oral$name), ]
# Drop names that stand for several species at once (CORE's "Streptococcus mitis pneumoniae
# infantis oralis" has 4 IDs), then repeats.
ids_per_name <- tapply(oral$ncbi_id, name_key(oral$name), function(v) length(unique(v)))
oral <- oral[ids_per_name[name_key(oral$name)] == 1 & !duplicated(name_key(oral$name)), ]

# NCBI's ID is kept where NCBI knows the name, so a name has the same ID in every database.
# The oral databases' IDs fill in the names NCBI did not know, and new names are added.
known <- match(name_key(taxa$name), name_key(oral$name))
fill  <- is.na(taxa$ncbi_id) & !is.na(known)
taxa[fill, c("ncbi_id", "ncbi_name", "rank")] <- oral[known[fill], c("ncbi_id", "ncbi_name", "rank")]
taxa$source[fill] <- paste0(taxa$source[fill], " (ID from ", oral$source[known[fill]], ")")
taxa <- rbind(taxa, oral[!name_key(oral$name) %in% name_key(taxa$name), names(taxa)])


###################### 6. Save ###############################################################
# Names that NCBI did not recognise are kept with ncbi_id = NA.
NCBI_lookup <- taxa[order(name_key(taxa$name)), c("name", "ncbi_id", "ncbi_name", "rank", "source")]
rownames(NCBI_lookup) <- NULL
save(NCBI_lookup, file = lookup_file, compress = "xz")
# message("Saved ", nrow(NCBI_lookup), " names (", sum(is.na(NCBI_lookup$ncbi_id)), " without an NCBI ID) to ",
#         lookup_file, ". Reinstall OraCol (Ctrl+Shift+B) to use it.")
