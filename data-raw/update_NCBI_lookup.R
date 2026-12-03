##############################################################################################
# data-raw/update_NCBI_lookup.R
#
# Adds new taxon names and their NCBI taxonomy IDs to OraCol's offline name list
# (data/NCBI_lookup.rda). Names that are already in the list are skipped.
#
# How to run: open the OraCol project (so the working directory is the OraCol folder), then
#   source("data-raw/update_NCBI_lookup.R")
# and reinstall OraCol (Ctrl+Shift+B) so it uses the new list.
#
# Needs the internet and the packages curl, jsonlite, TaxSEA and curatedMetagenomicData
# (OraCol itself needs none of them). If NCBI cannot be reached, nothing is saved.
# The data-raw folder is not part of the installed package (see .Rbuildignore).
##############################################################################################

lookup_file <- "data/NCBI_lookup.rda"   # read here, and saved back here in step 5
load(lookup_file)                       # gives NCBI_lookup; stops at once if the folder is wrong


###################### 1. Collect the names ##################################################
# Any names work: species names or MetaPhlAn lineages, with underscores or spaces.

# a) Every name in TaxSEA's list. Only the names are used (TaxSEA's IDs are GPL-3 licensed);
#    every ID comes from NCBI in step 4.
data("NCBI_ids", package = "TaxSEA")
taxsea_names <- unique(sub("\\.[0-9]+$", "", names(NCBI_ids)))   # drop the ".1", ".2" copies

# b) Every species found in any curatedMetagenomicData sample, from all body sites.
suppressPackageStartupMessages(library(curatedMetagenomicData))
studies <- unique(sampleMetadata$study_name)
message("Reading ", length(studies), " curatedMetagenomicData studies. This takes several minutes.")
cmd_names <- character(0)
for (study in studies) {
  tse <- suppressMessages(curatedMetagenomicData(paste0(study, ".relative_abundance"),
                                                 dryrun = FALSE))[[1]]
  abundance <- SummarizedExperiment::assay(tse)
  cmd_names <- unique(c(cmd_names, rownames(abundance)[rowSums(abundance) > 0]))
}

taxa <- rbind(data.frame(name = taxsea_names, source = "TaxSEA name list"),
              data.frame(name = cmd_names,    source = "curatedMetagenomicData samples"))


###################### 2. Keep only the names that are not in the list yet ###################
# Names are cleaned and matched exactly as in OraCol().
clean_name <- function(x) {
  x <- sub(".*\\|", "", x)        # "k__Bacteria|...|s__Genus_species" -> "s__Genus_species"
  x <- sub("^[a-z]__", "", x)     # "s__Genus_species" -> "Genus_species"
  trimws(gsub("[_ ]+", " ", x))   # "Genus_species" -> "Genus species"
}
# name_key() ignores capitals and punctuation, so "Genus_species" and "genus species" match.
name_key <- function(x) tolower(trimws(gsub("[^A-Za-z0-9]+", " ", x)))

taxa$name <- clean_name(taxa$name)
# Drop broken, empty and number-only names (OraCol reads numbers as NCBI IDs), then repeats,
# then names that are already in the list.
taxa <- taxa[!is.na(taxa$name) & nzchar(taxa$name) & !grepl("^[0-9]+$", taxa$name), ]
taxa <- taxa[!duplicated(name_key(taxa$name)), ]
taxa <- taxa[!name_key(taxa$name) %in% name_key(NCBI_lookup$name), ]
message(nrow(taxa), " new name(s) to look up at NCBI.")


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


###################### 4. Look up the new names (three tries) ################################
# Try 1: every new name.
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


###################### 5. Add the new names to the list and save ############################
# Names NCBI did not recognise are kept (ncbi_id = NA), so they are not looked up again.
if (nrow(taxa) == 0) {
  message("Nothing to add, so ", lookup_file, " is unchanged.")
} else {
  NCBI_lookup <- rbind(NCBI_lookup, taxa[names(NCBI_lookup)])
  NCBI_lookup <- NCBI_lookup[order(name_key(NCBI_lookup$name)), ]
  rownames(NCBI_lookup) <- NULL
  save(NCBI_lookup, file = lookup_file, compress = "xz")
  message("Added ", nrow(taxa), " name(s), ", sum(is.na(taxa$ncbi_id)), " of them unknown to NCBI. ",
          "The list now has ", nrow(NCBI_lookup), " names. Reinstall OraCol (Ctrl+Shift+B) to use it.")
}
