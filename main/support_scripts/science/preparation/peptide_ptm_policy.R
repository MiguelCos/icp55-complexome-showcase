# UniMod accessions come from the engine-specific search adapter.
ptm_policy_ids <- function(values) {
  ids <- as.character(unlist(values, use.names = FALSE))
  if (anyNA(ids) || any(!grepl("^[1-9][0-9]*$", ids))) {
    stop("List PTMs as positive numeric UniMod IDs, for example [21, 122].")
  }

  unique(ids)
}

peptide_ptm_policy <- function(cfg) {
  settings <- cfg$ptm_policy

  interest <- settings$biological_unimod_ids
  if (!is.null(interest)) interest <- ptm_policy_ids(interest)

  pool <- ptm_policy_ids(settings$pool_unimod_ids)
  ignored <- as.character(unlist(cfg$ptm_annotation$ignore_unimod_ids, use.names = FALSE))

  if (length(intersect(interest, pool))) stop("A PTM cannot be both protected and pooled.")
  if (length(intersect(c(interest, pool), ignored))) stop("Requested PTMs must be included in PTM annotation.")
  if ((length(interest) || length(pool)) && isFALSE(cfg$ptm_annotation$enabled)) {
    stop("Enable ptm_annotation when using the scientific PTM policy.")
  }
  if (!is.null(interest) && !identical(cfg$representative_peptide_selection$mode, "biology_aware")) {
    stop("PTM-specific protection requires representative_peptide_selection.mode: biology_aware.")
  }

  list(interest = interest, pool = pool)
}

has_interest_ptm <- function(identified_ids, interest) {
  tokens <- strsplit(as.character(identified_ids), "; *")
  vapply(tokens, function(ids) any(ids %in% interest), logical(1))
}

# Use a measured counterpart as the analysis ID. Retain unknown chemistry,
# ambiguous coordinates and forms without a unique counterpart under their own IDs.
peptide_pool_membership <- function(search, ptms, pool, termini) {
  features <- unique(search[, .(
    peptide_feature_id, protein_id, peptide_id, peptide_sequence, modified_sequence,
    assigned_modifications = if ("assigned_modifications" %in% names(search)) assigned_modifications else NA_character_
  )])

  boundaries <- unique(termini[, .(peptide_feature_id, peptide_start_in_protein, peptide_end_in_protein)])
  features <- merge(features, boundaries, by = "peptide_feature_id", all.x = TRUE)
  features[, analysis_peptide_id := peptide_id]
  features[, unambiguous := .N == 1L, by = peptide_feature_id]

  sites <- data.table::copy(ptms)
  sites[, pooled := unimod_id %in% pool]

  # Oxidation pooling applies to Met. Oxidation on another residue stays distinct.
  sites[unimod_id == "35" & (is.na(modified_residue) | modified_residue != "M"), pooled := FALSE]
  sites[, site := paste(unimod_id, modified_residue, peptide_position, sep = "@")]

  chemistry <- sites[, .(
    retained_sites = paste(sort(site[!pooled]), collapse = ";"),
    has_pooled_site = any(pooled),
    fully_parsed = all(!is.na(unimod_id) & is.finite(peptide_position)),
    parsed_sites = .N
  ), by = peptide_feature_id]

  features <- merge(features, chemistry, by = "peptide_feature_id", all.x = TRUE, sort = FALSE)
  features[is.na(parsed_sites), `:=`(
    retained_sites = "", has_pooled_site = FALSE,
    fully_parsed = modified_sequence == peptide_sequence, parsed_sites = 0L
  )]

  # Every encoded modification must be accounted for before merging chemistry.
  encoded_sites <- lengths(regmatches(features$modified_sequence,
    gregexpr("\\[[^]]+\\]|\\([^)]*\\)", features$modified_sequence)
  ))
  assigned_sites <- lengths(strsplit(ifelse(is.na(features$assigned_modifications), "",
    features$assigned_modifications), ",", fixed = TRUE))

  backbone <- gsub("\\[[^]]+\\]|\\([^)]*\\)", "", features$modified_sequence)
  backbone <- sub("^n|c$", "", backbone, perl = TRUE)
  features[, eligible := unambiguous & fully_parsed & backbone == peptide_sequence &
    parsed_sites == pmax(encoded_sites, assigned_sites) &
    is.finite(peptide_start_in_protein) & peptide_start_in_protein >= 1 &
    peptide_end_in_protein == peptide_start_in_protein + nchar(peptide_sequence) - 1L]

  group_columns <- c("protein_id", "peptide_sequence", "peptide_start_in_protein",
    "peptide_end_in_protein", "retained_sites")

  features[eligible == TRUE, analysis_peptide_id := {
    counterpart <- unique(peptide_id[!has_pooled_site])
    if (length(counterpart) == 1L) counterpart else peptide_id
  }, by = group_columns]

  unique(features[, .(protein_id, peptide_feature_id, peptide_id, analysis_peptide_id)])
}
