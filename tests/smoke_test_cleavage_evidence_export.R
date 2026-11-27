suppressPackageStartupMessages(library(data.table))

source("main/support_scripts/science/evidence_qualification/cleavage_feature_evidence.R")
source("main/support_scripts/pipeline/stages/cleavage_evidence_tables.R")
source("data_viewer/R/cleavage_evidence.R")

# An observed conventional edge, a genuinely absent counterpart, and insufficient
# conventional evidence are three different states at the same site and partner apex.
base <- data.table(condition = "WT", source_node_id = "P-original", target_node_id = "K-original",
  interaction_score = 0.42, pair_id = "P-K")

base[, `:=`(first = pmin(source_node_id, target_node_id), second = pmax(source_node_id, target_node_id))]

group <- data.table(condition = "WT", pair_id = "P-K", groups = "assembly-1")

archive <- list(complete = "WT", scores = base, groups = group, apex_tolerance = 2L)

native <- data.table(condition = "WT", protein_id = c("P", "K", "L"),
  node_id = c("P-original", "K-original", "L-original"), apex = c(15L, 15L, 15L),
  gene_name = c("gP", "gK", "gL"))

edges <- data.table(condition = "WT", node_id_a = "S", protein_id_a = "P", apex_a = 15L,
  node_id_b = c("K-original", "L-original"), protein_id_b = c("K", "L"), apex_b = 15L,
  endpoint_class = "site_conventional", left_a = 13L, right_a = 17L, left_b = 13L, right_b = 17L,
  status = "evaluable", score = 0.92, median_local_r = 0.91, n_evaluable_lanes = 4L,
  n_near_apex_lanes = 3L, median_joint_fractions = 5L, site_matched_score_a = 0.92,
  site_matched_score_b = NA_real_, parent_score_a = 0.31, parent_score_b = NA_real_,
  parent_delta_a = 0.61, parent_delta_b = NA_real_, n_parent_lanes_a = 4L, n_parent_lanes_b = 0L,
  background_n = 23L, background_status = "matched", background_tail_fraction = 1/24,
  background_n_b = NA_integer_, background_status_b = "not_a_site", background_tail_fraction_b = NA_real_)

lanes <- edges[, .(replicate = 1:4), by = .(condition, node_id_a, node_id_b, endpoint_class)]

lanes[, `:=`(n_joint = 5L, local_r = .94, score = .92, apex_distance = 0, nearby_apices = TRUE,
  n_parent_joint_a = 5L, parent_score_a = .31, site_matched_score_a = .92,
  parent_delta_a = c(-.20,.61,.65,.66)[replicate], n_parent_joint_b = NA_integer_, parent_score_b = NA_real_,
  site_matched_score_b = NA_real_, parent_delta_b = NA_real_)]

peaks <- data.table(condition = "WT", node_id = "S", feature_key = '["P","p"]',
  protein_id = "P", peptide_id = "p", peak_id = "S", gene_name = "gP")

scores <- function(archive) cleavage_network_tables(copy(edges), copy(lanes), native, archive, NULL, peaks)$network

x <- scores(archive)

stopifnot(
  all(x$prioritized),
  x[partner_node_id == "K-original", baseline_scored], x[partner_node_id == "K-original", baseline_grouped],
  !x[partner_node_id == "K-original", exclusive], x[partner_node_id == "L-original", exclusive],
  x[partner_node_id == "L-original", baseline_status] == "no_counterpart"
)

archive$complete <- character()
x <- scores(archive)

stopifnot(all(!x$exclusive), x[partner_node_id == "L-original", baseline_status] == "incomplete",
  is.na(x[partner_node_id == "L-original", baseline_scored]))

# Moving the native parent from F15 to F18 makes the same edge a counterpart
# under a three-slice tolerance, while it is absent under a two-slice tolerance.
shifted <- copy(native)
shifted[node_id == "P-original", apex := 18L]
archive$complete <- "WT"
short <- cleavage_baseline_comparison(copy(edges), shifted, archive)
archive$apex_tolerance <- 3L
wide <- cleavage_baseline_comparison(copy(edges), shifted, archive)
stopifnot(!short[1L, baseline_scored], wide[1L, baseline_scored], wide[1L, baseline_apex_tolerance] == 3L)

tests <- data.table(method = "manhattan", entity_level = "peptide", entity_id = "p", protein_id = "P",
  contrast = c("KO.vs.WT", "KO.vs.WT", "other.vs.WT"), test_status = c("ok_imputed_profile","excluded","ok"),
  included_in_test = c(TRUE,FALSE,TRUE), adjusted_p_value = c(.02, .001, .0001),
  n_imputed_fraction_values = c(2L,0L,0L), manhattan_mean_between = c(.7,.4,.2))

tested <- cleavage_native_da(tests, peaks, c("WT","KO"))

stopifnot(sum(tested$native_priority_eligible) == 1L,
  tested[native_priority_eligible == TRUE, manhattan_mean_between] == .7,
  tested[native_priority_eligible == TRUE, native_imputation_status] == "includes imputed fractions")

# Two boundaries can share the same traced molecule. The N- and C-oriented
# pairs must point to their respective index row while the source profile fans out.
inventory <- data.table(protein_id = "P", peptide_id = c("x","x","n","c"),
  specificity = c("specific","specific","semi_Nterm","semi_Cterm"), orientation = c("N","C","N","C"),
  feature_key = c("x-N","x-C","n","c"))

pairs <- data.table(protein_id = "P", orientation = c("N","C"), intermediate_id = c("n","c"),
  mature_id = "x", pair_id = c("N-pair","C-pair"))

partners <- cleavage_adjacent_rows(pairs, inventory)

stopifnot(partners[orientation == "C" & pair_role == "mature", feature_key] == "x-C",
  partners[orientation == "N" & pair_role == "mature", feature_key] == "x-N",
  nrow(cleavage_feature_keys(data.table(protein_id = "P", peptide_id = "x"), inventory)) == 2L)

stopifnot(is.null(data_viewer_cleavage_files(list(cleavage_migration=list(enabled=FALSE)),
  list(cleavage_features=list(enabled=TRUE)), tempdir(), 2L, 1024L)))

# A single replicated condition can show measured peptides with no native
# graph, no paired effect and no DA. Only an actual configured motif admits
# a reproducible fully tryptic Arg singleton to the separate comparison group.
inventory <- data.table(protein_id = "P", peptide_id = c("s","rMatch","rWrong"),
  sequence = c("AAGK","ASGK","ESGK"), gene_name = "G", specificity = c("semi_Nterm","specific","specific"),
  globally_unique = TRUE, source_shared = FALSE, positions_in_accession = 1L, start = c(27L,40L,130L),
  end = c(30L,43L,133L), include_arg_singleton = c(FALSE,TRUE,TRUE), bond_p2 = "L", bond_p1 = "R",
  bond_p1_prime = c("A","A","E"), bond_p2_prime = "S", n_bond_p2 = "L", n_bond_p1 = "R",
  n_bond_p1_prime = c("A","A","E"), n_bond_p2_prime = "S")

axis <- CJ(sample = c("WT1","WT2"), native_fraction = 1:4)
axis[, `:=`(condition = "WT", replicate = as.integer(sub("WT","",sample)),
  fraction_number = native_fraction, calibrated_mw = 400 / native_fraction)]

observations <- merge(as.data.frame(inventory[,.(peptide_id,protein_id)]), as.data.frame(axis), by = NULL)
observations <- as.data.table(observations)
observations[, intensity := c(1,2,3,2)[native_fraction]]

support <- observations[,.(n_positive=.N, support_eligible_lane=TRUE),by=.(protein_id,peptide_id,condition,sample,replicate)]

no_pairs <- pairs[0]
no_pairs[, pair_supported := logical()]

empty_peak <- peaks[0,.(condition,node_id,protein_id,peptide_id,peak_id)]

one_condition <- function(patterns) {
  assemble_cleavage_evidence(copy(inventory), copy(no_pairs), copy(axis), copy(observations), copy(support),
    copy(empty_peak), empty_peak[0], empty_peak[0], data.table(protein_id=character(),peptide_id=character(),
      peptide_log2_ratio=numeric()), NULL, NULL, native[0], edges[0], lanes[0],
    list(complete=character(), scores=NULL,groups=NULL,apex_tolerance=2L), patterns, "WT", list())
}

empty_pattern <- one_condition(list())
motif <- one_condition(list(list(name="Arg-Ala",orientation="N",position_min=1L,position_max=120L,
  p1="R",p1_prime="A")))

stopifnot(
  identical(empty_pattern$index$peptide_id,"s"),
  setequal(motif$index$peptide_id,c("s","rMatch")),
  motif$index[peptide_id=="rMatch", digest_compatible],
  !any(motif$index$one_condition), !any(motif$index$measured_change),
  nrow(motif$network)==0L, all(motif$conditions$reproducibly_measured)
)

# The downloaded standard-quoted TSV, sharding key and lazy JSON payload agree,
# including escaped quotes, tabs and explicit partner/family identities.
source("main/support_scripts/pipeline_utils.R")
source("data_viewer/R/exporter.R")

place <- tempfile("cleavage-browser-")
dir.create(place)
directory <- file.path(place, "input")
dir.create(directory)
output <- file.path(place, "viewer")
dir.create(output)

molecule <- cleavage_keys("P", 'a"quoted"peptide')
family <- cleavage_keys("P", "other")
label <- 'A "quoted" annotation\twith a tab'

for (name in c("index","axis","prioritized_network","pairs","peaks","profiles","conditions",
               "membership","differential","network","network_lanes")) {
  table <- data.table(feature_key = molecule, family_id = family, partner_feature_key = family, label = label)
  if (name == "index") table[, `:=`(molecular_key=molecule,protein_id="P",peptide_id='a"quoted"peptide',
    orientation="N",priority_rank=1L)]
  if (name %in% c("network","prioritized_network")) table[, `:=`(condition="WT",node_id="S",partner_node_id="W",
    prioritized=TRUE,exclusive=FALSE,baseline_status="scored")]
  fwrite(table, file.path(directory,paste0(name,".tsv")), sep="\t", na="")
}

package <- data_viewer_cleavage_files(
  list(project_root = place, cleavage_migration = list(enabled = TRUE)),
  list(cleavage_features = list(enabled = TRUE, input_dir = directory)),
  output, 2L, 1000000L
)

download <- read.delim(file.path(output,package$downloads$profiles),stringsAsFactors=FALSE)
fast <- data_viewer_read_cleavage_tsv(file.path(output,package$downloads$profiles))

descriptor <- package$files$cleavage_profile_shards

bucket <- data_viewer_hash_bucket(molecule, 2L)

json_path <- sub("{bucket}", as.character(bucket), descriptor$path_template, fixed=TRUE)

payload <- jsonlite::read_json(file.path(output,json_path),simplifyVector=FALSE)

browser <- stats::setNames(unlist(payload$data,use.names=FALSE),unlist(payload$columns,use.names=FALSE))

stopifnot(
  identical(download$feature_key,molecule), identical(fast$feature_key,molecule),
  identical(download$label,label), identical(fast$label,label),
  identical(unname(browser["feature_key"]),molecule), identical(unname(browser["family_id"]),family),
  identical(unname(browser["partner_feature_key"]),family), identical(unname(browser["label"]),label),
  identical(as.character(jsonlite::fromJSON(browser[["feature_key"]])),c("P",'a"quoted"peptide'))
)

cat("PASS: cleavage boundary identity, matched original score, positive and unknown exclusivity.\n")
