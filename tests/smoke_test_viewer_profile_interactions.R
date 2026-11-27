#!/usr/bin/env Rscript

repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
core_path <- file.path(repo_root, "data_viewer", "shared", "viewer-core.js")
core <- paste(readLines(core_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
minimal_index <- paste(readLines(file.path(repo_root, "data_viewer", "minimal_viewer", "index.html"), warn = FALSE), collapse = "\n")
minimal_bootstrap <- paste(readLines(file.path(repo_root, "data_viewer", "minimal_viewer", "bootstrap.js"), warn = FALSE), collapse = "\n")

stopifnot(
  grepl('data-viewer-build="cv-20261126.2"', minimal_index, fixed = TRUE),
  grepl("bootstrap.js?v=cv-20261126.2", minimal_index, fixed = TRUE),
  grepl("viewer-core.js?v=cv-20261126.2", minimal_bootstrap, fixed = TRUE),
  grepl("data-client.js?v=cv-20261126.2", core, fixed = TRUE),
  grepl("Search protein, gene, or description", core, fixed = TRUE),
  grepl("<th>Description</th>", core, fixed = TRUE),
  grepl("proteinMatchesQuery(row, query)", core, fixed = TRUE),
  grepl("data-peptide-visibility", core, fixed = TRUE),
  grepl("Highlight phosphopeptides", core, fixed = TRUE),
  grepl("Peptide group line style", core, fixed = TRUE),
  grepl("data-profile-zoom-surface", core, fixed = TRUE),
  grepl("Drag to select", core, fixed = TRUE),
  grepl('addEventListener("wheel"', core, fixed = TRUE),
  grepl("ArrowLeft", core, fixed = TRUE),
  grepl('data-svg-export="native"', core, fixed = TRUE),
  grepl("exportPeptideMapSvg", core, fixed = TRUE),
  grepl('data-svg-export-kind="peptide-map"', core, fixed = TRUE),
  !grepl("<foreignObject", core, fixed = TRUE),
  grepl("inlineSvgComputedStyles", core, fixed = TRUE),
  grepl("complexome-profiles.svg", core, fixed = TRUE),
  grepl("complexome-network.svg", core, fixed = TRUE),
  grepl("complexome-peptide-map.svg", core, fixed = TRUE),
  grepl("prepareNetworkSvgForExternalApps", core, fixed = TRUE),
  grepl('edge.hasAttribute("data-cleavage-line") ? "#000000" : "#b6bcc1"', core, fixed = TRUE),
  grepl('data-map-zoom-action="fit"', core, fixed = TRUE),
  grepl("data-map-fit-zoom", core, fixed = TRUE),
  grepl('data-svg-export-kind="network"', core, fixed = TRUE)
)

javascript <- gsub("(?m)^import .*?\n", "", core, perl = TRUE)
javascript <- gsub("export ", "", javascript, fixed = TRUE)
context <- V8::v8()
context$eval(javascript)
invisible(context$eval("queueMicrotask = function(callback) {}"))

# Condition lanes share a badge; distinct modified peptides and proteins do not.
invisible(context$eval('
  const trace = {protein_id: "P1", peptide_id: "Acetyl_PEPTIDE", values: [4, null]};
  const candidates = peptideShortlistCandidates([
    trace,
    {...trace, peptide_id: "n_PEPTIDE"},
    {...trace, protein_id: "P2"}
  ]);
  const mapKey = mappedPeptideProfileKey({
    protein_id: "P1", entity_key: "peptide::Acetyl_PEPTIDE", condition: "WT"
  });
'))
stopifnot(
  identical(context$eval("candidates.size"), "3"),
  identical(context$eval("candidates.get(mapKey).rows[0] === trace"), "true"),
  identical(context$eval("candidates.has(mappedPeptideProfileKey({protein_id: 'P1'}))"), "false")
)


stopifnot(
  identical(
    context$eval('proteinMatchesQuery({protein_id:"O14672",gene_name:"ADAM10",protein_name:"Disintegrin and metalloproteinase domain-containing protein 10"},"metalloproteinase")'),
    "true"
  ),
  identical(
    context$eval('proteinMatchesQuery({protein_id:"O14672",gene_name:"ADAM10",protein_name:"Disintegrin and metalloproteinase domain-containing protein 10"},"kinase")'),
    "false"
  ),
  identical(
    context$eval('peptideProfileLabel({peptide_sequence:"PEPTIDE",modified_sequence:"PEP(UniMod:21)TIDE",is_semi_specific:true,semi_specific_side:"N"})'),
    "PEPTIDE | Phospho | N-semi-specific"
  ),
  identical(
    context$eval('peptideProfileKey({protein_id:"P1",entity_key:"peptide::pep1",proteoform_id:"pf1"})'),
    "P1::peptide::pep1::pf1"
  ),
  identical(
    context$eval('peptideProfileLabel({peptide_sequence:"PEPTIDE",modified_sequence:"_PEPTIDE_"})'),
    "PEPTIDE | None | unknown"
  ),
  identical(
    context$eval('peptideProfileLabel({entity_id:"PEP(UniMod:21)TIDE",entity_type:"peptide"})'),
    "PEPTIDE | Phospho | unknown"
  ),
  identical(
    context$eval('traceColor({entity_type:"peptide",modified_sequence:"PEP(UniMod:21)TIDE"},0,{peptideStatusColors:{phosphoEnabled:true,phosphoColor:"#123456"}})'),
    "#123456"
  ),
  identical(
    context$eval('traceColor({entity_type:"peptide",modified_sequence:"PEP(UniMod:21)TIDE"},0,{peptideStatusColors:{phosphoEnabled:false}})'),
    "var(--cv-series-1)"
  )
)

peptide_controls_html <- context$eval('peptideTraceControls(
  [
    {protein_id:"P1",entity_key:"peptide::pep1",entity_type:"peptide",peptide_sequence:"PEPTIDE",modified_sequence:"PEP(UniMod:21)TIDE",proteoform_id:"pf1",profile_style_index:0},
    {protein_id:"P1",entity_key:"peptide::pep2",entity_type:"peptide",peptide_sequence:"OTHER",modified_sequence:"OTHER",proteoform_id:"pf2",profile_style_index:1,is_semi_specific:true,semi_specific_side:"C"}
  ],
  {excludedPeptideKeys:new Set(["P1::peptide::pep2::pf2"]),peptideStatusColors:{phosphoEnabled:true,semiSpecificEnabled:true}}
)')
stopifnot(
  grepl("PEPTIDE | Phospho | unknown", peptide_controls_html, fixed = TRUE),
  grepl("OTHER | None | C-semi-specific", peptide_controls_html, fixed = TRUE),
  grepl("1 of 2 visible", peptide_controls_html, fixed = TRUE),
  grepl('stroke-dasharray="8 3"', peptide_controls_html, fixed = TRUE)
)

profile_zoom_html <- context$eval('profileChart(
  [{entity_key:"protein::P1",entity_id:"P1",entity_type:"protein",values:[1,4,2],fractions:[
    {fraction_order:1,profile_column:"S1|1",calibrated_mw:300},
    {fraction_order:2,profile_column:"S1|2",calibrated_mw:150},
    {fraction_order:3,profile_column:"S1|3",calibrated_mw:75}
  ]}],
  0,null,function(){},{},{zoomRange:[0.2,0.8],onZoomChange:function(){}}
)')
stopifnot(
  grepl("1.7x zoom, 20-80% of the profile", profile_zoom_html, fixed = TRUE),
  grepl("data-profile-zoom-surface", profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="in"', profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="out"', profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="left"', profile_zoom_html, fixed = TRUE),
  grepl('data-profile-zoom-action="right"', profile_zoom_html, fixed = TRUE),
  grepl(">Reset view</button>", profile_zoom_html, fixed = TRUE),
  grepl('data-svg-export="native"', profile_zoom_html, fixed = TRUE),
  grepl('data-svg-export-id=', profile_zoom_html, fixed = TRUE)
)

map_fit_html <- context$eval('peptideMap([{protein_length:10000,start:1,end:10,proteoform_id:"pf1"}], [], 0.001)')
stopifnot(
  grepl('data-map-fit-zoom=', map_fit_html, fixed = TRUE),
  grepl('style="width:900px', map_fit_html, fixed = TRUE)
)

zoom_ranges <- jsonlite::fromJSON(context$eval('JSON.stringify({
  zoomIn: zoomProfileRange([0.2, 0.8], 0.5, 0.5),
  zoomOut: zoomProfileRange([0.2, 0.8], 2, 0.5),
  panRight: panProfileRange([0.2, 0.6], 0.25),
  panAtBoundary: panProfileRange([0.0, 0.4], -0.25),
  minimumWidth: normalizeProfileZoomRange([0.5, 0.501]),
  wheelIn: profileWheelZoomScale(-100),
  wheelOut: profileWheelZoomScale(100)
})'))
stopifnot(
  isTRUE(all.equal(as.numeric(zoom_ranges$zoomIn), c(0.35, 0.65))),
  isTRUE(all.equal(as.numeric(zoom_ranges$zoomOut), c(0, 1))),
  isTRUE(all.equal(as.numeric(zoom_ranges$panRight), c(0.3, 0.7))),
  isTRUE(all.equal(as.numeric(zoom_ranges$panAtBoundary), c(0, 0.4))),
  isTRUE(all.equal(diff(as.numeric(zoom_ranges$minimumWidth)), 0.02)),
  zoom_ranges$wheelIn < 1,
  zoom_ranges$wheelOut > 1
)

cat("Viewer peptide controls and profile zoom smoke test passed.\n")
