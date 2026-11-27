import { ComplexomeDataClient } from "./data-client.js?v=cv-20261126.2-icp55.1";

const SERIES = ["var(--cv-series-1)", "var(--cv-series-2)", "var(--cv-series-3)", "var(--cv-series-4)"];
const PROTEIN_COLORS = ["#1971c2", "#e8590c", "#2b8a3e", "#862e9c", "#c2255c", "#0b7285", "#5f3dc4", "#f08c00", "#087f5b", "#495057"];
const PEPTIDE_STATUS_COLORS = { n_semi: "#1971c2", c_semi: "#e8590c", semi: "#862e9c", phospho: "#c2255c" };
const PROFILE_DASHES = ["", "8 3"];
const PROFILE_MIN_ZOOM_WIDTH = 0.02;
const PROFILE_ZOOM_STEP = 0.65;
const MAP_MIN_ZOOM = 0.001;
let profileChartSequence = 0;
let svgExportSequence = 0;
const peptideMeasurementCache = new WeakMap();

function escapeHTML(value) {
  return String(value ?? "").replace(/[&<>'"]/g, char => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", "'": "&#39;", '"': "&quot;" })[char]);
}

function svgExportId(prefix) {
  svgExportSequence += 1;
  return `${prefix}-${svgExportSequence}`;
}

function svgExportButton(targetId, filename, label = "Download SVG") {
  return `<button type="button" class="cv-svg-export" data-svg-export="native" data-svg-export-target="${escapeHTML(targetId)}" data-svg-export-filename="${escapeHTML(filename)}">${escapeHTML(label)}</button>`;
}

function svgHtmlExportButton(targetId, filename, label = "Download SVG") {
  return `<button type="button" class="cv-svg-export" data-svg-export="html" data-svg-export-target="${escapeHTML(targetId)}" data-svg-export-filename="${escapeHTML(filename)}">${escapeHTML(label)}</button>`;
}

const SVG_EXPORT_STYLE_PROPERTIES = [
  "color", "fill", "fill-opacity", "stroke", "stroke-opacity", "stroke-width",
  "stroke-dasharray", "stroke-linecap", "stroke-linejoin", "font-family", "font-size",
  "font-style", "font-weight", "letter-spacing", "opacity", "paint-order",
  "text-anchor", "visibility"
];

function inlineSvgComputedStyles(source, clone) {
  const sourceElements = [source, ...source.querySelectorAll("*")];
  const cloneElements = [clone, ...clone.querySelectorAll("*")];
  sourceElements.forEach((element, index) => {
    const cloneElement = cloneElements[index];
    if (!cloneElement) return;
    const style = window.getComputedStyle(element);
    const declarations = SVG_EXPORT_STYLE_PROPERTIES
      .map(property => {
        const value = style.getPropertyValue(property);
        return value ? `${property}:${value}` : "";
      })
      .filter(Boolean)
      .join(";");
    if (declarations) cloneElement.setAttribute("style", `${cloneElement.getAttribute("style") || ""};${declarations}`);
  });
}

function setSvgExportProperty(element, property, value) {
  element.style.setProperty(property, value);
  element.setAttribute(property, value);
}

function prepareNetworkSvgForExternalApps(clone) {
  const viewBox = clone.viewBox?.baseVal;
  const width = viewBox?.width || Number(clone.getAttribute("width")) || 1040;
  const height = viewBox?.height || Number(clone.getAttribute("height")) || 720;
  clone.setAttribute("width", String(width));
  clone.setAttribute("height", String(height));
  for (const property of ["width", "height", "min-height", "max-height"]) {
    clone.style.removeProperty(property);
  }
  const background = document.createElementNS("http://www.w3.org/2000/svg", "rect");
  background.setAttribute("x", "0");
  background.setAttribute("y", "0");
  background.setAttribute("width", String(width));
  background.setAttribute("height", String(height));
  background.setAttribute("fill", "#ffffff");
  background.setAttribute("stroke", "none");
  clone.insertBefore(background, clone.firstChild);

  clone.querySelectorAll(".cv-network-node circle").forEach(node => {
    setSvgExportProperty(node, "stroke", "#ffffff");
    const widthValue = Number.parseFloat(node.style.getPropertyValue("stroke-width") || node.getAttribute("stroke-width"));
    setSvgExportProperty(node, "stroke-width", String(Number.isFinite(widthValue) ? widthValue : 2));
  });
  clone.querySelectorAll("[data-network-edge-line]").forEach(edge => {
    // Avoid CSS color-mix() in exported SVG: Affinity otherwise imports this as an empty stroke.
    setSvgExportProperty(edge, "stroke", edge.hasAttribute("data-cleavage-line") ? "#000000" : "#b6bcc1");
  });
  clone.querySelectorAll(".cv-network-label, .cv-network-edge-score").forEach(label => {
    setSvgExportProperty(label, "fill", "#202124");
    setSvgExportProperty(label, "stroke", "none");
    setSvgExportProperty(label, "stroke-width", "0");
    setSvgExportProperty(label, "paint-order", "normal");
  });
}

function downloadSvgText(text, filename) {
  const blob = new Blob([text], { type: "image/svg+xml;charset=utf-8" });
  const url = URL.createObjectURL(blob);
  const link = document.createElement("a");
  link.href = url;
  link.download = filename.endsWith(".svg") ? filename : `${filename}.svg`;
  link.style.display = "none";
  document.body.appendChild(link);
  link.click();
  link.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 0);
}

function exportNativeSvg(source, filename) {
  const clone = source.cloneNode(true);
  inlineSvgComputedStyles(source, clone);
  clone.querySelectorAll("[data-profile-zoom-surface], [data-profile-zoom-selection]").forEach(element => element.remove());
  if (source.dataset.svgExportKind === "network") prepareNetworkSvgForExternalApps(clone);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  clone.setAttribute("version", "1.1");
  downloadSvgText(`<?xml version="1.0" encoding="UTF-8"?>\n${new XMLSerializer().serializeToString(clone)}`, filename);
}

function peptideMapSvgBox(element, sourceRect) {
  const rect = element.getBoundingClientRect();
  return {
    x: Math.max(0, rect.left - sourceRect.left),
    y: Math.max(0, rect.top - sourceRect.top),
    width: Math.max(0, rect.width),
    height: Math.max(0, rect.height)
  };
}

function peptideMapSvgColor(style, property, fallback) {
  const value = String(style.getPropertyValue(property) || "").trim();
  return value && value !== "transparent" && value !== "rgba(0, 0, 0, 0)" ? value : fallback;
}

function peptideMapSvgText(element, sourceRect) {
  const box = peptideMapSvgBox(element, sourceRect);
  const style = window.getComputedStyle(element);
  const size = Math.max(1, finite(Number.parseFloat(style.fontSize), 12));
  const weight = style.fontWeight || "400";
  const family = style.fontFamily || "sans-serif";
  return `<text x="${box.x}" y="${box.y + size}" fill="${escapeHTML(peptideMapSvgColor(style, "color", "#17212b"))}" font-family="${escapeHTML(family)}" font-size="${size}" font-weight="${escapeHTML(weight)}">${escapeHTML(element.textContent || "")}</text>`;
}

function peptideMapSvgMark(element, sourceRect) {
  const box = peptideMapSvgBox(element, sourceRect);
  const style = window.getComputedStyle(element);
  const color = peptideMapSvgColor(style, "background-color", peptideMapSvgColor(style, "color", "#868e96"));
  const centerX = box.x + box.width / 2;
  if (element.classList.contains("cv-ptm-generic")) {
    const radius = Math.max(3, Math.max(box.width, box.height) * 0.45);
    return `<polygon points="${centerX},${box.y - radius} ${centerX + radius},${box.y} ${centerX},${box.y + radius} ${centerX - radius},${box.y}" fill="${escapeHTML(color)}" stroke="#f4f8fc" stroke-width="1"/>`;
  }
  const stemBottom = box.y + Math.max(8, box.height);
  return `<line x1="${centerX}" y1="${box.y + 4}" x2="${centerX}" y2="${stemBottom}" stroke="${escapeHTML(color)}" stroke-width="2"/><circle cx="${centerX}" cy="${box.y + 3}" r="4.5" fill="${escapeHTML(color)}" stroke="#f4f8fc" stroke-width="1"/>`;
}

function exportPeptideMapSvg(source, filename) {
  const width = Math.max(1, Math.ceil(source.scrollWidth));
  const height = Math.max(1, Math.ceil(source.scrollHeight));
  const sourceRect = source.getBoundingClientRect();
  const rootStyle = window.getComputedStyle(source);
  const background = peptideMapSvgColor(rootStyle, "background-color", "#f4f8fc");
  const parts = [`<rect x="0" y="0" width="${width}" height="${height}" fill="${escapeHTML(background)}"/>`];
  const rectangle = (element, radius = 0) => {
    const box = peptideMapSvgBox(element, sourceRect);
    const style = window.getComputedStyle(element);
    const fill = peptideMapSvgColor(style, "background-color", "none");
    const stroke = peptideMapSvgColor(style, "border-top-color", "none");
    const strokeWidth = Math.max(0, finite(Number.parseFloat(style.borderTopWidth), 0));
    const radiusAttribute = radius ? ` rx="${radius}"` : "";
    return `<rect x="${box.x}" y="${box.y}" width="${box.width}" height="${box.height}"${radiusAttribute} fill="${escapeHTML(fill)}" stroke="${escapeHTML(stroke)}" stroke-width="${strokeWidth}"/>`;
  };
  source.querySelectorAll(".cv-map-band").forEach(element => parts.push(rectangle(element, 5)));
  source.querySelectorAll(".cv-map-tick").forEach(element => {
    const box = peptideMapSvgBox(element, sourceRect);
    const style = window.getComputedStyle(element);
    const color = peptideMapSvgColor(style, "border-left-color", "#cbd7e3");
    parts.push(`<line x1="${box.x + 0.5}" y1="${box.y}" x2="${box.x + 0.5}" y2="${box.y + box.height}" stroke="${escapeHTML(color)}" stroke-width="1" stroke-dasharray="3 3" opacity="0.55"/>`);
  });
  source.querySelectorAll(".cv-protein-track").forEach(element => parts.push(rectangle(element, 4)));
  source.querySelectorAll(".cv-peptide-track").forEach(element => parts.push(rectangle(element, 3)));
  source.querySelectorAll(".cv-semi-slash").forEach(element => {
    const box = peptideMapSvgBox(element, sourceRect);
    parts.push(`<line x1="${box.x}" y1="${box.y + box.height}" x2="${box.x + box.width}" y2="${box.y}" stroke="#17212b" stroke-width="2"/>`);
  });
  source.querySelectorAll(".cv-peptide-ptm-mark, .cv-reference-ptm-mark").forEach(element => parts.push(peptideMapSvgMark(element, sourceRect)));
  const reference = source.querySelector(".cv-reference-sequence");
  if (reference) {
    const box = peptideMapSvgBox(reference, sourceRect);
    const style = window.getComputedStyle(reference);
    const border = peptideMapSvgColor(style, "border-top-color", "#17212b");
    const fill = peptideMapSvgColor(style, "background-color", "#ffffff");
    parts.push(`<rect x="${box.x}" y="${box.y}" width="${box.width}" height="${box.height}" rx="3" fill="${escapeHTML(fill)}" stroke="${escapeHTML(border)}" stroke-width="1"/>`);
    const letters = [...reference.children];
    const size = Math.max(1, finite(Number.parseFloat(style.fontSize), 10));
    const color = peptideMapSvgColor(style, "color", "#17212b");
    letters.forEach((letter, index) => {
      const text = String(letter.textContent || "").trim();
      if (!text) return;
      const overview = letters.length === 1;
      const x = overview ? box.x + 6 : box.x + (index + 0.5) * box.width / letters.length;
      const anchor = overview ? "" : ' text-anchor="middle"';
      parts.push(`<text x="${x}" y="${box.y + size + 4}"${anchor} fill="${escapeHTML(color)}" font-family="ui-monospace, monospace" font-size="${size}">${escapeHTML(text)}</text>`);
    });
  }
  source.querySelectorAll(".cv-map-label").forEach(element => parts.push(peptideMapSvgText(element, sourceRect)));
  const svg = `<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}">${parts.join("")}</svg>`;
  downloadSvgText(svg, filename);
}
function bindSvgExports(root) {
  if (root.dataset.svgExportsBound) return;
  root.dataset.svgExportsBound = "true";
  root.addEventListener("click", event => {
    const button = event.target.closest("[data-svg-export]");
    if (!button || !root.contains(button)) return;
    const targetId = button.dataset.svgExportTarget;
    const source = [...root.querySelectorAll("[data-svg-export-id]")]
      .find(element => element.dataset.svgExportId === targetId);
    if (!source) return;
    event.preventDefault();
    if (source.dataset.svgExportKind === "peptide-map") exportPeptideMapSvg(source, button.dataset.svgExportFilename || "complexome-figure.svg");
    else exportNativeSvg(source, button.dataset.svgExportFilename || "complexome-figure.svg");
  });
}

export function proteinMatchesQuery(row, query) {
  const normalizedQuery = String(query || "").trim().toLowerCase();
  if (!normalizedQuery) return true;
  const searchableText = [row?.protein_id, row?.gene_name, row?.protein_name]
    .filter(Boolean)
    .join(" ")
    .toLowerCase();
  return searchableText.includes(normalizedQuery);
}

function finite(value, fallback = 0) {
  const number = Number(value);
  return Number.isFinite(number) ? number : fallback;
}

function optionalFinite(value, fallback = NaN) {
  if (value == null || (typeof value === "string" && !value.trim())) return fallback;
  const number = Number(value);
  return Number.isFinite(number) ? number : fallback;
}

function truthy(value) {
  return value === true || value === 1 || /^(true|yes|1)$/i.test(String(value ?? ""));
}

function formatNumber(value, digits = 3) {
  const number = optionalFinite(value);
  if (!Number.isFinite(number)) return "-";
  return number.toLocaleString(undefined, { maximumSignificantDigits: digits });
}

function debounce(callback, delay = 150) {
  let timer;
  return (...args) => {
    clearTimeout(timer);
    timer = setTimeout(() => callback(...args), delay);
  };
}

function setURLState(state) {
  const url = new URL(window.location.href);
  for (const key of ["protein", "tab", "feature", "condition", "level", "profile_mode", "abundance", "plot_style"]) {
    const value = state[key];
    if (value) url.searchParams.set(key, value); else url.searchParams.delete(key);
  }
  const cleavage = state.tab === "network" ? state.cleavageNetworkFeatureKey : state.tab === "cleavage-features" ? state.cleavageFeatureKey : "";
  if (cleavage) url.searchParams.set("cleavage", cleavage); else url.searchParams.delete("cleavage");
  if (cleavage && state.cleavagePeakNodeId) url.searchParams.set("cleavage_peak", state.cleavagePeakNodeId); else url.searchParams.delete("cleavage_peak");
  history.replaceState(null, "", url);
}

function normalizeDatasetNotes(values) {
  if (Array.isArray(values)) return values.map(value => String(value || "").trim()).filter(Boolean);
  if (typeof values === "object" && values) {
    return Object.entries(values).map(([key, value]) => `${key}: ${value}`).filter(Boolean);
  }
  return String(values || "").split(/\r?\n|(?<=\.)\s+(?=[A-Z])/).map(value => value.trim()).filter(Boolean);
}

function datasetNotes(metadata = {}) {
  const sources = [metadata.comments, metadata.COMMENTS, metadata.processing_legend, metadata.legend, metadata.LEGEND];
  return [...new Set(sources.flatMap(normalizeDatasetNotes))];
}

function entityLabel(row) {
  return row.proteoform_id || row.peptide_id || row.entity_id || row.entity_key;
}

function gaussianSmooth(values, sigma) {
  if (!sigma || sigma <= 0) return values.map(value => optionalFinite(value, null));
  const radius = Math.max(1, Math.ceil(sigma * 3));
  return values.map((value, index) => {
    if (!Number.isFinite(value)) return null;
    let weighted = 0;
    let total = 0;
    for (let offset = -radius; offset <= radius; offset += 1) {
      const source = index + offset;
      if (source < 0 || source >= values.length || !Number.isFinite(values[source])) continue;
      const weight = Math.exp(-(offset * offset) / (2 * sigma * sigma));
      weighted += finite(values[source], 0) * weight;
      total += weight;
    }
    return total ? weighted / total : 0;
  });
}

function profileValues(row) {
  let values = row.values;
  if (typeof values === "string") {
    try { values = JSON.parse(values); } catch (_) { return []; }
  }
  return Array.isArray(values) ? values.map(value => optionalFinite(value, null)) : [];
}

function peptideIsSemiSpecific(row) {
  const side = String(row?.semi_specific_side || "").trim().toLowerCase();
  return truthy(row?.is_semi_specific) ||
    String(row?.cleavage_specificity_class || "").toLowerCase().includes("semi") ||
    Boolean(side && !["none", "unknown", "false", "0"].includes(side));
}

function peptideSemiSide(row) {
  const value = String(row?.semi_specific_side || row?.cleavage_specificity_class || "").toLowerCase();
  if (/c(?:-?term(?:inal)?)?/.test(value) && !/n(?:-?term(?:inal)?)?/.test(value)) return "C";
  if (/n(?:-?term(?:inal)?)?/.test(value)) return "N";
  return "";
}

function peptideHasPhospho(row) {
  return /phosph|unimod:21(?!\d)/i.test(`${row?.identified_ptm_class || ""} ${row?.identified_ptm_summary || ""} ${row?.modification_class || ""} ${row?.modified_sequence || ""} ${row?.peptide_id || ""} ${row?.entity_id || ""}`);
}

function peptideSequence(row) {
  const explicit = String(row?.peptide_sequence || row?.sequence || "").trim();
  if (explicit) return explicit;
  return String(row?.modified_sequence || row?.peptide_id || row?.entity_id || "")
    .replace(/\([^)]*\)|\[[^\]]*\]/g, "")
    .replace(/[^A-Za-z]/g, "")
    .toUpperCase();
}

function peptideModificationLabel(row) {
  const text = [
    row?.identified_ptm_class,
    row?.identified_ptm_summary,
    row?.modification_class,
    row?.ptm_annotation,
    row?.modified_sequence,
    row?.peptide_id,
    row?.entity_id
  ].filter(Boolean).join(" ");
  const labels = [];
  const add = label => { if (label && !labels.includes(label)) labels.push(label); };
  if (/phosph|unimod:21/i.test(text)) add("Phospho");
  if (/oxid|unimod:35/i.test(text)) add("Oxidation");
  if (/acetyl|unimod:1(?!\d)/i.test(text)) add("Acetyl");
  if (/carbamidomethyl|unimod:4(?!\d)/i.test(text)) add("Carbamidomethyl");
  if (/deamid|unimod:7(?!\d)/i.test(text)) add("Deamidation");
  const knownUnimodIds = new Set(["UniMod:1", "UniMod:4", "UniMod:7", "UniMod:21", "UniMod:35"]);
  [...text.matchAll(/unimod:(\d+)/gi)]
    .map(match => `UniMod:${match[1]}`)
    .filter(id => !knownUnimodIds.has(id))
    .forEach(add);
  const modified = String(row?.modified_sequence || "").trim();
  if (!labels.length && /\([^)]*\)|\[[^\]]*\]|\{[^}]*\}/.test(modified)) add("Other modification");
  return labels.length ? labels.join(", ") : "None";
}

function peptideSpecificityLabel(row) {
  if (peptideIsSemiSpecific(row)) {
    const side = peptideSemiSide(row);
    return side ? `${side}-semi-specific` : "Semi-specific";
  }
  const declared = String(row?.cleavage_specificity_class || "").trim();
  if (!declared) return "unknown";
  if (!/^(fully[_ -]?)?specific$/i.test(declared)) {
    return declared.replace(/[_-]+/g, " ");
  }
  return "Fully specific";
}

export function peptideProfileLabel(row) {
  return `${peptideSequence(row) || entityLabel(row)} | ${peptideModificationLabel(row)} | ${peptideSpecificityLabel(row)}`;
}

// Map rows can enrich chemistry without replacing native profile provenance.
export function mergePeptideProfileAnnotation(row, mappings = []) {
  const mapRows = Array.isArray(mappings) ? mappings : [mappings];
  const annotation = mapRows[mapRows.length - 1] || {};
  const enriched = {
    ...row,
    ...annotation,
    gene_name: annotation.gene_name || row.gene_name,
    protein_name: annotation.protein_name || row.protein_name
  };
  const profileFields = [
    "entity_key", "entity_id", "entity_type", "protein_id", "peptide_id",
    "proteoform_id", "proteoform_ids_by_sample", "condition", "Condition",
    "source_conditions", "values"
  ];
  for (const field of profileFields) {
    if (Object.hasOwn(row, field)) enriched[field] = row[field];
    else delete enriched[field];
  }
  if (mapRows.length) enriched.peptideMapRows = mapRows;
  return enriched;
}

function visiblePeptideMappings(row, conditions) {
  const mappings = row.peptideMapRows || [row];
  return conditions.length
    ? conditions.flatMap(condition => conditionEvidenceRows(mappings, condition))
    : mappings;
}

function precedingResidueLabel(mappings) {
  const labels = new Set(mappings.map(site => {
    if (Number(site.start) === 1) return "Protein start";
    const residue = String(site.preceding_residue || "").trim();
    return /^[ACDEFGHIKLMNOPQRSTUVWY]$/.test(residue) ? residue : "Unavailable";
  }));
  const known = [...labels].filter(label => label !== "Unavailable");
  if (known.length > 1) return "Ambiguous";
  return labels.size === 1 && known.length ? known[0] : "Unavailable";
}

function peptidePositionLabel(mappings) {
  const ranges = [];
  for (const site of mappings) {
    const start = optionalFinite(site.start);
    const end = optionalFinite(site.end);
    const proteinLength = optionalFinite(site.protein_length, Infinity);
    if (Number.isSafeInteger(start) && Number.isSafeInteger(end) &&
        start >= 1 && end >= start && end <= proteinLength) {
      ranges.push({ start, end });
    }
  }
  ranges.sort((a, b) => a.start - b.start || a.end - b.end);
  const labels = new Set(ranges.map(({ start, end }) => `${start}–${end}`));
  if (!ranges.length || ranges.length < mappings.length) labels.add("Unavailable");
  return [...labels].join(", ");
}

export function peptideProfileKey(row) {
  const peptide = row?.entity_key || row?.peptide_id || row?.modified_sequence || row?.peptide_sequence || row?.entity_id || "peptide";
  return `${row?.protein_id || ""}::${peptide}::${row?.proteoform_id || "unassigned"}`;
}

// A mapped peptide can appear in several condition lanes. Its exported trace
// is identified by protein and peptide entity, independently of the map lane.
function mappedPeptideProfileKey(row) {
  const entityKey = row.entity_key || (row.peptide_id && `peptide::${row.peptide_id}`);
  return row.protein_id && entityKey ? JSON.stringify([row.protein_id, entityKey]) : "";
}

function peptideShortlistCandidates(profileRows) {
  const candidates = new Map();
  for (const row of profileRows) {
    const key = mappedPeptideProfileKey(row);
    if (!key) continue;
    if (!candidates.has(key)) {
      candidates.set(key, {
        proteinId: row.protein_id,
        label: row.modified_sequence || row.peptide_id || row.entity_id,
        rows: []
      });
    }
    candidates.get(key).rows.push(row);
  }
  return candidates;
}

function peptideProteoformAssignments(row) {
  const declared = row?.proteoform_ids_by_sample;
  if (declared == null || declared === "") return null;
  try {
    const assignments = typeof declared === "string" ? JSON.parse(declared) : declared;
    return assignments && typeof assignments === "object" && !Array.isArray(assignments) ? assignments : null;
  } catch (_) {
    return null;
  }
}

function peptideGroupLabel(id) {
  if (id == null) return "Assignment unavailable";
  if (!id) return "Unassigned peptides";
  return /_0$/.test(id) ? `Unassigned/outlier peptides (${id})` : id;
}

// Reserve dashed lines for group 2, including the legacy "pf2" label.
function proteoformStyleIndex(id) {
  const group = String(id || "").trim();
  return /^(?:[^;,|]+_2|pf2)$/i.test(group) ? 1 : 0;
}

function seriesStyleIndex(row) {
  const group = row.proteoform_id || (row.entity_type === "proteoform" && row.entity_id);
  return group === row.protein_id ? 0 : proteoformStyleIndex(group);
}

export function peptideGroupAssignments(row, fractions = []) {
  const assignments = peptideProteoformAssignments(row);
  if (!assignments) {
    const declaredId = String(row.proteoform_id || "");
    const id = declaredId.trim() ? declaredId : null;
    return [{ sample: "", id, label: peptideGroupLabel(id) }];
  }
  const sourceSamples = new Map();
  fractions.forEach((fraction, index) => {
    const columns = Array.isArray(fraction.source_profile_columns) && fraction.source_profile_columns.length
      ? fraction.source_profile_columns : [fraction.profile_column];
    columns.forEach((column, sourceIndex) => {
      const name = String(column || "");
      const sample = name.includes("|") ? name.slice(0, name.lastIndexOf("|")) : fraction.sample;
      if (!sample) return;
      const sourceIndexValue = Array.isArray(fraction.source_value_index)
        ? fraction.source_value_index[sourceIndex] : fraction.source_value_index;
      const valueIndex = finite(sourceIndexValue, finite(fraction.value_index, index));
      if (!sourceSamples.has(sample)) sourceSamples.set(sample, []);
      sourceSamples.get(sample).push(valueIndex);
    });
  });
  const samples = fractions.length ? [...sourceSamples.keys()] : Object.keys(assignments);
  const values = profileValues(row);
  return samples.filter(sample => !fractions.length || sourceSamples.get(sample).some(index => Number.isFinite(values[index]))).map(sample => {
    const id = Object.hasOwn(assignments, sample) ? String(assignments[sample] ?? "") : null;
    const nativeStatus = row.cleavage_groups?.[sample];
    return { sample, id, label: nativeStatus ? [nativeStatus, id].filter(Boolean).join(" · ") : peptideGroupLabel(id) };
  });
}

function peptideSeriesAssignment(row, fractions) {
  if (row.entity_type !== "peptide" || !peptideProteoformAssignments(row)) return row;
  const assignments = peptideGroupAssignments(row, fractions);
  const ids = [...new Set(assignments.map(assignment => assignment.id))];
  const id = ids.length === 1 ? ids[0] : null;
  const labels = [...new Set(assignments.map(assignment => assignment.label))];
  const label = ids.length > 1 || labels.length > 1
    ? assignments.map(assignment => `${assignment.sample} (${assignment.label})`).join(" / ")
    : labels[0] || peptideGroupLabel(id);
  return {
    ...row,
    proteoform_id: id || "",
    peptide_group_label: label
  };
}

function peptideStatusColorOptions(options = {}) {
  const configured = options.peptideStatusColors || {};
  return {
    phosphoEnabled: configured.phosphoEnabled !== false,
    phosphoColor: configured.phosphoColor || PEPTIDE_STATUS_COLORS.phospho,
    selectedIds: (configured.selectedIds || []).filter(id => id !== "21"),
    semiSpecificEnabled: configured.semiSpecificEnabled !== false,
    semiSpecificColor: configured.semiSpecificColor || PEPTIDE_STATUS_COLORS.semi
  };
}

export function profileColorSettings(viewMode, entityLevel, conditionPeptideColorMode = "condition") {
  const showPeptideColorMode = viewMode === "conditions" && entityLevel === "peptide";
  const colorByCondition = ["conditions", "contrast"].includes(viewMode) &&
    (!showPeptideColorMode || conditionPeptideColorMode !== "category");
  return {
    colorByCondition,
    showPeptideColorMode,
    peptideColorMode: colorByCondition ? "condition" : "category"
  };
}

function peptideConditionPalette(fractions = []) {
  const conditions = [...new Set(fractions.map(row => row.condition || row.sample).filter(Boolean))];
  const bySample = new Map();
  fractions.forEach(fraction => {
    const condition = fraction.condition || fraction.sample;
    const color = SERIES[conditions.indexOf(condition) % SERIES.length];
    const columns = [...stringValues(fraction.source_profile_columns)];
    if (!columns.length) columns.push(fraction.profile_column || "");
    columns.forEach(column => {
      const sample = column.includes("|") ? column.slice(0, column.lastIndexOf("|")) : fraction.sample;
      if (sample) bySample.set(sample, color);
    });
  });
  return { conditions: conditions.map((label, index) => ({ label, color: SERIES[index % SERIES.length] })), bySample };
}

function traceColor(row, index, options = {}) {
  if (options.colorByCondition) {
    return SERIES[finite(row?.color_index, index) % SERIES.length];
  }
  if (row?.entity_type === "peptide") {
    const statusColors = peptideStatusColorOptions(options);
    if (statusColors.phosphoEnabled && peptideHasPhospho(row)) return statusColors.phosphoColor;
    const chemistry = [row.identified_ptm_summary, row.modified_sequence, row.peptide_id, row.modification_class].join(" ");
    if (statusColors.selectedIds.some(id => matchesUnimod(chemistry, id))) return "#9355a5";
    if (statusColors.semiSpecificEnabled && peptideIsSemiSpecific(row)) return statusColors.semiSpecificColor;
  }
  return options.proteinColors?.get(row?.protein_id) || row?.series_color || SERIES[finite(row?.color_index, index) % SERIES.length];
}

function parseConditionCounts(value) {
  const entries = value && typeof value === "object" && !Array.isArray(value)
    ? Object.entries(value)
    : String(value || "").split(";").map(item => {
      const separator = item.lastIndexOf(":");
      return separator > 0 ? [item.slice(0, separator), item.slice(separator + 1)] : ["", null];
    });
  return Object.fromEntries(entries
    .filter(([, count]) => typeof count === "number" || typeof count === "string")
    .map(([condition, count]) => [condition.trim(), optionalFinite(count)])
    .filter(([condition, count]) => condition && Number.isInteger(count) && count >= 0));
}

function proteoformCount(row) {
  return [row.n_proteoforms, row.called_proteoform_count]
    .filter(value => typeof value === "number" || typeof value === "string")
    .map(value => optionalFinite(value))
    .find(value => Number.isInteger(value) && value >= 0);
}

function proteoformCountLabel(row, conditions) {
  const counts = parseConditionCounts(row.called_proteoform_counts);
  const hasCompleteCounts = conditions.length > 0 &&
    conditions.every(condition => Object.prototype.hasOwnProperty.call(counts, condition));
  return hasCompleteCounts
    ? conditions.map(condition => `${condition}:${counts[condition]}`).join(" · ")
    : formatNumber(proteoformCount(row));
}

function passesProteoformCount(row, scope, conditions) {
  const counts = parseConditionCounts(row.called_proteoform_counts);
  if (!Object.keys(counts).length) return proteoformCount(row) >= 2;
  const expectedConditions = conditions.length ? conditions : Object.keys(counts);
  if (scope === "both") {
    return expectedConditions.length > 0 && expectedConditions.every(condition => counts[condition] >= 2);
  }
  if (scope === "either") {
    return expectedConditions.some(condition => counts[condition] >= 2);
  }
  return counts[scope] >= 2;
}

function profileXAxis(presentation = {}) {
  const configured = presentation?.profile_x_axis || {};
  return {
    displayDirection: configured.display_direction === "high_mw_left" ? "high_mw_left" : "increasing_fraction_left_to_right",
    mirrorProfiles: truthy(configured.mirror_profiles)
  };
}

function profileDisplayRows(sourceRows, axis) {
  const source = [...sourceRows].sort((a, b) =>
    finite(a.fraction_order) - finite(b.fraction_order) || String(a.profile_column || "").localeCompare(String(b.profile_column || ""))
  );
  const hasCompleteMwAxis = source.length > 1 && source.every(row => Number.isFinite(optionalFinite(row.calibrated_mw)));
  const display = axis.displayDirection === "high_mw_left" && hasCompleteMwAxis
    ? [...source].sort((a, b) => optionalFinite(b.calibrated_mw) - optionalFinite(a.calibrated_mw) || finite(a.fraction_order) - finite(b.fraction_order))
    : source;
  const sourceForDisplay = axis.mirrorProfiles ? [...source].reverse() : display.map(row => row);
  return display.map((row, index) => {
    const sourceRow = sourceForDisplay[index] || row;
    return {
      ...row,
      source_profile_columns: [String(sourceRow.profile_column || "")].filter(Boolean),
      source_fraction_order: sourceRow.fraction_order,
      source_original_fraction: sourceRow.original_fraction,
      source_value_index: finite(sourceRow.value_index, index)
    };
  });
}

export function buildProfileSeries(rows, fractions, displayMode = "condition_mean", presentation = {}) {
  const axis = profileXAxis(presentation);
  const samples = [...new Set(fractions.map(row => row.sample).filter(Boolean))];
  const bySample = new Map(samples.map(sample => {
    const source = fractions
      .map((row, index) => ({ ...row, value_index: finite(row.value_index, index) }))
      .filter(row => row.sample === sample);
    return [sample, profileDisplayRows(source, axis)];
  }));
  const conditions = [...new Set(fractions.map(row => row.condition || row.sample).filter(Boolean))];
  const output = [];
  rows.forEach(row => {
    const raw = profileValues(row);
    const baseLabel = row.profile_label || entityLabel(row);
    const labelForCondition = condition => row.abundance_fallback_conditions?.includes(condition)
      ? `${baseLabel} (exported profile fallback)` : baseLabel;
    if (displayMode === "individual") {
      samples.forEach(sample => {
        const sampleFractions = bySample.get(sample) || [];
        if (!sampleFractions.length) return;
        const condition = sampleFractions[0].condition || sample;
        if (row.profile_conditions && !row.profile_conditions.includes(condition)) return;
        const values = sampleFractions.map(item => raw[item.source_value_index] ?? null);
        if (!values.some(Number.isFinite)) return;
        const assigned = peptideSeriesAssignment(row, sampleFractions);
        output.push({
          ...assigned,
          values,
          fractions: sampleFractions,
          condition,
          sample,
          display_label: `${labelForCondition(condition)} | ${sample}`,
          color_index: Math.max(0, conditions.indexOf(condition)),
          style_index: seriesStyleIndex(assigned)
        });
      });
      return;
    }
    conditions.forEach((condition, conditionIndex) => {
      if (row.profile_conditions && !row.profile_conditions.includes(condition)) return;
      const conditionSamples = samples.filter(sample => (bySample.get(sample)?.[0]?.condition || sample) === condition);
      const sourceFraction = item => row.cleavage_native_fractions?.[item.source_profile_columns?.[0]] ?? finite(item.fraction_order);
      const laneRows = conditionSamples.map(sample => bySample.get(sample) || []);
      const axisRows = row.cleavage_source
        ? [...new Map(laneRows.flat().map(item => [sourceFraction(item), item])).values()].sort((a,b) =>
          axis.displayDirection === "high_mw_left" && a.calibrated_mw && b.calibrated_mw
            ? b.calibrated_mw - a.calibrated_mw : sourceFraction(a) - sourceFraction(b))
        : laneRows[0] || [];
      const meanFractions = [];
      const meanValues = [];
      axisRows.forEach((axisRow, displayIndex) => {
        const sourceRows = conditionSamples
          .map(sample => (bySample.get(sample) || []).find(item => sourceFraction(item) === sourceFraction(axisRow)))
          .filter(Boolean);
        const values = sourceRows.map(item => raw[item.source_value_index]).filter(Number.isFinite);
        const mwValues = sourceRows.map(item => optionalFinite(item.calibrated_mw));
        const sharedMw = mwValues.length === sourceRows.length && mwValues.every(Number.isFinite) &&
          mwValues.every(value => Math.abs(value - mwValues[0]) <= Math.max(1e-9, Math.abs(mwValues[0]) * 1e-9))
          ? mwValues[0]
          : null;
        meanValues.push(values.length ? values.reduce((sum, value) => sum + value, 0) / values.length : null);
        meanFractions.push({
          ...axisRow,
          calibrated_mw: sharedMw,
          profile_column: `mean|${condition}|${axisRow.fraction_order}`,
          sample: `${condition} mean`,
          condition,
          replicate: null,
          source_profile_columns: sourceRows.flatMap(item => item.source_profile_columns || item.profile_column),
          source_fraction_order: sourceRows.map(item => item.source_fraction_order),
          source_original_fraction: sourceRows.map(item => item.source_original_fraction),
          source_value_index: sourceRows.map(item => item.source_value_index),
          display_index: displayIndex
        });
      });
      if (!meanValues.some(Number.isFinite)) return;
      const assigned = peptideSeriesAssignment(row, conditionSamples.flatMap(sample => bySample.get(sample) || []));
      output.push({
        ...assigned,
        values: meanValues,
        fractions: meanFractions,
        condition,
        sample: `${condition} mean`,
        display_label: `${labelForCondition(condition)} | ${condition} mean`,
        color_index: conditionIndex,
        style_index: seriesStyleIndex(assigned)
      });
    });
  });
  return output;
}

function empty(message) {
  return `<div class="cv-empty">${escapeHTML(message)}</div>`;
}

function tabDefinitions(mode, capabilities) {
  const tabs = mode === "minimal" ? [
    { id: "profiles", label: "Profiles", enabled: capabilities.profiles },
    { id: "conditions", label: "Conditions", enabled: capabilities.multi_condition_profiles },
    { id: "network", label: "Network", enabled: capabilities.network },
    { id: "peptide-map", label: "Peptide map", enabled: capabilities.peptide_map }
  ] : [
    { id: "contrast", label: "Contrast", enabled: capabilities.differential_results },
    { id: "conditions", label: "Conditions", enabled: capabilities.multi_condition_profiles },
    { id: "profiles", label: "Profiles", enabled: capabilities.profiles },
    { id: "network", label: "Network", enabled: capabilities.network },
    { id: "peptide-map", label: "Peptide map", enabled: capabilities.peptide_map }
  ];
  tabs.push({ id: "cleavage-features", label: "Cleavage features", enabled: capabilities.cleavage_features });
  if (capabilities.cleavage_features && capabilities.cleavage_network !== false) tabs.find(tab => tab.id === "network").enabled = true;
  if (mode === "extended") {
    tabs.push(
      { id: "ptm", label: "PTM explorer", enabled: capabilities.ptm_sites },
      { id: "features", label: "Called features", enabled: capabilities.called_features },
      { id: "feature-inspection", label: "Feature inspection", enabled: capabilities.feature_inspection },
      { id: "complexes", label: "Complexes", enabled: capabilities.candidate_complexes || capabilities.expected_complexes }
    );
  }
  return tabs.filter(tab => tab.enabled);
}

export function presentationInitialTab(manifest, tabs) {
  const declared = String(manifest?.presentation?.default_view || "").toLowerCase();
  const requested = declared === "quantitative"
    ? "contrast"
    : declared === "network"
      ? "network"
      : declared === "calibration"
        ? "profiles"
        : "";
  return tabs.some(tab => tab.id === requested) ? requested : "";
}

function renderShell(root) {
  root.className = "complexome-viewer";
  root.innerHTML = `
    <header class="cv-header">
      <div><h1 data-role="title">Complexome Viewer</h1><div class="cv-subtitle" data-role="subtitle"></div></div>
      <nav class="cv-related" data-role="related" aria-label="Related datasets"></nav>
    </header>
    <div class="cv-layout">
      <aside class="cv-sidebar">
        <label class="cv-label">Search protein, gene, or description<input type="search" data-role="search" autocomplete="off" placeholder="e.g. ADAM10 or metalloproteinase"></label>
        <div class="cv-filter-row">
          <label class="cv-check"><input type="checkbox" data-role="phospho-filter"> Identified phosphosite</label>
          <label class="cv-check"><input type="checkbox" data-role="proteoform-filter"> >=2 called proteoforms</label>
        </div>
        <label class="cv-label">Proteoform-count scope<select data-role="proteoform-scope"><option value="either">Either condition</option><option value="both">Both conditions</option></select></label>
        <label class="cv-label">Minimum semi-specific peptides<input type="number" min="0" step="1" value="0" data-role="semi-filter"></label>
        <div data-role="differential-filters" hidden>
          <label class="cv-check"><input type="checkbox" data-role="diff-apply"> Apply differential abundance filter</label>
          <div data-role="differential-filter-controls" hidden>
            <label class="cv-label">Differential method<select data-role="diff-method"></select></label>
            <label class="cv-label">P-value type<select data-role="diff-p-kind"><option value="adjusted">BH-adjusted / q-value</option><option value="raw">Raw p-value</option></select></label>
            <label class="cv-label">Maximum p-value<input type="number" min="0" max="1" step="0.001" value="0.05" data-role="diff-p"></label>
            <label class="cv-label">Minimum absolute log2 FC<input type="number" min="0" step="0.1" value="1" data-role="diff-fc"></label>
            <label class="cv-label" data-role="shape-filter-wrap">Minimum Manhattan |log2 ratio|<input type="number" min="0" step="0.1" value="0" data-role="diff-shape"></label>
          </div>
        </div>
        <div class="cv-protein-count" data-role="protein-count"></div>
        <div class="cv-protein-table-wrap">
          <table class="cv-protein-table">
            <thead><tr><th>Protein</th><th>Gene</th><th>Description</th><th>Proteoforms</th><th>Monomer MW</th></tr></thead>
            <tbody data-role="protein-list"></tbody>
          </table>
        </div>
        <div class="cv-selected-proteins" data-role="selected-proteins"></div>
        <button type="button" class="cv-clear-selection" data-role="clear-selection">Clear protein selection</button>
        <div class="cv-selected-proteins cv-selected-peptides" data-role="selected-peptides" aria-live="polite"></div>
        <details class="cv-dataset-notes" data-role="dataset-notes" open>
          <summary>Dataset notes</summary>
          <ul data-role="dataset-notes-list"></ul>
        </details>
      </aside>
      <section class="cv-main">
        <nav class="cv-tabs" data-role="tabs" aria-label="Viewer sections"></nav>
        <div class="cv-tab-panel" data-role="panel"></div>
      </section>
    </div>
    <footer class="cv-footer" data-role="footer"></footer>`;
}

function stringValues(value) {
  if (Array.isArray(value)) return value.map(item => String(item || "").trim()).filter(Boolean);
  if (value == null || value === "") return [];
  return [String(value).trim()].filter(Boolean);
}

export function profilePointEvidenceSelection(row, fraction) {
  const entityKeys = stringValues(row?.evidence_entity_keys?.length ? row.evidence_entity_keys : row?.entity_key);
  const profileColumns = stringValues(fraction?.source_profile_columns?.length ? fraction.source_profile_columns : fraction?.profile_column);
  const sourceFractions = stringValues(fraction?.source_original_fraction?.length ? fraction.source_original_fraction : fraction?.source_original_fraction);
  return {
    entityKeys: [...new Set(entityKeys)],
    fallbackEntityKeys: stringValues(row?.evidence_fallback_entity_keys),
    profileColumns: [...new Set(profileColumns)],
    displayProfileColumn: String(fraction?.profile_column || ""),
    label: String(row?.display_label || entityLabel(row) || ""),
    fraction: fraction?.original_fraction ?? fraction?.fraction_order ?? "",
    sourceFractions,
    ...(row?.cleavage_source ? {sourcePoints: profileColumns.map(column => ({
      column, fraction: row.cleavage_native_fractions?.[column], amount: row.peptide_measurement_values?.[column]
    }))} : {}),
    calibratedMw: optionalFinite(fraction?.calibrated_mw),
    condition: String(fraction?.condition || row?.condition || ""),
    sample: String(fraction?.sample || row?.sample || "")
  };
}

export function profileCoordinateModel(seriesRows) {
  const axes = seriesRows
    .map(row => row.fractions || [])
    .filter(fractions => fractions.length > 1);
  const allFractions = axes.flat();
  const calibrated = allFractions.map(row => optionalFinite(row.calibrated_mw));
  const complete = allFractions.length > 1 && calibrated.every(value => Number.isFinite(value) && value > 0);
  if (!complete) {
    return {
      mode: "fraction_index",
      distinctCalibrations: false,
      minMw: NaN,
      maxMw: NaN,
      tickValues: []
    };
  }
  const signatures = new Set(axes.map(fractions => fractions
    .map(row => optionalFinite(row.calibrated_mw).toPrecision(10))
    .join("|")));
  const sorted = [...new Set(calibrated)].sort((a, b) => b - a);
  const tickCount = Math.min(12, sorted.length);
  const tickValues = [...new Set(Array.from({ length: tickCount }, (_, index) => {
    const sourceIndex = tickCount === 1 ? 0 : Math.round(index * (sorted.length - 1) / (tickCount - 1));
    return sorted[sourceIndex];
  }))];
  return {
    mode: "calibrated_mw",
    distinctCalibrations: signatures.size > 1,
    minMw: Math.min(...calibrated),
    maxMw: Math.max(...calibrated),
    tickValues
  };
}

// Legacy bundles without condition provenance retain their original visibility.
export function conditionEvidenceRows(rows, condition) {
  if (!condition || condition === "all") return rows;
  return rows.filter(row => {
    const declared = String(row.condition || "").trim();
    const conditions = declared ? [declared] : String(row.source_conditions || "")
      .split(";").map(value => value.trim()).filter(Boolean);
    return !conditions.length || conditions.includes(condition);
  });
}

// Final exported calls take precedence over exploratory peptide-cluster labels.
export function acceptedProteoformRows(profiles) {
  return profiles.filter(row => row.entity_type === "proteoform").map(row => ({
    ...row,
    evidence_fallback_entity_keys: row.proteoform_id && row.proteoform_id === row.protein_id
      ? [`protein::${row.protein_id}`]
      : [],
    profile_label: row.proteoform_id === row.protein_id
      ? `${row.protein_id} (protein-level export)`
      : row.profile_label
  }));
}

export function profileHoverLabel(row) {
  const protein = [row.gene_name, row.protein_id].filter(Boolean).join(" / ");
  const entity = row.entity_type === "peptide" ? peptideProfileLabel(row) : row.display_label || entityLabel(row);
  const assignment = row.peptide_group_label || peptideGroupAssignments(row)[0]?.label || "Assignment unavailable";
  const group = row.entity_type === "peptide" ? `Peptide assignment ${assignment}` : "";
  return [protein, entity, group, row.sample || row.condition].filter(Boolean).join("; ");
}

// Selection follows each lane's exported profiles. Independent runs can retain
// different splits, and a missing lane must not become a zero-valued trace.
export function selectProfileRowsForConditions(rows, fractions, entityLevel) {
  const byCondition = new Map();
  fractions.forEach((fraction, index) => {
    const condition = fraction.condition || fraction.sample;
    if (!byCondition.has(condition)) byCondition.set(condition, []);
    byCondition.get(condition).push(finite(fraction.value_index, index));
  });
  const valuesByRow = new Map(rows.map(row => [row, profileValues(row)]));
  const available = (row, condition) => byCondition.get(condition).some(index =>
    Number.isFinite(valuesByRow.get(row)[index]));
  if (entityLevel !== "proteoform") {
    return rows
      .filter(row => entityLevel === "peptide" || row.entity_type === entityLevel)
      .map(row => ({ ...row, profile_conditions: [...byCondition.keys()].filter(condition => available(row, condition)) }))
      .filter(row => row.profile_conditions.length);
  }

  const byProtein = new Map();
  rows.forEach(row => {
    if (!["protein", "proteoform"].includes(row.entity_type)) return;
    if (!byProtein.has(row.protein_id)) byProtein.set(row.protein_id, []);
    byProtein.get(row.protein_id).push(row);
  });
  const selected = new Map();
  const retain = (row, condition) => {
    const key = `${row.entity_key || entityLabel(row)}\u0000${row.profile_label || ""}`;
    if (!selected.has(key)) selected.set(key, { ...row, profile_conditions: [] });
    selected.get(key).profile_conditions.push(condition);
  };
  byProtein.forEach((proteinRows, proteinId) => {
    byCondition.forEach((_, condition) => {
      const observed = proteinRows.filter(row => available(row, condition));
      const parent = observed.find(row => row.entity_type === "protein");
      const forms = observed.filter(row => row.entity_type === "proteoform" &&
        !String(row.proteoform_id || row.entity_id || "").endsWith("_0"));
      const splits = [...new Map(forms
        .filter(row => String(row.proteoform_id || row.entity_id || "") !== String(proteinId))
        .map(row => [row.proteoform_id || row.entity_id || row.entity_key, row])).values()];
      if (splits.length > 1) {
        splits.forEach(row => retain(row, condition));
      } else if (parent) {
        retain({
          ...parent,
          entity_type: "proteoform",
          proteoform_id: proteinId,
          profile_label: `${parent.profile_label || entityLabel(parent)} (protein-level fallback)`
        }, condition);
      } else if (forms.length) {
        const legacy = forms.find(row => row.proteoform_id === proteinId) || forms[0];
        const label = legacy.proteoform_id === proteinId ? "legacy exported profile" : "single exported group";
        retain({
          ...legacy,
          profile_label: `${entityLabel(legacy)} (${label}; independent protein profile unavailable)`
        }, condition);
      }
    });
  });
  return [...selected.values()];
}

export function profileRowsForDisplay(rows, entityLevel, maximum) {
  return entityLevel === "peptide" ? rows : rows.slice(0, maximum);
}

export async function profileRowsForAbundance(rows, fractions, mode, client) {
  if (!["raw", "normalized"].includes(mode)) return rows;
  const field = mode === "raw" ? "raw_intensity" : "normalized_intensity";
  const conditionByColumn = new Map(fractions.map(fraction => [fraction.profile_column, fraction.condition || fraction.sample]));
  return Promise.all(rows.map(async row => {
    if (row.cleavage_source) return { ...row, abundance_fallback: mode === "raw" };
    const keys = [...new Set(stringValues(row.source_entity_keys?.length
      ? row.source_entity_keys
      : row.evidence_entity_keys?.length ? row.evidence_entity_keys : row.entity_key))];
    const fallbackKeys = stringValues(row.evidence_fallback_entity_keys).filter(key => !keys.includes(key));
    const load = async entityKeys => (await Promise.all(entityKeys.map(async key =>
      (await client.loadShard("point_stat_shards", key)).filter(stat => stat.entity_key === key)
    ))).flat();
    const [stats, fallbackStats] = await Promise.all([load(keys), load(fallbackKeys)]);
    const exported = profileValues(row);
    const conditionsWithStats = new Set([...stats, ...fallbackStats]
      .filter(stat => Number.isFinite(optionalFinite(stat[field])) && conditionByColumn.has(stat.profile_column))
      .map(stat => conditionByColumn.get(stat.profile_column)));
    const fallbackConditions = new Set();
    let hasRequestedValues = false;
    const values = fractions.map((fraction, index) => {
      const observed = source => source
        .filter(stat => stat.profile_column === fraction.profile_column)
        .map(stat => optionalFinite(stat[field]))
        .filter(Number.isFinite);
      const primary = observed(stats);
      const selected = primary.length ? primary : observed(fallbackStats);
      if (!selected.length) {
        const condition = fraction.condition || fraction.sample;
        if (conditionsWithStats.has(condition)) return null;
        const value = exported[finite(fraction.value_index, index)] ?? null;
        if (Number.isFinite(value) && (!row.profile_conditions || row.profile_conditions.includes(condition))) {
          fallbackConditions.add(condition);
        }
        return value;
      }
      hasRequestedValues = true;
      return selected.reduce((sum, value) => sum + value, 0);
    });
    return {
      ...row,
      values,
      abundance_fallback: fallbackConditions.size > 0 || !hasRequestedValues,
      abundance_fallback_conditions: [...fallbackConditions]
    };
  }));
}

// Source quantification is not proof of direct MS/MS identification. Missing
// records cannot establish whether a processed value was imputed.
export async function profileRowsForPeptideMeasurements(rows, fractions, mode, client) {
  if (!["support", "measured"].includes(mode)) return rows;
  if (!peptideMeasurementCache.has(client)) peptideMeasurementCache.set(client, new Map());
  const cache = peptideMeasurementCache.get(client);
  const buckets = new Map();
  const load = key => {
    if (cache.has(key)) return cache.get(key);
    const count = client.manifest?.sharding?.bucket_count;
    const bucket = count ? [...new TextEncoder().encode(key)].reduce((sum, value) => sum + value, 0) % count : key;
    if (!buckets.has(bucket)) buckets.set(bucket, client.loadShard("point_stat_shards", key));
    const request = buckets.get(bucket).then(stats => stats.filter(stat => stat.entity_key === key).map(stat => ({
      profile_column: stat.profile_column,
      raw_intensity: optionalFinite(stat.raw_intensity),
      normalized_intensity: optionalFinite(stat.normalized_intensity),
      n_identified_peptides: optionalFinite(stat.n_identified_peptides)
    })));
    cache.set(key, request);
    request.catch(() => cache.delete(key));
    return request;
  };
  return Promise.all(rows.map(async row => {
    if (row.entity_type !== "peptide" || row.cleavage_source) return row;
    const keys = [...new Set(stringValues(row.source_entity_keys?.length
      ? row.source_entity_keys : row.evidence_entity_keys?.length ? row.evidence_entity_keys : row.entity_key))];
    const stats = (await Promise.all(keys.map(load))).flat();
    const records = {};
    stats.forEach(stat => {
      if (!stat.profile_column) return;
      const supported = stat.n_identified_peptides > 0 &&
        (Number.isFinite(stat.raw_intensity) || Number.isFinite(stat.normalized_intensity));
      const previous = records[stat.profile_column];
      const add = field => {
        const values = [previous?.[field], stat[field]].filter(Number.isFinite);
        return values.length ? values.reduce((sum, value) => sum + value, 0) : null;
      };
      records[stat.profile_column] = {
        supported: Boolean(previous?.supported || supported),
        raw_intensity: add("raw_intensity"),
        normalized_intensity: add("normalized_intensity"),
        n_identified_peptides: add("n_identified_peptides")
      };
    });
    const original = profileValues(row);
    const values = mode === "measured" ? Array(original.length).fill(null) : original;
    if (mode === "measured") fractions.forEach((fraction, index) => {
      const record = records[fraction.profile_column];
      values[finite(fraction.value_index, index)] = record?.supported && Number.isFinite(record.normalized_intensity)
        ? record.normalized_intensity : null;
    });
    return {
      ...row,
      values,
      peptide_measurement_mode: mode,
      peptide_measurement_records: records,
      peptide_measurement_values: Object.fromEntries(fractions.map((fraction, index) =>
        [fraction.profile_column, values[finite(fraction.value_index, index)]]))
    };
  }));
}

export function peptidePointMeasurement(row, fraction) {
  if (!row.peptide_measurement_records) return null;
  const columns = [...new Set(stringValues(fraction.source_profile_columns?.length
    ? fraction.source_profile_columns : fraction.profile_column))];
  const sources = columns.map(column => ({
    column,
    record: row.peptide_measurement_records[column],
    contributes: Number.isFinite(row.peptide_measurement_values?.[column])
  }));
  const measured = sources.filter(source => source.record?.supported).length;
  const recorded = sources.filter(source => source.record).length;
  const contributors = sources.filter(source => source.contributes).length;
  const measuredContributors = sources.filter(source => source.contributes && source.record?.supported).length;
  const status = measured === sources.length && measured > 0 ? "measured" : measured > 0 ? "partial" : recorded > 0 ? "recorded_without_support" : "unknown";
  const detail = sources.map(source => `${source.column}: ${source.record?.supported
    ? `source measurement; raw ${formatNumber(source.record.raw_intensity)}; normalized ${formatNumber(source.record.normalized_intensity)}`
    : source.record ? "source record without measured peptide support" : "no exported measurement record"}`).join("; ");
  return {
    status, measured, recorded, total: sources.length, contributors, measuredContributors,
    text: `Source support ${measured}/${sources.length} source fractions; ${measuredContributors}/${contributors} curve contributors have support. ${detail}`
  };
}

export function peptideTraceControls(rows, options = {}) {
  const uniqueRows = [...new Map(rows.map(row => [peptideProfileKey(row), row])).values()];
  if (!uniqueRows.length) return "";
  const excluded = options.excludedPeptideKeys || new Set();
  const statusColors = peptideStatusColorOptions(options);
  const visibleCount = uniqueRows.filter(row => !excluded.has(peptideProfileKey(row))).length;
  const conditionPalette = peptideConditionPalette(options.fractions);
  const visibleConditions = conditionPalette.conditions.map(condition => condition.label);
  const colorDisabled = options.colorByCondition ? " disabled" : "";
  const colorHelp = options.colorByCondition
    ? `Conditions use distinct colors; specificity remains visible through marker shape and peptide groups through line style.${options.showPeptideColorMode ? " Choose Peptide category to highlight phospho and semi-specific peptides." : ""}`
    : `Phospho color takes priority when a peptide is both phosphorylated and semi-specific.${options.showPeptideColorMode ? " Conditions remain in trace labels and hover readouts; switch to Condition to compare their colors." : ""}`;
  const colorModeControl = options.showPeptideColorMode
    ? `<div class="cv-peptide-color-mode" role="group" aria-label="Peptide color coding"><span>Color by</span><button type="button" data-peptide-color-mode="condition" aria-pressed="${Boolean(options.colorByCondition)}">Condition</button><button type="button" data-peptide-color-mode="category" aria-pressed="${!options.colorByCondition}">Peptide category</button></div>`
    : "";
  const measurementControl = options.showPeptideMeasurements
    ? `<label>Source measurements <select data-peptide-measurement-mode aria-label="Source measurements"><option value="processed"${options.peptideMeasurementMode === "processed" ? " selected" : ""}>Standard profile</option><option value="support"${options.peptideMeasurementMode === "support" ? " selected" : ""}>Mark source support</option><option value="measured"${options.peptideMeasurementMode === "measured" ? " selected" : ""}>Measured values (normalized)</option></select></label>`
    : "";
  const colorEntries = options.colorByCondition ? conditionPalette.conditions : [
    ...(statusColors.phosphoEnabled ? [{ label: "Phosphopeptides", color: statusColors.phosphoColor }] : []),
    ...(statusColors.selectedIds.length ? [{ label: "Selected PTMs (" + statusColors.selectedIds.map(id => "UniMod:" + id).join(", ") + ")", color: "#9355a5" }] : []),
    ...(statusColors.semiSpecificEnabled ? [{ label: "Semi-specific peptides", color: statusColors.semiSpecificColor }] : []),
    { label: statusColors.phosphoEnabled || statusColors.selectedIds.length || statusColors.semiSpecificEnabled ? "Other peptides" : "All peptides", color: options.proteinColors?.get(uniqueRows[0].protein_id) || SERIES[0] }
  ];
  const colorKey = options.showPeptideColorMode
    ? `<div class="cv-peptide-style-key cv-peptide-color-key"><strong>${options.colorByCondition ? "Condition colors" : "Peptide colors"}</strong>${colorEntries.map(entry => `<span><svg class="cv-line-key" viewBox="0 0 24 8" aria-hidden="true"><line x1="1" x2="23" y1="4" y2="4" stroke="${escapeHTML(entry.color)}" stroke-width="2.5"></line></svg>${escapeHTML(entry.label)}</span>`).join("")}</div>`
    : "";
  const assignmentsByRow = new Map(uniqueRows.map(row => [row, peptideGroupAssignments(row, options.fractions || [])]));
  const groupEntries = uniqueRows.flatMap(row => assignmentsByRow.get(row));
  const proteoformRows = [...new Map(groupEntries.map(assignment => [assignment.label, assignment])).values()];
  const proteoformKey = proteoformRows.map(assignment => {
    const dash = PROFILE_DASHES[proteoformStyleIndex(assignment.id)];
    return `<span><svg class="cv-line-key" viewBox="0 0 24 8" aria-hidden="true"><line x1="1" x2="23" y1="4" y2="4" stroke="currentColor" stroke-width="2.5" stroke-dasharray="${dash}"></line></svg>${escapeHTML(assignment.label)}</span>`;
  }).join("");
  const items = uniqueRows
    .sort((a, b) => peptideProfileLabel(a).localeCompare(peptideProfileLabel(b)))
    .map((row, index) => {
      const key = peptideProfileKey(row);
      const color = traceColor(row, index, options);
      const checked = excluded.has(key) ? "" : " checked";
      const assignmentLabels = assignmentsByRow.get(row).map(assignment => {
        const label = assignment.sample ? `${assignment.sample} · ${assignment.label}` : assignment.label;
        const assignmentDash = PROFILE_DASHES[proteoformStyleIndex(assignment.id)];
        const assignmentColor = options.colorByCondition ? conditionPalette.bySample.get(assignment.sample) || "currentColor" : color;
        return `<span><svg class="cv-line-key" viewBox="0 0 24 8" aria-hidden="true"><line x1="1" x2="23" y1="4" y2="4" stroke="${assignmentColor}" stroke-width="2.5" stroke-dasharray="${assignmentDash}"></line></svg>${escapeHTML(label)}</span>`;
      }).join("<br>");
      const mappings = visiblePeptideMappings(row, visibleConditions);
      return `<tr data-peptide-inventory-row><td><input type="checkbox" aria-label="Show ${escapeHTML(peptideProfileLabel(row))}" data-peptide-visibility="${escapeHTML(key)}"${checked}></td><td>${precedingResidueLabel(mappings)}</td><td title="${escapeHTML(row.modified_sequence || row.peptide_id || "")}">${escapeHTML(peptideSequence(row))}</td><td>${peptidePositionLabel(mappings)}</td><td>${escapeHTML(peptideModificationLabel(row))}</td><td>${escapeHTML(peptideSpecificityLabel(row))}</td><td>${assignmentLabels}</td></tr>`;
    }).join("");
  return `<details class="cv-peptide-controls" open><summary>Peptide traces <span>${visibleCount} of ${uniqueRows.length} visible</span></summary><div class="cv-peptide-control-toolbar"><button type="button" data-peptide-visibility-action="all">Show all</button><button type="button" data-peptide-visibility-action="none">Hide all</button>${colorModeControl}${measurementControl}<label><input type="checkbox" data-peptide-color-toggle="phospho"${statusColors.phosphoEnabled ? " checked" : ""}${colorDisabled}> Highlight phosphopeptides</label><input type="color" data-peptide-color="phospho" value="${escapeHTML(statusColors.phosphoColor)}" aria-label="Phosphopeptide color"${colorDisabled}><label><input type="checkbox" data-peptide-color-toggle="semi"${statusColors.semiSpecificEnabled ? " checked" : ""}${colorDisabled}> Highlight semi-specific</label><input type="color" data-peptide-color="semi" value="${escapeHTML(statusColors.semiSpecificColor)}" aria-label="Semi-specific peptide color"${colorDisabled}></div>${options.showPeptideMeasurements ? `<p class="cv-muted">Mark source support distinguishes source measurements from points without exported records. Measured values uses normalized source values, leaves gaps and ignores smoothing. Source measurement is not proof of direct MS/MS identification; missing records do not establish imputation.</p>` : ""}${colorKey}<div class="cv-peptide-style-key"><strong>Peptide group line style</strong>${proteoformKey}</div><p class="cv-muted cv-peptide-color-help">${escapeHTML(colorHelp)}</p><label class="cv-label">Find peptide<input type="search" data-peptide-inventory-search placeholder="Sequence, modification, specificity or group"></label><div class="cv-peptide-inventory" style="max-height:300px;overflow:auto"><table><thead><tr><th>Show</th><th title="Amino acid immediately before the mapped peptide N-terminus (TermineR aa_before)">Preceding residue</th><th>Sequence</th><th title="First and last residues in the mapped protein (1-based, inclusive)">Protein position (aa)</th><th>Modification</th><th>Specificity</th><th>Exported peptide group</th></tr></thead><tbody>${items}</tbody></table></div></details>`;
}

function bindPeptideTraceControls(scope, rows, state, redraw) {
  const search = scope.querySelector("[data-peptide-inventory-search]");
  const inventory = scope.querySelector(".cv-peptide-inventory");
  const applySearch = () => {
    const query = String(state.peptideInventoryQuery || "").trim().toLowerCase();
    scope.querySelectorAll("[data-peptide-inventory-row]").forEach(row => {
      row.hidden = !row.textContent.toLowerCase().includes(query);
    });
  };
  if (search) search.value = state.peptideInventoryQuery || "";
  if (inventory) inventory.scrollTop = state.peptideInventoryScrollTop || 0;
  applySearch();
  search?.addEventListener("input", event => {
    state.peptideInventoryQuery = event.target.value;
    applySearch();
  });
  const rememberScroll = () => {
    state.peptideInventoryScrollTop = inventory?.scrollTop || 0;
  };
  scope.querySelector("[data-peptide-measurement-mode]")?.addEventListener("change", event => {
    state.peptideMeasurementMode = event.target.value;
    rememberScroll();
    redraw();
  });
  scope.querySelectorAll("[data-peptide-color-mode]").forEach(button => {
    button.addEventListener("click", () => {
      state.conditionPeptideColorMode = button.dataset.peptideColorMode;
      rememberScroll();
      redraw();
    });
  });
  scope.querySelectorAll("[data-peptide-visibility]").forEach(input => {
    input.addEventListener("change", event => {
      const key = event.target.dataset.peptideVisibility;
      if (event.target.checked) state.excludedPeptideKeys.delete(key);
      else state.excludedPeptideKeys.add(key);
      rememberScroll();
      redraw();
    });
  });
  scope.querySelectorAll("[data-peptide-visibility-action]").forEach(button => {
    button.addEventListener("click", () => {
      rememberScroll();
      rows.forEach(row => {
        const key = peptideProfileKey(row);
        if (button.dataset.peptideVisibilityAction === "all") state.excludedPeptideKeys.delete(key);
        else state.excludedPeptideKeys.add(key);
      });
      redraw();
    });
  });
  scope.querySelectorAll("[data-peptide-color-toggle]").forEach(input => {
    input.addEventListener("change", event => {
      if (event.target.dataset.peptideColorToggle === "phospho") {
        state.peptideStatusColors.phosphoEnabled = event.target.checked;
      } else {
        state.peptideStatusColors.semiSpecificEnabled = event.target.checked;
      }
      redraw();
    });
  });
  scope.querySelectorAll("[data-peptide-color]").forEach(input => {
    input.addEventListener("change", event => {
      if (event.target.dataset.peptideColor === "phospho") {
        state.peptideStatusColors.phosphoColor = event.target.value;
      } else {
        state.peptideStatusColors.semiSpecificColor = event.target.value;
      }
      redraw();
    });
  });
}

export function normalizeProfileZoomRange(range) {
  const requestedStart = Array.isArray(range) ? optionalFinite(range[0], 0) : 0;
  const requestedEnd = Array.isArray(range) ? optionalFinite(range[1], 1) : 1;
  const lower = Math.max(0, Math.min(1, Math.min(requestedStart, requestedEnd)));
  const upper = Math.max(0, Math.min(1, Math.max(requestedStart, requestedEnd)));
  const rangeWidth = Math.max(PROFILE_MIN_ZOOM_WIDTH, Math.min(1, upper - lower));
  const center = (lower + upper) / 2;
  let start = center - rangeWidth / 2;
  let end = center + rangeWidth / 2;
  if (start < 0) {
    end -= start;
    start = 0;
  }
  if (end > 1) {
    start -= end - 1;
    end = 1;
  }
  return [Math.max(0, start), Math.min(1, end)];
}

export function zoomProfileRange(range, scale, anchor = 0.5) {
  const [start, end] = normalizeProfileZoomRange(range);
  const currentWidth = end - start;
  const safeScale = Math.max(0.05, optionalFinite(scale, 1));
  const nextWidth = Math.max(PROFILE_MIN_ZOOM_WIDTH, Math.min(1, currentWidth * safeScale));
  const anchorPosition = Math.max(start, Math.min(end, optionalFinite(anchor, (start + end) / 2)));
  const anchorRatio = currentWidth > 0 ? (anchorPosition - start) / currentWidth : 0.5;
  let nextStart = anchorPosition - nextWidth * anchorRatio;
  let nextEnd = nextStart + nextWidth;
  if (nextStart < 0) {
    nextEnd -= nextStart;
    nextStart = 0;
  }
  if (nextEnd > 1) {
    nextStart -= nextEnd - 1;
    nextEnd = 1;
  }
  return normalizeProfileZoomRange([nextStart, nextEnd]);
}

export function panProfileRange(range, proportion) {
  const [start, end] = normalizeProfileZoomRange(range);
  const width = end - start;
  const shift = width * optionalFinite(proportion);
  const nextStart = Math.max(0, Math.min(1 - width, start + shift));
  return [nextStart, nextStart + width];
}

export function profileWheelZoomScale(deltaY) {
  const boundedDelta = Math.max(-240, Math.min(240, optionalFinite(deltaY)));
  return Math.exp(boundedDelta * 0.0025);
}

function bindProfileZoom(chart, scope, chartId, geometry, options) {
  const { width, height, margin, plotWidth, zoomStart, zoomEnd } = geometry;
  const surface = chart.querySelector(`[data-profile-zoom-surface="${chartId}"]`);
  const selection = chart.querySelector(`[data-profile-zoom-selection="${chartId}"]`);
  const controls = scope.querySelectorAll(`[data-profile-zoom-chart="${chartId}"]`);
  if (!surface || !selection || typeof options.onZoomChange !== "function") return;
  const clampX = value => Math.max(margin.left, Math.min(width - margin.right, value));
  const position = event => clampX(svgPointerPosition(chart, event, width, height).x);
  const currentRange = [zoomStart, zoomEnd];
  const applyRange = range => {
    const normalized = normalizeProfileZoomRange(range);
    const isFullRange = normalized[0] < 0.001 && normalized[1] > 0.999;
    options.onZoomChange(isFullRange ? null : normalized);
  };
  const anchorFromPosition = (x, range = currentRange) => {
    const localPosition = (x - margin.left) / plotWidth;
    return range[0] + localPosition * (range[1] - range[0]);
  };
  const zoomAt = (scale, anchor = (zoomStart + zoomEnd) / 2) => {
    applyRange(zoomProfileRange(currentRange, scale, anchor));
  };
  const panBy = proportion => applyRange(panProfileRange(currentRange, proportion));
  let dragStart = null;
  let draggingPan = false;
  let pendingWheelRange = null;
  let wheelTimer = null;

  surface.addEventListener("pointerdown", event => {
    if (event.button !== 0) return;
    dragStart = position(event);
    // A normal drag selects a new zoom region. Shift+drag moves an existing
    // zoom window horizontally instead.
    draggingPan = Boolean(event.shiftKey && (zoomEnd - zoomStart) < 0.999);
    if (draggingPan) {
      selection.hidden = true;
      surface.setPointerCapture?.(event.pointerId);
      return;
    }
    selection.setAttribute("x", dragStart);
    selection.setAttribute("width", 0);
    selection.hidden = false;
    surface.setPointerCapture?.(event.pointerId);
  });
  surface.addEventListener("pointermove", event => {
    if (dragStart == null) return;
    const current = position(event);
    if (draggingPan) return;
    selection.setAttribute("x", Math.min(dragStart, current));
    selection.setAttribute("width", Math.abs(current - dragStart));
  });
  const finishZoom = event => {
    if (dragStart == null) return;
    const current = position(event);
    if (draggingPan) {
      const movement = (current - dragStart) / plotWidth;
      dragStart = null;
      draggingPan = false;
      // Dragging the visible trace right reveals the earlier (left) region.
      if (Math.abs(movement) >= 0.01) panBy(-movement);
      return;
    }
    const left = Math.min(dragStart, current);
    const right = Math.max(dragStart, current);
    dragStart = null;
    selection.hidden = true;
    if (right - left < 12) return;
    const localStart = (left - margin.left) / plotWidth;
    const localEnd = (right - margin.left) / plotWidth;
    const currentWidth = zoomEnd - zoomStart;
    applyRange([
      zoomStart + localStart * currentWidth,
      zoomStart + localEnd * currentWidth
    ]);
  };
  surface.addEventListener("pointerup", finishZoom);
  surface.addEventListener("pointercancel", () => {
    dragStart = null;
    draggingPan = false;
    selection.hidden = true;
  });
  surface.addEventListener("dblclick", event => {
    event.preventDefault();
    const anchor = anchorFromPosition(position(event));
    zoomAt(event.shiftKey ? 1 / PROFILE_ZOOM_STEP : PROFILE_ZOOM_STEP, anchor);
  });
  surface.addEventListener("keydown", event => {
    const action = {
      "+": "in",
      "=": "in",
      "-": "out",
      ArrowLeft: "left",
      ArrowRight: "right",
      "0": "reset",
      Home: "reset"
    }[event.key];
    if (!action) return;
    event.preventDefault();
    if (action === "in") zoomAt(PROFILE_ZOOM_STEP);
    if (action === "out") zoomAt(1 / PROFILE_ZOOM_STEP);
    if (action === "left") panBy(-0.25);
    if (action === "right") panBy(0.25);
    if (action === "reset") options.onZoomChange(null);
  });
  chart.addEventListener("wheel", event => {
    const pointer = svgPointerPosition(chart, event, width, height);
    const insidePlot = pointer.x >= margin.left && pointer.x <= width - margin.right &&
      pointer.y >= margin.top && pointer.y <= height - margin.bottom;
    if (!insidePlot || event.deltaY === 0) return;
    event.preventDefault();
    const startingRange = pendingWheelRange || currentRange;
    const anchor = anchorFromPosition(clampX(pointer.x), startingRange);
    pendingWheelRange = zoomProfileRange(
      startingRange,
      profileWheelZoomScale(event.deltaY),
      anchor
    );
    clearTimeout(wheelTimer);
    wheelTimer = setTimeout(() => {
      applyRange(pendingWheelRange);
      pendingWheelRange = null;
    }, 45);
  }, { passive: false });
  controls.forEach(control => {
    control.addEventListener("click", () => {
      const action = control.dataset.profileZoomAction;
      if (action === "in") zoomAt(PROFILE_ZOOM_STEP);
      if (action === "out") zoomAt(1 / PROFILE_ZOOM_STEP);
      if (action === "left") panBy(-0.25);
      if (action === "right") panBy(0.25);
      if (action === "reset") options.onZoomChange(null);
    });
  });
}

function profileChart(seriesRows, sigma, selectedFeature, onPoint, scope, options = {}) {
  const profileNote = '<p class="cv-muted" data-role="profile-note"></p>';
  if (!seriesRows.length) return empty(options.measurementMode === "measured"
    ? "No exported normalized source measurements are available for the selected peptides. Missing records do not establish imputation."
    : "No profiles are available for this selection.") + profileNote;
  const sampleFractions = seriesRows[0].fractions || [];
  if (!sampleFractions.length) return empty("No aligned fractions are available for this selection.") + profileNote;
  const chartId = `profile-${++profileChartSequence}`;
  const exportId = svgExportId("profiles");
  const width = 1200;
  const height = 385;
  const margin = { left: 85, right: 30, top: 56, bottom: 48 };
  const relative = options.abundanceMode === "relative";
  const logScale = options.scaleMode === "log10";
  const showPoints = options.plotStyle !== "line";
  const allSeries = seriesRows.map(row => {
    const smoothed = gaussianSmooth(profileValues(row), row.cleavage_source ? 0 : sigma);
    const maximum = Math.max(0, ...smoothed.filter(Number.isFinite));
    const scaled = relative && maximum > 0 ? smoothed.map(value => value == null ? null : value / maximum) : smoothed;
    return logScale ? scaled.map(value => value == null ? null : Math.log10(Math.max(0, value) + 1)) : scaled;
  });
  const coordinateModel = profileCoordinateModel(seriesRows);
  const plotWidth = width - margin.left - margin.right;
  const mwLogMax = Math.log10(coordinateModel.maxMw);
  const mwLogMin = Math.log10(coordinateModel.minMw);
  const [zoomStart, zoomEnd] = normalizeProfileZoomRange(options.zoomRange);
  const pointPosition = (fraction, index, count) => coordinateModel.mode === "calibrated_mw"
    ? (mwLogMax - Math.log10(optionalFinite(fraction?.calibrated_mw))) / Math.max(1e-12, mwLogMax - mwLogMin)
    : index / Math.max(1, count - 1);
  const pointX = (fraction, index, count) => margin.left +
    (pointPosition(fraction, index, count) - zoomStart) * plotWidth / Math.max(0.02, zoomEnd - zoomStart);
  const mwX = mw => margin.left +
    ((mwLogMax - Math.log10(mw)) / Math.max(1e-12, mwLogMax - mwLogMin) - zoomStart) *
    plotWidth / Math.max(0.02, zoomEnd - zoomStart);
  const visibleValues = allSeries.flatMap((values, rowIndex) => {
    const fractions = seriesRows[rowIndex].fractions || sampleFractions;
    return values.filter((_, index) => {
      const position = pointPosition(fractions[index], index, fractions.length);
      return position >= zoomStart && position <= zoomEnd;
    });
  });
  const maxValue = Math.max(1, ...(visibleValues.length ? visibleValues : allSeries.flat()));
  const y = value => height - margin.bottom - value / maxValue * (height - margin.top - margin.bottom);
  const ticks = Array.from({ length: 5 }, (_, index) => maxValue * index / 4);
  const grid = ticks.map(value => `<line class="cv-gridline" x1="${margin.left}" x2="${width - margin.right}" y1="${y(value)}" y2="${y(value)}"></line><text class="cv-axis-label" x="${margin.left - 8}" y="${y(value) + 4}" text-anchor="end">${escapeHTML(formatNumber(value))}</text>`).join("");
  const overlay = selectedFeature ? (() => {
    const left = finite(selectedFeature.left_pp, finite(selectedFeature.left_fraction, 1));
    const right = finite(selectedFeature.right_pp, finite(selectedFeature.right_fraction, left));
    const apex = finite(selectedFeature.apex, left);
    const fractionToIndex = value => sampleFractions.reduce((bestIndex, row, index) =>
      Math.abs(finite(row.fraction_order) - value) < Math.abs(finite(sampleFractions[bestIndex]?.fraction_order) - value) ? index : bestIndex,
    0);
    const leftIndex = fractionToIndex(left);
    const rightIndex = fractionToIndex(right);
    const apexIndex = fractionToIndex(apex);
    const leftX = pointX(sampleFractions[leftIndex], leftIndex, sampleFractions.length);
    const rightX = pointX(sampleFractions[rightIndex], rightIndex, sampleFractions.length);
    const apexX = pointX(sampleFractions[apexIndex], apexIndex, sampleFractions.length);
    return `<rect class="cv-feature-overlay" x="${Math.min(leftX, rightX)}" y="${margin.top}" width="${Math.max(2, Math.abs(rightX - leftX))}" height="${height - margin.top - margin.bottom}"></rect><line class="cv-feature-apex" x1="${apexX}" x2="${apexX}" y1="${margin.top}" y2="${height - margin.bottom}"></line>`;
  })() : "";
  const evidenceSelections = [];
  const series = seriesRows.map((row, rowIndex) => {
    const values = allSeries[rowIndex];
    const rowFractions = row.fractions || sampleFractions;
    const segments = [];
    let currentSegment = [];
    let priorFraction = null;
    values.forEach((value, index) => {
      const column = rowFractions[index]?.source_profile_columns?.[0];
      const nativeFraction = row.cleavage_native_fractions?.[column];
      if (nativeFraction != null && priorFraction != null && Math.abs(nativeFraction - priorFraction) > 1 && currentSegment.length) {
        segments.push(currentSegment.join(" "));
        currentSegment = [];
      }
      priorFraction = nativeFraction;
      if (value == null) {
        if (currentSegment.length) segments.push(currentSegment.join(" "));
        currentSegment = [];
      } else {
        currentSegment.push(`${pointX(rowFractions[index], index, rowFractions.length)},${y(value)}`);
      }
    });
    if (currentSegment.length) segments.push(currentSegment.join(" "));
    const color = traceColor(row, rowIndex, options);
    const dash = PROFILE_DASHES[row.style_index] || "";
    const semi = peptideIsSemiSpecific(row);
    const side = peptideSemiSide(row);
    const hasMeasurementRecords = Object.keys(row.peptide_measurement_records || {}).length > 0;
    const markers = values.map((value, index) => {
      if (value == null) return "";
      const cx = pointX(rowFractions[index], index, rowFractions.length), cy = y(value);
      const sourceColumn = stringValues(rowFractions[index]?.source_profile_columns)[0] || rowFractions[index]?.profile_column || "";
      const measurement = peptidePointMeasurement(row, rowFractions[index]);
      const title = `${profileHoverLabel(row)}; ${sourceColumn}; abundance ${formatNumber(value)}${semi ? `; semi-specific ${side || "end"}` : ""}${measurement ? `; ${measurement.text}` : ""}`;
      const measurementStyle = measurement && hasMeasurementRecords
        ? ` data-source-support="${measurement.status}" style="fill:${measurement.measured ? color : "var(--cv-bg)"};fill-opacity:${measurement.status === "partial" ? 0.35 : 1};stroke:${color};stroke-opacity:${measurement.measured ? 1 : 0.45}"`
        : measurement ? ' data-source-support="unknown"' : "";
      const selection = profilePointEvidenceSelection(row, rowFractions[index]);
      const selectionIndex = evidenceSelections.push(selection) - 1;
      const selectable = options.evidenceEnabled !== false && selection.entityKeys.length && selection.profileColumns.length;
      const data = selectable
        ? ` data-profile-hover="${escapeHTML(title)}" data-evidence-point="${selectionIndex}" role="button" tabindex="0" aria-label="${escapeHTML(`Peptide evidence for ${selection.label}, fraction ${selection.fraction}`)}"`
        : "";
      const isolated = !Number.isFinite(values[index - 1]) && !Number.isFinite(values[index + 1]);
      const pointClass = showPoints || isolated ? "cv-point" : "cv-point cv-point-hidden";
      if (semi && side === "N") return `<path class="${pointClass} cv-semi-point"${data}${measurementStyle} d="M ${cx} ${cy - 5} L ${cx + 5} ${cy + 4} L ${cx - 5} ${cy + 4} Z" fill="var(--cv-bg)" stroke="${color}"><title>${escapeHTML(title)}</title></path>`;
      if (semi && side === "C") return `<rect class="${pointClass} cv-semi-point"${data}${measurementStyle} x="${cx - 4}" y="${cy - 4}" width="8" height="8" fill="var(--cv-bg)" stroke="${color}"><title>${escapeHTML(title)}</title></rect>`;
      if (semi) return `<path class="${pointClass} cv-semi-point"${data}${measurementStyle} d="M ${cx} ${cy - 5} L ${cx + 5} ${cy} L ${cx} ${cy + 5} L ${cx - 5} ${cy} Z" fill="var(--cv-bg)" stroke="${color}"><title>${escapeHTML(title)}</title></path>`;
      return `<circle class="${pointClass}"${data}${measurementStyle} cx="${cx}" cy="${cy}" r="${showPoints ? 3.4 : 5}" fill="${color}"><title>${escapeHTML(title)}</title></circle>`;
    }).join("");
    const hoverLabel = profileHoverLabel(row);
    const lines = segments.map(points => `<polyline class="cv-series ${semi ? "cv-semi-series" : ""}" data-profile-hover="${escapeHTML(hoverLabel)}" style="pointer-events:stroke" stroke="${color}" stroke-dasharray="${dash}" points="${points}"><title>${escapeHTML(hoverLabel)}</title></polyline>`).join("");
    return lines + markers;
  }).join("");
  const xLabels = coordinateModel.distinctCalibrations ? "" : sampleFractions.map((row, index) =>
    index % Math.max(1, Math.ceil(sampleFractions.length / 16)) === 0 &&
      pointX(row, index, sampleFractions.length) >= margin.left &&
      pointX(row, index, sampleFractions.length) <= width - margin.right
      ? `<text class="cv-axis-label" x="${pointX(row, index, sampleFractions.length)}" y="${height - 22}" text-anchor="middle">${escapeHTML(row.original_fraction ?? row.fraction_order)}</text>`
      : ""
  ).join("");
  const mwLabels = coordinateModel.tickValues.map(mw => {
    const position = mwX(mw);
    if (position < margin.left || position > width - margin.right) return "";
    return `<line class="cv-axis" x1="${position}" x2="${position}" y1="${margin.top}" y2="${margin.top - 5}"></line><text class="cv-axis-label cv-mw-label" x="${position}" y="${margin.top - 10}" text-anchor="middle">${escapeHTML(formatNumber(mw, 4))}</text>`;
  }).join("");
  const hasMW = coordinateModel.mode === "calibrated_mw";
  const peptideMode = seriesRows.every(row => row.entity_type === "peptide");
  const legend = peptideMode ? "" : seriesRows.slice(0, 24).map((row, index) => {
    const color = traceColor(row, index, options);
    const dash = PROFILE_DASHES[row.style_index] || "";
    const status = row.entity_type === "peptide" ? peptideHasPhospho(row) ? " · phospho" : peptideIsSemiSpecific(row) ? ` · ${peptideSemiSide(row) || "semi"}-semi` : "" : "";
    return `<span class="cv-badge"><svg class="cv-line-key" viewBox="0 0 24 8" aria-hidden="true"><line x1="1" x2="23" y1="4" y2="4" stroke="${color}" stroke-width="2.5" stroke-dasharray="${dash}"></line></svg> ${escapeHTML(row.display_label || entityLabel(row))}${escapeHTML(status)}</span>`;
  }).join("");
  const yLabel = relative ? "Relative abundance" : logScale ? "log10(abundance + 1)" : options.abundanceMode === "raw" ? "Raw abundance" : options.abundanceMode === "normalized" ? "Normalized abundance" : "Abundance";
  const mwTitle = coordinateModel.distinctCalibrations ? "Apparent MW (kDa; lane-specific calibration)" : "Apparent MW (kDa)";
  const fractionTitle = coordinateModel.distinctCalibrations ? "Condition-specific fraction (hover for source fraction)" : "Fraction";
  const topAxis = hasMW ? `<line class="cv-axis cv-mw-axis" x1="${margin.left}" x2="${width - margin.right}" y1="${margin.top}" y2="${margin.top}"></line>${mwLabels}<text class="cv-axis-title" x="${width / 2}" y="14" text-anchor="middle">${mwTitle}</text>` : "";
  const zoomed = zoomStart > 0.001 || zoomEnd < 0.999;
  const zoomWidth = zoomEnd - zoomStart;
  const zoomLabel = `${(1 / zoomWidth).toFixed(1)}x zoom, ${Math.round(zoomStart * 100)}-${Math.round(zoomEnd * 100)}% of the profile`;
  const canZoomIn = zoomWidth > PROFILE_MIN_ZOOM_WIDTH + 0.001;
  const canPanLeft = zoomStart > 0.001;
  const canPanRight = zoomEnd < 0.999;
  const clipId = `${chartId}-clip`;
  const measurementNote = options.measurementMode === "measured"
    ? "Normalized source measurements only; condition means average available measurements, with source-fraction contributors shown on hover. Missing records remain gaps. No smoothing is applied. Measurements are not proof of direct MS/MS identification."
    : options.measurementMode === "support"
      ? "Filled markers: source measurement; translucent: partial source support; hollow: no supported source record. Legacy traces without any records retain their marker style and have unknown source support. Missing records do not establish imputation."
      : "";
  const controls = `${measurementNote ? `<p class="cv-muted" data-peptide-measurement-note>${escapeHTML(measurementNote)}</p>` : ""}<div class="cv-profile-legend">${legend}</div><div data-profile-hover-readout role="status" class="cv-muted">Hover over a trace or point to identify its protein and peptide.</div><div class="cv-profile-zoom-controls"><span class="cv-profile-zoom-help"><strong>Zoom:</strong> drag across a region, scroll over the plot, or double-click. <strong>Pan:</strong> zoom first, then use Pan left/right, Shift+drag horizontally, or focus the plot and press Left/Right Arrow. Shift+double-click or Zoom out widens the view.</span><strong>${escapeHTML(zoomLabel)}</strong><div class="cv-profile-zoom-buttons"><button type="button" data-profile-zoom-chart="${chartId}" data-profile-zoom-action="left"${canPanLeft ? "" : " disabled"} aria-label="Pan profile left">Pan left</button><button type="button" data-profile-zoom-chart="${chartId}" data-profile-zoom-action="out"${zoomed ? "" : " disabled"} aria-label="Zoom profile out">Zoom out</button><button type="button" data-profile-zoom-chart="${chartId}" data-profile-zoom-action="in"${canZoomIn ? "" : " disabled"} aria-label="Zoom profile in">Zoom in</button><button type="button" data-profile-zoom-chart="${chartId}" data-profile-zoom-action="right"${canPanRight ? "" : " disabled"} aria-label="Pan profile right">Pan right</button><button type="button" data-profile-zoom-chart="${chartId}" data-profile-zoom-action="reset"${zoomed ? "" : " disabled"}>Reset view</button></div>${svgExportButton(exportId, "complexome-profiles.svg")}</div>`;
  const html = `<div class="cv-chart"><svg data-svg-export-id="${exportId}" data-profile-chart="${chartId}" viewBox="0 0 ${width} ${height}" role="img" aria-label="Co-elution profiles"><defs><clipPath id="${clipId}"><rect x="${margin.left}" y="${margin.top}" width="${plotWidth}" height="${height - margin.top - margin.bottom}"></rect></clipPath></defs><line class="cv-axis" x1="${margin.left}" x2="${width - margin.right}" y1="${height - margin.bottom}" y2="${height - margin.bottom}"></line><line class="cv-axis" x1="${margin.left}" x2="${margin.left}" y1="${margin.top}" y2="${height - margin.bottom}"></line>${topAxis}${grid}<rect class="cv-profile-zoom-surface" data-profile-zoom-surface="${chartId}" x="${margin.left}" y="${margin.top}" width="${plotWidth}" height="${height - margin.top - margin.bottom}" tabindex="0" role="group" aria-label="Interactive profile plot. Drag to select a zoom region. After zooming, hold Shift while dragging to pan; use the mouse wheel or double-click to zoom; use Left and Right Arrow keys to pan."></rect><g clip-path="url(#${clipId})">${overlay}${series}</g><rect class="cv-profile-zoom-selection" data-profile-zoom-selection="${chartId}" y="${margin.top}" height="${height - margin.top - margin.bottom}" hidden></rect>${xLabels}<text class="cv-axis-title" x="${width / 2}" y="${height - 4}" text-anchor="middle">${escapeHTML(fractionTitle)}</text><text class="cv-axis-title" transform="translate(16 ${height / 2}) rotate(-90)" text-anchor="middle">${escapeHTML(yLabel)}</text></svg></div>
    <div class="cv-profile-footer">
      ${profileNote}
      ${controls}
    </div>`;
  queueMicrotask(() => {
    const chart = scope.querySelector(`[data-profile-chart="${chartId}"]`);
    if (!chart) return;
    const hoverReadout = scope.querySelector("[data-profile-hover-readout]");
    chart.querySelectorAll("[data-profile-hover]").forEach(target => {
      const show = () => { if (hoverReadout) hoverReadout.textContent = target.dataset.profileHover; };
      target.addEventListener("pointerenter", show);
      target.addEventListener("focus", show);
    });
    const selectEvidencePoint = target => {
      const point = target?.closest?.("[data-evidence-point]");
      if (!point || !chart.contains(point)) return false;
      const selection = evidenceSelections[finite(point.dataset.evidencePoint, -1)];
      if (!selection) return false;
      onPoint(selection);
      return true;
    };
    chart.addEventListener("click", event => {
      if (selectEvidencePoint(event.target)) event.stopPropagation();
    });
    chart.addEventListener("keydown", event => {
      if (!["Enter", " "].includes(event.key)) return;
      if (!selectEvidencePoint(event.target)) return;
      event.preventDefault();
      event.stopPropagation();
    });
    bindProfileZoom(chart, scope, chartId, { width, height, margin, plotWidth, zoomStart, zoomEnd }, options);
  });
  return html;
}

function evidenceRowMatchesSelection(row, selection) {
  const entityKey = String(row?.entity_key || row?.profile_id || "");
  if (!selection.entityKeys.includes(entityKey)) return false;
  const profileColumn = String(row?.profile_column || "");
  if (profileColumn) return selection.profileColumns.includes(profileColumn);
  const profileIndex = String(row?.profile_index ?? "");
  return Boolean(profileIndex) && selection.profileColumns.some(column => String(column).split("|").pop() === profileIndex);
}

export function evidenceRowsForSelection(rows, selection) {
  return rows.filter(row => evidenceRowMatchesSelection(row, selection));
}

export async function loadProfilePointEvidence(client, selection) {
  const load = async entityKeys => {
    const loaded = await Promise.all(entityKeys.map(async entityKey => {
      const [stats, evidence] = await Promise.all([
        client.loadShard("point_stat_shards", entityKey),
        client.loadShard("evidence_shards", entityKey)
      ]);
      const sourceSelection = { ...selection, entityKeys: [entityKey] };
      return {
        stats: evidenceRowsForSelection(stats, sourceSelection),
        evidence: evidenceRowsForSelection(evidence, sourceSelection)
      };
    }));
    return {
      stats: loaded.flatMap(item => item.stats),
      evidence: loaded.flatMap(item => item.evidence),
      selection: { ...selection, entityKeys }
    };
  };
  const primary = await load(selection.entityKeys);
  if (primary.evidence.length || !selection.fallbackEntityKeys?.length) return primary;
  // Legacy protein-level exports can share a profile ID with the parent
  // protein. Their evidence was stored under that parent's entity key.
  const fallback = await load(selection.fallbackEntityKeys);
  return fallback.evidence.length ? fallback : primary;
}

function evidenceVisualization(stats, evidence, selection) {
  const matchingStats = evidenceRowsForSelection(stats, selection);
  const matchingEvidence = evidenceRowsForSelection(evidence, selection)
    .sort((a, b) => String(a.profile_column || "").localeCompare(String(b.profile_column || "")) || String(a.modified_sequence || a.peptide_sequence || a.peptide_id || "").localeCompare(String(b.modified_sequence || b.peptide_sequence || b.peptide_id || "")));
  const exportId = svgExportId("peptide-evidence");
  const mw = Number.isFinite(selection.calibratedMw) ? `; ${formatNumber(selection.calibratedMw, 4)} kDa` : "";
  const sourceLabel = selection.profileColumns.length === 1
    ? selection.profileColumns[0]
    : `${selection.profileColumns.length} source fractions`;
  const identified = matchingStats.reduce((sum, row) => sum + finite(row.n_identified_peptides), 0);
  const rawTotal = matchingStats.reduce((sum, row) => sum + finite(row.raw_intensity), 0);
  const normalizedTotal = matchingStats.reduce((sum, row) => sum + finite(row.normalized_intensity), 0);
  if (!matchingEvidence.length) {
    return `<div class="cv-card cv-evidence-panel"><div class="cv-evidence-head"><h3>Peptide evidence</h3><span>${escapeHTML(`${selection.label}; fraction ${selection.fraction}${mw}`)}</span></div><p class="cv-muted">${matchingStats.length ? `${formatNumber(identified)} identified peptides; raw ${formatNumber(rawTotal)}; normalized ${formatNumber(normalizedTotal)}.` : "Point statistics unavailable."}</p>${empty("No peptide-level evidence was exported for this profile point.")}</div>`;
  }
  const displayRows = matchingEvidence.slice(0, 400);
  const layers = [
    { key: "raw_intensity", label: "Before normalization", color: "#b98224", offset: -5 },
    { key: "normalized_intensity", label: "After normalization", color: "#2d6f98", offset: 5 }
  ];
  const positive = displayRows.flatMap(row => layers.map(layer => optionalFinite(row[layer.key]))).filter(value => Number.isFinite(value) && value > 0);
  let chart = empty("No positive peptide intensity values are available for this profile point.");
  if (positive.length) {
    const width = Math.max(900, Math.min(20000, 100 + displayRows.length * 34));
    const height = 330, left = 68, right = 22, top = 46, bottom = 102;
    const logs = positive.map(value => Math.log10(Math.max(value, 1)));
    const observedMin = Math.min(...logs), observedMax = Math.max(...logs);
    const observedRange = Math.max(0.25, observedMax - observedMin);
    const yMin = Math.max(0, observedMin - observedRange * 0.12);
    const yMax = observedMax + observedRange * 0.12;
    const x = index => left + ((index + 0.5) / Math.max(1, displayRows.length)) * (width - left - right);
    const y = value => top + (1 - (Math.log10(Math.max(value, 1)) - yMin) / Math.max(0.1, yMax - yMin)) * (height - top - bottom);
    const grid = Array.from({ length: 5 }, (_, index) => {
      const yValue = top + index * (height - top - bottom) / 4;
      const tick = yMax - (yMax - yMin) * index / 4;
      return `<line class="cv-gridline" x1="${left}" x2="${width - right}" y1="${yValue}" y2="${yValue}"></line><text class="cv-axis-label" x="${left - 8}" y="${yValue + 4}" text-anchor="end">${tick.toFixed(1)}</text>`;
    }).join("");
    const legend = layers.map((layer, index) => `<circle cx="${width - 258 + index * 132}" cy="18" r="4" fill="${layer.color}"></circle><text class="cv-axis-label" x="${width - 248 + index * 132}" y="22">${layer.label}</text>`).join("");
    const marks = displayRows.map((row, index) => {
      const peptide = row.modified_sequence || row.peptide_sequence || row.peptide_id || "";
      const profile = row.profile_column || row.profile_index || "";
      const label = `<text class="cv-axis-label cv-evidence-x-label" x="${x(index)}" y="${height - bottom + 12}" transform="rotate(55 ${x(index)} ${height - bottom + 12})">${escapeHTML(peptide)}</text>`;
      const points = layers.map(layer => {
        const intensity = optionalFinite(row[layer.key]);
        if (!Number.isFinite(intensity) || intensity <= 0) return "";
        return `<circle class="cv-evidence-point" cx="${x(index) + layer.offset}" cy="${y(intensity)}" r="3.3" fill="${layer.color}"><title>${escapeHTML(`${peptide}; ${profile}; ${layer.label}: ${formatNumber(intensity, 5)}; q-value ${formatNumber(row.q_value, 4)}`)}</title></circle>`;
      }).join("");
      return `${label}${points}`;
    }).join("");
    chart = `<div class="cv-figure-toolbar">${svgExportButton(exportId, "complexome-peptide-evidence.svg")}</div><div class="cv-evidence-chart"><svg data-svg-export-id="${exportId}" viewBox="0 0 ${width} ${height}" style="width:${width}px" role="img" aria-label="Raw and normalized peptide evidence for the selected profile point">${grid}${legend}<line class="cv-axis" x1="${left}" x2="${width - right}" y1="${height - bottom}" y2="${height - bottom}"></line><text class="cv-axis-title" transform="translate(16 ${top + (height - top - bottom) / 2}) rotate(-90)" text-anchor="middle">log10 intensity</text>${marks}</svg></div>`;
  }
  const omitted = matchingEvidence.length - displayRows.length;
  const rows = displayRows.map(row => `<tr><td>${escapeHTML(row.profile_column || row.profile_index || "")}</td><td>${escapeHTML(row.modified_sequence || row.peptide_id)}</td><td>${escapeHTML(row.peptide_sequence)}</td><td>${escapeHTML(row.ptm_annotation || row.modification_class || "")}</td><td>${formatNumber(row.raw_intensity)}</td><td>${formatNumber(row.normalized_intensity)}</td><td>${formatNumber(row.q_value)}</td></tr>`).join("");
  return `<div class="cv-card cv-evidence-panel"><div class="cv-evidence-head"><h3>Peptide evidence</h3><span>${escapeHTML(`${selection.label}; fraction ${selection.fraction}${mw}; ${sourceLabel}`)}</span></div><p class="cv-muted">${matchingStats.length ? `${formatNumber(identified)} identified peptide observations; raw ${formatNumber(rawTotal)}; normalized ${formatNumber(normalizedTotal)}.` : `${matchingEvidence.length} exported evidence rows.`}${omitted > 0 ? ` Plot and table show the first ${displayRows.length}; ${omitted} additional rows are omitted.` : ""}</p>${chart}<div class="cv-table-wrap cv-evidence-table-wrap"><table class="cv-evidence-table"><thead><tr><th>Source fraction</th><th>Modified peptide</th><th>Peptide</th><th>PTM</th><th>Raw intensity</th><th>Normalized</th><th>q-value</th></tr></thead><tbody>${rows}</tbody></table></div></div>`;
}

function splitProteoformIds(value) {
  return String(value || "").split(/[;,|]/).map(item => item.trim()).filter(Boolean);
}

function assignPeptideLanes(rows) {
  const lanes = [];
  return [...rows]
    .sort((a, b) => finite(a.start) - finite(b.start) || finite(a.end) - finite(b.end))
    .map(row => {
      const start = finite(row.start);
      const end = Math.max(start, finite(row.end, start));
      let lane = lanes.findIndex(lastEnd => start > lastEnd + 2);
      if (lane < 0) {
        lane = lanes.length;
        lanes.push(end);
      } else {
        lanes[lane] = end;
      }
      return { ...row, lane };
    });
}

// Some historical exports put the entire peptide summary on every site.
function siteAnnotation(site) {
  const terms = String(site.annotation || "").split(/;\s*/);
  if (terms.length === 1 || site.source === "reference") return [site.annotation, site.ptm_class, site.site_label].join(" ");
  const label = String(site.site_label || "").toLowerCase();
  return terms.filter(term => term.toLowerCase().split(/\s+/).includes(label)).join(" ");
}

function matchesUnimod(text, id) {
  const accessions = [...String(text).matchAll(/unimod\s*:\s*(\d+)/gi)];
  if (accessions.length) return accessions.some(match => match[1] === String(id));
  const names = { 1: /acetyl/i, 4: /carbamidomethyl/i, 7: /deamid/i,
    21: /phosph/i, 35: /oxid/i, 122: /formyl/i };
  return names[id]?.test(text) || false;
}

function ptmMarkClass(site) {
  const text = siteAnnotation(site);
  if (matchesUnimod(text, 21)) return "phospho";
  if (matchesUnimod(text, 122)) return "formyl";
  return "generic";
}

function peptideMapGroupStatus(group, profileContext) {
  if (group.rows.every(row => row.cleavage_source)) return "Measured peptide";
  if (!group.proteoform || group.proteoform === "unassigned" || /_0$/.test(group.proteoform)) return "Unassigned/outlier peptides";
  if (group.proteoform === group.rows[0]?.protein_id) return "Protein assignment";
  if (!profileContext) return "";
  if (!group.condition) return "Exported assignment";
  const fractions = (profileContext.fractions || [])
    .map((fraction, index) => ({ ...fraction, value_index: finite(fraction.value_index, index) }))
    .filter(fraction => (fraction.condition || fraction.sample) === group.condition);
  const retained = (profileContext.profiles || []).some(row => {
    if (row.entity_type !== "proteoform" || String(row.proteoform_id || row.entity_id || "") !== group.proteoform) return false;
    const values = profileValues(row);
    return fractions.some((fraction, index) => Number.isFinite(values[finite(fraction.value_index, index)]));
  });
  return retained ? "Retained group" : "Candidate assignment";
}

export function peptideMap(peptides, sites, zoom = 1, conditionCalls = [], conditionOrder = [], profileContext = null) {
  const exportId = svgExportId("peptide-map");
  const proteinSequence = String(peptides.find(row => String(row.protein_sequence || "").length)?.protein_sequence || "").replace(/\s+/g, "").toUpperCase();
  const declaredLengths = peptides
    .map(row => finite(row.protein_length, 0))
    .filter(length => length >= 1);
  const inferredLength = Math.max(
    1,
    proteinSequence.length,
    ...peptides.map(row => finite(row.end, 1)),
    ...sites.map(row => finite(row.site_position, 1))
  );
  // A declared protein length defines the drawable sequence frame. Invalid
  // peptide/PTM coordinates are clipped to that frame rather than extending it.
  const proteinLength = declaredLengths.length ? Math.max(...declaredLengths) : inferredLength;
  const width = Math.max(900, Math.min(20000, proteinLength * 8 * zoom));
  const fitZoom = Math.max(MAP_MIN_ZOOM, Math.min(1, 900 / Math.max(1, proteinLength * 8)));
  const left = 150;
  const trackWidth = width - left - 30;
  const x = position => left + Math.max(0, finite(position, 1) - 1) / Math.max(1, proteinLength - 1) * trackWidth;
  let mappedRows = peptides.filter(row => Number.isFinite(Number(row.start)) && Number.isFinite(Number(row.end)));
  mappedRows = mappedRows.flatMap(row => {
    const explicitCondition = String(row.condition || "").trim();
    if (explicitCondition) return [{ ...row, condition: explicitCondition }];
    const sourceConditions = [...new Set(String(row.source_conditions || "")
      .split(";")
      .map(condition => condition.trim())
      .filter(Boolean))];
    return sourceConditions.length
      ? sourceConditions.map(condition => ({ ...row, condition }))
      : [row];
  });
  const hasPeptideCondition = mappedRows.some(row => String(row.condition || "").trim());
  if (!hasPeptideCondition && conditionCalls.length) {
    const formCalls = [];
    const seenCalls = new Set();
    conditionCalls.forEach(call => {
      splitProteoformIds(call.proteoform_id || call.proteoform_ids || call.entity_id).forEach(form => {
        const key = `${call.condition}||${form}`;
        if (seenCalls.has(key)) return;
        seenCalls.add(key);
        formCalls.push({ ...call, form });
      });
    });
    const sourceRows = mappedRows;
    const expandedRows = formCalls.flatMap(call => sourceRows
      .filter(row => String(row.proteoform_id || "") === call.form)
      .map(row => ({ ...row, condition: call.condition, called_feature_id: call.condition_feature_id || call.feature_id })));
    mappedRows = expandedRows.length ? expandedRows : sourceRows;
  }
  const conditions = [...new Set(mappedRows.map(row => row.condition).filter(Boolean))];
  const orderedConditions = [
    ...conditionOrder.filter(condition => conditions.includes(condition)),
    ...conditions.filter(condition => !conditionOrder.includes(condition)).sort()
  ];
  const groupKey = row => `${row.condition || ""}||${row.proteoform_id || (row.cleavage_source ? "Source measurements" : "unassigned")}`;
  const groupKeys = [...new Set(mappedRows.map(groupKey))].sort((a, b) => {
    const [conditionA, formA] = a.split("||"), [conditionB, formB] = b.split("||");
    const conditionDelta = (orderedConditions.indexOf(conditionA) + 1 || 999) - (orderedConditions.indexOf(conditionB) + 1 || 999);
    return formA.localeCompare(formB, undefined, { numeric: true }) || conditionDelta;
  });
  const groups = groupKeys.map(key => {
    const [condition, proteoform] = key.split("||");
    const rows = assignPeptideLanes(mappedRows.filter(row => groupKey(row) === key).slice(0, 700));
    return { condition, proteoform, rows, laneCount: Math.max(1, ...rows.map(row => row.lane + 1)) };
  });
  if (!groups.length) return empty("No positioned peptide rows are available for this protein.");
  let cursor = 42;
  groups.forEach(group => {
    group.top = cursor;
    group.height = 34 + group.laneCount * 18;
    cursor += group.height + 12;
  });
  const referenceTop = cursor + 34;
  const height = referenceTop + 88;
  const highlights = profileContext?.highlights;
  const visibleSites = sites.filter(site => {
    if (highlights && !profileContext.showAllPtms &&
        !highlights.unimod_ids.some(id => matchesUnimod(siteAnnotation(site), id))) return false;
    const position = finite(site.site_position, NaN);
    return Number.isFinite(position) && position >= 1 && position <= proteinLength;
  });
  const identifiedSites = visibleSites.filter(site => String(site.source || "").toLowerCase() !== "reference");
  const groupHtml = groups.map((group, groupIndex) => {
    const label = [group.proteoform, group.condition, peptideMapGroupStatus(group, profileContext)].filter(Boolean).join(" · ");
    const groupSites = conditionEvidenceRows(identifiedSites, group.condition);
    const tracks = group.rows.map(row => {
      const top = group.top + 26 + row.lane * 18;
      const peptideStart = Math.max(1, Math.min(proteinLength, finite(row.start, 1)));
      const peptideEnd = Math.max(peptideStart, Math.min(proteinLength, finite(row.end, peptideStart)));
      const start = x(peptideStart);
      const end = x(peptideEnd);
      const semi = peptideIsSemiSpecific(row);
      const side = peptideSemiSide(row);
      const semiLabel = semi ? `Semi-specific ${side || "end"}` : "";
      const terminer = row.terminer_feature_type ? `TermineR: ${row.terminer_feature_type}` : "";
      const key = mappedPeptideProfileKey(row);
      const selectable = profileContext?.shortlistCandidates?.has(key);
      const selected = selectable && profileContext.shortlistedPeptides.has(key);
      const title = [
        row.modified_sequence || row.peptide_sequence || row.peptide_id,
        `${peptideStart}-${peptideEnd}`,
        semiLabel,
        terminer,
        profileContext?.shortlistCandidates && !selectable
          ? "No exported peptide profile" : ""
      ].filter(Boolean).join("; ");
      const hue = (205 + groupIndex * 47) % 360;
      const slash = semi && highlights?.semi_specific !== false ? `<span class="cv-semi-slash cv-semi-${side.toLowerCase() || "unknown"}" aria-hidden="true"></span>` : "";
      const marks = groupSites.filter(site => {
        const positioned = finite(site.site_position) >= peptideStart && finite(site.site_position) <= peptideEnd;
        const siteSequence = String(site.modified_sequence || "").trim();
        const rowSequence = String(row.modified_sequence || row.peptide_id || "").trim();
        return positioned && (!siteSequence || !rowSequence || siteSequence === rowSequence);
      }).map(site => {
        const markClass = ptmMarkClass(site);
        const markLeft = Math.max(0, Math.min(Math.max(0, end - start), x(site.site_position) - start));
        const markTitle = `Identified ${site.ptm_class || "PTM"} at ${site.site_label || site.site_position}`;
        return `<span class="cv-peptide-ptm-mark cv-ptm-${markClass}" style="left:${markLeft}px" title="${escapeHTML(markTitle)}"></span>`;
      }).join("");
      const control = selectable ? `role="button" tabindex="0" data-shortlist-key="${escapeHTML(key)}"` : "";
      return `<div class="cv-peptide-track ${semi && highlights?.semi_specific !== false ? "cv-semi-specific" : ""}${selected ? " is-shortlisted" : ""}" ${control} style="--cv-peptide-color:hsl(${hue} 54% 46%);left:${start}px;top:${top}px;width:${Math.max(1, end - start)}px" aria-label="${escapeHTML(title)}" title="${escapeHTML(title)}">${slash}${marks}</div>`;
    }).join("");
    return `<div class="cv-map-band ${groupIndex % 2 ? "cv-map-band-alt" : ""}" style="left:4px;top:${group.top - 5}px;width:${width - 8}px;height:${group.height}px"></div><div class="cv-map-label cv-map-group-label" style="left:8px;top:${group.top}px" title="${escapeHTML(label)}">${escapeHTML(label)}</div><div class="cv-protein-track" style="left:${left}px;top:${group.top + 17}px;width:${trackWidth}px"></div>${tracks}`;
  }).join("");
  const identifiedKeys = new Set(identifiedSites.map(site => `${Math.round(finite(site.site_position))}|${ptmMarkClass(site)}`));
  const referenceOnlySites = visibleSites.filter(site => String(site.source || "").toLowerCase() === "reference" && !identifiedKeys.has(`${Math.round(finite(site.site_position))}|${ptmMarkClass(site)}`));
  const referenceMarks = referenceOnlySites.map(site => {
    const markClass = ptmMarkClass(site);
    const title = `Reference-only ${site.ptm_class || "PTM"} at ${site.site_label || site.site_position}`;
    return `<span class="cv-reference-ptm-mark cv-ptm-${markClass}" style="left:${x(site.site_position)}px;top:${referenceTop - 17}px" title="${escapeHTML(title)}"></span>`;
  }).join("");
  const residueWidth = trackWidth / proteinLength;
  let sequenceLetters;
  if (!proteinSequence) {
    sequenceLetters = `<span class="cv-sequence-unavailable">Reference sequence unavailable in this export</span>`;
  } else if (residueWidth >= 4) {
    sequenceLetters = [...proteinSequence.slice(0, proteinLength)]
      .map((aminoAcid, index) => `<span title="${aminoAcid}${index + 1}">${escapeHTML(aminoAcid)}</span>`)
      .join("");
  } else {
    sequenceLetters = `<span class="cv-sequence-unavailable">Full ${formatNumber(proteinLength)} aa sequence at overview scale - increase Map scale to inspect residues</span>`;
  }
  const referenceSequence = `<div class="cv-map-label cv-reference-label" style="left:8px;top:${referenceTop + 2}px">Reference protein</div><div class="cv-reference-sequence" style="left:${left}px;top:${referenceTop}px;width:${trackWidth}px">${sequenceLetters}</div>${referenceMarks}`;
  const referenceSiteCount = referenceOnlySites.length;
  const identifiedSiteCount = identifiedSites.length;
  const tickCount = Math.min(12, Math.max(2, Math.ceil(proteinLength / 100)));
  const sequenceTicks = Array.from({ length: tickCount + 1 }, (_, index) => {
    const position = Math.max(1, Math.round(1 + index * (proteinLength - 1) / tickCount));
    return `<div class="cv-map-tick" style="left:${x(position)}px;top:30px;height:${Math.max(20, referenceTop + 16)}px"></div><div class="cv-map-label cv-map-tick-label" style="left:${x(position) - 12}px;top:${referenceTop + 35}px">${position}</div>`;
  }).join("");
  const classes = new Set(visibleSites.map(ptmMarkClass));
  const legend = [["phospho", "Phospho lollipop"], ["formyl", "Formyl lollipop"], ["generic", "Other PTM"]]
    .filter(([kind]) => classes.has(kind))
    .map(([kind, label]) => `<span><i class="cv-ptm-key cv-${kind}-key"></i> ${label}</span>`).join("");
  const assignmentHelp = profileContext ? " Lane labels distinguish retained groups, candidate assignments and unassigned peptides." : "";
  const shortlistHelp = profileContext?.shortlistCandidates?.size
    ? " Double-click a peptide, or focus it and press Enter, to shortlist its trace in Profiles and Conditions." : "";
  return `<div class="cv-figure-toolbar">${svgExportButton(exportId, "complexome-peptide-map.svg")}</div><div class="cv-map-legend">${legend}<span>${identifiedSiteCount} identified marks on peptide tracks</span><span>${referenceSiteCount} reference-only marks on the sequence</span></div><p class="cv-muted cv-map-help">Peptide lanes follow exported peptide-group assignments.${assignmentHelp} Identified PTMs mark the peptides carrying them. Reference-only annotations appear on the amino-acid sequence.${shortlistHelp}</p><div class="cv-map-wrap"><div class="cv-peptide-map" data-svg-export-id="${exportId}" data-svg-export-kind="peptide-map" data-map-fit-zoom="${fitZoom}" style="width:${width}px;height:${height}px">${sequenceTicks}${groupHtml}${referenceSequence}<div class="cv-map-label" style="left:${width - 52}px;top:${referenceTop + 35}px">aa</div></div></div>`;
}

const NETWORK_NODE_COLORS = {
  proteoform_specific: "#d9485f",
  shared_proteoform: "#805ad5",
  single_proteoform: "#2f9e44",
  protein_level: "#2f9e44",
  cleavage: "#555555"
};

function networkNodeCategory(node) {
  const value = String(node?.node_feature_class || node?.node_feature_type || "protein_level").toLowerCase();
  if (value === "cleavage") return "cleavage";
  if (value.includes("shared")) return "shared_proteoform";
  if (value.includes("proteoform_specific") || value === "proteoform") return "proteoform_specific";
  if (value.includes("single")) return "single_proteoform";
  return "protein_level";
}

function networkNodeCategoryLabel(category) {
  if (category === "cleavage") return "Cleavage peptide migration peak";
  if (category === "proteoform_specific") return "Proteoform-specific feature";
  if (category === "shared_proteoform") return "Feature shared by proteoforms";
  if (category === "single_proteoform") return "Single-proteoform protein feature";
  return "Protein-level feature";
}

function networkHash(value) {
  let hash = 2166136261;
  for (const character of String(value || "")) {
    hash ^= character.charCodeAt(0);
    hash = Math.imul(hash, 16777619);
  }
  return hash >>> 0;
}

function networkNodeRadius(degree) {
  return 6 + Math.min(9, Math.sqrt(Math.max(1, degree)) * 1.7);
}

function networkNodeMatchesQuery(node, key, query) {
  const normalized = String(query || "").trim().toLowerCase();
  if (!normalized) return true;
  return [
    key,
    node?.entity_key,
    node?.node_id,
    node?.protein_id,
    node?.gene_name,
    node?.label
  ].some(value => String(value || "").toLowerCase().includes(normalized));
}

function svgPointerPosition(svg, event, width, height) {
  const matrix = svg.getScreenCTM?.();
  if (matrix && typeof matrix.inverse === "function" && typeof svg.createSVGPoint === "function") {
    const point = svg.createSVGPoint();
    point.x = event.clientX;
    point.y = event.clientY;
    const transformed = point.matrixTransform(matrix.inverse());
    if (Number.isFinite(transformed.x) && Number.isFinite(transformed.y)) return transformed;
  }
  const rect = svg.getBoundingClientRect();
  const scale = Math.max(Number.EPSILON, Math.min(rect.width / width, rect.height / height));
  const left = rect.left + (rect.width - width * scale) / 2;
  const top = rect.top + (rect.height - height * scale) / 2;
  return {
    x: (event.clientX - left) / scale,
    y: (event.clientY - top) / scale
  };
}

function layoutNetworkPositions(keys, edges, nodeByKey, width = 1040, height = 720) {
  const cx = width / 2, cy = height / 2;
  const degree = new Map(keys.map(key => [key, 0]));
  edges.forEach(edge => {
    const source = edge.source_entity_key || edge.source;
    const target = edge.target_entity_key || edge.target;
    degree.set(source, (degree.get(source) || 0) + 1);
    degree.set(target, (degree.get(target) || 0) + 1);
  });
  const ordered = [...keys].sort((a, b) => (degree.get(b) || 0) - (degree.get(a) || 0) || String(a).localeCompare(String(b)));
  const goldenAngle = Math.PI * (3 - Math.sqrt(5));
  const positions = new Map(ordered.map((key, index) => {
    const angle = index * goldenAngle + (networkHash(key) % 360) * Math.PI / 1800;
    const radial = index === 0 ? 0 : 17 * Math.sqrt(index);
    return [key, {
      x: cx + Math.cos(angle) * radial * 1.18,
      y: cy + Math.sin(angle) * radial,
      vx: 0,
      vy: 0,
      degree: degree.get(key) || finite(nodeByKey.get(key)?.degree),
      radius: networkNodeRadius(degree.get(key) || finite(nodeByKey.get(key)?.degree))
    }];
  }));
  const iterations = Math.max(170, Math.min(300, 150 + ordered.length));
  for (let iteration = 0; iteration < iterations; iteration += 1) {
    const alpha = 1 - iteration / iterations;
    edges.forEach(edge => {
      const source = edge.source_entity_key || edge.source;
      const target = edge.target_entity_key || edge.target;
      const a = positions.get(source), b = positions.get(target);
      if (!a || !b) return;
      const dx = b.x - a.x || 0.01, dy = b.y - a.y || 0.01;
      const distance = Math.max(1, Math.hypot(dx, dy));
      const score = Math.max(0, Math.min(1, finite(edge.interaction_score)));
      const desired = 78 + (1 - score) * 78;
      const force = (distance - desired) * (0.008 + score * 0.007) * alpha;
      const fx = dx / distance * force, fy = dy / distance * force;
      a.vx += fx; a.vy += fy; b.vx -= fx; b.vy -= fy;
    });
    for (let aIndex = 0; aIndex < ordered.length; aIndex += 1) {
      const a = positions.get(ordered[aIndex]);
      for (let bIndex = aIndex + 1; bIndex < ordered.length; bIndex += 1) {
        const b = positions.get(ordered[bIndex]);
        let dx = b.x - a.x, dy = b.y - a.y;
        let distance = Math.hypot(dx, dy);
        if (distance < 0.1) {
          const angle = (aIndex + 1) * goldenAngle;
          dx = Math.cos(angle) * 0.1;
          dy = Math.sin(angle) * 0.1;
          distance = 0.1;
        }
        const minimum = a.radius + b.radius + 18;
        const repulsion = Math.min(7, 2400 / Math.max(225, distance * distance)) * alpha;
        const collision = distance < minimum ? (minimum - distance) * 0.09 * alpha : 0;
        const push = repulsion + collision;
        const fx = dx / distance * push, fy = dy / distance * push;
        a.vx -= fx; a.vy -= fy; b.vx += fx; b.vy += fy;
      }
    }
    positions.forEach(position => {
      position.vx += (cx - position.x) * 0.0035 * alpha;
      position.vy += (cy - position.y) * 0.0035 * alpha;
      position.vx *= 0.82;
      position.vy *= 0.82;
      position.x += position.vx;
      position.y += position.vy;
    });
  }
  const values = [...positions.values()];
  if (values.length) {
    const minX = Math.min(...values.map(position => position.x - position.radius));
    const maxX = Math.max(...values.map(position => position.x + position.radius));
    const minY = Math.min(...values.map(position => position.y - position.radius));
    const maxY = Math.max(...values.map(position => position.y + position.radius));
    const paddingX = 64, paddingY = 54;
    const horizontalStretch = Math.max(1, width / height);
    const scale = Math.min(1, (width - paddingX * 2) / Math.max(1, (maxX - minX) * horizontalStretch), (height - paddingY * 2) / Math.max(1, maxY - minY));
    const middleX = (minX + maxX) / 2, middleY = (minY + maxY) / 2;
    positions.forEach(position => {
      position.x = cx + (position.x - middleX) * scale * horizontalStretch;
      position.y = cy + (position.y - middleY) * scale;
    });
  }
  return positions;
}

function networkEdgeEndpoints(edge) {
  return [edge.source_entity_key || edge.source, edge.target_entity_key || edge.target];
}

export function networkInteractionEncoding(value) {
  const score = Math.max(0, Math.min(1, finite(value)));
  return {
    score,
    strokeWidth: 0.8 + 3.2 * score,
    opacity: 0.24 + 0.6 * score,
    label: formatNumber(value)
  };
}

export function networkCoupledMovementWeights(sourceKey, edges) {
  const direct = new Set();
  for (const edge of edges || []) {
    const [source, target] = networkEdgeEndpoints(edge);
    if (source === sourceKey && target) direct.add(target);
    if (target === sourceKey && source) direct.add(source);
  }
  const second = new Set();
  for (const neighbor of direct) {
    for (const edge of edges || []) {
      const [source, target] = networkEdgeEndpoints(edge);
      const candidate = source === neighbor ? target : target === neighbor ? source : "";
      if (candidate && candidate !== sourceKey && !direct.has(candidate)) second.add(candidate);
    }
  }
  return new Map([
    ...[...direct].map(key => [key, 0.58]),
    ...[...second].map(key => [key, 0.22])
  ]);
}

export function moveNetworkCoupledNodes(sourceKey, positions, edges, dx, dy, bounds) {
  const moved = [];
  for (const [key, weight] of networkCoupledMovementWeights(sourceKey, edges)) {
    const position = positions.get(key);
    if (!position) continue;
    position.x = Math.max(bounds.minX, Math.min(bounds.maxX, position.x + dx * weight));
    position.y = Math.max(bounds.minY, Math.min(bounds.maxY, position.y + dy * weight));
    moved.push(key);
  }
  return moved;
}

function networkNodeHoverHTML(node, key, degree, proteinOnly = false) {
  const category = networkNodeCategory(node);
  const forms = optionalFinite(node.protein_n_called_proteoforms);
  const features = optionalFinite(node.n_network_features);
  const apex = optionalFinite(node.apex);
  const apparentMw = optionalFinite(node.apex_mw);
  return [
    `<strong>${escapeHTML(node.gene_name || node.label || node.protein_id || key)}</strong>`,
    `<span>Protein: ${escapeHTML(node.protein_id || key)}</span>`,
    `<span>${escapeHTML(networkNodeCategoryLabel(category))}</span>`,
    Number.isFinite(apex) ? `<span>Migration peak: fraction ${escapeHTML(formatNumber(apex))}${Number.isFinite(apparentMw) ? `; ${escapeHTML(formatNumber(apparentMw))} kDa` : ""}</span>` : "",
    !proteinOnly && Number.isFinite(forms) ? `<span>Called proteoforms: ${escapeHTML(formatNumber(forms))}</span>` : "",
    Number.isFinite(features) ? `<span>Network features: ${escapeHTML(formatNumber(features))}</span>` : "",
    Number.isFinite(optionalFinite(node.peak_qvalue)) ? `<span>Peak q-value ${escapeHTML(formatNumber(node.peak_qvalue, 4))}</span>` : "",
    node.feature_status ? `<span>Peak status ${escapeHTML(node.feature_status)}</span>` : "",
    `<span>Visible degree: ${escapeHTML(formatNumber(degree))}</span>`
  ].filter(Boolean).join("");
}

// Both ends of a peptide-to-peptide association can occur in the oriented
// evidence table. Draw one line while retaining the row for the selected site.
export function cleavageNetworkOverlay(rows, condition, featureKey = "", peakId = "", proteins = []) {
  const genes = new Map(proteins.map(row => [row.protein_id, row.gene_name]));
  const nodes = new Map(), edges = new Map();
  for (const row of rows) {
    if (!truthy(row.prioritized) || row.condition !== condition) continue;
    if (featureKey && row.feature_key !== featureKey) continue;
    if (peakId && row.node_id !== peakId) continue;
    const source = row.node_id, target = row.partner_node_id;
    if (!source || !target) continue;
    const key = JSON.stringify([source, target].sort());
    if (edges.has(key)) continue;
    const addNode = (id, protein, gene, apex, peptidePeak) => {
      const label = gene || genes.get(protein) || protein;
      nodes.set(id, {entity_key: id, protein_id: protein, apex, condition,
        gene_name: peptidePeak ? label + " · F" + formatNumber(apex) : label,
        node_feature_class: peptidePeak ? "cleavage" : "protein_level"});
    };
    addNode(source, row.protein_id, row.gene_name, row.apex, true);
    addNode(target, row.partner_protein_id, row.partner_gene_name, row.partner_apex, String(target).startsWith("semi|"));
    edges.set(key, {...row, source_entity_key: source, target_entity_key: target,
      interaction_score: row.score, edge_resolution_class: "Potential cleavage-derived association",
      focusedAssociation: true, showMidpoint: truthy(row.exclusive) && row.baseline_status === "no_counterpart"});
  }
  return {nodes: [...nodes.values()], edges: [...edges.values()]};
}

function cleavageEdgeDetails(edge, lanes) {
  const number = value => escapeHTML(formatNumber(value, 4));
  const baseline = {scored: "Scored counterpart", no_counterpart: "No scored counterpart",
    incomplete: "Incomplete conventional scores", not_comparable: "Comparison unavailable"};
  const grouped = edge.baseline_grouped == null ? "Unknown" : truthy(edge.baseline_grouped) ? "Yes" : "No";
  const backgroundSize = optionalFinite(edge.background_n);
  const tailFraction = optionalFinite(edge.background_tail_fraction);
  // The scientific score includes the observed partner in its upper-tail rank.
  const rank = Number.isFinite(backgroundSize) && Number.isFinite(tailFraction)
    ? Math.round(tailFraction * (1 + backgroundSize)) + " of " + (1 + backgroundSize)
    : "Unavailable";
  const summary = [
    ["Site–partner score", number(edge.score)], ["Site on shared fractions", number(edge.site_matched_score)],
    ["Independent parent–partner score", number(edge.parent_score)], ["Paired score advantage", number(edge.parent_delta)],
    ["Matched-background rank", rank + " · upper-tail fraction " + number(edge.background_tail_fraction)],
    ["Complete conventional network", escapeHTML(baseline[edge.baseline_status] || "Unknown")],
    ["Conventional score", number(edge.baseline_score)],
    ["Original candidate-complex membership of the pair", grouped]
  ];
  const columns = [["Replicate", "replicate"], ["Joint fractions", "n_joint"], ["Site score", "score"],
    ["Site on shared fractions", "site_matched_score"], ["Parent score", "parent_score"], ["Difference", "parent_delta"]];
  const table = lanes.length ? '<div class="cv-table-wrap"><table class="cv-data-table"><thead><tr>' +
    columns.map(([label]) => '<th>' + label + '</th>').join("") + '</tr></thead><tbody>' +
    lanes.map(lane => '<tr>' + columns.map(([, field]) => '<td>' +
      (field === "replicate" ? escapeHTML(lane[field]) : number(lane[field])) + '</td>').join("") + '</tr>').join("") +
    '</tbody></table></div>' : "<p>No replicate scores supplied.</p>";
  return '<h3>' + escapeHTML(edge.condition + " · " + edge.peptide_id + " (F" + edge.apex + ") ↔ " +
    (edge.partner_gene_name || edge.partner_protein_id) + " (F" + edge.partner_apex + ")") + '</h3>' +
    '<dl class="cv-cleavage-edge-facts">' + summary.map(([label, value]) => '<div><dt>' + label +
      '</dt><dd>' + value + '</dd></div>').join("") + '</dl>' + table;
}

function networkEdgeHoverHTML(edge, nodeByKey) {
  if (edge.focusedAssociation) return "<strong>" + escapeHTML(edge.peptide_id) + " ↔ " +
    escapeHTML(edge.partner_gene_name || edge.partner_protein_id) + "</strong><span>Potential cleavage-derived association · " +
    escapeHTML(edge.condition) + " · score " + escapeHTML(formatNumber(edge.score)) +
    "</span><span>Select the line for replicate and parent evidence.</span>";
  const [sourceKey, targetKey] = networkEdgeEndpoints(edge);
  const sourceNode = nodeByKey.get(sourceKey) || {};
  const targetNode = nodeByKey.get(targetKey) || {};
  const sourceLabel = sourceNode.gene_name || sourceNode.label || edge.source_gene || edge.source_protein || sourceKey;
  const targetLabel = targetNode.gene_name || targetNode.label || edge.target_gene || edge.target_protein || targetKey;
  const qvalue = optionalFinite(edge.qvalue);
  return [
    `<strong>${escapeHTML(sourceLabel)} - ${escapeHTML(targetLabel)}</strong>`,
    `<span>${escapeHTML(sourceNode.protein_id || edge.source_protein || sourceKey)} to ${escapeHTML(targetNode.protein_id || edge.target_protein || targetKey)}</span>`,
    `<span>Interaction score: ${escapeHTML(formatNumber(edge.interaction_score, 4))}</span>`,
    Number.isFinite(qvalue) ? `<span>Edge q-value ${escapeHTML(formatNumber(qvalue, 4))}</span>` : "",
    edge.edge_resolution_class ? `<span>Class: ${escapeHTML(edge.edge_resolution_class)}</span>` : ""
  ].filter(Boolean).join("");
}

function fitNetworkCanvas(panel) {
  const canvas = panel.querySelector(".cv-network-canvas");
  if (!canvas || !canvas.isConnected) return;
  const view = panel.ownerDocument.defaultView;
  // Use the document position so scrolling cannot make the graph grow.
  const top = canvas.getBoundingClientRect().top + view.scrollY;
  const height = Math.max(180, Math.floor(view.innerHeight - top - 12));
  if (canvas.style.height !== `${height}px`) canvas.style.height = `${height}px`;
  canvas.dispatchEvent(new view.Event("complexome-network-resize"));
}

function bindNetworkViewport(root, panel) {
  const view = panel.ownerDocument.defaultView;
  let pendingFrame = 0;
  const resize = () => {
    if (pendingFrame) return;
    pendingFrame = view.requestAnimationFrame(() => {
      pendingFrame = 0;
      fitNetworkCanvas(panel);
    });
  };
  const observer = view.ResizeObserver ? new view.ResizeObserver(resize) : null;
  [panel, root.querySelector(".cv-header"), root.querySelector(".cv-tabs")]
    .filter(Boolean).forEach(element => observer?.observe(element));
  view.addEventListener("resize", resize);
  return () => {
    view.removeEventListener("resize", resize);
    observer?.disconnect();
    if (pendingFrame) view.cancelAnimationFrame(pendingFrame);
  };
}

function networkView(nodes, edges, selectedProtein, onAdd, scope, options = {}) {
  const threshold = finite(options.threshold);
  const topEdges = Math.max(1, Math.min(250, finite(options.topEdges, 80)));
  const nodeByKey = new Map(nodes.map(node => [node.entity_key || node.node_id, node]));
  const selectedKeys = new Set(nodes.filter(node => node.protein_id === selectedProtein).map(node => node.entity_key || node.node_id));
  const query = String(options.query || "").trim();
  const queryKeys = new Set(nodes
    .filter(node => networkNodeMatchesQuery(node, node.entity_key || node.node_id, query))
    .map(node => node.entity_key || node.node_id));
  if (query && !queryKeys.size) {
    return `<div class="cv-network">${empty(`No network proteins match "${query}".`)}</div>`;
  }
  let visibleEdges = [...edges]
    .filter(edge => finite(edge.interaction_score) >= threshold)
    .filter(edge => !options.focusOnly || networkEdgeEndpoints(edge).some(key => selectedKeys.has(key)));
  if (query) {
    visibleEdges = visibleEdges.filter(edge => networkEdgeEndpoints(edge).some(key => queryKeys.has(key)));
  }
  visibleEdges = visibleEdges
    .sort((a, b) => finite(b.interaction_score) - finite(a.interaction_score))
    .slice(0, topEdges);
  const focusedEdges = (options.overlayEdges || [])
    .filter(edge => !options.focusOnly || networkEdgeEndpoints(edge).some(key => selectedKeys.has(key)))
    .filter(edge => !query || networkEdgeEndpoints(edge).some(key => queryKeys.has(key)));
  visibleEdges.push(...focusedEdges);
  const keys = [...new Set(visibleEdges.flatMap(networkEdgeEndpoints))].filter(Boolean);
  if (!visibleEdges.length || !keys.length) {
    const message = query
      ? `No interactions for "${query}" pass the current condition, score, and hub filters.`
      : "No network edges pass the current filters.";
    return `<div class="cv-network">${empty(message)}</div>`;
  }

  let width = 1040, height = 720;
  const exportId = svgExportId("network");
  let positions = layoutNetworkPositions(keys, visibleEdges, nodeByKey, width, height);
  const savedPositions = options.positions instanceof Map ? options.positions : new Map();
  const restorePositions = () => positions.forEach((position, key) => {
    const saved = savedPositions.get(key);
    if (!saved || !Number.isFinite(saved.x) || !Number.isFinite(saved.y)) return;
    const x = saved.x * width / finite(saved.width, 1040);
    const y = saved.y * height / finite(saved.height, 720);
    position.x = Math.max(20, Math.min(width - 20, x));
    position.y = Math.max(20, Math.min(height - 20, y));
  });
  restorePositions();
  const degrees = new Map(keys.map(key => [key, 0]));
  visibleEdges.forEach(edge => networkEdgeEndpoints(edge).forEach(key => degrees.set(key, (degrees.get(key) || 0) + 1)));

  const edgeMarkup = visibleEdges.map((edge, index) => {
    const [source, target] = networkEdgeEndpoints(edge);
    const a = positions.get(source), b = positions.get(target);
    const encoding = networkInteractionEncoding(edge.interaction_score);
    const sourceLabel = nodeByKey.get(source)?.label || nodeByKey.get(source)?.gene_name || edge.source_gene || edge.source_protein || source;
    const targetLabel = nodeByKey.get(target)?.label || nodeByKey.get(target)?.gene_name || edge.target_gene || edge.target_protein || target;
    if (edge.focusedAssociation) {
      const label = escapeHTML(edge.peptide_id + " to " + (edge.partner_gene_name || edge.partner_protein_id));
      const dot = edge.showMidpoint ? `<circle data-cleavage-midpoint="${index}" cx="${(a.x + b.x) / 2}" cy="${(a.y + b.y) / 2}" r="4.5" fill="#000" pointer-events="none"/>` : "";
      return `<g class="cv-network-edge" data-network-edge="${index}"><line data-cleavage-line data-network-edge-line="${index}" tabindex="0" role="button" aria-label="${label}" style="stroke:#000;cursor:pointer" stroke-width="3" x1="${a.x}" y1="${a.y}" x2="${b.x}" y2="${b.y}"><title>${label}</title></line>${dot}</g>`;
    }
    return `<g class="cv-network-edge" data-network-edge="${index}"><line class="cv-edge" data-network-edge-line="${index}" data-network-source="${escapeHTML(source)}" data-network-target="${escapeHTML(target)}" x1="${a.x}" y1="${a.y}" x2="${b.x}" y2="${b.y}" stroke-width="${encoding.strokeWidth}" style="opacity:${encoding.opacity}"><title>${escapeHTML(sourceLabel)} - ${escapeHTML(targetLabel)}; interaction score ${encoding.label}</title></line><text class="cv-network-edge-score" data-network-edge-score="${index}" x="${(a.x + b.x) / 2}" y="${(a.y + b.y) / 2 - 4}" text-anchor="middle" style="opacity:${Math.min(0.9, encoding.opacity + 0.12)}">${escapeHTML(encoding.label)}</text></g>`;
  }).join("");
  const nodeMarkup = keys.map(key => {
    const node = nodeByKey.get(key) || { entity_key: key, protein_id: key };
    const pos = positions.get(key);
    const category = networkNodeCategory(node);
    const classes = [
      node.protein_id === selectedProtein ? "cv-selected" : "",
      query && queryKeys.has(key) ? "cv-query-match" : "",
      `cv-node-${category}`
    ].filter(Boolean).join(" ");
    const label = node.gene_name || node.label || node.protein_id || key;
    const formCount = optionalFinite(node.protein_n_called_proteoforms);
    const formText = !options.proteinOnly && Number.isFinite(formCount) ? `; ${formatNumber(formCount)} called proteoform${formCount === 1 ? "" : "s"}` : "";
    const title = `${label}; ${networkNodeCategoryLabel(category)}${formText}`;
    return `<g class="cv-network-node" data-network-node="${escapeHTML(key)}"><circle class="cv-node ${classes}" cx="${pos.x}" cy="${pos.y}" r="${pos.radius}" fill="${NETWORK_NODE_COLORS[category]}"><title>${escapeHTML(title)}</title></circle><text class="cv-network-label" x="${pos.x + pos.radius + 5}" y="${pos.y + 4}">${escapeHTML(label)}</text></g>`;
  }).join("");

  queueMicrotask(() => {
    const network = scope.querySelector(".cv-network");
    const svg = network?.querySelector("svg");
    const tooltip = network?.querySelector("[data-network-tooltip]");
    if (!svg || !network || !tooltip) return;
    let dragState = null;
    let suppressClick = false;
    let networkClickTimer = null;

    const showTooltip = (event, html) => {
      const bounds = network.getBoundingClientRect();
      tooltip.innerHTML = html;
      tooltip.hidden = false;
      const left = Math.min(Math.max(8, event.clientX - bounds.left + 12), Math.max(8, bounds.width - 330));
      const top = Math.min(Math.max(8, event.clientY - bounds.top + 12), Math.max(8, bounds.height - 170));
      tooltip.style.left = `${left}px`;
      tooltip.style.top = `${top}px`;
    };
    const hideTooltip = () => { tooltip.hidden = true; };
    const persistentFocus = () => positions.has(options.focusedKey) ? options.focusedKey : "";
    const setPersistentFocus = key => {
      options.focusedKey = options.focusedKey === key ? "" : key;
      options.onFocus?.(options.focusedKey);
    };
    const applyFocus = (hoveredKey = "", hoveredEdge = -1) => {
      const activeKey = hoveredKey || persistentFocus();
      const neighbors = activeKey
        ? new Set([...networkCoupledMovementWeights(activeKey, visibleEdges)].filter(([, weight]) => weight === 0.58).map(([key]) => key))
        : new Set();
      svg.querySelectorAll("[data-network-edge-line]").forEach(line => {
        const index = Number(line.dataset.networkEdgeLine);
        const edge = visibleEdges[index];
        const encoding = networkInteractionEncoding(edge?.interaction_score);
        const incident = activeKey && networkEdgeEndpoints(edge).includes(activeKey);
        const active = hoveredEdge === index;
        const visible = (!activeKey && hoveredEdge < 0) || incident || active;
        line.style.opacity = String(visible ? (edge.focusedAssociation ? 1 : encoding.opacity) : 0.07);
        const dot = svg.querySelector(`[data-cleavage-midpoint="${index}"]`);
        if (dot) dot.style.opacity = line.style.opacity;
        line.setAttribute("stroke-width", encoding.strokeWidth + (incident || active ? 1.7 : 0));
        const score = svg.querySelector(`[data-network-edge-score="${index}"]`);
        if (score) score.style.opacity = String(visible ? Math.min(0.9, encoding.opacity + 0.12) : 0.08);
      });
      svg.querySelectorAll("[data-network-node]").forEach(group => {
        const key = group.dataset.networkNode;
        const circle = group.querySelector("circle");
        const endpointOfHoveredEdge = hoveredEdge >= 0 && networkEdgeEndpoints(visibleEdges[hoveredEdge]).includes(key);
        const focused = Boolean(activeKey && key === activeKey);
        const neighbor = Boolean(activeKey && neighbors.has(key));
        group.style.opacity = String((!activeKey && hoveredEdge < 0) || focused || neighbor || endpointOfHoveredEdge ? 1 : 0.18);
        circle?.classList.toggle("cv-focused", focused);
        circle?.classList.toggle("cv-neighbor", neighbor);
      });
    };
    const savePosition = key => {
      const position = positions.get(key);
      if (position) savedPositions.set(key, { x: position.x, y: position.y, width, height });
    };
    const updateGeometry = () => {
      positions.forEach((position, key) => {
        const group = svg.querySelector(`[data-network-node="${CSS.escape(key)}"]`);
        const circle = group?.querySelector("circle");
        const label = group?.querySelector("text");
        circle?.setAttribute("cx", position.x);
        circle?.setAttribute("cy", position.y);
        label?.setAttribute("x", position.x + position.radius + 5);
        label?.setAttribute("y", position.y + 4);
      });
      visibleEdges.forEach((edge, index) => {
        const [source, target] = networkEdgeEndpoints(edge);
        const a = positions.get(source), b = positions.get(target);
        const line = svg.querySelector(`[data-network-edge-line="${index}"]`);
        const score = svg.querySelector(`[data-network-edge-score="${index}"]`);
        if (!a || !b || !line) return;
        line.setAttribute("x1", a.x); line.setAttribute("y1", a.y);
        line.setAttribute("x2", b.x); line.setAttribute("y2", b.y);
        const dot = svg.querySelector(`[data-cleavage-midpoint="${index}"]`);
        dot?.setAttribute("cx", (a.x + b.x) / 2);
        dot?.setAttribute("cy", (a.y + b.y) / 2);
        score?.setAttribute("x", (a.x + b.x) / 2);
        score?.setAttribute("y", (a.y + b.y) / 2 - 4);
      });
    };
    const canvasBounds = svg.parentElement.getBoundingClientRect();
    width = Math.max(180, Math.round(canvasBounds.width));
    height = Math.max(180, Math.round(canvasBounds.height));
    positions = layoutNetworkPositions(keys, visibleEdges, nodeByKey, width, height);
    restorePositions();
    svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
    updateGeometry();
    svg.parentElement.addEventListener("complexome-network-resize", () => {
      const bounds = svg.parentElement.getBoundingClientRect();
      const nextWidth = Math.max(180, Math.round(bounds.width));
      const nextHeight = Math.max(180, Math.round(bounds.height));
      if (nextWidth === width && nextHeight === height) return;
      positions.forEach(position => {
        position.x = Math.max(20, Math.min(nextWidth - 20, position.x * nextWidth / width));
        position.y = Math.max(20, Math.min(nextHeight - 20, position.y * nextHeight / height));
      });
      width = nextWidth;
      height = nextHeight;
      svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
      updateGeometry();
    });
    const moveNode = (key, event, offset) => {
      const position = positions.get(key);
      if (!position) return;
      const point = svgPointerPosition(svg, event, width, height);
      const oldX = position.x, oldY = position.y;
      position.x = Math.max(20, Math.min(width - 20, point.x + offset.x));
      position.y = Math.max(20, Math.min(height - 20, point.y + offset.y));
      const dx = position.x - oldX, dy = position.y - oldY;
      for (const relatedKey of moveNetworkCoupledNodes(key, positions, visibleEdges, dx, dy, {
        minX: 20,
        maxX: width - 20,
        minY: 20,
        maxY: height - 20
      })) {
        savePosition(relatedKey);
      }
      savePosition(key);
      updateGeometry();
    };

    svg.querySelectorAll("[data-network-edge-line]").forEach(line => {
      const index = Number(line.dataset.networkEdgeLine);
      if (visibleEdges[index].focusedAssociation) {
        const inspect = () => options.onInspectEdge?.(visibleEdges[index]);
        line.addEventListener("click", inspect);
        line.addEventListener("keydown", event => {
          if (event.key === "Enter" || event.key === " ") { event.preventDefault(); inspect(); }
        });
      }
      line.addEventListener("pointermove", event => {
        applyFocus("", index);
        showTooltip(event, networkEdgeHoverHTML(visibleEdges[index], nodeByKey));
      });
      line.addEventListener("pointerleave", () => { applyFocus(); hideTooltip(); });
    });
    svg.querySelectorAll("[data-network-node]").forEach(group => {
      group.addEventListener("click", () => {
        if (suppressClick) { suppressClick = false; return; }
        clearTimeout(networkClickTimer);
        networkClickTimer = setTimeout(() => {
          setPersistentFocus(group.dataset.networkNode);
          applyFocus();
        }, 220);
      });
      group.addEventListener("dblclick", event => {
        event.preventDefault();
        event.stopPropagation();
        clearTimeout(networkClickTimer);
        options.focusedKey = group.dataset.networkNode;
        options.onFocus?.(options.focusedKey);
        applyFocus();
        onAdd(group.dataset.networkNode, event.ctrlKey || event.metaKey);
      });
      group.addEventListener("pointerdown", event => {
        event.preventDefault();
        const key = group.dataset.networkNode;
        const point = svgPointerPosition(svg, event, width, height);
        const position = positions.get(key);
        dragState = {
          key,
          pointerId: event.pointerId,
          startClientX: event.clientX,
          startClientY: event.clientY,
          offset: { x: position.x - point.x, y: position.y - point.y },
          moved: false
        };
        suppressClick = false;
        group.classList.add("is-dragging");
        group.setPointerCapture?.(event.pointerId);
        applyFocus(key);
        hideTooltip();
      });
      group.addEventListener("pointermove", event => {
        if (!dragState || dragState.key !== group.dataset.networkNode || dragState.pointerId !== event.pointerId) {
          applyFocus(group.dataset.networkNode);
          const node = nodeByKey.get(group.dataset.networkNode) || {};
          showTooltip(event, networkNodeHoverHTML(node, group.dataset.networkNode, degrees.get(group.dataset.networkNode) || 0, options.proteinOnly));
          return;
        }
        const movement = Math.hypot(event.clientX - dragState.startClientX, event.clientY - dragState.startClientY);
        if (!dragState.moved && movement < 3) return;
        dragState.moved = true;
        suppressClick = true;
        moveNode(dragState.key, event, dragState.offset);
      });
      group.addEventListener("pointerup", event => {
        if (dragState?.pointerId !== event.pointerId) return;
        suppressClick = dragState.moved;
        group.releasePointerCapture?.(event.pointerId);
        group.classList.remove("is-dragging");
        dragState = null;
        applyFocus();
      });
      group.addEventListener("pointercancel", event => {
        if (dragState?.pointerId !== event.pointerId) return;
        group.classList.remove("is-dragging");
        dragState = null;
        applyFocus();
      });
      group.addEventListener("pointerleave", () => {
        if (!dragState) { applyFocus(); hideTooltip(); }
      });
    });
    scope.querySelectorAll("[data-network-result-node]").forEach(button => {
      button.addEventListener("click", () => onAdd(button.dataset.networkResultNode, false));
    });
    applyFocus();
  });

  const legend = (options.proteinOnly ? [["protein_level", "Protein migration feature"]] : [
    ["proteoform_specific", "Proteoform-specific"],
    ["shared_proteoform", "Shared by ≥2 proteoforms"],
    ["single_proteoform", "Single-proteoform / protein-level"]
  ]).map(([category, label]) => `<span><i class="cv-network-key" style="background:${NETWORK_NODE_COLORS[category]}"></i>${label}</span>`).join("");
  const interactionRows = query ? visibleEdges.map(edge => {
    const [sourceKey, targetKey] = networkEdgeEndpoints(edge);
    const sourceNode = nodeByKey.get(sourceKey) || {};
    const targetNode = nodeByKey.get(targetKey) || {};
    const sourceLabel = sourceNode.gene_name || sourceNode.label || sourceNode.protein_id || sourceKey;
    const targetLabel = targetNode.gene_name || targetNode.label || targetNode.protein_id || targetKey;
    return `<tr><td><button type="button" class="cv-network-result-protein" data-network-result-node="${escapeHTML(sourceKey)}">${escapeHTML(sourceLabel)}</button><small>${escapeHTML(sourceNode.protein_id || sourceKey)}</small></td><td><button type="button" class="cv-network-result-protein" data-network-result-node="${escapeHTML(targetKey)}">${escapeHTML(targetLabel)}</button><small>${escapeHTML(targetNode.protein_id || targetKey)}</small></td><td>${formatNumber(edge.interaction_score)}</td><td>${escapeHTML(edge.edge_resolution_class || "")}</td></tr>`;
  }).join("") : "";
  const interactionTable = interactionRows
    ? `<div class="cv-network-results"><h3>Interactions matching "${escapeHTML(query)}"</h3><div class="cv-table-wrap"><table class="cv-data-table"><thead><tr><th>Source</th><th>Target</th><th>Score</th><th>Class</th></tr></thead><tbody>${interactionRows}</tbody></table></div></div>`
    : "";
  const summary = query
    ? `${visibleEdges.length} interactions for ${queryKeys.size} matching node${queryKeys.size === 1 ? "" : "s"} \u00b7 ${keys.length} displayed nodes`
    : `${visibleEdges.length - focusedEdges.length} conventional edges${focusedEdges.length ? ` · ${focusedEdges.length} potential cleavage-derived associations` : ""} · ${keys.length} nodes`;
  const focusedLegend = options.overlayEnabled ? '<span><i class="cv-cleavage-line-key"></i> Potential cleavage-derived association</span><span><i class="cv-cleavage-dot-key"></i> No conventional scored counterpart</span>' : "";
  return `<div class="cv-network"><div class="cv-network-header"><div class="cv-network-heading"><h2>${escapeHTML(options.title || "Empirical network")}</h2><strong>${escapeHTML(summary)}</strong></div><div class="cv-network-legend">${legend}${focusedLegend}</div>${svgExportButton(exportId, "complexome-network.svg")}</div><div class="cv-network-canvas"><svg data-svg-export-id="${exportId}" data-svg-export-kind="network" viewBox="0 0 ${width} ${height}" preserveAspectRatio="xMidYMid meet" role="img" aria-label="Empirical co-elution network">${edgeMarkup}${nodeMarkup}</svg></div><div class="cv-network-tooltip" data-network-tooltip hidden></div>${interactionTable}</div>`;
}

function featureTable(features, filters) {
  const filtered = features.filter(row => {
    const text = `${row.protein_id || ""} ${row.gene_name || row.entity_gene_name || ""} ${row.proteoform_ids || ""}`.toLowerCase();
    if (filters.query && !text.includes(filters.query.toLowerCase())) return false;
    if (filters.resolution && row.feature_resolution_class !== filters.resolution) return false;
    if (Number.isFinite(filters.maxQ) && Number(row.qvalue) > filters.maxQ) return false;
    if (Number.isFinite(filters.minScore) && finite(row.coelution_score || row.max_interaction_score) < filters.minScore) return false;
    if (filters.edgesOnly && finite(row.edge_count) < 1) return false;
    return true;
  });
  const rows = filtered.slice(0, 1000).map(row => `<tr data-feature-id="${escapeHTML(row.feature_entity_id || row.feature_row_id)}"><td>${escapeHTML(row.gene_name || row.entity_gene_name || "")}</td><td>${escapeHTML(row.protein_id)}</td><td>${escapeHTML(row.proteoform_ids || row.entity_id)}</td><td>${escapeHTML(row.feature_resolution_class || row.feature_detection_class)}</td><td>${escapeHTML(row.feature_rescue_status || (row.strict_filter_fail_reason ? "filtered" : "called"))}</td><td>${formatNumber(row.apex)}</td><td>${formatNumber(row.apex_mw)}</td><td>${formatNumber(row.qvalue)}</td><td>${formatNumber(row.coelution_score || row.max_interaction_score)}</td><td>${formatNumber(row.edge_count)}</td></tr>`).join("");
  return { filtered, html: `<div class="cv-table-wrap"><table class="cv-data-table"><thead><tr><th>Gene</th><th>Protein</th><th>Proteoform</th><th>Class</th><th>Status</th><th>Apex</th><th>MW</th><th>q-value</th><th>Score</th><th>Edges</th></tr></thead><tbody>${rows}</tbody></table></div>` };
}

function differentialRowsMatch(rows, filters) {
  return rows.filter(row => {
    const method = String(row.method || "").toLowerCase();
    if (filters.method && filters.method !== "all" && method !== filters.method) return false;
    if (filters.entityLevel && String(row.entity_level || "").toLowerCase() !== filters.entityLevel) return false;
    const adjustedP = optionalFinite(row.adjusted_p_value);
    const pValue = filters.pKind === "raw"
      ? optionalFinite(row.p_value)
      : Number.isFinite(adjustedP) ? adjustedP : optionalFinite(row.q_value);
    if (!Number.isFinite(pValue) || pValue > filters.maxP) return false;
    const foldChange = method === "manhattan"
      ? optionalFinite(row.profile_area_log2FC, optionalFinite(row.log2fc))
      : optionalFinite(row.log2fc, optionalFinite(row.effect_value));
    if (!Number.isFinite(foldChange) || Math.abs(foldChange) < filters.minAbsFC) return false;
    if (method === "manhattan" && filters.minShape > 0) {
      const shape = optionalFinite(row.manhattan_log2_ratio, optionalFinite(row.effect_value));
      if (!Number.isFinite(shape) || Math.abs(shape) < filters.minShape) return false;
    }
    return true;
  });
}

function differentialTable(rows) {
  if (!rows.length) return empty("No differential-result rows match this protein and profile level.");
  const body = rows.slice(0, 500).map(row => {
    const method = String(row.method || "");
    const foldChange = method.toLowerCase() === "manhattan"
      ? row.profile_area_log2FC
      : row.log2fc;
    return `<tr><td>${escapeHTML(method)}</td><td>${escapeHTML(row.entity_level)}</td><td>${escapeHTML(row.entity_id)}</td><td>${formatNumber(row.apex)}</td><td>${escapeHTML(row.contrast)}</td><td>${formatNumber(row.p_value)}</td><td>${formatNumber(row.adjusted_p_value ?? row.q_value)}</td><td>${formatNumber(foldChange)}</td><td>${formatNumber(row.manhattan_mean_between)}</td><td>${formatNumber(row.manhattan_mean_within)}</td><td>${formatNumber(row.manhattan_delta)}</td><td>${formatNumber(row.manhattan_ratio)}</td><td>${escapeHTML(row.effect_name)}</td><td>${formatNumber(row.effect_value)}</td><td>${escapeHTML(row.test_status)}</td></tr>`;
  }).join("");
  return `<div class="cv-table-wrap"><table class="cv-data-table"><thead><tr><th>Method</th><th>Level</th><th>Entity</th><th>Feature apex</th><th>Contrast</th><th>p</th><th>Adjusted p</th><th>log2 FC</th><th>Manhattan between</th><th>Manhattan within</th><th>Distance delta</th><th>Distance ratio</th><th>Effect</th><th>Effect value</th><th>Test status</th></tr></thead><tbody>${body}</tbody></table></div>`;
}

function differentialFoldChange(row) {
  return String(row.method || "").toLowerCase() === "manhattan"
    ? optionalFinite(row.profile_area_log2FC, optionalFinite(row.log2fc))
    : optionalFinite(row.log2fc, optionalFinite(row.effect_value));
}

function differentialProteinTable(rows, proteinById, selectedProtein, pKind = "adjusted", page = 1, pageSize = 250) {
  if (!rows.length) {
    return {
      html: empty("No protein-level contrast results match the current filters."),
      page: 1,
      pages: 1,
      total: 0
    };
  }
  const pForSort = row => {
    if (pKind === "raw") return optionalFinite(row.p_value, Infinity);
    return optionalFinite(row.adjusted_p_value, optionalFinite(row.q_value, Infinity));
  };
  const sorted = [...rows].sort((a, b) =>
    pForSort(a) - pForSort(b) ||
    Math.abs(differentialFoldChange(b)) - Math.abs(differentialFoldChange(a)) ||
    String(a.protein_id || "").localeCompare(String(b.protein_id || ""))
  );
  const effectivePageSize = pageSize > 0 ? pageSize : sorted.length;
  const pages = Math.max(1, Math.ceil(sorted.length / Math.max(1, effectivePageSize)));
  const activePage = Math.max(1, Math.min(pages, page));
  const start = (activePage - 1) * effectivePageSize;
  const visible = sorted.slice(start, start + effectivePageSize);
  const body = visible.map(row => {
    const protein = proteinById.get(row.protein_id) || {};
    const classes = row.protein_id === selectedProtein ? "is-active" : "";
    return `<tr class="${classes}" data-contrast-protein="${escapeHTML(row.protein_id)}" title="Select ${escapeHTML(row.protein_id)} for profile inspection"><td><strong>${escapeHTML(protein.gene_name || "-")}</strong></td><td>${escapeHTML(row.protein_id)}</td><td>${escapeHTML(String(row.method || ""))}</td><td>${formatNumber(row.p_value)}</td><td>${formatNumber(row.adjusted_p_value ?? row.q_value)}</td><td>${formatNumber(differentialFoldChange(row))}</td><td>${formatNumber(row.manhattan_log2_ratio)}</td><td>${formatNumber(row.effect_value)}</td></tr>`;
  }).join("");
  const end = Math.min(sorted.length, start + visible.length);
  const pagination = pages > 1
    ? `<div class="cv-table-pagination"><button type="button" data-contrast-page="previous"${activePage === 1 ? " disabled" : ""}>Previous</button><span>Rows ${(start + 1).toLocaleString()}-${end.toLocaleString()} of ${sorted.length.toLocaleString()} · page ${activePage} of ${pages}</span><button type="button" data-contrast-page="next"${activePage === pages ? " disabled" : ""}>Next</button></div>`
    : `<div class="cv-table-pagination"><span>${sorted.length.toLocaleString()} matching row${sorted.length === 1 ? "" : "s"}</span></div>`;
  return {
    html: `${pagination}<div class="cv-table-wrap cv-contrast-table-wrap"><table class="cv-data-table cv-contrast-protein-table"><thead><tr><th>Gene</th><th>Protein</th><th>Method</th><th>p</th><th>Adjusted p</th><th>log2 FC</th><th>Manhattan log2 ratio</th><th>Effect</th></tr></thead><tbody>${body}</tbody></table></div>`,
    page: activePage,
    pages,
    total: sorted.length
  };
}

export async function mountComplexomeViewer(root, options = {}) {
  if (!root) throw new Error("mountComplexomeViewer requires a root element.");
  renderShell(root);
  bindSvgExports(root);
  const roles = name => root.querySelector(`[data-role="${name}"]`);
  const panel = roles("panel");
  const releaseNetworkViewport = bindNetworkViewport(root, panel);
  panel.innerHTML = `<div class="cv-loading">Loading viewer index...</div>`;
  const mode = ["quant", "extended"].includes(options.mode) ? options.mode : "minimal";
  const client = new ComplexomeDataClient(options.manifestUrl || "../viewer_manifest.json");

  try {
    const boot = await client.bootstrap();
    const proteinOnly = boot.manifest.presentation?.entity_level === "protein";
    root.classList.toggle("cv-protein-only", proteinOnly);
    if (proteinOnly) {
      ["phospho-filter", "proteoform-filter", "proteoform-scope", "semi-filter"].forEach(role => {
        roles(role).closest("label").hidden = true;
      });
      root.querySelector(".cv-protein-table thead th:nth-child(4)").hidden = true;
    }
    const differentialRowsByProtein = new Map();
    for (const row of boot.differentialFilterIndex) {
      const proteinId = row.protein_id;
      if (!differentialRowsByProtein.has(proteinId)) differentialRowsByProtein.set(proteinId, []);
      differentialRowsByProtein.get(proteinId).push(row);
    }
    const tabs = tabDefinitions(mode, boot.manifest.capabilities);
    const queryState = new URLSearchParams(location.search);
    const declaredInitialTab = presentationInitialTab(boot.manifest, tabs);
    const fractionConditions = [...new Set(boot.fractions.map(row => row.condition).filter(Boolean))];
    const oneLanePerCondition = fractionConditions.every(condition => new Set(boot.fractions.filter(row => row.condition === condition).map(row => row.sample)).size === 1);
    const networkConditions = [...new Set(boot.networkEdges.map(row => row.condition).filter(Boolean))];
    const state = {
      protein: options.initialProtein || queryState.get("protein") || boot.proteins[0]?.protein_id,
      tab: options.initialTab || queryState.get("tab") || declaredInitialTab || tabs[0]?.id || "contrast",
      feature: options.initialFeature || queryState.get("feature"),
      condition: queryState.get("condition") || networkConditions[0] || fractionConditions[0] || boot.manifest.project.condition,
      entityLevel: proteinOnly ? "protein" : options.initialLevel || queryState.get("level") || "proteoform",
      profileDisplayMode: proteinOnly && oneLanePerCondition ? "individual" : queryState.get("profile_mode") || "condition_mean",
      abundanceMode: proteinOnly && !["exported", "relative"].includes(queryState.get("abundance")) ? "exported" : queryState.get("abundance") || "exported",
      profileScale: "linear",
      plotStyle: queryState.get("plot_style") || "line_points",
      profiles: [], peptideProfiles: [],
      peptides: [], sites: [], features: [], conditionCalls: [], differentialResults: [],
      selectedProteins: [],
      shortlistedPeptides: new Map(),
      cleavageFeatureKey: boot.manifest.capabilities.cleavage_features ? queryState.get("cleavage") || "" : "",
      cleavagePeakNodeId: boot.manifest.capabilities.cleavage_features ? queryState.get("cleavage_peak") || "" : "",
      cleavageNetworkFeatureKey: boot.manifest.capabilities.cleavage_features && boot.manifest.capabilities.cleavage_network !== false && queryState.get("tab") === "network" ? queryState.get("cleavage") || "" : "",
      expandedCleavageFeatures: new Set(),
      cleavageFilters: {scope: queryState.has("cleavage") ? "all" : "prioritized", sort:"priority"},
      showPeptideShortlist: false,
      proteinColors: new Map(),
      conditionPeptideColorMode: "condition",
      showAllPtms: !boot.manifest.peptide_highlights,
      peptideMeasurementMode: "processed",
      peptideStatusColors: {
        phosphoEnabled: boot.manifest.peptide_highlights?.unimod_ids.includes("21") ?? true,
        selectedIds: boot.manifest.peptide_highlights?.unimod_ids || [],
        phosphoColor: PEPTIDE_STATUS_COLORS.phospho,
        semiSpecificEnabled: boot.manifest.peptide_highlights?.semi_specific !== false,
        semiSpecificColor: PEPTIDE_STATUS_COLORS.semi
      },
      excludedPeptideKeys: new Set(),
      profileZoomRange: null,
      networkTopEdges: 80, networkMinScore: 0, networkFocusOnly: false, networkQuery: "",
      networkNodePositions: new Map(), networkFocusedNode: "",
      contrastQuery: "", contrastMethod: "all", contrastPKind: "adjusted",
      contrastMaxP: 0.05, contrastMinAbsFC: 0, contrastMinShape: 0,
      contrastPage: 1, contrastPageSize: 250,
      sigma: 0, zoom: 1, maxEntities: 24
    };
    state.selectedProteins = state.protein ? [state.protein] : [];
    state.level = state.entityLevel;
    state.profile_mode = state.profileDisplayMode;
    state.abundance = state.abundanceMode;
    state.plot_style = state.plotStyle;
    if (!tabs.some(tab => tab.id === state.tab)) state.tab = tabs[0]?.id;
    const proteinById = new Map(boot.proteins.map(row => [row.protein_id, row]));
    const findProtein = id => proteinById.get(id);
    const selectedProtein = () => findProtein(state.protein);
    const fractionRows = boot.fractions.map((row, valueIndex) => ({ ...row, value_index: valueIndex }));
    const colorForProtein = proteinId => {
      if (!state.proteinColors.has(proteinId)) {
        const used = new Set(state.proteinColors.values());
        state.proteinColors.set(proteinId, PROTEIN_COLORS.find(color => !used.has(color)) || PROTEIN_COLORS[state.proteinColors.size % PROTEIN_COLORS.length]);
      }
      return state.proteinColors.get(proteinId);
    };
    state.selectedProteins.forEach(colorForProtein);

    roles("title").textContent = boot.metadata.title || boot.manifest.project.title;
    roles("subtitle").textContent = [boot.manifest.project.species, boot.manifest.project.condition, boot.manifest.project.version].filter(Boolean).join(" | ");
    if (options.updateDocumentTitle) document.title = `${boot.manifest.project.title} - ${mode}`;
    roles("footer").textContent = proteinOnly
      ? "Protein abundance profiles | protein migration peaks | empirical condition networks"
      : `${boot.manifest.schema_version} | ${boot.manifest.counts.entities || 0} entities | canonical Parquet retained; browser data loaded lazily`;
    const notes = datasetNotes(boot.metadata);
    roles("dataset-notes-list").innerHTML = (notes.length ? notes : [
      `Project: ${boot.manifest.project.title || boot.manifest.project.id || "complexome dataset"}`,
      boot.metadata.source_profile_tsv ? `Profile source: ${boot.metadata.source_profile_tsv}` : "Profile data exported by the standardized complexome pipeline."
    ]).map(note => `<li>${escapeHTML(note)}</li>`).join("");
    roles("proteoform-scope").innerHTML = [
      '<option value="either">Either condition</option>',
      '<option value="both">Both conditions</option>',
      ...fractionConditions.map(condition => `<option value="${escapeHTML(condition)}">${escapeHTML(condition)} only</option>`)
    ].join("");
    if (boot.manifest.capabilities.differential_results) {
      roles("differential-filters").hidden = false;
      const methods = [...new Set(boot.differentialFilterIndex.map(row => String(row.method || "").toLowerCase()).filter(Boolean))].sort();
      roles("diff-method").innerHTML = methods.map(method => `<option value="${escapeHTML(method)}">${escapeHTML(method === "ccprofiler" ? "CCprofiler" : method === "manhattan" ? "Manhattan" : method)}</option>`).join("");
    }
    const related = options.relatedViewers || boot.manifest.related_viewers || [];
    roles("related").innerHTML = related.map((item, index) => `<a data-related-index="${index}" href="${escapeHTML(item.href)}">${escapeHTML(item.label)}</a>`).join("");
    roles("related").querySelectorAll("[data-related-index]").forEach(anchor => anchor.addEventListener("click", () => {
      const item = related[Number(anchor.dataset.relatedIndex)];
      const url = new URL(item.href, window.location.href);
      if (state.protein) url.searchParams.set("protein", state.protein);
      if (state.tab) url.searchParams.set("tab", state.tab);
      if (state.feature) url.searchParams.set("feature", state.feature);
      if (item.condition) url.searchParams.set("condition", item.condition);
      anchor.href = url.href;
    }));

    let proteinClickTimer = null;
    const renderSelectedProteins = () => {
      const singleProteinTab = ["contrast", "conditions"].includes(state.tab);
      roles("selected-proteins").innerHTML = state.selectedProteins.length
        ? `<div class="cv-selected-heading">${singleProteinTab ? "Condition-comparison protein" : "Profile badges"}</div>${state.selectedProteins.map(proteinId => {
          const protein = findProtein(proteinId);
          return `<button type="button" class="cv-protein-badge ${proteinId === state.protein ? "is-active" : ""}" data-selected-protein="${escapeHTML(proteinId)}" title="Activate ${escapeHTML(proteinId)}"><span>${escapeHTML(protein?.gene_name || proteinId)}</span><small>${escapeHTML(proteinId)}</small><i data-remove-protein="${escapeHTML(proteinId)}" aria-label="Remove ${escapeHTML(proteinId)}">×</i></button>`;
        }).join("")}`
        : `<p class="cv-muted">${singleProteinTab ? "Select one protein to compare its condition profiles." : "Double-click a protein row or click a network node to add profile badges."}</p>`;
      roles("selected-proteins").querySelectorAll("[data-selected-protein]").forEach(button => button.addEventListener("click", async event => {
        if (event.target.closest("[data-remove-protein]")) return;
        state.protein = button.dataset.selectedProtein;
        state.feature = null;
        setURLState(state);
        renderSelectedProteins();
        renderProteinList();
        await renderActiveTab();
      }));
      roles("selected-proteins").querySelectorAll("[data-remove-protein]").forEach(remove => remove.addEventListener("click", async event => {
        event.stopPropagation();
        state.selectedProteins = state.selectedProteins.filter(id => id !== remove.dataset.removeProtein);
        if (!state.selectedProteins.includes(state.protein)) state.protein = state.selectedProteins[0] || state.protein;
        setURLState(state);
        renderSelectedProteins();
        renderProteinList();
        await renderActiveTab();
      }));
    };

    const renderPeptideBadges = () => {
      const target = roles("selected-peptides");
      if (!state.shortlistedPeptides.size) {
        target.replaceChildren();
        return;
      }
      const badges = [...state.shortlistedPeptides].map(([key, peptide]) => {
        const protein = findProtein(peptide.proteinId);
        const parent = [protein?.gene_name, peptide.proteinId].filter(Boolean).join(" · ");
        return `<button type="button" class="cv-protein-badge cv-peptide-badge" data-remove-peptide="${escapeHTML(key)}" aria-label="Remove ${escapeHTML(peptide.label)} (${escapeHTML(parent)}) from shortlist" title="Remove from shortlist"><span>${escapeHTML(peptide.label)}</span><small>${escapeHTML(parent)}</small><i aria-hidden="true">×</i></button>`;
      });
      target.innerHTML = `<div class="cv-selected-heading">Shortlisted peptides</div>${badges.join("")}`;
    };

    roles("selected-peptides").addEventListener("click", async event => {
      const badge = event.target.closest("[data-remove-peptide]");
      if (!badge) return;
      const key = badge.dataset.removePeptide;
      state.shortlistedPeptides.delete(key);
      if (!state.shortlistedPeptides.size) state.showPeptideShortlist = false;
      renderPeptideBadges();
      panel.querySelectorAll("[data-shortlist-key]").forEach(track => {
        if (track.dataset.shortlistKey === key) track.classList.remove("is-shortlisted");
      });
      if (["profiles", "conditions", "peptide-map"].includes(state.tab)) await renderActiveTab();
    });

    const selectProtein = async (proteinId, additive = false, toggle = false) => {
      colorForProtein(proteinId);
      if (toggle && state.selectedProteins.includes(proteinId)) {
        state.selectedProteins = state.selectedProteins.filter(id => id !== proteinId);
      } else if (additive) {
        state.selectedProteins = [...new Set([...state.selectedProteins, proteinId])];
      } else {
        state.selectedProteins = [proteinId];
      }
      state.protein = proteinId;
      state.feature = null;
      setURLState(state);
      renderSelectedProteins();
      renderProteinList();
      await renderActiveTab();
    };

    const renderProteinList = () => {
      const query = roles("search").value.trim().toLowerCase();
      const phosphoOnly = roles("phospho-filter").checked;
      const multiOnly = roles("proteoform-filter").checked;
      const multiScope = roles("proteoform-scope").value;
      const minSemi = finite(roles("semi-filter").value);
      const differentialFilters = boot.manifest.capabilities.differential_results && roles("diff-apply").checked ? {
        method: roles("diff-method").value || "all",
        entityLevel: state.entityLevel,
        pKind: roles("diff-p-kind").value,
        maxP: finite(roles("diff-p").value, 0.05),
        minAbsFC: finite(roles("diff-fc").value, 1),
        minShape: finite(roles("diff-shape").value)
      } : null;
      const filtered = boot.proteins.filter(row => {
        if (!proteinMatchesQuery(row, query)) return false;
        if (phosphoOnly && !truthy(row.has_identified_phosphosite)) return false;
        if (finite(row.n_semi_specific_peptides) < minSemi) return false;
        if (multiOnly) {
          if (!passesProteoformCount(
            row,
            multiScope,
            fractionConditions
          )) return false;
        }
        if (differentialFilters) {
          const rows = differentialRowsByProtein.get(row.protein_id) || [];
          if (!differentialRowsMatch(rows, differentialFilters).length) return false;
        }
        return true;
      });
      roles("protein-count").textContent = `${filtered.length.toLocaleString()} matching proteins`;
      roles("protein-list").innerHTML = filtered.slice(0, 1000).map(row => {
        const peptides = finite(row.n_peptides, finite(row.peptide_count));
        const mw = optionalFinite(row.predicted_mw_kda, optionalFinite(row.monomeric_mw_kda, optionalFinite(row.mw_kda)));
        const formLabel = proteoformCountLabel(row, fractionConditions);
        const classes = [row.protein_id === state.protein ? "is-active" : "", state.selectedProteins.includes(row.protein_id) ? "is-selected" : ""].filter(Boolean).join(" ");
        const title = [row.protein_name, `${peptides} peptides`, truthy(row.has_identified_phosphosite) ? "identified phosphosite" : truthy(row.has_identified_ptm) ? "identified PTM" : "", finite(row.n_semi_specific_peptides) ? `${finite(row.n_semi_specific_peptides)} semi-specific peptides` : ""].filter(Boolean).join("; ");
        const proteinName = row.protein_name || "-";
        return `<tr class="${classes}" data-protein="${escapeHTML(row.protein_id)}" title="${escapeHTML(title)}"><td>${escapeHTML(row.protein_id)}</td><td><strong>${escapeHTML(row.gene_name || "-")}</strong></td><td class="cv-protein-name-cell" title="${escapeHTML(row.protein_name || "Protein description unavailable")}">${escapeHTML(proteinName)}</td><td${proteinOnly ? " hidden" : ""}>${escapeHTML(formLabel)}</td><td>${formatNumber(mw, 4)} kDa</td></tr>`;
      }).join("");
      roles("protein-list").querySelectorAll("[data-protein]").forEach(row => {
        row.addEventListener("click", () => {
          clearTimeout(proteinClickTimer);
          proteinClickTimer = setTimeout(() => selectProtein(row.dataset.protein, false), 220);
        });
        row.addEventListener("dblclick", event => {
          event.preventDefault();
          clearTimeout(proteinClickTimer);
          const singleProteinTab = ["contrast", "conditions"].includes(state.tab);
          selectProtein(row.dataset.protein, !singleProteinTab, !singleProteinTab && (event.ctrlKey || event.metaKey));
        });
      });
    };

    const proteinDataCache = new Map();
    const fetchProteinData = async proteinId => {
      if (proteinDataCache.has(proteinId)) return proteinDataCache.get(proteinId);
      const [profiles, peptideProfiles, peptides, sites, features, conditionCalls, differentialResults] = await Promise.all([
        client.loadShard("profile_shards", proteinId),
        boot.manifest.capabilities.peptide_profiles ? client.loadShard("peptide_profile_shards", proteinId) : [],
        boot.manifest.capabilities.peptide_map ? client.loadShard("peptide_shards", proteinId) : [],
        boot.manifest.capabilities.ptm_sites ? client.loadShard("ptm_shards", proteinId) : [],
        boot.manifest.capabilities.called_features ? client.loadShard("feature_shards", proteinId) : [],
        boot.manifest.capabilities.condition_feature_calls ? client.loadShard("condition_feature_shards", proteinId) : [],
        boot.manifest.capabilities.differential_results ? client.loadShard("differential_result_shards", proteinId) : []
      ]);
      const filteredPeptides = peptides.filter(row => row.protein_id === proteinId);
      const peptideByKey = new Map();
      for (const peptide of filteredPeptides) {
        const keys = new Set([peptide.entity_key, peptide.peptide_id, peptide.modified_sequence].filter(Boolean));
        for (const key of keys) {
          if (!peptideByKey.has(key)) peptideByKey.set(key, []);
          peptideByKey.get(key).push(peptide);
        }
      }
      const data = {
        proteinId,
        profiles: profiles.filter(row => row.protein_id === proteinId),
        peptideProfiles: peptideProfiles.filter(row => row.protein_id === proteinId).map(row => {
          const annotation = peptideByKey.get(row.entity_key) || peptideByKey.get(row.peptide_id) || peptideByKey.get(row.entity_id) || [];
          return mergePeptideProfileAnnotation(row, annotation);
        }),
        peptides: filteredPeptides,
        sites: sites.filter(row => row.protein_id === proteinId),
        features: features.filter(row => row.protein_id === proteinId),
        conditionCalls: conditionCalls.filter(row => row.protein_id === proteinId),
        differentialResults: differentialResults.filter(row => row.protein_id === proteinId)
      };
      proteinDataCache.set(proteinId, data);
      return data;
    };

    const loadProteinData = async proteinId => {
      const data = await fetchProteinData(proteinId);
      state.profiles = data.profiles;
      state.peptideProfiles = data.peptideProfiles;
      state.peptides = data.peptides;
      state.sites = data.sites;
      state.features = data.features;
      state.conditionCalls = data.conditionCalls;
      state.differentialResults = data.differentialResults;
      return data;
    };

    const deriveProteoformRows = data => {
      const explicit = acceptedProteoformRows(data.profiles);
      if (explicit.length) return explicit;
      const parentRows = data.profiles.filter(row => row.entity_type === "protein");
      if (parentRows.length) return parentRows.map(row => ({
        ...row,
        entity_type: "proteoform",
        proteoform_id: data.proteinId,
        profile_label: `${entityLabel(row)} (protein-level export)`
      }));
      const peptideRows = data.peptideProfiles.filter(row => row.evidence_status !== "exploratory_peptide_group" && String(row.proteoform_id || "").trim());
      const allFormIds = [...new Set(peptideRows.map(row => String(row.proteoform_id).trim()))].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));
      const informativeIds = allFormIds.some(id => !/_0$/.test(id)) ? allFormIds.filter(id => !/_0$/.test(id)) : allFormIds;
      const derived = informativeIds.map(proteoformId => {
        const members = peptideRows.filter(row => String(row.proteoform_id).trim() === proteoformId);
        const memberProfiles = members.map(profileValues);
        const length = Math.max(0, ...memberProfiles.map(values => values.length));
        const values = Array.from({ length }, (_, index) => {
          const observed = memberProfiles.map(profile => profile[index]).filter(Number.isFinite);
          return observed.length ? observed.reduce((sum, value) => sum + value, 0) : null;
        });
        return {
          entity_key: `proteoform::${proteoformId}`,
          entity_id: proteoformId,
          entity_type: "proteoform",
          protein_id: data.proteinId,
          gene_name: findProtein(data.proteinId)?.gene_name || members[0]?.gene_name || "",
          protein_name: findProtein(data.proteinId)?.protein_name || members[0]?.protein_name || "",
          proteoform_id: proteoformId,
          peptide_id: "",
          source_entity_keys: members.map(row => row.entity_key).filter(Boolean),
          values
        };
      });
      const byId = new Map(derived.map(row => [row.proteoform_id, row]));
      explicit.forEach(row => byId.set(row.proteoform_id || row.entity_id, row));
      const forms = [...byId.values()].sort((a, b) => entityLabel(a).localeCompare(entityLabel(b), undefined, { numeric: true }));
      if (forms.length) return forms;
      return data.profiles.filter(row => row.entity_type === "protein").slice(0, 1).map(row => ({ ...row, entity_type: "proteoform", proteoform_id: `${data.proteinId} aggregate`, profile_label: `${entityLabel(row)} (protein fallback)` }));
    };

    let evidenceRequestId = 0;
    const renderEvidence = async selection => {
      const target = panel.querySelector("[data-role='evidence']");
      if (!target || !selection?.entityKeys?.length || !selection?.profileColumns?.length) return;
      const requestId = ++evidenceRequestId;
      if (selection.sourcePoints) {
        const points = selection.sourcePoints.map(point => `<tr><td>${escapeHTML(point.column)}</td><td>${formatNumber(point.fraction)}</td><td>${formatNumber(point.amount)}</td></tr>`).join("");
        target.innerHTML = `<section class="cv-card"><h3>Measured peptide evidence</h3><p>${escapeHTML(selection.label)}</p><table class="cv-data-table"><thead><tr><th>Source column</th><th>Physical fraction</th><th>Normalized intensity</th></tr></thead><tbody>${points}</tbody></table></section>`;
        return;
      }
      target.innerHTML = `<div class="cv-card cv-evidence-panel"><div class="cv-evidence-head"><h3>Peptide evidence</h3><span>Loading ${escapeHTML(selection.label)}</span></div><div class="cv-loading">Loading fraction evidence...</div></div>`;
      try {
        const loaded = await loadProfilePointEvidence(client, selection);
        if (requestId !== evidenceRequestId || panel.querySelector("[data-role='evidence']") !== target) return;
        target.innerHTML = evidenceVisualization(loaded.stats, loaded.evidence, loaded.selection);
      } catch (error) {
        if (requestId !== evidenceRequestId || panel.querySelector("[data-role='evidence']") !== target) return;
        target.innerHTML = `<div class="cv-card cv-evidence-panel"><div class="cv-evidence-head"><h3>Peptide evidence</h3><span>Could not load selected point</span></div><div class="cv-error">${escapeHTML(error.message)}</div></div>`;
      }
    };

    const renderProfiles = async (selectedFeature, viewMode = "profiles") => {
      const contrastMode = viewMode === "contrast";
      const conditionComparisonMode = viewMode === "conditions";
      const combinedConditionMode = contrastMode || conditionComparisonMode;
      const shortlistAvailable = !selectedFeature && !contrastMode && state.shortlistedPeptides.size > 0;
      const shortlistMode = shortlistAvailable && state.showPeptideShortlist;
      const selectedIds = combinedConditionMode
        ? (state.protein ? [state.protein] : [])
        : (state.selectedProteins.length ? state.selectedProteins : []);
      if (!combinedConditionMode && fractionConditions.length && !fractionConditions.includes(state.condition)) {
        state.condition = fractionConditions[0];
      }
      const selectedData = await Promise.all(selectedIds.map(fetchProteinData));
      const labelRows = (rows, proteinId) => {
        const protein = findProtein(proteinId);
        const prefix = selectedIds.length > 1 ? `${protein?.gene_name || proteinId} · ` : "";
        return rows.map(row => ({ ...row, profile_label: `${prefix}${row.profile_label || entityLabel(row)}` }));
      };
      const combinedProfiles = selectedData.flatMap(data => labelRows([
        ...data.profiles.filter(row => row.entity_type !== "proteoform"),
        ...(proteinOnly ? [] : deriveProteoformRows(data))
      ], data.proteinId));
      const combinedPeptideProfiles = selectedData.flatMap(data => labelRows(data.peptideProfiles, data.proteinId));
      const combinedDifferentialResults = selectedData.flatMap(data => data.differentialResults);
      const levels = [
        "protein",
        combinedProfiles.some(row => row.entity_type === "proteoform") ? "proteoform" : null,
        combinedPeptideProfiles.length ? "peptide" : null
      ].filter(Boolean);
      if (!levels.includes(state.entityLevel)) state.entityLevel = levels.includes("proteoform") ? "proteoform" : levels[0] || "protein";
      state.level = state.entityLevel;
      const plotLevel = shortlistMode ? "peptide" : state.entityLevel;
      const chartLevels = shortlistAvailable ? [...levels, "shortlist"] : levels;
      const chartLevel = shortlistMode ? "shortlist" : plotLevel;
      const shortlist = shortlistMode ? [...state.shortlistedPeptides.values()] : [];
      const chartProteinIds = shortlistMode ? [...new Set(shortlist.map(entry => entry.proteinId))] : selectedIds;
      const shortlistedRows = [...new Set(shortlist.flatMap(entry => entry.rows))].map(row => ({
        ...row,
        profile_label: `${findProtein(row.protein_id)?.gene_name || row.protein_id} · ${row.modified_sequence || row.peptide_id || peptideSequence(row)}`
      }));
      const levelLabel = { protein: "Protein", proteoform: "Proteoform", peptide: "Peptide", shortlist: "Shortlisted peptides" };
      const conditionControl = !combinedConditionMode && fractionConditions.length
        ? `<label class="cv-label">Condition<select data-role="profile-condition">${fractionConditions.map(condition => `<option value="${escapeHTML(condition)}"${condition === state.condition ? " selected" : ""}>${escapeHTML(condition)}</option>`).join("")}</select></label>`
        : "";
      const differentialPanel = contrastMode && boot.manifest.capabilities.differential_results
        ? `<div class="cv-card cv-contrast-results">
            <h2>Protein differential calls</h2>
            <p class="cv-muted">The default view applies BH-adjusted p &lt;= 0.05; set maximum p-value to 1 to inspect every test. Manhattan contributes one whole-profile test per entity. CCprofiler tests detected peak features, so one entity can contribute several apex rows. Row counts and unique-protein counts are therefore reported separately. Click a row to inspect that protein above. Fold change is treatment relative to control according to the exported contrast.</p>
            <div class="cv-toolbar cv-contrast-toolbar">
              <label class="cv-label">Protein / gene<input data-contrast-filter="query" type="search" value="${escapeHTML(state.contrastQuery)}" placeholder="Search hits"></label>
              <label class="cv-label">Method<select data-contrast-filter="method"><option value="all"${state.contrastMethod === "all" ? " selected" : ""}>All methods</option><option value="manhattan"${state.contrastMethod === "manhattan" ? " selected" : ""}>Manhattan</option><option value="ccprofiler"${state.contrastMethod === "ccprofiler" ? " selected" : ""}>CCprofiler</option></select></label>
              <label class="cv-label">P-value<select data-contrast-filter="p-kind"><option value="adjusted"${state.contrastPKind === "adjusted" ? " selected" : ""}>BH-adjusted / q-value</option><option value="raw"${state.contrastPKind === "raw" ? " selected" : ""}>Raw p-value</option></select></label>
              <label class="cv-label">Maximum p-value<input data-contrast-filter="p" type="number" min="0" max="1" step="0.001" value="${state.contrastMaxP}"></label>
              <label class="cv-label">Minimum |log2 FC|<input data-contrast-filter="fc" type="number" min="0" step="0.1" value="${state.contrastMinAbsFC}"></label>
              <label class="cv-label">Minimum Manhattan |log2 ratio|<input data-contrast-filter="shape" type="number" min="0" step="0.1" value="${state.contrastMinShape}"></label>
              <label class="cv-label">Rows per page<select data-contrast-page-size><option value="100"${state.contrastPageSize === 100 ? " selected" : ""}>100</option><option value="250"${state.contrastPageSize === 250 ? " selected" : ""}>250</option><option value="500"${state.contrastPageSize === 500 ? " selected" : ""}>500</option><option value="1000"${state.contrastPageSize === 1000 ? " selected" : ""}>1,000</option><option value="0"${state.contrastPageSize === 0 ? " selected" : ""}>All</option></select></label>
            </div>
            <div data-role="global-differential-summary"></div>
            <div data-role="global-differential-table"></div>
            <div class="cv-selected-differential">
              <h3>Selected protein details</h3>
              <p class="cv-muted">Detailed ${escapeHTML(state.entityLevel)} rows for ${escapeHTML(findProtein(state.protein)?.gene_name || state.protein)}.</p>
              <div data-role="selected-differential-summary"></div>
              <div data-role="selected-differential-table"></div>
            </div>
          </div>`
        : "";
      const profileViewTitle = contrastMode ? "Contrast view" : conditionComparisonMode ? "Condition comparison" : "Within-condition profile view";
      const profileViewDescription = shortlistMode
        ? (combinedConditionMode ? "Shortlisted peptides across conditions." : "Shortlisted peptides in the selected condition.")
        : combinedConditionMode
        ? "One protein across all conditions; condition is encoded by color. This view does not imply or display differential-abundance results."
        : "Multiple badge-selected proteins within one actively selected condition.";
      const selectedProteinInfo = shortlistMode ? null : selectedProtein();
      const selectedMonomerMw = optionalFinite(
        selectedProteinInfo?.predicted_mw_kda,
        optionalFinite(selectedProteinInfo?.monomeric_mw_kda, optionalFinite(selectedProteinInfo?.mw_kda))
      );
      const selectedMonomerMwLabel = Number.isFinite(selectedMonomerMw)
        ? ` · Monomer MW ${formatNumber(selectedMonomerMw, 4)} kDa`
        : "";
      panel.innerHTML = `<div class="cv-profile-options"><div class="cv-view-intro"><strong>${profileViewTitle}</strong><span>${profileViewDescription}</span></div><div class="cv-toolbar">${conditionControl}<label class="cv-label">Entity level<select data-role="entity-level">${chartLevels.map(level => `<option value="${level}"${level === chartLevel ? " selected" : ""}>${levelLabel[level]}</option>`).join("")}</select></label><label class="cv-label">Profile display<select data-role="profile-display"><option value="condition_mean"${state.profileDisplayMode === "condition_mean" ? " selected" : ""}>${combinedConditionMode ? "Mean per condition" : "Condition mean"}</option><option value="individual"${state.profileDisplayMode === "individual" ? " selected" : ""}>Individual replicates</option></select></label><label class="cv-label">Maximum entities<input data-role="max-entities" type="number" min="1" max="100" step="1" value="${state.maxEntities}"></label><label class="cv-label">Gaussian smoothing sigma <input data-role="sigma" type="range" min="0" max="5" step="0.25" value="${state.sigma}"></label></div></div><div class="cv-card cv-profile-card"><h2>${escapeHTML(selectedProteinInfo?.gene_name || state.protein)} ${escapeHTML(levelLabel[state.entityLevel].toLowerCase())} profiles</h2><div class="cv-profile-identity"><p class="cv-muted">${escapeHTML(selectedProteinInfo?.protein_id || state.protein)}${selectedMonomerMwLabel}</p>${selectedProteinInfo?.protein_name ? `<p class="cv-protein-description">${escapeHTML(selectedProteinInfo.protein_name)}</p>` : ""}</div><div data-role="profile-chart"></div></div>${differentialPanel}<div data-role="evidence"><div class="cv-card cv-evidence-panel"><div class="cv-evidence-head"><h3>Peptide evidence</h3><span>No profile point selected</span></div><div class="cv-empty">No profile point selected.</div></div></div>`;
      panel.querySelector("[data-role='profile-chart']")?.insertAdjacentHTML("afterend", `<div data-role="peptide-trace-controls"></div>`);
      panel.querySelector(".cv-toolbar")?.insertAdjacentHTML("beforeend", `<label class="cv-label">Abundance values<select data-role="abundance-mode"><option value="exported"${state.abundanceMode === "exported" ? " selected" : ""}>Exported profile</option><option value="relative"${state.abundanceMode === "relative" ? " selected" : ""}>Relative (series maximum = 1)</option><option value="raw"${state.abundanceMode === "raw" ? " selected" : ""}>Raw abundance</option><option value="normalized"${state.abundanceMode === "normalized" ? " selected" : ""}>Normalized abundance</option></select></label><label class="cv-label">Scale<select data-role="profile-scale"><option value="linear"${state.profileScale === "linear" ? " selected" : ""}>Linear</option><option value="log10"${state.profileScale === "log10" ? " selected" : ""}>log10</option></select></label><label class="cv-label">Plot<select data-role="plot-style"><option value="line"${state.plotStyle === "line" ? " selected" : ""}>Line only</option><option value="line_points"${state.plotStyle === "line_points" ? " selected" : ""}>Line + dots</option></select></label>`);
      if (shortlistMode) panel.querySelector(".cv-profile-identity")?.remove();
      const profileHeading = panel.querySelector(".cv-card h2");
      if (profileHeading) profileHeading.textContent = shortlistMode ? "Shortlisted peptide profiles" : `${selectedIds.length ? selectedIds.map(id => findProtein(id)?.gene_name || id).join(", ") : "No selected proteins"} ${levelLabel[state.entityLevel].toLowerCase()} profiles`;
      const sigmaInput = panel.querySelector("[data-role='sigma']");
      sigmaInput?.insertAdjacentHTML("afterend", `<output class="cv-sigma-value" data-role="sigma-value">σ = ${state.sigma.toFixed(2)}</output>`);
      if (!combinedConditionMode) {
        panel.querySelector(".cv-toolbar")?.insertAdjacentHTML("afterend", `<div class="cv-profile-color-controls"><span>Protein colors</span>${chartProteinIds.map(proteinId => `<label><input type="color" data-profile-color="${escapeHTML(proteinId)}" value="${escapeHTML(colorForProtein(proteinId))}"> ${escapeHTML(findProtein(proteinId)?.gene_name || proteinId)}</label>`).join("")}</div>`);
      }
      let profileRedrawId = 0;
      const redraw = async () => {
        const redrawId = ++profileRedrawId;
        const requestedChartTarget = panel.querySelector("[data-role='profile-chart']");
        const activeFractions = combinedConditionMode
          ? fractionRows
          : fractionRows.filter(row => row.condition === state.condition);
        const peptideMode = plotLevel === "peptide";
        const peptideRows = shortlistMode ? shortlistedRows : combinedPeptideProfiles;
        const sourceRows = peptideMode
          ? conditionEvidenceRows(peptideRows, combinedConditionMode ? "" : state.condition)
          : combinedProfiles;
        const allRows = selectProfileRowsForConditions(sourceRows, activeFractions, plotLevel);
        const profileRows = profileRowsForDisplay(allRows, plotLevel, state.maxEntities);
        const colorSettings = profileColorSettings(viewMode, plotLevel, state.conditionPeptideColorMode);
        if (!colorSettings.colorByCondition) chartProteinIds.forEach(colorForProtein);
        const colorOptions = {
          ...colorSettings,
          peptideStatusColors: state.peptideStatusColors,
          proteinColors: colorSettings.colorByCondition ? null : state.proteinColors
        };
        const maximumInput = panel.querySelector("[data-role='max-entities']");
        if (maximumInput) {
          maximumInput.disabled = peptideMode;
          maximumInput.title = peptideMode ? "All exported peptides are available; use the table to select traces." : "Maximum plotted entities";
        }
        const peptideOptions = {
          ...colorOptions,
          excludedPeptideKeys: state.excludedPeptideKeys,
          fractions: activeFractions,
          showPeptideMeasurements: peptideMode && ["profiles", "conditions"].includes(viewMode),
          peptideMeasurementMode: state.peptideMeasurementMode
        };
        const peptideControlTarget = panel.querySelector("[data-role='peptide-trace-controls']");
        if (peptideControlTarget) {
          peptideControlTarget.innerHTML = peptideMode ? peptideTraceControls(profileRows, peptideOptions) : "";
          if (peptideMode) bindPeptideTraceControls(peptideControlTarget, profileRows, state, redraw);
        }
        const visibleProfileRows = peptideMode
          ? profileRows.filter(row => !state.excludedPeptideKeys.has(peptideProfileKey(row)))
          : profileRows;
        const measurementMode = peptideOptions.showPeptideMeasurements ? state.peptideMeasurementMode : "processed";
        const measuredOnly = measurementMode === "measured";
        const abundanceRows = measuredOnly ? visibleProfileRows
          : await profileRowsForAbundance(visibleProfileRows, boot.fractions, state.abundanceMode, client);
        const displayRows = await profileRowsForPeptideMeasurements(abundanceRows, fractionRows, measurementMode, client);
        if (redrawId !== profileRedrawId || panel.querySelector("[data-role='profile-chart']") !== requestedChartTarget) return;
        const fixedSmoothing = measuredOnly || (visibleProfileRows.length > 0 && visibleProfileRows.every(row => row.cleavage_source));
        if (sigmaInput) {
          sigmaInput.disabled = fixedSmoothing;
          sigmaInput.value = String(fixedSmoothing ? 0 : state.sigma);
        }
        const abundanceInput = panel.querySelector("[data-role='abundance-mode']");
        if (abundanceInput) abundanceInput.disabled = measuredOnly;
        const sigmaOutput = panel.querySelector("[data-role='sigma-value']");
        if (sigmaOutput) sigmaOutput.textContent = fixedSmoothing ? "σ = 0 (measured values)" : `σ = ${state.sigma.toFixed(2)}`;
        const series = buildProfileSeries(
          displayRows,
          activeFractions,
          state.profileDisplayMode,
          boot.manifest.presentation
        );
        const chartTarget = panel.querySelector("[data-role='profile-chart']");
        if (!chartTarget) return;
        chartTarget.innerHTML = profileChart(series, measuredOnly ? 0 : state.sigma, shortlistMode ? null : selectedFeature, renderEvidence, root, {
          evidenceEnabled: !proteinOnly || boot.manifest.capabilities.fraction_evidence,
          abundanceMode: measuredOnly ? "normalized" : state.abundanceMode,
          measurementMode,
          scaleMode: state.profileScale,
          plotStyle: state.plotStyle,
          ...colorOptions,
          zoomRange: state.profileZoomRange,
          onZoomChange: range => {
            state.profileZoomRange = range;
            redraw();
          }
        });
        const fallbackCount = abundanceRows.filter(row => row.abundance_fallback).length;
        const comparisonColorNote = peptideMode
          ? `${colorOptions.colorByCondition ? "Colors identify conditions." : "Colors highlight peptide categories; use hover readouts to identify conditions and samples."} Line styles identify exported peptide groups; marker shapes retain specificity.`
          : "Colors identify conditions. Group 2 uses a dashed line.";
        panel.querySelector(".cv-view-intro span").textContent = !shortlistMode && conditionComparisonMode && peptideMode && !colorOptions.colorByCondition
          ? "One protein across all conditions; color highlights peptide categories. This view does not imply or display differential-abundance results."
          : profileViewDescription;
        panel.querySelector("[data-role='profile-note']").textContent = combinedConditionMode
          ? `${visibleProfileRows.length} of ${allRows.length} selected profiles for ${findProtein(state.protein)?.gene_name || state.protein} in the ${state.entityLevel} view. ${comparisonColorNote}${conditionComparisonMode ? " No differential-abundance table is included in this network-mode comparison." : ""}${fallbackCount ? ` ${fallbackCount} profile${fallbackCount === 1 ? "" : "s"} lack exported ${state.abundanceMode} point values and retain the exported profile.` : ""}`
          : proteinOnly
            ? `${visibleProfileRows.length} protein abundance profile${visibleProfileRows.length === 1 ? "" : "s"} in ${state.condition}. Intensities sum the selected peptides. Migration peaks do not identify distinct molecular proteoforms.`
            : `${visibleProfileRows.length} of ${allRows.length} selected profiles from ${selectedIds.length} selected protein${selectedIds.length === 1 ? "" : "s"} in ${state.condition} in the ${state.entityLevel} view. Colors identify proteins. Group 2 uses a dashed line. Peptide visibility and category colors are controlled in the trace panel.${fallbackCount ? ` ${fallbackCount} profile${fallbackCount === 1 ? "" : "s"} lack exported ${state.abundanceMode} point values and retain the exported profile.` : ""}`;
        const activeConditions = [...new Set(activeFractions.map(row => row.condition || row.sample))];
        if (shortlistMode) {
          const profileNote = panel.querySelector("[data-role='profile-note']");
          profileNote.textContent = `${visibleProfileRows.length} of ${shortlistedRows.length} shortlisted peptide profiles displayed${conditionComparisonMode ? " across conditions" : " in " + state.condition}.`;
          if (shortlistedRows.some(row => row.cleavage_source)) profileNote.textContent += " Cleavage feature traces show measured normalized intensities with native gaps.";
          if (fallbackCount) {
            profileNote.textContent += ` ${fallbackCount} profile${fallbackCount === 1 ? "" : "s"} lack exported ${state.abundanceMode} point values and retain the exported profile.`;
          }
        }
        const unavailable = chartProteinIds.flatMap(proteinId => activeConditions
          .filter(condition => !allRows.some(row => row.protein_id === proteinId && row.profile_conditions.includes(condition)))
          .map(condition => `${findProtein(proteinId)?.gene_name || proteinId} in ${condition}`));
        if (unavailable.length) {
          const profileKind = plotLevel === "protein" ? "independent protein" : plotLevel;
          panel.querySelector("[data-role='profile-note']").textContent += ` No exported ${profileKind} abundance profile is available for ${unavailable.join(", ")}.`;
        }
        if (proteinOnly) {
          panel.querySelectorAll("[data-role='abundance-mode'] option").forEach(option => {
            if (["raw", "normalized"].includes(option.value)) option.remove();
          });
          if (oneLanePerCondition) panel.querySelector("[data-role='profile-display']")?.closest("label").setAttribute("hidden", "");
          if (!boot.manifest.capabilities.fraction_evidence) panel.querySelector("[data-role='evidence']")?.setAttribute("hidden", "");
          panel.querySelector("[data-role='protein-peak-table']")?.remove();
          const peaks = selectedData.flatMap(data => data.features).filter(row => combinedConditionMode || row.condition === state.condition);
          const peakRows = peaks.map((row, index) => {
            const evidenceRoute = row.feature_detection_class === "rescued_low_peptide_profile" ? "Low-peptide profile rescue"
              : row.feature_rescue_status === "rescued_low_peak_count" ? "Heuristic peak rescue"
              : row.feature_rescue_status === "scoreFeatures" ? "Passes peak q-value filter" : "Protein migration peak";
            return `<tr><td>${escapeHTML(row.gene_name || row.protein_id)}</td><td>${escapeHTML(row.condition)}</td><td><button type="button" data-protein-peak="${index}">${formatNumber(row.apex)}</button></td><td>${formatNumber(row.apex_mw)} kDa</td><td>${formatNumber(row.qvalue)}</td><td>${escapeHTML(evidenceRoute)}</td></tr>`;
          }).join("");
          panel.insertAdjacentHTML("beforeend", `<div class="cv-card" data-role="protein-peak-table"><h3>Protein migration peaks</h3><p class="cv-muted">Peak calling uses all retained peptide traces; abundance profiles use the configured peptide selection. Additional profile-rescue nodes are labeled separately in the network.</p><div class="cv-table-wrap"><table class="cv-data-table"><thead><tr><th>Protein</th><th>Condition</th><th>Apex fraction</th><th>Apparent MW</th><th>Peak q-value</th><th>Evidence route</th></tr></thead><tbody>${peakRows}</tbody></table></div></div>`);
          panel.querySelectorAll("[data-protein-peak]").forEach(button => button.addEventListener("click", () => {
            const peak = peaks[Number(button.dataset.proteinPeak)];
            state.condition = peak.condition;
            state.tab = "profiles";
            state.feature = peak.feature_entity_id;
            setURLState(state);
            renderTabs();
            renderProfiles(peak, "profiles");
          }));
        }
        const globalDifferentialTarget = panel.querySelector("[data-role='global-differential-table']");
        const selectedDifferentialTarget = panel.querySelector("[data-role='selected-differential-table']");
        if (globalDifferentialTarget && selectedDifferentialTarget) {
          state.contrastQuery = panel.querySelector("[data-contrast-filter='query']")?.value.trim() || "";
          state.contrastMethod = panel.querySelector("[data-contrast-filter='method']")?.value || "all";
          state.contrastPKind = panel.querySelector("[data-contrast-filter='p-kind']")?.value || "adjusted";
          state.contrastMaxP = finite(panel.querySelector("[data-contrast-filter='p']")?.value, 0.05);
          state.contrastMinAbsFC = finite(panel.querySelector("[data-contrast-filter='fc']")?.value);
          state.contrastMinShape = finite(panel.querySelector("[data-contrast-filter='shape']")?.value);
          const commonFilters = {
            method: state.contrastMethod,
            pKind: state.contrastPKind,
            maxP: state.contrastMaxP,
            minAbsFC: state.contrastMinAbsFC,
            minShape: state.contrastMinShape
          };
          let globalMatching = differentialRowsMatch(boot.differentialFilterIndex, {
            ...commonFilters,
            entityLevel: "protein"
          });
          if (state.contrastQuery) {
            const query = state.contrastQuery.toLowerCase();
            globalMatching = globalMatching.filter(row => {
              const protein = proteinById.get(row.protein_id) || {};
              return `${row.protein_id || ""} ${protein.gene_name || ""} ${protein.protein_name || ""}`
                .toLowerCase()
                .includes(query);
            });
          }
          const globalTable = differentialProteinTable(
            globalMatching,
            proteinById,
            state.protein,
            state.contrastPKind,
            state.contrastPage,
            state.contrastPageSize
          );
          state.contrastPage = globalTable.page;
          globalDifferentialTarget.innerHTML = globalTable.html;
          const globalSummaryTarget = panel.querySelector("[data-role='global-differential-summary']");
          if (globalSummaryTarget) {
            const proteinCount = new Set(globalMatching.map(row => row.protein_id)).size;
            const manhattanRows = globalMatching.filter(row => String(row.method).toLowerCase() === "manhattan");
            const ccprofilerRows = globalMatching.filter(row => String(row.method).toLowerCase() === "ccprofiler");
            const manhattanProteins = new Set(manhattanRows.map(row => row.protein_id)).size;
            const ccprofilerProteins = new Set(ccprofilerRows.map(row => row.protein_id)).size;
            globalSummaryTarget.innerHTML = `<div class="cv-contrast-metrics"><span><strong>${proteinCount.toLocaleString()}</strong> unique proteins</span><span><strong>${globalMatching.length.toLocaleString()}</strong> matching test rows</span><span><strong>${manhattanProteins.toLocaleString()}</strong> Manhattan proteins</span><span><strong>${ccprofilerProteins.toLocaleString()}</strong> CCprofiler proteins / ${ccprofilerRows.length.toLocaleString()} apex rows</span></div>`;
          }
          globalDifferentialTarget.querySelectorAll("[data-contrast-protein]").forEach(row => {
            row.addEventListener("click", () => selectProtein(row.dataset.contrastProtein, false));
          });
          globalDifferentialTarget.querySelectorAll("[data-contrast-page]").forEach(button => {
            button.addEventListener("click", () => {
              state.contrastPage += button.dataset.contrastPage === "next" ? 1 : -1;
              redraw();
            });
          });

          const selectedMatching = differentialRowsMatch(combinedDifferentialResults, {
            ...commonFilters,
            entityLevel: state.entityLevel
          });
          selectedDifferentialTarget.innerHTML = differentialTable(selectedMatching);
          const selectedSummaryTarget = panel.querySelector("[data-role='selected-differential-summary']");
          if (selectedSummaryTarget) {
            const manhattanRows = selectedMatching.filter(row => String(row.method).toLowerCase() === "manhattan");
            const ccprofilerRows = selectedMatching.filter(row => String(row.method).toLowerCase() === "ccprofiler");
            const entityCount = new Set(selectedMatching.map(row => `${row.method}::${row.entity_level}::${row.entity_id}`)).size;
            selectedSummaryTarget.innerHTML = `<div class="cv-contrast-metrics"><span><strong>${entityCount}</strong> method-specific entities</span><span><strong>${selectedMatching.length}</strong> matching test rows</span><span><strong>${manhattanRows.length}</strong> Manhattan rows</span><span><strong>${ccprofilerRows.length}</strong> CCprofiler apex rows</span></div>`;
          }
        }
      };
      panel.querySelector("[data-role='entity-level']")?.addEventListener("change", event => {
        const level = event.target.value;
        if (shortlistAvailable) state.showPeptideShortlist = level === "shortlist";
        if (level !== "shortlist") state.entityLevel = level;
        state.level = state.entityLevel;
        setURLState(state);
        renderProteinList();
        renderProfiles(selectedFeature, viewMode);
      });
      panel.querySelector("[data-role='profile-condition']")?.addEventListener("change", event => {
        state.condition = event.target.value;
        setURLState(state);
        redraw();
      });
      panel.querySelector("[data-role='profile-display']")?.addEventListener("change", event => {
        state.profileDisplayMode = event.target.value;
        state.profile_mode = state.profileDisplayMode;
        setURLState(state);
        redraw();
      });
      panel.querySelector("[data-role='abundance-mode']")?.addEventListener("change", event => {
        state.abundanceMode = event.target.value;
        state.abundance = state.abundanceMode;
        setURLState(state);
        redraw();
      });
      panel.querySelector("[data-role='profile-scale']")?.addEventListener("change", event => {
        state.profileScale = event.target.value;
        redraw();
      });
      panel.querySelector("[data-role='plot-style']")?.addEventListener("change", event => {
        state.plotStyle = event.target.value;
        state.plot_style = state.plotStyle;
        setURLState(state);
        redraw();
      });
      panel.querySelectorAll("[data-profile-color]").forEach(input => input.addEventListener("input", event => {
        state.proteinColors.set(event.target.dataset.profileColor, event.target.value);
        redraw();
      }));
      const refilterContrast = () => {
        state.contrastPage = 1;
        redraw();
      };
      panel.querySelectorAll("[data-contrast-filter]").forEach(input => {
        input.addEventListener("input", debounce(refilterContrast, 100));
        input.addEventListener("change", refilterContrast);
      });
      panel.querySelector("[data-contrast-page-size]")?.addEventListener("change", event => {
        state.contrastPageSize = Math.max(0, finite(event.target.value, 250));
        state.contrastPage = 1;
        redraw();
      });
      panel.querySelector("[data-role='max-entities']")?.addEventListener("change", event => { state.maxEntities = Math.max(1, finite(event.target.value, 12)); redraw(); });
      panel.querySelector("[data-role='sigma']")?.addEventListener("input", event => {
        state.sigma = finite(event.target.value);
        const output = panel.querySelector("[data-role='sigma-value']");
        if (output) output.textContent = `σ = ${state.sigma.toFixed(2)}`;
        redraw();
      });
      redraw();
    };

    // The index is small and dataset-wide. Source measurements and native tests are loaded for one exact peptide on demand.
    let cleavageIndexPromise, loadCleavageTests;
    const cleavageDetails = new Map();
    const cleavageModule = () => import("./cleavage-features.js?v=cv-20261126.2-icp55.1");
    const loadCleavageIndex = () => {
      if (!cleavageIndexPromise) cleavageIndexPromise = client.loadFile("cleavage_index");
      return cleavageIndexPromise;
    };
    const loadCleavageFeature = async key => {
      if (!key || !boot.manifest.capabilities.cleavage_features) return null;
      if (!cleavageDetails.has(key)) {
        const request = Promise.all([loadCleavageIndex(), cleavageModule()]).then(([index, module]) => {
          const row = index.find(item => item.feature_key === key);
          return row ? module.loadCleavageDetail(client, row) : null;
        });
        cleavageDetails.set(key, request);
        request.catch(() => cleavageDetails.delete(key));
      }
      return cleavageDetails.get(key);
    };
    const addCleavagePeptide = async detail => {
      const module = await cleavageModule();
      const row = module.cleavageSourceProfile(detail, fractionRows);
      if (!row.values.some(Number.isFinite)) return false;
      const key = mappedPeptideProfileKey(row);
      state.shortlistedPeptides.set(key, {proteinId:row.protein_id, label:row.modified_sequence, rows:[row]});
      state.excludedPeptideKeys.delete(peptideProfileKey(row));
      state.showPeptideShortlist = true;
      renderPeptideBadges();
      return true;
    };
    const navigateCleavage = async (row, tab) => {
      state.protein = row.protein_id;
      state.selectedProteins = [row.protein_id];
      state.feature = null;
      state.tab = tab;
      setURLState(state);
      renderSelectedProteins();
      renderProteinList();
      renderTabs();
      await renderActiveTab();
    };
    const openCleavageNetwork = async (key, peakNodeId = "") => {
      const detail = await loadCleavageFeature(key);
      if (!detail) return;
      state.cleavageFeatureKey = key;
      state.cleavageNetworkFeatureKey = key;
      state.cleavagePeakNodeId = peakNodeId;
      const peak = detail.peaks.find(peak => peak.node_id === peakNodeId);
      if (peak) state.condition = peak.condition;
      await navigateCleavage(detail.row, "network");
    };
    const renderCleavage = async () => {
      const [index, module] = await Promise.all([loadCleavageIndex(), cleavageModule()]);
      if (state.tab !== "cleavage-features") return;
      module.mountCleavageExplorer(panel, index, {
        expanded: state.expandedCleavageFeatures,
        filters: state.cleavageFilters, active: state.cleavageFeatureKey, protein: state.protein,
        loadTests: loadCleavageTests ||= module.nativeTestLookup(client),
        downloadFiles: boot.manifest.cleavage_features?.downloads || {}, baseUrl: client.baseUrl,
        hasNetwork: Boolean(boot.manifest.files.cleavage_prioritized_network) && boot.manifest.capabilities.cleavage_network !== false,
        availableTabs: tabs.map(tab => tab.id), getDetail: loadCleavageFeature, shortlist: addCleavagePeptide,
        openNetwork: openCleavageNetwork,
        onFocus: key => {
          if (key !== state.cleavageFeatureKey) state.cleavagePeakNodeId = "";
          state.cleavageFeatureKey = key;
          setURLState(state);
        },
        navigate: async (detail, tab) => {
          await addCleavagePeptide(detail);
          const observed = detail.conditions.filter(row => Number(row.n_detected) > 0).map(row => row.condition);
          if (observed.length && !observed.includes(state.condition)) state.condition = observed[0];
          if (tab === "peptide-map") state.mapCondition = "all";
          await navigateCleavage(detail.row, tab);
        }
      });
    };

    const renderPeptideMap = () => {
      const mapConditions = ["all", ...fractionConditions];
      if (!mapConditions.includes(state.mapCondition)) state.mapCondition = fractionConditions.length === 1 ? fractionConditions[0] : "all";
      const choices = mapConditions.map(condition => `<option value="${escapeHTML(condition)}"${condition === state.mapCondition ? " selected" : ""}>${condition === "all" ? "All conditions" : escapeHTML(condition)}</option>`).join("");
      panel.innerHTML = `<div class="cv-toolbar"><label class="cv-label">Condition<select data-role="map-condition">${choices}</select></label><label class="cv-label">Map scale <input data-role="zoom" type="range" min="${MAP_MIN_ZOOM}" max="4" step="0.001" value="${state.zoom}"></label><label><input type="checkbox" data-role="all-ptms"${state.showAllPtms ? " checked" : ""}> Show all PTMs</label><button type="button" data-map-zoom-action="fit">Fit whole sequence</button><span class="cv-muted" data-role="map-note"></span></div><div class="cv-card"><h2>${escapeHTML(selectedProtein()?.gene_name || state.protein)} peptide and PTM map</h2><div data-role="map"></div></div>`;
      const map = panel.querySelector("[data-role='map']");
      const shortlistCandidates = peptideShortlistCandidates(state.peptideProfiles);
      const sourceShortlist = [...state.shortlistedPeptides].filter(([, entry]) =>
        entry.proteinId === state.protein && entry.rows.some(row => row.cleavage_source));
      sourceShortlist.forEach(([key, entry]) => shortlistCandidates.set(key, entry));
      const addPeptide = event => {
        const track = event.target.closest("[data-shortlist-key]");
        if (!track) return;
        event.preventDefault();
        const key = track.dataset.shortlistKey;
        const peptide = shortlistCandidates.get(key);
        state.shortlistedPeptides.set(key, peptide);
        state.showPeptideShortlist = true;
        peptide.rows.forEach(row => state.excludedPeptideKeys.delete(peptideProfileKey(row)));
        map.querySelectorAll("[data-shortlist-key]").forEach(lane => {
          if (lane.dataset.shortlistKey === key) lane.classList.add("is-shortlisted");
        });
        renderPeptideBadges();
      };
      map.addEventListener("dblclick", addPeptide);
      map.addEventListener("keydown", event => {
        if (event.key === "Enter" || event.key === " ") addPeptide(event);
      });
      const redrawMap = () => {
        const regular = conditionEvidenceRows(state.peptides, state.mapCondition);
        const sourceRows = sourceShortlist.flatMap(([, entry]) => entry.rows.flatMap(row =>
          String(row.source_conditions).split(";").filter(condition => condition && (state.mapCondition === "all" || condition === state.mapCondition))
            .filter(condition => !regular.some(other => mappedPeptideProfileKey(other) === mappedPeptideProfileKey(row) &&
              (other.condition === condition || String(other.source_conditions || "").split(";").includes(condition))))
            .map(condition => ({ ...row, condition }))));
        const peptides = [...regular, ...sourceRows];
        const calls = conditionEvidenceRows(state.conditionCalls, state.mapCondition);
        const sites = conditionEvidenceRows(state.sites, state.mapCondition);
        const order = state.mapCondition === "all" ? fractionConditions : [state.mapCondition];
        const unknown = peptides.filter(row => !String(row.condition || row.source_conditions || "").trim()).length;
        const mappedPeptides = state.mapCondition === "all" ? peptides
          : peptides.map(row => ({ ...row, condition: state.mapCondition }));
        map.innerHTML = peptideMap(mappedPeptides, sites, state.zoom, calls, order, {
          profiles: state.profiles, fractions: fractionRows,
          highlights: boot.manifest.peptide_highlights || { unimod_ids: [], semi_specific: true },
          showAllPtms: state.showAllPtms,
          shortlistCandidates, shortlistedPeptides: state.shortlistedPeptides
        });
        panel.querySelector("[data-role='map-note']").textContent = `${peptides.length} mapped peptides. ${state.mapCondition === "all" ? "Showing exported condition lanes on the same protein sequence." : "Showing exported peptide assignments for " + state.mapCondition + "."}${unknown ? " Condition specificity is unavailable for " + unknown + " legacy peptide rows." : ""} Fit whole sequence shows the complete coordinate span.`;
      };
      panel.querySelector("[data-role=all-ptms]").addEventListener("change", event => {
        state.showAllPtms = event.target.checked;
        redrawMap();
      });
      const zoomControl = panel.querySelector("[data-role='zoom']");
      zoomControl.addEventListener("input", event => {
        state.zoom = Math.max(MAP_MIN_ZOOM, finite(event.target.value, 1));
        redrawMap();
      });
      panel.querySelector("[data-role='map-condition']").addEventListener("change", event => {
        state.mapCondition = event.target.value;
        redrawMap();
      });
      panel.querySelector("[data-map-zoom-action='fit']").addEventListener("click", () => {
        state.zoom = finite(panel.querySelector("[data-role='map'] [data-map-fit-zoom]")?.dataset.mapFitZoom, MAP_MIN_ZOOM);
        zoomControl.value = String(state.zoom);
        redrawMap();
      });
      redrawMap();
    };

    const renderPTM = () => {
      const rows = state.sites.map(row => `<tr><td>${escapeHTML(row.source)}</td><td>${escapeHTML(row.ptm_class)}</td><td>${escapeHTML(row.site_label || row.site_position)}</td><td>${formatNumber(row.site_position)}</td><td>${escapeHTML(row.modified_sequence || "")}</td><td>${escapeHTML(row.annotation || "")}</td></tr>`).join("");
      panel.innerHTML = `<div class="cv-card"><h2>PTM explorer - ${escapeHTML(selectedProtein()?.gene_name || state.protein)}</h2>${rows ? `<div class="cv-table-wrap"><table class="cv-data-table"><thead><tr><th>Source</th><th>Class</th><th>Site</th><th>Position</th><th>Modified peptide</th><th>Annotation</th></tr></thead><tbody>${rows}</tbody></table></div>` : empty("No identified or reference PTM sites are available.")}</div>`;
    };

    const renderFeatures = async () => {
      const allFeatures = await client.loadFile("called_feature_index");
      const resolutions = [...new Set(allFeatures.map(row => row.feature_resolution_class).filter(Boolean))];
      panel.innerHTML = `<div class="cv-toolbar"><label class="cv-label">Protein / gene / proteoform<input type="search" data-feature-filter="query"></label><label class="cv-label">Resolution<select data-feature-filter="resolution"><option value="">All</option>${resolutions.map(value => `<option>${escapeHTML(value)}</option>`).join("")}</select></label><label class="cv-label">Maximum q-value<input type="number" min="0" max="1" step="0.001" value="1" data-feature-filter="q"></label><label class="cv-label">Minimum score<input type="number" min="0" max="1" step="0.01" value="0" data-feature-filter="score"></label><label class="cv-check"><input type="checkbox" data-feature-filter="edges"> With network edge</label></div><div class="cv-card"><h2>Called features</h2><div data-role="feature-table"></div></div>`;
      const redraw = () => {
        const result = featureTable(allFeatures, { query: panel.querySelector("[data-feature-filter='query']").value, resolution: panel.querySelector("[data-feature-filter='resolution']").value, maxQ: finite(panel.querySelector("[data-feature-filter='q']").value, 1), minScore: finite(panel.querySelector("[data-feature-filter='score']").value), edgesOnly: panel.querySelector("[data-feature-filter='edges']").checked });
        panel.querySelector("[data-role='feature-table']").innerHTML = result.html;
        panel.querySelectorAll("[data-feature-id]").forEach(row => row.addEventListener("click", async () => {
          state.feature = row.dataset.featureId;
          const selected = allFeatures.find(feature => String(feature.feature_entity_id || feature.feature_row_id) === String(state.feature));
          if (selected?.protein_id) {
            state.protein = selected.protein_id;
            state.selectedProteins = [selected.protein_id];
            renderSelectedProteins();
          }
          state.tab = "feature-inspection";
          setURLState(state);
          renderProteinList();
          renderTabs();
          await renderActiveTab();
        }));
      };
      panel.querySelectorAll("[data-feature-filter]").forEach(control => control.addEventListener("input", debounce(redraw, 80)));
      redraw();
    };

    const renderFeatureInspection = async () => {
      const feature = state.features.find(row => String(row.feature_entity_id || row.feature_row_id) === String(state.feature)) || state.features[0];
      if (!feature) { panel.innerHTML = empty("Select a called feature first."); return; }
      state.feature = feature.feature_entity_id || feature.feature_row_id;
      await renderProfiles(feature);
      panel.insertAdjacentHTML("afterbegin", `<div class="cv-card"><h2>Feature ${escapeHTML(state.feature)}</h2><p><span class="cv-badge">${escapeHTML(feature.feature_resolution_class || feature.feature_detection_class)}</span> Apex ${formatNumber(feature.apex)} | boundaries ${formatNumber(feature.left_pp)}-${formatNumber(feature.right_pp)} | apparent MW ${formatNumber(feature.apex_mw)} kDa | q-value ${formatNumber(feature.qvalue)} | score ${formatNumber(feature.coelution_score || feature.interaction_score)} | ${formatNumber(feature.edge_count)} network edges</p></div>`);
    };

    const renderComplexes = async () => {
      const rows = [
        ...(boot.manifest.capabilities.candidate_complexes ? await client.loadFile("candidate_complexes") : []),
        ...(boot.manifest.capabilities.expected_complexes ? await client.loadFile("expected_complexes") : [])
      ];
      const matching = rows.filter(row => !row.protein_id || row.protein_id === state.protein || String(row.members || "").split(/[;,]/).map(value => value.trim()).includes(state.protein));
      panel.innerHTML = `<div class="cv-card"><h2>Complex exploration</h2>${matching.length ? `<div class="cv-table-wrap"><table class="cv-data-table"><thead><tr><th>Complex</th><th>Type</th><th>Members</th><th>Completeness</th><th>Score</th></tr></thead><tbody>${matching.map(row => `<tr><td>${escapeHTML(row.complex_name || row.complex_id)}</td><td>${escapeHTML(row.complex_type || row.source)}</td><td>${escapeHTML(row.members)}</td><td>${formatNumber(row.completeness)}</td><td>${formatNumber(row.score || row.interaction_score)}</td></tr>`).join("")}</tbody></table></div>` : empty("No complex rows match this protein.")}</div>`;
    };

    const renderNetwork = async () => {
      const overlayAvailable = Boolean(boot.manifest.capabilities.cleavage_features && boot.manifest.capabilities.cleavage_network !== false && boot.manifest.files.cleavage_prioritized_network);
      const associations = overlayAvailable ? await client.loadFile("cleavage_prioritized_network") : [];
      if (state.tab !== "network") return;
      const conditions = [...new Set([...boot.networkEdges, ...associations].map(row => row.condition).filter(Boolean))];
      const clearFocus = state.cleavageNetworkFeatureKey ? '<button type="button" data-clear-cleavage-focus>Show all peptide associations</button>' : '';
      const overlayControl = overlayAvailable ? '<label class="cv-check"><input type="checkbox" data-network-filter="cleavage"' +
        (state.showCleavageNetwork === false ? "" : " checked") + '> Potential cleavage-derived associations</label>' : "";
      if (conditions.length && !conditions.includes(state.condition)) state.condition = conditions[0];
      panel.innerHTML = `<div class="cv-toolbar cv-network-toolbar"><label class="cv-label">Interacting protein / gene<input type="search" value="${escapeHTML(state.networkQuery)}" placeholder="e.g. Q9NRG9 or gene" title="Show direct interactions for a matching protein or gene in the selected condition" data-network-filter="query"></label>${conditions.length ? `<label class="cv-label">Condition<select data-network-filter="condition">${conditions.map(condition => `<option value="${escapeHTML(condition)}"${condition === state.condition ? " selected" : ""}>${escapeHTML(condition)}</option>`).join("")}</select></label>` : ""}<label class="cv-label"><span>${overlayAvailable ? "Minimum conventional score" : "Minimum interaction score"} <output data-network-score-label>${state.networkMinScore.toFixed(2)}</output></span><input type="range" min="0" max="1" step="0.01" value="${state.networkMinScore}" data-network-filter="score"></label><label class="cv-label">${overlayAvailable ? "Top conventional interactions" : "Top interactions"}<input type="number" min="1" max="250" step="1" value="${state.networkTopEdges}" data-network-filter="top-edges"></label><label class="cv-check cv-network-hub-filter" title="Restrict the network to connections of the selected protein"><input type="checkbox" data-network-filter="focus-only"${state.networkFocusOnly ? " checked" : ""}> Only active-protein hub</label>${overlayControl}${clearFocus}</div><div class="cv-network-panel"><div data-cleavage-focus-note hidden></div><div data-role="network-view"></div><section class="cv-card" data-cleavage-edge-details aria-live="polite" hidden></section></div>`;
      const redraw = () => {
        const threshold = finite(panel.querySelector("[data-network-filter='score']").value);
        const topEdges = Math.max(1, Math.min(250, finite(panel.querySelector("[data-network-filter='top-edges']")?.value, 80)));
        const condition = panel.querySelector("[data-network-filter='condition']")?.value || "";
        const focusOnly = Boolean(panel.querySelector("[data-network-filter='focus-only']")?.checked);
        const query = panel.querySelector("[data-network-filter='query']")?.value.trim() || "";
        state.condition = condition || state.condition;
        state.networkTopEdges = topEdges;
        state.networkMinScore = threshold;
        state.networkFocusOnly = focusOnly;
        state.networkQuery = query;
        panel.querySelector("[data-network-score-label]").textContent = threshold.toFixed(2);
        const edges = condition ? boot.networkEdges.filter(row => !row.condition || row.condition === condition) : boot.networkEdges;
        const conventionalNodes = condition ? boot.networkNodes.filter(row => !row.condition || row.condition === condition) : boot.networkNodes;
        state.showCleavageNetwork = Boolean(panel.querySelector("[data-network-filter='cleavage']")?.checked);
        const overlay = cleavageNetworkOverlay(state.showCleavageNetwork ? associations : [], condition,
          state.cleavageNetworkFeatureKey, state.cleavageNetworkFeatureKey ? state.cleavagePeakNodeId : "", boot.proteins);
        const note = panel.querySelector("[data-cleavage-focus-note]");
        note.hidden = !state.cleavageNetworkFeatureKey || !state.showCleavageNetwork;
        if (!note.hidden) note.textContent = overlay.edges.length + " prioritized potential cleavage-derived association" +
          (overlay.edges.length === 1 ? "" : "s") + " for the selected cleavage feature in " + condition + ".";
        const knownKeys = new Set(conventionalNodes.map(row => row.entity_key || row.node_id));
        const nodes = conventionalNodes.concat(overlay.nodes.filter(row => !knownKeys.has(row.entity_key)));
        const detail = panel.querySelector("[data-cleavage-edge-details]");
        detail.hidden = true;
        let inspected = null;
        panel.querySelector("[data-role='network-view']").innerHTML = networkView(nodes, edges, state.protein, (key, toggle) => {
          const node = nodes.find(row => (row.entity_key || row.node_id) === key);
          if (node?.protein_id) selectProtein(node.protein_id, true, toggle);
        }, root, {
          threshold,
          topEdges,
          focusOnly,
          query,
          proteinOnly,
          title: `Empirical network${state.condition ? ` - ${state.condition}` : ""}`,
          positions: state.networkNodePositions,
          focusedKey: state.networkFocusedNode,
          overlayEnabled: state.showCleavageNetwork,
          overlayEdges: overlay.edges,
          onInspectEdge: async edge => {
            inspected = edge;
            detail.hidden = false;
            detail.textContent = "Loading replicate scores…";
            try {
              const lanes = await client.loadShard("cleavage_network_lane_shards", edge.feature_key);
              if (detail.isConnected && inspected === edge) detail.innerHTML = cleavageEdgeDetails(edge,
                lanes.filter(row => row.condition === edge.condition && row.node_id === edge.node_id &&
                  row.partner_node_id === edge.partner_node_id));
            } catch (error) {
              if (detail.isConnected && inspected === edge) detail.textContent = error.message;
            }
          },
          onFocus: key => { state.networkFocusedNode = key; }
        });
        fitNetworkCanvas(panel);
      };
      panel.querySelector("[data-clear-cleavage-focus]")?.addEventListener("click", () => {
        state.cleavageNetworkFeatureKey = "";
        state.cleavagePeakNodeId = "";
        setURLState(state);
        renderNetwork();
      });
      panel.querySelector("[data-network-filter='condition']")?.addEventListener("change", event => {
        state.condition = event.target.value;
        state.cleavagePeakNodeId = "";
        setURLState(state);
        renderNetwork();
      });
      panel.querySelectorAll("[data-network-filter]").forEach(control => control.addEventListener("input", debounce(redraw, 80)));
      redraw();
    };

    const renderActiveTab = async () => {
      panel.innerHTML = `<div class="cv-loading">Loading ${escapeHTML(state.tab)}...</div>`;
      if (["contrast", "conditions", "profiles", "peptide-map", "ptm", "feature-inspection"].includes(state.tab)) await loadProteinData(state.protein);
      if (state.tab === "contrast") await renderProfiles(null, "contrast");
      else if (state.tab === "conditions") await renderProfiles(null, "conditions");
      else if (state.tab === "profiles") await renderProfiles(null, "profiles");
      else if (state.tab === "peptide-map") renderPeptideMap();
      else if (state.tab === "cleavage-features") await renderCleavage();
      else if (state.tab === "network") await renderNetwork();
      else if (state.tab === "ptm") renderPTM();
      else if (state.tab === "features") await renderFeatures();
      else if (state.tab === "feature-inspection") await renderFeatureInspection();
      else if (state.tab === "complexes") await renderComplexes();
    };

    const renderTabs = () => {
      roles("tabs").innerHTML = tabs.map(tab => `<button type="button" data-tab="${tab.id}" aria-selected="${tab.id === state.tab}">${escapeHTML(tab.label)}</button>`).join("");
      roles("tabs").querySelectorAll("[data-tab]").forEach(button => button.addEventListener("click", async () => {
        state.tab = button.dataset.tab;
        if (["contrast", "conditions"].includes(state.tab) && state.protein) state.selectedProteins = [state.protein];
        setURLState(state);
        renderSelectedProteins();
        renderProteinList();
        renderTabs();
        await renderActiveTab();
      }));
    };

    roles("clear-selection").addEventListener("click", async () => {
      state.selectedProteins = ["contrast", "conditions"].includes(state.tab) && state.protein ? [state.protein] : [];
      renderSelectedProteins();
      renderProteinList();
      await renderActiveTab();
    });
    roles("search").addEventListener("input", debounce(renderProteinList));
    roles("phospho-filter").addEventListener("change", renderProteinList);
    roles("proteoform-filter").addEventListener("change", renderProteinList);
    roles("proteoform-scope").addEventListener("change", renderProteinList);
    roles("semi-filter").addEventListener("input", debounce(renderProteinList, 80));
    if (boot.manifest.capabilities.differential_results) {
      const updateDifferentialFilters = () => {
        const enabled = roles("diff-apply").checked;
        roles("differential-filter-controls").hidden = !enabled;
        roles("shape-filter-wrap").hidden = !enabled || roles("diff-method").value !== "manhattan";
        renderProteinList();
      };
      roles("diff-apply").addEventListener("change", updateDifferentialFilters);
      for (const role of ["diff-method", "diff-p-kind", "diff-p", "diff-fc", "diff-shape"]) {
        roles(role).addEventListener("input", debounce(updateDifferentialFilters, 80));
        roles(role).addEventListener("change", updateDifferentialFilters);
      }
      roles("differential-filter-controls").hidden = true;
      roles("shape-filter-wrap").hidden = true;
    }
    renderSelectedProteins();
    renderProteinList();
    renderTabs();
    setURLState(state);
    await renderActiveTab();
    root.dispatchEvent(new CustomEvent("complexome-viewer-ready", { detail: { manifest: boot.manifest, mode } }));
    return { client, state, manifest: boot.manifest, destroy: () => { releaseNetworkViewport(); root.innerHTML = ""; root.className = ""; } };
  } catch (error) {
    releaseNetworkViewport();
    panel.innerHTML = `<div class="cv-error"><strong>Viewer could not load.</strong> ${escapeHTML(error.message)}<br><br>Serve this directory over HTTP(S); direct file:// loading is not supported.</div>`;
    throw error;
  }
}
