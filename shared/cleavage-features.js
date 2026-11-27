import { viewerHashBucket } from "./data-client.js?v=cv-20261126.2-icp55.1";

// The optional cleavage tables contain exact, measured peptide evidence.
// Keep the analysis identifiers intact when moving between this view and the existing charts.
const text = value => String(value ?? "");
const html = value => text(value).replace(/[&<>"']/g, char => ({
  "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
})[char]);
const number = value => value == null || value === "" || !Number.isFinite(Number(value))
  ? "—" : Number(value).toLocaleString(undefined, {maximumSignificantDigits: 4});
const flag = value => value === true || value === 1 || /^(true|1)$/i.test(text(value));
const list = value => (Array.isArray(value) ? value : text(value).split(";")).map(x => text(x).trim()).filter(Boolean);
const label = value => text(value).replaceAll("_", " ");
const cellKey = row => JSON.stringify([row.sample, Number(row.fraction)]);
const isC = row => row.orientation === "C" || /semi[_ -]?c/i.test(row.specificity);

export async function loadCleavageDetail(client, row) {
  const names = {peaks: "peak", profiles: "profile",
    conditions: "condition", membership: "membership"};
  const parts = await Promise.all(Object.entries(names).map(async ([name, source]) => {
    const bucket = await client.loadShard("cleavage_" + source + "_shards", row.feature_key);
    return [name, bucket.filter(item => item.feature_key === row.feature_key)];
  }));
  return {row, ...Object.fromEntries(parts), axis: await client.loadFile("cleavage_axis")};
}

export function cleavageSourceProfile(detail, fractions) {
  const {row, axis, profiles, membership} = detail;
  const columns = new Map(axis.map(point => [cellKey(point), point.profile_column]));
  const columnIndices = new Map(fractions.map((fraction, index) => [fraction.profile_column, index]));
  const values = Array(fractions.length).fill(null);
  const records = {};
  const conditions = new Set();
  for (const point of profiles) {
    const column = columns.get(cellKey(point));
    if (!column || !columnIndices.has(column) || !(Number(point.intensity) > 0)) continue;
    values[columnIndices.get(column)] = Number(point.intensity);
    conditions.add(point.condition);
    records[column] = {normalized_intensity: Number(point.intensity), raw_intensity: null, supported: true};
  }
  const side = /semi[_ -]?n/i.test(row.specificity) ? "N" : /semi[_ -]?c/i.test(row.specificity) ? "C" : "";
  const groups = Object.fromEntries(membership.map(lane => [lane.sample, label(lane.group_status)]));
  const assignments = Object.fromEntries(membership.filter(lane => lane.final_group_id).map(lane => [lane.sample, lane.final_group_id]));
  return {
    ...row, entity_key: "peptide::" + row.peptide_id, entity_id: row.peptide_id, entity_type: "peptide",
    peptide_sequence: row.sequence, modified_sequence: row.modified_sequence || row.peptide_id,
    semi_specific_side: side, cleavage_specificity_class: row.specificity, preceding_residue: row.preceding_residue || null,
    cleavage_source: true, cleavage_groups: groups, proteoform_ids_by_sample: assignments,
    cleavage_native_fractions: Object.fromEntries(axis.map(point => [point.profile_column, Number(point.fraction)])),
    peptide_measurement_records: records,
    peptide_measurement_values: Object.fromEntries(Object.entries(records).map(([column, record]) => [column, record.normalized_intensity])),
    source_conditions: [...conditions].join(";"), values
  };
}

const measurementCategories = ["Observed", "Reproducibly measured", "Reproducible migration peak"];

function matchesMeasurement(row, condition, category) {
  const observed = list(row.conditions_observed);
  if (!category) return !condition || observed.includes(condition);
  const peaks = list(row.conditions_with_peak);
  const reproducible = list(row.conditions_reproducible);
  return observed.some(laneCondition => {
    if (condition && laneCondition !== condition) return false;
    const status = peaks.includes(laneCondition) ? measurementCategories[2]
      : reproducible.includes(laneCondition) ? measurementCategories[1] : measurementCategories[0];
    return status === category;
  });
}

function networkStatus(row) {
  if (Number(row.n_exclusive) > 0) return "Exclusive prioritized edge";
  if (Number(row.n_prioritized) > 0) return "Prioritized edge";
  if (Number(row.n_evaluable) > 0) return "Evaluated, no prioritized edge";
  return Number(row.n_nearby_candidates) > 0 ? "Nearby candidates only" : "No nearby candidate";
}

function siteLabel(row) {
  const residue = isC(row) ? row.bond_p1 : row.bond_p1_prime;
  return text(residue) + text(row.site_position ?? row.start);
}

function familyKey(row) {
  return row.family_id ? JSON.stringify([row.protein_id, row.family_id]) : row.feature_key;
}

export function cleavageFamilies(rows, filters = {}, protein = "") {
  const families = new Map();
  const query = text(filters.query).trim().toLowerCase();
  for (const row of rows) {
    if (filters.scope === "selected" && row.protein_id !== protein) continue;
    const key = familyKey(row);
    if (!families.has(key)) families.set(key, {rows: [], matchedKeys: new Set(), prioritized: false});
    const family = families.get(key);
    family.rows.push(row);
    if (flag(row.prioritized)) family.prioritized = true;
    const searchText = [row.gene_name, row.protein_id, row.peptide_id, row.sequence, siteLabel(row)].join(" ").toLowerCase();
    if (query && !query.split(/\s+/).every(term => searchText.includes(term))) continue;
    if (!matchesMeasurement(row, filters.condition, filters.evidence)) continue;
    if (filters.orientation && row.orientation !== filters.orientation) continue;
    if (filters.position_min && (row.site_position == null || Number(row.site_position) < Number(filters.position_min))) continue;
    if (filters.position_max && (row.site_position == null || Number(row.site_position) > Number(filters.position_max))) continue;
    if (filters.priority_reasons && !list(row.priority_reasons).includes(filters.priority_reasons)) continue;
    if (filters.network && networkStatus(row) !== filters.network) continue;
    if (["stratum", "specificity", "bond_p2", "bond_p1", "bond_p1_prime", "bond_p2_prime"]
      .some(field => filters[field] && row[field] !== filters[field])) continue;
    family.matchedKeys.add(row.feature_key);
  }
  const prioritizedOnly = !filters.scope || filters.scope === "prioritized";
  // Map insertion order preserves the exported family rank, including source coverage tie-breaks.
  const result = [...families.values()].filter(family => family.matchedKeys.size && (!prioritizedOnly || family.prioritized));
  const start = family => Math.min(...family.rows.map(row => Number(row.site_position)));
  const gene = family => text(family.rows[0].gene_name || family.rows[0].protein_id);
  if (filters.sort === "position") result.sort((a,b) => start(a) - start(b) || gene(a).localeCompare(gene(b)));
  if (filters.sort === "protein") result.sort((a,b) => gene(a).localeCompare(gene(b)) || start(a) - start(b));
  for (const family of result) family.rows.sort((a, b) =>
    Number(a.family_order || a.start) - Number(b.family_order || b.start) || text(a.peptide_id).localeCompare(text(b.peptide_id)));
  return result;
}

function traces(detail) {
  const observed = new Map(detail.profiles.filter(point => point.intensity != null).map(point => [cellKey(point), Number(point.intensity)]));
  const cells = detail.axis.map(point => ({...point, intensity: observed.get(cellKey(point)) ?? null}));
  const lanes = new Map();
  cells.forEach(point => {
    if (!lanes.has(point.sample)) lanes.set(point.sample, []);
    lanes.get(point.sample).push(point);
  });
  if (!lanes.size) return "<p>Source fraction axis unavailable.</p>";
  const min = Math.min(...cells.map(point => Number(point.fraction)));
  const max = Math.max(...cells.map(point => Number(point.fraction)));
  const top = Math.max(1, ...cells.map(point => point.intensity ?? 0));
  const x = fraction => 8 + (fraction - min) / Math.max(1, max - min) * 480;
  const y = intensity => 42 - 39 * intensity / top;
  const plots = [...lanes].map(([sample, points]) => {
    let last = null;
    const svg = points.sort((a,b) => a.fraction - b.fraction).map(point => {
      if (!(point.intensity > 0)) { last = null; return ""; }
      const cx = x(point.fraction), cy = y(point.intensity);
      const line = last && point.fraction - last.fraction === 1 ? '<line x1="' + x(last.fraction) + '" y1="' + y(last.intensity) + '" x2="' + cx + '" y2="' + cy + '"/>' : "";
      last = point;
      const title = sample + " · F" + point.fraction + " · " + number(point.intensity) + " · " + number(point.calibrated_mw) + " kDa";
      return line + '<circle cx="' + cx + '" cy="' + cy + '" r="2"><title>' + html(title) + '</title></circle>';
    }).join("");
    const measured = points.filter(point => point.intensity > 0).length;
    return '<div class="cv-cleavage-lane"><span>' + html(sample) + '</span><svg viewBox="0 0 496 46" role="img" aria-label="' +
      html(sample + ", " + measured + " measured fractions") + '"><path d="M8 43H488"/>' + svg + '</svg><small>' + measured + '/' + points.length + '</small></div>';
  }).join("");
  return '<div class="cv-cleavage-traces">' + plots + '</div><p class="cv-muted">Physical fractions ' + min + '–' + max +
    ' · Shared normalized intensity scale 0–' + number(top) + '. Gaps show fractions without positive source intensity. ' +
    cells.filter(point => point.intensity === 0).length + ' recorded zeros; ' + cells.filter(point => point.intensity == null).length +
    ' fractions have no source record.</p>';
}

export function detailMarkup(detail, hasNetwork) {
  const {peaks} = detail;
  const section = (title, content) => '<section><h4>' + html(title) + '</h4>' + content + '</section>';
  const peakButtons = hasNetwork ? peaks.map(peak => '<button type="button" data-cleavage-network="' + html(peak.node_id) + '">' +
    html(peak.condition + ' network at F' + peak.apex) + '</button>').join(" ") : "";
  const links = '<div class="cv-toolbar"><button type="button" data-cleavage-shortlist>Add to peptide shortlist</button>' +
    '<button type="button" data-cleavage-destination="profiles">Profiles</button><button type="button" data-cleavage-destination="conditions">Conditions</button>' +
    '<button type="button" data-cleavage-destination="peptide-map">Peptide map</button>' + peakButtons + '</div>';
  return links + section("Source peptide profiles", traces(detail));
}

// Each bucket is decoded once. Only visible table rows request test results.
export function nativeTestLookup(client) {
  const buckets = new Map();
  return async key => {
    const bucket = viewerHashBucket(key, client.manifest.sharding.bucket_count);
    if (!buckets.has(bucket)) {
      const request = client.loadShard("cleavage_da_shards", key).then(rows => {
        const groups = new Map();
        for (const row of rows) {
          if (row.evidence_type !== "native_peptide_test") continue;
          if (!groups.has(row.feature_key)) groups.set(row.feature_key, []);
          groups.get(row.feature_key).push(row);
        }
        return groups;
      });
      request.catch(() => buckets.delete(bucket));
      buckets.set(bucket, request);
    }
    return (await buckets.get(bucket)).get(key) || [];
  };
}

function testCell(tests, method) {
  const selected = tests.filter(test => text(test.method).toLowerCase() === method);
  if (!selected.length) return '<small>No test</small>';
  return selected.map(test => {
    const peak = test.apex == null ? "" : "F" + number(test.apex) + " · ";
    const effect = test.effect_value ?? (method === "ccprofiler" ? test.log2fc : test.manhattan_log2_ratio);
    const status = test.test_status || "";
    const context = [test.contrast, test.effect_name, status].filter(Boolean).join(" · ");
    return '<div title="' + html(context) + '">' + html(peak) + number(effect) +
      ' · ' + number(test.adjusted_p_value) + '<small>' + html(test.contrast || "") +
      (/imput/i.test(status) ? ' · imputed' : '') + '</small></div>';
  }).join("");
}

export function mountCleavageExplorer(panel, index, options) {
  const {filters, protein, getDetail, shortlist, navigate, openNetwork} = options;
  const unique = values => [...new Set(values.filter(Boolean))].sort((a, b) => String(a).localeCompare(String(b)));
  const select = (field, title, values) => {
    const entries = values.map(value => Array.isArray(value) ? value : [value, label(value)]);
    return '<label class="cv-label">' + html(title) + '<select data-cleavage-filter="' + html(field) + '">' +
      entries.map(([value, title]) => '<option value="' + html(value) + '"' + (text(filters[field]) === text(value) ? ' selected' : '') + '>' + html(title) + '</option>').join("") + '</select></label>';
  };
  const criterion = (field, title, values) => select(field, title, [["","All"], ...unique(values)]);
  const main = select("scope","Show", [["prioritized","Prioritized"],["all","All features"],["selected","Selected protein"]]) +
    '<label class="cv-label">Protein / gene / peptide<input type="search" data-cleavage-filter="query" placeholder="Gene, accession, peptide or site" value="' + html(filters.query) + '"></label>' +
    criterion("condition","Detected in condition", index.flatMap(row => list(row.conditions_observed))) +
    select("sort","Sort by", [["priority","Priority"],["protein","Protein"],["position","Position"]]);
  const position = (field, title) => '<label class="cv-label">' + title + '<input type="number" min="1" step="1" data-cleavage-filter="' +
    field + '" value="' + html(filters[field] || "") + '"></label>';
  const criteria = select("evidence","Evidence in condition", [["","All"], ...measurementCategories]) +
    select("orientation","Boundary orientation", [["","All"],["N","N-terminal"],["C","C-terminal"]]) +
    position("position_min","Site from (aa)") + position("position_max","Site through (aa)") +
    [["stratum","Peptide location"],["specificity","Cleavage specificity"],["bond_p2","P2"],["bond_p1","P1"],["bond_p1_prime","P1′"],["bond_p2_prime","P2′"]]
    .map(([field,title]) => criterion(field, title, index.map(row => row[field]))).join("") +
    criterion("priority_reasons","Priority reason", index.flatMap(row => list(row.priority_reasons))) +
    (options.hasNetwork ? criterion("network","Network status", index.map(networkStatus)) : "");
  const downloadNames = {index:"Feature index", axis:"Fraction axis", profiles:"Source intensities", conditions:"Condition support",
    peaks:"Migration peaks", pairs:"Adjacent pairs", membership:"Native group assignments", differential:"Differential evidence",
    network:"Network candidates", network_lanes:"Network replicates", prioritized_network:"Prioritized network"};
  const downloads = Object.entries(options.downloadFiles || {}).flatMap(([name,path]) => {
    if (typeof path !== "string" || !options.baseUrl) return [];
    const url = new URL(path, options.baseUrl);
    return url.origin === options.baseUrl.origin && ["http:", "https:"].includes(url.protocol)
      ? ['<a href="' + html(url.href) + '" download>' + html(downloadNames[name] || label(name)) + '</a>'] : [];
  });
  const downloadList = downloads.length ? '<details class="cv-cleavage-downloads"><summary>Download evidence (TSV)</summary><div>' + downloads.join(" · ") + '</div></details>' : "";
  panel.innerHTML = '<div class="cv-card cv-cleavage-explorer"><h2>Cleavage features</h2>' + downloadList + '<div class="cv-toolbar">' + main +
    '</div><details class="cv-cleavage-filters"><summary>More filters</summary><div class="cv-toolbar">' + criteria +
    '</div></details><div data-cleavage-list></div></div>';
  const target = panel.querySelector("[data-cleavage-list]");
  const expanded = options.expanded;
  let active = options.active || "", observer;
  if (active) expanded.add(active);

  const displayDetail = async (key, scroll = false) => {
    const button = target.querySelector('[data-cleavage-expand="' + CSS.escape(key) + '"]');
    if (!button) return;
    button.setAttribute("aria-expanded", "true");
    const detailRow = document.createElement("tr");
    detailRow.dataset.cleavageDetails = key;
    detailRow.insertCell().colSpan = options.hasNetwork ? 8 : 7;
    button.closest("tr").after(detailRow);
    const cell = detailRow.firstElementChild;
    cell.textContent = "Loading peptide evidence…";
    try {
      const detail = await getDetail(key);
      if (!detail || !detailRow.isConnected) return;
      cell.innerHTML = detailMarkup(detail, options.hasNetwork);
      cell.querySelector("[data-cleavage-shortlist]").addEventListener("click", async event => {
        const button = event.currentTarget;
        const added = await shortlist(detail);
        button.textContent = added ? "Added to peptide shortlist" : "No aligned measured source trace";
      });
      cell.querySelectorAll("[data-cleavage-destination]").forEach(button => {
        if (!options.availableTabs.includes(button.dataset.cleavageDestination)) {button.remove(); return;}
        button.addEventListener("click", () => navigate(detail, button.dataset.cleavageDestination));
      });
      cell.querySelectorAll("[data-cleavage-network]").forEach(button => button.addEventListener("click", () => openNetwork(key, button.dataset.cleavageNetwork)));
      if (scroll) detailRow.previousElementSibling.scrollIntoView({block:"nearest"});
    } catch (error) {
      if (detailRow.isConnected) cell.textContent = "Could not load peptide evidence. " + error.message;
    }
  };
  const draw = (findActive = false) => {
    observer?.disconnect();
    const families = cleavageFamilies(index, filters, protein);
    const summary = families.reduce((n, family) => n + family.rows.length, 0);
    const rows = families.flatMap(family => family.rows.map(row => {
      const key = html(row.feature_key);
      const reference = [row.bond_p2,row.bond_p1].map(x => x || "·").join("") + " | " +
        [row.bond_p1_prime,row.bond_p2_prime].map(x => x || "·").join("");
      const adjacentContext = !family.matchedKeys.has(row.feature_key);
      const reasoning = flag(row.context_only) ? "Weaker partner context" : flag(row.digest_compatible) && !flag(row.pair_supported)
        ? "Digest-compatible singleton · origin ambiguous" : list(row.priority_reasons).map(label).join(" · ");
      const role = list(row.pair_role).map(label).join(" / ");
      return '<tr data-cleavage-row="' + key + '"' + (flag(row.context_only) || adjacentContext ? ' class="cv-cleavage-context"' : '') +
        '><td><button aria-expanded="false" type="button" data-cleavage-expand="' + key + '">' + html(row.gene_name || row.protein_id) +
        ' ' + html(siteLabel(row)) + '</button><small>' + html(row.protein_id) + '</small></td><td>' + html(row.peptide_id) +
        '<small>' + html(row.start) + '–' + html(row.end) + (role ? ' · ' + html(role) : '') + '</small></td><td>' + html(reference) +
        '<small>' + html(row.motif_names && list(row.motif_names).join(", ")) + '</small></td><td>' +
        html(list(row.conditions_observed).join(", ") || "No measured lane") + '</td><td>' + html(reasoning || label(row.priority_tier)) + (adjacentContext ? '<small>Adjacent partner outside filters</small>' : '') +
        '</td><td data-native="manhattan">…</td><td data-native="ccprofiler">…</td>' + (options.hasNetwork ? '<td>' + number(row.n_prioritized) + '</td>' : '') + '</tr>';
    })).join("");
    const matches = families.reduce((n, family) => n + family.matchedKeys.size, 0);
    const counts = '<div class="cv-toolbar">' + matches + ' matching peptides' + (summary > matches ? ' + ' +
      (summary - matches) + ' adjacent partners' : '') + ' · ' + families.length + ' families</div>';
    target.innerHTML = counts + (rows ? '<div class="cv-table-wrap cv-cleavage-scroll"><table class="cv-data-table cv-cleavage-table"><thead><tr><th>Protein / site</th><th>Peptide / position</th><th>P2 P1 | P1′ P2′</th><th>Detected in</th><th>Priority evidence</th><th>Manhattan<small>log₂ distance ratio · adjusted p</small></th><th>CCprofiler<small>log₂ FC · adjusted p</small></th>' + (options.hasNetwork ? '<th>Prioritized edges</th>' : '') + '</tr></thead><tbody>' + rows + '</tbody></table></div>' : '<p class="cv-muted">No cleavage features match this selection.</p>');
    const scroll = target.querySelector(".cv-cleavage-scroll");
    if (scroll) {
      observer = new IntersectionObserver(entries => {
        for (const entry of entries) {
          if (!entry.isIntersecting) continue;
          const row = entry.target;
          observer.unobserve(row);
          options.loadTests(row.dataset.cleavageRow).then(tests => {
            if (!row.isConnected) return;
            row.querySelectorAll("[data-native]").forEach(cell => { cell.innerHTML = testCell(tests,cell.dataset.native); });
          }).catch(() => row.querySelectorAll("[data-native]").forEach(cell => { cell.textContent = "Unavailable"; }));
        }
      }, {root:scroll, rootMargin:"240px 0px"});
      scroll.querySelectorAll("[data-cleavage-row]").forEach(row => observer.observe(row));
    }
    for (const key of expanded) void displayDetail(key, findActive && key === active);
  };
  target.addEventListener("click", event => {
    const button = event.target.closest("[data-cleavage-expand]");
    if (!button || event.detail > 1) return;
    const key = button.dataset.cleavageExpand;
    if (expanded.has(key)) {
      expanded.delete(key);
      button.setAttribute("aria-expanded", "false");
      button.closest("tr").nextElementSibling.remove();
      if (key === active) {
        active = [...expanded].reverse().find(openKey =>
          target.querySelector('[data-cleavage-expand="' + CSS.escape(openKey) + '"]')) || "";
        options.onFocus(active);
      }
    } else {
      expanded.add(key);
      active = key;
      options.onFocus(key);
      void displayDetail(key);
    }
  });
  target.addEventListener("dblclick", async event => {
    const selected = event.target.closest("[data-cleavage-row]");
    if (!selected) return;
    const detail = await getDetail(selected.dataset.cleavageRow);
    if (detail) await shortlist(detail);
  });
  panel.querySelectorAll("[data-cleavage-filter]").forEach(control => {
    control.addEventListener(["search","number"].includes(control.type) ? "input" : "change", () => {
      filters[control.dataset.cleavageFilter] = control.value;
      draw();
    });
  });
  panel.style.setProperty("--cv-cleavage-top", Math.max(0, panel.getBoundingClientRect().top) + "px");
  draw(Boolean(active));
}
