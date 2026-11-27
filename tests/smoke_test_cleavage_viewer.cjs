// Serve the canonical viewer with a measured-only peptide absent from its processed profile and map tables.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const http = require("node:http");
const { chromium } = require("playwright");
const scaffold = path.resolve(__dirname, "../data_viewer");

const key = id => JSON.stringify(["P1", id]);
const rows = [
  {peptide_id:"n_VAQK", sequence:"VAQK", start:36, site_position:36, family_order:1, pair_role:"intermediate", context_only:true},
  {peptide_id:"n_AQK", sequence:"AQK", start:37, site_position:37, family_order:2, prioritized:true, pair_role:"mature", conditions_reproducible:"WT", bond_p1:"V", bond_p1_prime:"A", id_score_status:"available", id_score_source:"DIA-NN precursor", id_q_value_min:0.008}
].map(row => ({protein_id:"P1", gene_name:"HIBADH", end:39, feature_key:key(row.peptide_id), family_id:"P1-pair",
  conditions_observed:"WT", conditions_with_peak:"", specificity:"semi_Nterm", orientation:"N", priority_rank:1, priority_reasons:"measured support", ...row}));
const mature = rows[1];
const fractions = ["WT","KO"].flatMap(condition => [1,2].flatMap(replicate => [27,28,29,30].map(fraction => ({
  sample:condition + replicate, condition, replicate, original_fraction:fraction, fraction_order:fraction - 26,
  profile_column:condition + replicate + "|" + (fraction - 26), fraction, calibrated_mw:1000 / fraction
}))));
const measured = fractions.filter(f => f.condition === "WT" && [28,29].includes(f.fraction)).map(f => ({...f,
  intensity: f.replicate * f.fraction, feature_key:mature.feature_key}));
const payloads = {metadata:{title:"Cleavage viewer smoke"}, fractions, protein_index:[{protein_id:"P1",gene_name:"HIBADH"}],
  cleavage_index:rows, cleavage_axis:fractions, cleavage_profile_shards:measured,
  cleavage_membership_shards:[{feature_key:mature.feature_key,sample:"WT1", group_status:"not_admitted"}],
  cleavage_condition_shards:[{feature_key:mature.feature_key,condition:"WT",n_detected:2,n_lanes:2,n_supported:2},
    {feature_key:mature.feature_key,condition:"KO",n_detected:0,n_lanes:2,n_supported:0}],
  cleavage_da_shards:[{feature_key:mature.feature_key,evidence_type:"native_peptide_test",method:"Manhattan",test_status:"no test"}]};
const files = Object.fromEntries(Object.keys(payloads).map(name => [name,name.endsWith("_shards") ? {path_template:name + "-{bucket}.json"} : {path:name + ".json"}]));
const requests = [];
const server = http.createServer((req,res) => {
  const url = new URL(req.url,"http://localhost");
  const [,scope,...parts] = decodeURIComponent(url.pathname).split("/");
  const relative = parts.join("/");
  requests.push([scope,relative]);
  const json = data => {res.writeHead(200,{"Content-Type":"application/json"});res.end(JSON.stringify(data));};
  if (relative === "viewer_manifest.json") {
    const manifest = {schema_version:"complexome-viewer-v1",project:{id:"tiny",title:"Two conditions"},counts:{},
      capabilities:{profiles:true,multi_condition_profiles:true,peptide_map:true},sharding:{bucket_count:1},files:{...files}};
    if (scope === "on") manifest.capabilities.cleavage_features = true;
    if (scope === "off") Object.keys(manifest.files).filter(name => name.startsWith("cleavage")).forEach(name => delete manifest.files[name]);
    return json(manifest);
  }
  if (relative.endsWith(".json")) return json(payloads[relative.replace(/(?:-0)?\.json$/,"")] || []);
  const file = path.resolve(scaffold, relative);
  if (!file.startsWith(scaffold + path.sep) || !fs.existsSync(file)) {res.writeHead(404).end(); return;}
  res.writeHead(200,{"Content-Type": file.endsWith(".js") ? "text/javascript" : file.endsWith(".css") ? "text/css" : "text/html"});
  fs.createReadStream(file).pipe(res);
});
async function verifyFilters() {
  const {cleavageFamilies} = await import("../data_viewer/shared/cleavage-features.js");
  const strong = {...mature, protein_id:"P99", gene_name:"ZZZ", family_id:"top", feature_key:"top",
    conditions_observed:"WT; KO", conditions_reproducible:"KO", conditions_with_peak:"KO", orientation:"C", site_position:100};
  const ordered = [strong, ...rows];
  const matching = filters => cleavageFamilies(ordered, {scope:"prioritized",...filters});
  assert.deepEqual(matching({}).map(family => family.rows[0].gene_name),["ZZZ","HIBADH"],"Producer rank before alphabetical order");
  assert.deepEqual(matching({sort:"protein"}).map(family => family.rows[0].gene_name),["HIBADH","ZZZ"]);
  assert.equal(matching({evidence:"Reproducible migration peak",condition:"WT"}).length,0);
  assert.deepEqual([...matching({evidence:"Reproducible migration peak",condition:"KO"})[0].matchedKeys],["top"]);
  assert.deepEqual([...matching({orientation:"C",position_min:"100",position_max:"100",condition:"WT",evidence:"Observed"})[0].matchedKeys],["top"]);
  assert.equal(matching({orientation:"C",position_max:"99"}).length,0);
  const support = matching({condition:"WT",evidence:"Reproducibly measured"});
  assert.equal(support.length,1);
  assert.deepEqual([...support[0].matchedKeys],[mature.feature_key]);
  assert.deepEqual(support[0].rows,rows);
}

// Optional acceptance against the exported quantitative NV000 bundle.
async function verifyNV000(browser, viewerUrl) {
  const page = await browser.newPage({viewport:{width:1500,height:1000}});
  page.setDefaultTimeout(120000);
  const errors = [];
  page.on("pageerror", error => errors.push(error.message));
  const url = new URL(viewerUrl);
  url.searchParams.set("tab","cleavage-features");
  await page.goto(url.href);
  const search = page.locator("[data-cleavage-filter='query']");
  let detail;
  const expand = async (gene, site, featureKey = "") => {
    await search.fill(gene + " " + site);
    const row = featureKey ? page.locator("[data-cleavage-row='" + featureKey + "']") : page;
    const button = row.getByRole("button",{name:gene + " " + site,exact:true});
    const key = await button.getAttribute("data-cleavage-expand");
    detail = page.locator("[data-cleavage-details='" + key + "']");
    if (await button.getAttribute("aria-expanded") !== "true") await button.click();
    await detail.getByRole("heading",{name:"Source peptide profiles"}).waitFor();
  };
  const texts = async locator => locator.locator("tbody tr").evaluateAll(rows => rows.map(row => [...row.cells].map(cell => cell.textContent)));
  await search.fill("COX5B");
  const coxButtons = ["S30", "M31"].map(site => page.getByRole("button", {name:"COX5B " + site, exact:true}));
  for (const button of coxButtons) await button.click();
  for (const button of coxButtons) {
    const key = await button.getAttribute("data-cleavage-expand");
    const ownPanel = page.locator("[data-cleavage-row='" + key + "'] + [data-cleavage-details='" + key + "']");
    await ownPanel.getByRole("heading", {name:"Source peptide profiles"}).waitFor();
    assert.ok(await ownPanel.locator("svg circle").count() > 0);
  }
  await coxButtons[0].press("Enter");
  assert.equal(await coxButtons[1].getAttribute("aria-expanded"), "true");
  assert.equal(await page.locator("[data-cleavage-details]").count(), 1);
  await expand("UQCRC1","A39");
  const family = await page.locator("[data-cleavage-row]").allTextContents();
  assert.ok(family.some((row,i) => row.includes("F38") && family[i+1]?.includes("A39")));
  assert.equal(await detail.locator("table").count(), 0);
  assert.equal(await page.locator("[data-cleavage-page]").count(), 0);
  await detail.locator("[data-cleavage-shortlist]").click();
  await expand("UQCRC1","F38");
  await detail.locator("[data-cleavage-shortlist]").press("Enter");
  await page.waitForFunction(() => document.querySelectorAll("[data-remove-peptide]").length === 2);
  const deepLink = page.url();
  assert.equal(new URL(deepLink).searchParams.get("cleavage"), JSON.stringify(["P31930","n_FAQALQFVPETQVSLLDNGLR"]));
  const deep = await browser.newPage();
  await deep.goto(deepLink);
  await deep.locator("[data-cleavage-details]:visible [data-cleavage-shortlist]").waitFor({timeout:120000});
  assert.match(await deep.locator("[data-cleavage-expand][aria-expanded='true']").textContent(),/F38/);
  await deep.close();
  await expand("HIBADH","A37");
  const hibadh = page.locator("[data-cleavage-row]").filter({has: page.getByRole("button",{name:"HIBADH A37", exact:true})});
  assert.match(await hibadh.textContent(), /supported adjacent pair/);
  assert.doesNotMatch(await hibadh.textContent(), /supported pattern/);
  const titles = await detail.locator(".cv-cleavage-lane circle title").allTextContents();
  const overlap = titles.filter(title => /WT[24] · F2[89] ·/.test(title));
  assert.equal(overlap.length,4);
  assert.equal(titles.length,7);
  assert.ok(titles.every(title => title.startsWith("WT")));
  await detail.locator("[data-cleavage-destination='conditions']").click();
  await page.locator("[data-role='profile-display']").selectOption("individual");
  await page.waitForFunction(() => [...document.querySelectorAll(".cv-point[data-source-support] title")].filter(el => el.textContent.includes("ASKTPVGFIGLGNMGNPMAK")).length === 7);
  await page.locator("[data-tab='cleavage-features']").click();
  await expand("HSPD1","A27");
  await detail.getByRole("button",{name:"WT network at F15",exact:true}).click();
  const edge = page.locator("line[data-cleavage-line][aria-label*='to NNT']");
  await edge.waitFor();
  assert.equal(await edge.locator("..").locator("[data-cleavage-midpoint]").count(),0);
  await edge.press("Enter");
  const edgeDetail = page.locator("[data-cleavage-edge-details]");
  await edgeDetail.getByRole("heading",{name:/NNT/}).waitFor();
  const laneScores = await texts(edgeDetail);
  assert.equal(laneScores.length,4);
  assert.ok(laneScores.filter(row => Number(row.at(-1)) > 0).length >= 3);
  assert.match(await edgeDetail.textContent(), /Scored counterpart/);
  await page.locator("[data-tab='cleavage-features']").click();
  await expand("ECHS1","A28",JSON.stringify(["P30084","n_ASGANFEYIIAEK"]));
  const all = page.locator("[data-cleavage-filter='scope']");
  await all.selectOption("all");
  await search.fill("");
  assert.equal(await page.locator("[data-cleavage-row]").count(),6677);
  await page.setViewportSize({width:2545,height:1259});
  const viewport = await page.locator(".cv-cleavage-scroll").boundingBox();
  assert.ok(viewport.height > 800 && viewport.y + viewport.height >= 1200);
  await page.locator("[data-cleavage-row]").last().scrollIntoViewIfNeeded();
  await search.fill("PDHA1");
  const tested = page.locator("[data-cleavage-row='" + JSON.stringify(["P08559","n_FANDATFEIK"]) + "']");
  await tested.scrollIntoViewIfNeeded();
  await tested.locator("[data-native='manhattan']").getByText("ICP55.vs.WT", {exact:false}).first().waitFor();
  assert.match(await tested.locator("[data-native='manhattan']").textContent(), /-0.1207/);
  const cc = await tested.locator("[data-native='ccprofiler']").textContent();
  for (const expected of ["F6","F27","F38","-0.4213","0.9999"]) assert.ok(cc.includes(expected),expected);
  assert.equal(await page.locator("[data-cleavage-page]").count(),0);
  const downloads = page.locator(".cv-cleavage-downloads a[download]");
  assert.ok(await downloads.count() >= 8);
  const indexDownload = downloads.filter({hasText:"Feature index"});
  assert.ok((await page.request.head(await indexDownload.getAttribute("href"))).ok());
  assert.deepEqual(errors, []);
  console.log("NV000 cleavage browser verified", JSON.stringify({overlap, NNT_lane_scores: laneScores}));
  await page.close();
}

(async () => {
  await verifyFilters();
  await new Promise(resolve => server.listen(0,"127.0.0.1",resolve));
  const browser = await chromium.launch({headless:true, executablePath:process.env.CHROME_PATH || undefined});
  try {
    const base = "http://127.0.0.1:" + server.address().port;
    const page = await browser.newPage();
    const errors = [];
    page.on("pageerror", error => errors.push(error.message));
    await page.goto(base + "/off/minimal_viewer/index.html?tab=cleavage-features");
    await page.locator("[data-tab='profiles']").waitFor();
    assert.equal(await page.locator("[data-tab='cleavage-features']").count(),0);
    assert.equal(requests.filter(([scope,name]) => scope === "off" && name.includes("cleavage")).length,0);
    await page.goto(base + "/on/minimal_viewer/index.html?tab=cleavage-features");
    await page.locator("[data-tab='cleavage-features']").waitFor();
    const tabs = await page.locator("[data-tab]").evaluateAll(buttons => buttons.map(b => b.dataset.tab));
    assert.equal(tabs.indexOf("cleavage-features"),tabs.indexOf("peptide-map")+1);
    await page.locator("[data-cleavage-row]").first().waitFor();
    assert.deepEqual(await page.locator("[data-cleavage-row]").evaluateAll(els => els.map(e => e.dataset.cleavageRow)),rows.map(r => r.feature_key));
    await page.getByText("More filters",{exact:true}).click();
    await page.locator("[data-cleavage-filter='condition']").selectOption("WT");
    await page.locator("[data-cleavage-filter='evidence']").selectOption("Reproducibly measured");
    await page.locator("[data-cleavage-filter='orientation']").selectOption("N");
    await page.locator("[data-cleavage-filter='position_min']").fill("37");
    await page.getByText("Adjacent partner outside filters",{exact:true}).waitFor();
    await page.locator("[data-cleavage-filter='position_max']").fill("36");
    await page.getByText("No cleavage features match this selection.").waitFor();
    await page.locator("[data-cleavage-filter='position_max']").fill("37");
    await page.locator("[data-cleavage-filter='query']").fill("HIBADH A37");
    await page.getByRole("button",{name:"HIBADH A37"}).press("Enter");
    const detail = page.locator("[data-cleavage-details]:visible");
    await detail.getByRole("heading",{name:"Source peptide profiles"}).waitFor();
    assert.equal(await detail.locator("table").count(),0);
    assert.equal(await detail.locator("svg circle").count(),4);
    assert.equal(await detail.locator("svg line").count(),2);
    await page.locator("[data-cleavage-row]").nth(1).dblclick({position:{x:120,y:12}});
    await page.locator("[data-remove-peptide]").waitFor();
    await detail.locator("[data-cleavage-destination='peptide-map']").click();
    await page.locator("[data-shortlist-key].is-shortlisted").waitFor();
    assert.equal(await page.locator("[data-shortlist-key].is-shortlisted").count(),1);
    await page.locator("[data-role='map-condition']").selectOption("KO");
    assert.equal(await page.locator("[data-shortlist-key]").count(),0);
    await page.locator("[data-tab='conditions']").click();
    await page.waitForFunction(() => document.querySelector("[data-role='entity-level']")?.value === "shortlist");
    await page.locator("[data-role='profile-display']").selectOption("individual");
    await page.waitForFunction(() => document.querySelectorAll(".cv-point[data-source-support='measured']").length === 4);
    assert.equal(await page.locator("[data-role='sigma']").isDisabled(),true);
    await page.locator("[data-tab='profiles']").click();
    await page.waitForFunction(() => document.querySelector("[data-role='entity-level']")?.value === "shortlist");
    await page.locator("[data-role='profile-condition']").selectOption("KO");
    await page.getByText("No profiles are available for this selection.").waitFor();
    assert.deepEqual(errors,[]);
    console.log("cleavage_viewer_smoke_ok optional tab, pair context, measured shortlist, maps and charts");
    if (process.env.NV000_VIEWER_URL) await verifyNV000(browser, process.env.NV000_VIEWER_URL);
  } finally {await browser.close(); server.close();}
})().catch(error => {console.error(error);server.close();process.exitCode=1;});
