// Serve immutable fixtures with the current canonical viewer for browser regression checks.
const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const fs = require("node:fs");
const http = require("node:http");
const path = require("node:path");
const { chromium } = require("playwright");

const fixtures = process.argv.slice(2).map(directory => path.resolve(directory));
assert(fixtures.length, "Pass one or more frozen viewer-bundle directories.");
const canonical = path.resolve(__dirname, "../data_viewer");
const observedFiles = new Map();
const hash = file => crypto.createHash("sha256").update(fs.readFileSync(file)).digest("hex");
const server = http.createServer((request, response) => {
  const match = new URL(request.url, "http://localhost").pathname.match(/^\/(\d+)\/(.*)$/);
  if (!match || !fixtures[Number(match[1])]) { response.writeHead(404).end(); return; }
  const relative = decodeURIComponent(match[2]);
  const asset = /^(shared|minimal_viewer|quant_viewer|extended_viewer)\//.test(relative);
  const root = asset ? canonical : fixtures[Number(match[1])];
  const file = path.resolve(root, relative);
  if (!file.startsWith(root + path.sep) || !fs.existsSync(file) || !fs.statSync(file).isFile()) {
    response.writeHead(404).end(); return;
  }
  if (!asset && !observedFiles.has(file)) observedFiles.set(file, hash(file));
  const contentType = { ".js": "text/javascript", ".css": "text/css", ".html": "text/html", ".json": "application/json" }[path.extname(file)];
  response.writeHead(200, { "Content-Type": contentType || "application/octet-stream" });
  fs.createReadStream(file).pipe(response);
});

async function checkSvg(page, filename) {
  const button = page.locator(`[data-svg-export-filename='${filename}']`).first();
  const downloadEvent = page.waitForEvent("download");
  await button.click();
  const download = await downloadEvent;
  const xml = fs.readFileSync(await download.path(), "utf8");
  const result = await page.evaluate(source => {
    const doc = new DOMParser().parseFromString(source, "image/svg+xml");
    return {
      errors: doc.querySelectorAll("parsererror").length,
      foreign: doc.querySelectorAll("foreignObject").length,
      marks: doc.querySelectorAll("path,rect,circle,line,polyline,text").length,
      emptyEdges: [...doc.querySelectorAll(".cv-edge")].filter(edge => !edge.getAttribute("stroke") || edge.getAttribute("stroke") === "none").length
    };
  }, xml);
  assert.equal(result.errors, 0, filename);
  assert.equal(result.foreign, 0, filename);
  assert(result.marks > 0, filename);
  assert.equal(result.emptyEdges, 0, filename);
  return result;
}

async function checkPointEvidence(page, condition) {
  const peakIndex = await page.locator("[data-evidence-point]").evaluateAll((points, sourceCondition) =>
    points.map((point, index) => ({
      index,
      y: Number(point.getAttribute("cy")),
      source: point.getAttribute("data-profile-hover")
    }))
      .filter(point => point.y > 90 && point.y < 430 && point.source.includes(`; ${sourceCondition}`))
      .sort((a, b) => a.y - b.y)[0]?.index, condition);
  assert(Number.isInteger(peakIndex), `A positive ${condition} point must be available inside the plot bounds`);
  const point = page.locator("[data-evidence-point]").nth(peakIndex);
  await point.scrollIntoViewIfNeeded();
  const beforeHover = await point.boundingBox();
  await point.hover();
  const afterHover = await point.boundingBox();
  assert(beforeHover && afterHover);
  assert(Math.abs(beforeHover.y - afterHover.y) <= 0.5, "Hover labels must not move the profile point away from the pointer");
  await point.click();
  await page.locator(".cv-evidence-table tbody tr").first().waitFor();
  const columns = await page.locator(".cv-evidence-table tbody tr td:first-child").allTextContents();
  assert(columns.every(column => column.startsWith(condition)), "Evidence must retain its selected source condition");
  return columns.length;
}

(async () => {
  await new Promise(resolve => server.listen(0, "127.0.0.1", resolve));
  const browser = await chromium.launch({ headless: true, executablePath: process.env.CHROME_PATH || undefined });
  const results = [];
  try {
    for (const [index, directory] of fixtures.entries()) {
      const page = await browser.newPage({ viewport: { width: 1440, height: 1000 }, acceptDownloads: true });
      const errors = [];
      page.on("pageerror", error => errors.push(error.message));
      const manifest = JSON.parse(fs.readFileSync(path.join(directory, "viewer_manifest.json"), "utf8"));
      const protein = /ch005/i.test(directory) ? "P07256" : /ws001/i.test(directory) ? "O00231" : /aw001/i.test(directory) ? "O06944" : "";
      const entrypoint = manifest.capabilities.differential_results ? "quant_viewer" : "minimal_viewer";
      await page.goto(`http://127.0.0.1:${server.address().port}/${index}/${entrypoint}/index.html?tab=profiles&protein=${protein}`);
      await page.locator("[data-profile-chart]").first().waitFor({ timeout: 120000 });
      const result = { project: manifest.project.id, manifest_sha256: hash(path.join(directory, "viewer_manifest.json")), svg: {} };
      result.svg.profiles = await checkSvg(page, "complexome-profiles.svg");
      if (["O06944", "O00231"].includes(protein) && manifest.capabilities.fraction_evidence) {
        result.evidence_rows = {};
        const conditions = await page.locator("[data-role='profile-condition'] option").evaluateAll(options => options.map(option => option.value));
        const levels = await page.locator("[data-role='entity-level'] option").evaluateAll(options =>
          options.map(option => option.value).filter(level => ["protein", "proteoform"].includes(level)));
        const tabs = ["profiles"];
        if (await page.locator("[data-tab='conditions']").count()) tabs.push("conditions");
        for (const tab of tabs) {
          await page.locator(`[data-tab='${tab}']`).click();
          for (const condition of conditions) {
            if (tab === "profiles") await page.locator("[data-role='profile-condition']").selectOption(condition);
            for (const mode of ["condition_mean", "individual"]) {
              await page.locator("[data-role='profile-display']").selectOption(mode);
              for (const level of levels) {
                await page.locator("[data-role='entity-level']").selectOption(level);
                result.evidence_rows[`${tab}/${condition}/${mode}/${level}`] = await checkPointEvidence(page, condition);
              }
            }
          }
        }
        await page.locator("[data-tab='profiles']").click();
      }
      if (manifest.project.id === "ch005_joint_copf") {
        result.peptide_inventory = {};
        await page.locator("[data-role='entity-level']").selectOption("peptide");
        for (const [condition, expected] of Object.entries({ Mito: 263, Membrane: 270, Soluble: 189 })) {
          await page.locator("[data-role='profile-condition']").selectOption(condition);
          await page.waitForFunction(count => document.querySelectorAll("[data-peptide-inventory-row]").length === count, expected);
          result.peptide_inventory[condition] = await page.locator("[data-peptide-inventory-row]").count();
        }
      }
      if (manifest.presentation?.entity_level === "protein") {
        assert.equal(await page.locator("[data-role='entity-level']").inputValue(), "protein");
      }
      if (manifest.capabilities.peptide_map) {
        await page.locator("[data-tab='peptide-map']").click();
        const choices = await page.locator("[data-role='map-condition'] option").evaluateAll(options => options.map(option => option.value));
        for (const condition of choices) {
          await page.locator("[data-role='map-condition']").selectOption(condition);
          assert((await page.locator("[data-role='map-note']").textContent()).length > 0);
          if (protein === "O06944" && condition !== "all") {
            const labels = await page.locator(".cv-map-group-label").evaluateAll(elements =>
              elements.map(element => ({ text: element.textContent, width: element.clientWidth, scroll: element.scrollWidth })));
            assert(labels.every(label => label.text.startsWith("O06944")));
            assert(labels.every(label => label.scroll <= label.width), "Condition-focused AW001 labels must fit their header row");
            result.condition_map_labels = labels.map(label => label.text);
          }
        }
        await page.locator("[data-role='map-condition']").selectOption("all");
        await page.locator("[data-map-zoom-action='fit']").click();
        result.map_conditions = choices;
        if (protein === "O06944") {
          const labels = await page.locator(".cv-map-group-label").evaluateAll(elements =>
            elements.map(element => ({ text: element.textContent, width: element.clientWidth, scroll: element.scrollWidth })));
          assert(labels.every(label => label.text.startsWith("O06944")));
          assert(labels.every(label => label.scroll <= label.width), "AW001 map group labels must fit their header row");
          result.map_labels = labels.map(label => label.text);
        }
        result.svg.map = await checkSvg(page, "complexome-peptide-map.svg");
      }
      if (manifest.capabilities.network) {
        await page.locator("[data-tab='network']").click();
        await page.locator("[data-svg-export-kind='network']").waitFor();
        result.svg.network = await checkSvg(page, "complexome-network.svg");
        result.network_conditions = [];
        const conditions = await page.locator("[data-network-filter='condition'] option").evaluateAll(options => options.map(option => option.value));
        for (const condition of conditions) {
          await page.locator("[data-network-filter='condition']").selectOption(condition);
          await page.locator("[data-svg-export-kind='network']").waitFor();
          result.network_conditions.push(condition);
        }
      }
      if (manifest.capabilities.differential_results) {
        await page.locator("[data-tab='contrast']").click();
        await page.locator(".cv-contrast-protein-table").waitFor();
        result.contrast = true;
      }
      assert.deepEqual(errors, []);
      results.push(result);
      await page.close();
    }
    for (const [file, before] of observedFiles) assert.equal(hash(file), before, file);
    console.log(JSON.stringify({ results, unchanged_scientific_files: observedFiles.size }, null, 2));
  } finally {
    await browser.close();
    await new Promise(resolve => server.close(resolve));
  }
})().catch(error => { console.error(error); server.close(); process.exitCode = 1; });
