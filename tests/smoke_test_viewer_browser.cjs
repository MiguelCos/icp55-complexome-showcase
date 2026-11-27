#!/usr/bin/env node

const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright");

const nvViewerUrl = process.env.NV_VIEWER_URL;
const wsViewerUrl = process.env.WS_VIEWER_URL;
const outputDir = process.env.VIEWER_BROWSER_EVIDENCE_DIR;

assert(nvViewerUrl, "NV_VIEWER_URL is required.");
assert(wsViewerUrl, "WS_VIEWER_URL is required.");
assert(outputDir, "VIEWER_BROWSER_EVIDENCE_DIR is required.");

fs.mkdirSync(outputDir, { recursive: true });
fs.rmSync(path.join(outputDir, "browser-audit.failed.json"), { force: true });

const viewports = [
  { name: "desktop", width: 1440, height: 1000 },
  { name: "mobile", width: 390, height: 844 },
  { name: "above-breakpoint", width: 821, height: 900 },
  { name: "at-breakpoint", width: 820, height: 900 }
];
const allowedNodeColors = new Set(["#d9485f", "#805ad5", "#2f9e44"]);
const report = {
  generated_at: new Date().toISOString(),
  chromium: "",
  inputs: { nvViewerUrl, wsViewerUrl },
  shell_audits: [],
  evidence: {},
  network: {},
  peptide_map: {},
  states: {},
  errors: []
};

function withQuery(base, values) {
  const url = new URL(base);
  for (const [key, value] of Object.entries(values)) url.searchParams.set(key, value);
  return url.href;
}

async function waitForViewer(page) {
  await page.waitForSelector(".complexome-viewer [data-role='tabs'] button", { timeout: 120000 });
  await page.waitForFunction(() => {
    const panel = document.querySelector(".cv-tab-panel");
    return panel && !panel.matches(":has(> .cv-loading)");
  }, null, { timeout: 120000 });
  const error = await page.locator(".cv-error").allTextContents();
  assert.equal(error.length, 0, `Viewer rendered an error: ${error.join(" | ")}`);
}

function monitorPage(page, label) {
  page.on("pageerror", error => report.errors.push(`${label} pageerror: ${error.message}`));
  page.on("console", message => {
    if (message.type() === "error") report.errors.push(`${label} console: ${message.text()}`);
  });
  page.on("requestfailed", request => {
    report.errors.push(`${label} request failed: ${request.url()} (${request.failure()?.errorText || "unknown"})`);
  });
  page.on("response", response => {
    if (response.status() >= 400) report.errors.push(`${label} HTTP ${response.status()}: ${response.url()}`);
  });
}

async function shellAudit(browser, dataset, baseUrl, viewport) {
  const page = await browser.newPage({ viewport });
  const label = `${dataset}-${viewport.name}`;
  monitorPage(page, label);
  await page.goto(baseUrl, { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(page);
  const metrics = await page.evaluate(() => {
    const visibleButtons = [...document.querySelectorAll("button")].filter(button => {
      const rect = button.getBoundingClientRect();
      return rect.width > 0 && rect.height > 0;
    });
    return {
      title: document.querySelector("[data-role='title']")?.textContent?.trim() || "",
      activeTab: document.querySelector("[data-tab][aria-selected='true']")?.dataset.tab || "",
      rootWidth: document.documentElement.scrollWidth,
      viewportWidth: window.innerWidth,
      overflowingButtons: visibleButtons
        .filter(button => button.scrollWidth > button.clientWidth + 2 || button.scrollHeight > button.clientHeight + 2)
        .map(button => button.textContent.trim()).slice(0, 20)
    };
  });
  assert(metrics.title, `${label} has no viewer title.`);
  assert(metrics.activeTab, `${label} has no active tab.`);
  assert(metrics.rootWidth <= metrics.viewportWidth + 1, `${label} has global horizontal overflow (${metrics.rootWidth} > ${metrics.viewportWidth}).`);
  assert.deepEqual(metrics.overflowingButtons, [], `${label} has clipped button text.`);
  const screenshot = path.join(outputDir, `${label}.png`);
  await page.screenshot({ path: screenshot, fullPage: true });
  assert(fs.statSync(screenshot).size > 15000, `${label} screenshot appears blank.`);
  report.shell_audits.push({ dataset, viewport, ...metrics, screenshot: path.basename(screenshot) });
  await page.close();
}

async function evidenceAudit(browser) {
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  monitorPage(page, "nv-evidence");
  await page.goto(withQuery(nvViewerUrl, {
    protein: "P06576",
    tab: "profiles",
    level: "proteoform",
    profile_mode: "individual",
    plot_style: "line_points"
  }), { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(page);
  const points = page.locator(".cv-point[data-evidence-point]");
  assert(await points.count() > 0, "NV000 profile has no selectable evidence points.");
  const evidencePoint = page.locator(".cv-point[aria-label^='Peptide evidence for P06576_1 ']").first();
  assert(await evidencePoint.count() === 1, "NV000 P06576_1 evidence trace is missing.");
  // Replicate traces can overlap exactly. Keyboard activation verifies the
  // point's accessible interaction without choosing a different overlaid row.
  await evidencePoint.focus();
  await evidencePoint.press("Enter");
  await page.waitForFunction(() => {
    const panel = document.querySelector("[data-role='evidence']");
    return panel && !panel.querySelector(".cv-loading");
  }, null, { timeout: 120000 });
  const values = await page.evaluate(() => ({
    rows: document.querySelectorAll(".cv-evidence-table tbody tr").length,
    chartPoints: document.querySelectorAll(".cv-evidence-chart .cv-evidence-point").length,
    heading: document.querySelector("[data-role='evidence'] .cv-evidence-head span")?.textContent?.trim() || "",
    sourceFractions: [...document.querySelectorAll(".cv-evidence-table tbody tr td:first-child")].map(cell => cell.textContent.trim())
  }));
  assert(values.rows > 0, "Selected NV000 profile point returned no peptide-evidence rows.");
  assert(values.chartPoints > 0, "Selected NV000 profile point returned no plotted intensity values.");
  assert(values.sourceFractions.every(Boolean), "Peptide evidence lost its exact source-fraction identity.");
  const screenshot = path.join(outputDir, "nv-evidence-profile.png");
  await page.screenshot({ path: screenshot, fullPage: true });
  report.evidence = { ...values, screenshot: path.basename(screenshot) };
  await page.close();
}

async function networkAudit(browser) {
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  monitorPage(page, "ws-network");
  await page.goto(withQuery(wsViewerUrl, { tab: "network" }), { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(page);
  await page.waitForSelector("[data-network-node] circle", { timeout: 120000 });
  const before = await page.evaluate(() => {
    const groups = [...document.querySelectorAll("[data-network-node]")];
    const lines = [...document.querySelectorAll("[data-network-edge-line]")];
    const adjacency = new Map(groups.map(group => [group.dataset.networkNode, new Set()]));
    lines.forEach(line => {
      adjacency.get(line.dataset.networkSource)?.add(line.dataset.networkTarget);
      adjacency.get(line.dataset.networkTarget)?.add(line.dataset.networkSource);
    });
    const candidates = groups.map((group, index) => {
      const key = group.dataset.networkNode;
      const direct = [...(adjacency.get(key) || [])];
      const second = [...new Set(direct.flatMap(neighbor => [...(adjacency.get(neighbor) || [])]))]
        .filter(candidate => candidate !== key && !direct.includes(candidate));
      const circle = group.querySelector("circle");
      return { index, key, direct, second, x: Number(circle?.getAttribute("cx")), y: Number(circle?.getAttribute("cy")) };
    });
    const chosen = candidates.find(row => row.direct.length && row.second.length && row.x > 180 && row.x < 860 && row.y > 150 && row.y < 570)
      || candidates.find(row => row.direct.length && row.second.length);
    if (!chosen) return null;
    const position = key => {
      const circle = groups.find(group => group.dataset.networkNode === key)?.querySelector("circle");
      return circle ? { x: Number(circle.getAttribute("cx")), y: Number(circle.getAttribute("cy")) } : null;
    };
    const incident = lines.find(line => line.dataset.networkSource === chosen.key || line.dataset.networkTarget === chosen.key);
    const incidentIndex = incident?.dataset.networkEdgeLine;
    const score = incidentIndex == null ? null : document.querySelector(`[data-network-edge-score="${incidentIndex}"]`);
    return {
      chosen,
      source: position(chosen.key),
      direct: position(chosen.direct[0]),
      second: position(chosen.second[0]),
      incidentIndex,
      score: score ? { x: Number(score.getAttribute("x")), y: Number(score.getAttribute("y")) } : null,
      edgeCount: lines.length,
      scoreCount: document.querySelectorAll("[data-network-edge-score]").length,
      scoreLabels: [...document.querySelectorAll("[data-network-edge-score]")].map(node => node.textContent.trim()),
      colors: [...new Set([...document.querySelectorAll("[data-network-node] circle")].map(node => node.getAttribute("fill")))]
    };
  });
  assert(before, "Could not find a WS001 node with first- and second-order neighbors.");
  assert.equal(before.scoreCount, before.edgeCount, "Every visible edge must have an interaction-score label.");
  assert(before.scoreLabels.every(value => value && Number.isFinite(Number(value))), "Interaction-score labels must be numeric.");
  assert(before.colors.length > 0 && before.colors.every(color => allowedNodeColors.has(color)), `Unexpected network node colors: ${before.colors.join(", ")}`);

  const sourceCircle = page.locator("[data-network-node]").nth(before.chosen.index).locator("circle");
  const box = await sourceCircle.boundingBox();
  assert(box, "Chosen WS001 network node has no browser geometry.");
  await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
  await page.mouse.down();
  await page.mouse.move(box.x + box.width / 2 + 70, box.y + box.height / 2 + 45, { steps: 8 });
  await page.mouse.up();

  const after = await page.evaluate(({ key, directKey, secondKey, incidentIndex }) => {
    const position = nodeKey => {
      const circle = [...document.querySelectorAll("[data-network-node]")]
        .find(group => group.dataset.networkNode === nodeKey)?.querySelector("circle");
      return circle ? { x: Number(circle.getAttribute("cx")), y: Number(circle.getAttribute("cy")) } : null;
    };
    const score = document.querySelector(`[data-network-edge-score="${incidentIndex}"]`);
    return {
      source: position(key),
      direct: position(directKey),
      second: position(secondKey),
      score: score ? { x: Number(score.getAttribute("x")), y: Number(score.getAttribute("y")) } : null
    };
  }, {
    key: before.chosen.key,
    directKey: before.chosen.direct[0],
    secondKey: before.chosen.second[0],
    incidentIndex: before.incidentIndex
  });
  const distance = (a, b) => Math.hypot(a.x - b.x, a.y - b.y);
  const sourceMovement = distance(before.source, after.source);
  const directMovement = distance(before.direct, after.direct);
  const secondMovement = distance(before.second, after.second);
  const scoreMovement = distance(before.score, after.score);
  assert(sourceMovement > 10, `Dragged node moved only ${sourceMovement.toFixed(2)} SVG units.`);
  assert(directMovement > sourceMovement * 0.42 && directMovement < sourceMovement * 0.72, "Direct neighbor did not follow the 0.58 coupled movement.");
  assert(secondMovement > sourceMovement * 0.10 && secondMovement < sourceMovement * 0.35, "Second-order neighbor did not follow the 0.22 coupled movement.");
  assert(scoreMovement > 2, "Incident interaction-score label did not follow the dragged geometry.");

  const selectedBadgesBefore = await page.locator(".cv-protein-badge").count();
  await sourceCircle.click();
  await page.waitForTimeout(300);
  assert(await page.locator("[data-network-node] circle.cv-focused").count() === 1, "Single-click network focus was not retained.");
  assert.equal(await page.locator(".cv-protein-badge").count(), selectedBadgesBefore, "Single-click network focus unexpectedly changed profile badges.");

  const firstLine = page.locator("[data-network-edge-line]").first();
  await firstLine.hover({ force: true });
  await page.waitForFunction(() => {
    const tooltip = document.querySelector("[data-network-tooltip]");
    return tooltip && !tooltip.hidden && /Interaction score:/i.test(tooltip.textContent);
  });
  const tooltip = await page.locator("[data-network-tooltip]").innerText();
  const screenshot = path.join(outputDir, "ws-network-drag-score.png");
  await page.screenshot({ path: screenshot, fullPage: true });
  report.network = {
    node: before.chosen.key,
    edge_count: before.edgeCount,
    colors: before.colors,
    source_movement: sourceMovement,
    direct_neighbor_movement: directMovement,
    second_neighbor_movement: secondMovement,
    score_label_movement: scoreMovement,
    tooltip,
    screenshot: path.basename(screenshot)
  };
  await page.close();
}

async function peptideMapAudit(browser) {
  const page = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  monitorPage(page, "nv-peptide-map");
  await page.goto(withQuery(nvViewerUrl, { protein: "P06576", tab: "peptide-map" }), { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(page);
  await page.waitForSelector(".cv-peptide-map", { timeout: 120000 });
  const metrics = await page.evaluate(() => {
    const map = document.querySelector(".cv-peptide-map").getBoundingClientRect();
    const identified = [...document.querySelectorAll(".cv-peptide-ptm-mark")];
    const phospho = [...document.querySelectorAll(".cv-reference-ptm-mark.cv-ptm-phospho")];
    const generic = [...document.querySelectorAll(".cv-peptide-ptm-mark.cv-ptm-generic")];
    const inMap = node => {
      const rect = node.getBoundingClientRect();
      return rect.left >= map.left - 2 && rect.right <= map.right + 2 && rect.top >= map.top - 12 && rect.bottom <= map.bottom + 2;
    };
    const phosphoStyle = phospho[0] ? {
      height: getComputedStyle(phospho[0]).height,
      stemWidth: getComputedStyle(phospho[0]).width,
      headWidth: getComputedStyle(phospho[0], "::before").width,
      headHeight: getComputedStyle(phospho[0], "::before").height,
      headRadius: getComputedStyle(phospho[0], "::before").borderRadius
    } : null;
    return {
      identified: identified.length,
      referencePhospho: phospho.length,
      generic: generic.length,
      marksWithinMap: [...identified, ...phospho].every(inMap),
      phosphoStyle,
      activeTab: document.querySelector("[data-tab][aria-selected='true']")?.dataset.tab,
      proteinInUrl: new URL(location.href).searchParams.get("protein")
    };
  });
  assert(metrics.identified > 0, "P06576 peptide map has no identified PTM marks.");
  assert(metrics.referencePhospho > 0, "P06576 peptide map has no reference phosphosite lollipop.");
  assert(metrics.generic > 0, "P06576 peptide map has no identified generic PTM mark.");
  assert(metrics.marksWithinMap, "A PTM mark is outside the peptide-map coordinate surface.");
  assert.equal(metrics.phosphoStyle.height, "17px");
  assert.equal(metrics.phosphoStyle.stemWidth, "2px");
  assert.equal(metrics.phosphoStyle.headWidth, "10px");
  assert.equal(metrics.phosphoStyle.headHeight, "10px");
  assert.equal(metrics.phosphoStyle.headRadius, "50%");
  assert.equal(metrics.activeTab, "peptide-map", "Peptide-map deep link did not retain its tab.");
  assert.equal(metrics.proteinInUrl, "P06576", "Peptide-map deep link did not retain its protein.");
  await page.locator(".cv-map-wrap").evaluate(wrap => {
    const mark = wrap.querySelector(".cv-reference-ptm-mark.cv-ptm-phospho");
    if (mark) wrap.scrollLeft = Math.max(0, mark.offsetLeft - wrap.clientWidth / 2);
  });
  const screenshot = path.join(outputDir, "nv-peptide-map-lollipops.png");
  await page.locator(".cv-tab-panel .cv-card").screenshot({ path: screenshot });
  report.peptide_map = { ...metrics, screenshot: path.basename(screenshot) };
  await page.close();
}

async function stateAudit(browser) {
  const emptyPage = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  monitorPage(emptyPage, "ws-empty-state");
  await emptyPage.goto(withQuery(wsViewerUrl, { tab: "network" }), { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(emptyPage);
  await emptyPage.locator("[data-network-filter='query']").fill("__NO_SUCH_COMPLEXOME_PROTEIN__");
  await emptyPage.waitForSelector(".cv-network .cv-empty", { timeout: 30000 });
  const emptyText = await emptyPage.locator(".cv-network .cv-empty").innerText();
  const emptyScreenshot = path.join(outputDir, "state-empty-network.png");
  await emptyPage.locator(".cv-network-panel").screenshot({ path: emptyScreenshot });
  await emptyPage.close();

  const loadingPage = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  monitorPage(loadingPage, "nv-loading-state");
  await loadingPage.route("**/browser/shards/evidence/*.json", async route => {
    await new Promise(resolve => setTimeout(resolve, 1200));
    await route.continue();
  });
  await loadingPage.goto(withQuery(nvViewerUrl, {
    protein: "P06576",
    tab: "profiles",
    level: "proteoform",
    profile_mode: "individual"
  }), { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(loadingPage);
  const loadingPoint = loadingPage.locator(".cv-point[aria-label^='Peptide evidence for P06576_1 ']").first();
  await loadingPoint.focus();
  await loadingPoint.press("Enter");
  await loadingPage.waitForSelector("[data-role='evidence'] .cv-loading", { timeout: 30000 });
  const loadingText = await loadingPage.locator("[data-role='evidence'] .cv-loading").innerText();
  const loadingScreenshot = path.join(outputDir, "state-loading-evidence.png");
  await loadingPage.locator("[data-role='evidence']").screenshot({ path: loadingScreenshot });
  await loadingPage.waitForSelector(".cv-evidence-table tbody tr", { timeout: 120000 });
  await loadingPage.close();

  const errorPage = await browser.newPage({ viewport: { width: 1440, height: 1000 } });
  await errorPage.route("**/browser/shards/evidence/*.json", route => route.fulfill({
    status: 500,
    contentType: "application/json",
    body: "{}"
  }));
  await errorPage.goto(withQuery(nvViewerUrl, {
    protein: "P06576",
    tab: "profiles",
    level: "proteoform",
    profile_mode: "individual"
  }), { waitUntil: "domcontentloaded", timeout: 120000 });
  await waitForViewer(errorPage);
  const errorPoint = errorPage.locator(".cv-point[aria-label^='Peptide evidence for P06576_1 ']").first();
  await errorPoint.focus();
  await errorPoint.press("Enter");
  await errorPage.waitForSelector("[data-role='evidence'] .cv-error", { timeout: 30000 });
  const errorText = await errorPage.locator("[data-role='evidence'] .cv-error").innerText();
  assert(/Failed to load.*\(500\)/.test(errorText), `Unexpected evidence error state: ${errorText}`);
  const errorOverflow = await errorPage.evaluate(() => {
    const error = document.querySelector("[data-role='evidence'] .cv-error");
    return {
      page: document.documentElement.scrollWidth > window.innerWidth + 1,
      panel: error.scrollWidth > error.clientWidth + 1
    };
  });
  assert.deepEqual(errorOverflow, { page: false, panel: false }, "Evidence error URL overflows its responsive panel.");
  const errorScreenshot = path.join(outputDir, "state-error-evidence.png");
  await errorPage.locator("[data-role='evidence']").screenshot({ path: errorScreenshot });
  await errorPage.close();

  report.states = {
    empty: { text: emptyText, screenshot: path.basename(emptyScreenshot) },
    loading: { text: loadingText, screenshot: path.basename(loadingScreenshot) },
    error: { text: errorText, overflow: errorOverflow, screenshot: path.basename(errorScreenshot), expected_http_status: 500 }
  };
}

(async () => {
  const browser = await chromium.launch({ headless: true });
  report.chromium = browser.version();
  try {
    for (const viewport of viewports) {
      await shellAudit(browser, "nv", nvViewerUrl, viewport);
      await shellAudit(browser, "ws", wsViewerUrl, viewport);
    }
    await evidenceAudit(browser);
    await networkAudit(browser);
    await peptideMapAudit(browser);
    await stateAudit(browser);
  } finally {
    await browser.close();
  }
  assert.deepEqual(report.errors, [], `Browser errors were observed:\n${report.errors.join("\n")}`);
  fs.writeFileSync(path.join(outputDir, "browser-audit.json"), `${JSON.stringify(report, null, 2)}\n`);
  process.stdout.write(`viewer_browser_smoke_ok chromium=${report.chromium} screenshots=${report.shell_audits.length + 6}\n`);
})().catch(error => {
  report.errors.push(error.stack || error.message);
  fs.writeFileSync(path.join(outputDir, "browser-audit.failed.json"), `${JSON.stringify(report, null, 2)}\n`);
  console.error(error);
  process.exitCode = 1;
});
