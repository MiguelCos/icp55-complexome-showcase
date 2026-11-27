// Exercise the public deep links in an installed Chromium browser. Node 22+.
const assert = require("node:assert/strict");
const fs = require("node:fs/promises");
const os = require("node:os");
const path = require("node:path");
const {spawn} = require("node:child_process");
const {setTimeout: delay} = require("node:timers/promises");

async function check(url, executable) {
  const profile = await fs.mkdtemp(path.join(os.tmpdir(), "icp55-browser-"));
  const browser = spawn(executable, ["--headless=new", "--no-first-run", "--disable-gpu",
    "--disable-background-networking", "--remote-debugging-port=0", "--user-data-dir=" + profile, "about:blank"],
    {stdio: "ignore", windowsHide: true});
  let socket;
  async function until(fn, label, ms = 60000) {
    const end = Date.now() + ms;
    while (Date.now() < end) {
      const result = await fn().catch(() => null);
      if (result) return result;
      await delay(150);
    }
    throw Error("Timed out waiting for " + label);
  }
  try {
    const port = await until(async () => (await fs.readFile(path.join(profile, "DevToolsActivePort"), "utf8")).split(/\r?\n/)[0], "Chromium");
    const tabs = await (await fetch("http://127.0.0.1:" + port + "/json/list")).json();
    socket = new WebSocket(tabs.find(t => t.type === "page").webSocketDebuggerUrl);
    await new Promise((resolve, reject) => {socket.onopen = resolve; socket.onerror = reject;});
    const pending = new Map(), errors = [], requests = [];
    let next = 0;
    socket.onmessage = ({data}) => {
      const msg = JSON.parse(data);
      if (msg.id && pending.has(msg.id)) {
        const {resolve, reject} = pending.get(msg.id);
        pending.delete(msg.id);
        if (msg.error) reject(Error(msg.error.message)); else resolve(msg.result);
      }
      if (msg.method === "Runtime.exceptionThrown") errors.push(msg.params.exceptionDetails.exception?.description || msg.params.exceptionDetails.text);
      if (msg.method === "Network.requestWillBeSent") requests.push(msg.params.request.url);
    };
    const send = (method, params = {}) => new Promise((resolve, reject) => {
      const id = ++next;
      pending.set(id, {resolve, reject});
      socket.send(JSON.stringify({id, method, params}));
    });
    const evaluate = async expression => {
      const r = await send("Runtime.evaluate", {expression, returnByValue:true, awaitPromise:true});
      if (r.exceptionDetails) throw Error(r.exceptionDetails.text);
      return r.result.value;
    };
    await send("Runtime.enable"); await send("Page.enable"); await send("Network.enable");
    const open = async href => {
      const nav = await send("Page.navigate", {url:href});
      assert.ok(!nav.errorText, nav.errorText);
      await until(() => evaluate("location.pathname === " + JSON.stringify(new URL(href).pathname) + " && document.readyState === 'complete'"), href);
    };
    await open(url);
    const links = await evaluate("Array.from(document.querySelectorAll('tbody tr'),r => ({gene:r.cells[0].firstChild.textContent.trim(),url:r.cells[2].firstElementChild.href,map:r.cells[2].lastElementChild.href}))");
    assert.deepEqual(links.map(row => row.gene), ["HSPD1", "UQCRC1", "NDUFAF7", "MTERF4"]);
    for (const row of links) {
      const key = new URL(row.url).searchParams.get("cleavage");
      await open(row.url);
      await until(() => evaluate("Array.from(document.querySelectorAll('[data-cleavage-details]')).some(el => el.dataset.cleavageDetails === " + JSON.stringify(key) + " && el.querySelector('.cv-cleavage-traces'))"), row.gene + " measured trace");
      assert.equal(await evaluate("document.querySelectorAll('[data-cleavage-network], [data-cleavage-filter=network]').length"), 0);
      assert.equal(await evaluate("document.querySelector('.cv-cleavage-table').tHead.innerText.includes('Prioritized edges')"), false);
      const plots = await evaluate("document.querySelectorAll('[data-cleavage-details] .cv-cleavage-traces svg').length");
      assert.equal(plots, 8, row.gene);
      console.log(row.gene, "measured traces for", plots, "lanes");
    }
    await open(links[0].map);
    await until(() => evaluate("document.querySelectorAll('.cv-map-band').length > 0").then(Boolean), "HSPD1 peptide map");
    await open(new URL("quant_viewer/index.html?protein=P10809&tab=network", url).href);
    await until(() => evaluate("!!document.querySelector('[data-network-filter=query]') && !!document.querySelector('.cv-network svg')"), "conventional network");
    assert.equal(await evaluate("document.querySelectorAll('[data-network-filter=cleavage]').length"), 0);
    assert.ok(!requests.some(p => /cleavage[/-](?:prioritized[-_])?network/.test(p)), "Unexpected request for focused network data");
    assert.deepEqual(errors, []);
    console.log("Conventional network and peptide map opened.");
  } finally {
    socket?.close();
    browser.kill();
    await fs.rm(profile, {recursive:true, force:true, maxRetries:8, retryDelay:300}).catch(() => {});
  }
}
const [url, browser] = process.argv.slice(2);
if (!url || !browser) throw Error("Supply a site URL ending in / and a Chromium executable.");
check(url, browser).catch(error => {console.error(error); process.exitCode = 1;});
