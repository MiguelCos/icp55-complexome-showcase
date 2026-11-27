#!/usr/bin/env node

import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import vm from "node:vm";
import {
  cleavageNetworkOverlay,
  moveNetworkCoupledNodes,
  networkCoupledMovementWeights,
  networkInteractionEncoding
} from "../data_viewer/shared/viewer-core.js";

const candidate = {feature_key: "A27", condition: "WT", node_id: "semi|A|WT|1",
  protein_id: "A", peptide_id: "peptideA", apex: 15, partner_node_id: "WT||B|apex16",
  partner_protein_id: "B", partner_apex: 16, prioritized: true, score: 0.96};
const associations = ["scored", "no_counterpart", "incomplete"].map((baseline_status, i) =>
  ({...candidate, partner_node_id: candidate.partner_node_id + i, baseline_status, exclusive: i !== 0}));
const overlay = cleavageNetworkOverlay(associations, "WT", "A27", candidate.node_id);
assert.equal(overlay.nodes.length, 4);
assert.deepEqual(overlay.edges.map(edge => edge.showMidpoint), [false, true, false]);
assert.equal(cleavageNetworkOverlay(associations, "KO").edges.length, 0);
assert.equal(cleavageNetworkOverlay(associations, "WT", "A39").edges.length, 0);

const midpoint = networkInteractionEncoding(0.5);
assert.equal(midpoint.score, 0.5);
assert.ok(Math.abs(midpoint.strokeWidth - 2.4) < 1e-12);
assert.ok(Math.abs(midpoint.opacity - 0.54) < 1e-12);
assert.equal(midpoint.label, "0.5");
assert.equal(networkInteractionEncoding(-1).score, 0);
assert.equal(networkInteractionEncoding(2).score, 1);

const edges = [
  { source_entity_key: "A", target_entity_key: "B" },
  { source_entity_key: "A", target_entity_key: "E" },
  { source_entity_key: "B", target_entity_key: "C" },
  { source_entity_key: "E", target_entity_key: "C" },
  { source_entity_key: "C", target_entity_key: "D" },
  { source: "X", target: "Y" }
];
const weights = networkCoupledMovementWeights("A", edges);
assert.deepEqual(Object.fromEntries(weights), { B: 0.58, E: 0.58, C: 0.22 });
assert.equal(weights.has("A"), false);
assert.equal(weights.has("D"), false);
assert.deepEqual(Object.fromEntries(networkCoupledMovementWeights("X", edges)), { Y: 0.58 });

const positions = new Map([
  ["A", { x: 50, y: 50 }],
  ["B", { x: 40, y: 40 }],
  ["C", { x: 95, y: 20 }],
  ["D", { x: 25, y: 25 }],
  ["E", { x: 30, y: 30 }]
]);
const moved = moveNetworkCoupledNodes("A", positions, edges, 20, -20, {
  minX: 20,
  maxX: 100,
  minY: 20,
  maxY: 100
});
assert.deepEqual(moved, ["B", "E", "C"]);
assert.deepEqual(positions.get("B"), { x: 51.6, y: 28.4 });
assert.deepEqual(positions.get("E"), { x: 41.6, y: 20 });
assert.deepEqual(positions.get("C"), { x: 99.4, y: 20 });
assert.deepEqual(positions.get("D"), { x: 25, y: 25 });

const triangleWeights = networkCoupledMovementWeights("A", [
  { source_entity_key: "A", target_entity_key: "B" },
  { source_entity_key: "A", target_entity_key: "C" },
  { source_entity_key: "B", target_entity_key: "C" }
]);
assert.deepEqual(Object.fromEntries(triangleWeights), { B: 0.58, C: 0.58 });

const source = await readFile(new URL("../data_viewer/shared/viewer-core.js", import.meta.url), "utf8");
const context = vm.createContext({ TextEncoder });
vm.runInContext(source.replace(/^import .*\r?\n/gm, "").replace(/^export /gm, ""), context);

// Exercise the same SVG builder used after clicking the Network tab.
context.queueMicrotask = () => {};
const overlayMarkup = context.networkView(overlay.nodes, [], "A", () => {}, {},
  {overlayEnabled: true, overlayEdges: overlay.edges});
assert.equal((overlayMarkup.match(/<line data-cleavage-line/g) || []).length, 3);
assert.equal((overlayMarkup.match(/<circle data-cleavage-midpoint/g) || []).length, 1);
assert.match(overlayMarkup, /data-cleavage-midpoint="1"[^>]*fill="#000"/);

// Responsive SVG height can introduce horizontal or vertical letterboxing.
// Project known screen points back into the unchanged network coordinates.
for (const fixture of [
  {
    rect: { left: 100, top: 50, width: 320, height: 180 },
    points: [
      { clientX: 130, clientY: 50, x: 0, y: 0 },
      { clientX: 390, clientY: 230, x: 1040, y: 720 },
      { clientX: 330, clientY: 80, x: 800, y: 120 }
    ]
  },
  {
    rect: { left: 20, top: 30, width: 208, height: 360 },
    points: [
      { clientX: 20, clientY: 138, x: 0, y: 0 },
      { clientX: 228, clientY: 282, x: 1040, y: 720 },
      { clientX: 180, clientY: 162, x: 800, y: 120 }
    ]
  }
]) {
  const svg = { getBoundingClientRect: () => fixture.rect };
  for (const expected of fixture.points) {
    const actual = context.svgPointerPosition(svg, expected, 1040, 720);
    assert.ok(Math.abs(actual.x - expected.x) < 1e-9, "Horizontal drag position must account for SVG letterboxing.");
    assert.ok(Math.abs(actual.y - expected.y) < 1e-9, "Vertical drag position must account for SVG letterboxing.");
  }
}

const inverseMatrix = { a: 0.5, b: 0, c: 0, d: 2, e: -10, f: 20 };
const matrixSvg = {
  getScreenCTM: () => ({ inverse: () => inverseMatrix }),
  createSVGPoint: () => ({
    x: 0,
    y: 0,
    matrixTransform(matrix) {
      assert.equal(matrix, inverseMatrix);
      return { x: matrix.a * this.x + matrix.c * this.y + matrix.e, y: matrix.b * this.x + matrix.d * this.y + matrix.f };
    }
  }),
  getBoundingClientRect: () => { throw new Error("A valid screen CTM must take precedence over the rectangle fallback."); }
};
const transformedPoint = context.svgPointerPosition(matrixSvg, { clientX: 220, clientY: 40 }, 1040, 720);
assert.equal(transformedPoint.x, 100);
assert.equal(transformedPoint.y, 100);

// Export dimensions follow the current logical canvas, independently of CSS.
for (const dimensions of [{ width: 1040, height: 720 }, { width: 1486, height: 544 }]) {
  const exportAttributes = {};
  const responsiveStyles = new Set(["width", "height", "min-height", "max-height"]);
  let backgroundAttributes;
  context.document = {
    createElementNS: () => {
      backgroundAttributes = {};
      return { setAttribute: (name, value) => { backgroundAttributes[name] = value; } };
    }
  };
  context.prepareNetworkSvgForExternalApps({
    viewBox: { baseVal: dimensions },
    getAttribute: name => exportAttributes[name],
    setAttribute: (name, value) => { exportAttributes[name] = value; },
    style: { removeProperty: name => responsiveStyles.delete(name) },
    insertBefore: () => {},
    querySelectorAll: () => []
  });
  assert.equal(exportAttributes.width, String(dimensions.width));
  assert.equal(exportAttributes.height, String(dimensions.height));
  assert.equal(responsiveStyles.size, 0);
  assert.equal(backgroundAttributes.width, String(dimensions.width));
  assert.equal(backgroundAttributes.height, String(dimensions.height));
}

for (const required of [
  "networkNodePositions: new Map()",
  "networkFocusedNode",
  "data-network-edge-score",
  "networkEdgeHoverHTML",
  "savePosition(relatedKey)",
  "options.onFocus?.(options.focusedKey)"
]) {
  assert.equal(source.includes(required), true, `Missing canonical network behavior: ${required}`);
}
assert.equal(source.includes("function legacyNetworkViewUnused"), false);

console.log("viewer_network_smoke_ok");
