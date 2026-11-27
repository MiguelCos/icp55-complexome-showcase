#!/usr/bin/env node

import { presentationInitialTab } from "../data_viewer/shared/viewer-core.js";

const tabs = [
  { id: "profiles" },
  { id: "network" },
  { id: "contrast" }
];

const cases = [
  ["network", "network"],
  ["quantitative", "contrast"],
  ["calibration", "profiles"],
  ["unknown", ""]
];

for (const [defaultView, expected] of cases) {
  const actual = presentationInitialTab(
    { presentation: { default_view: defaultView } },
    tabs
  );
  if (actual !== expected) {
    throw new Error(`Expected ${defaultView} to resolve to ${expected}; received ${actual}.`);
  }
}

if (presentationInitialTab({ presentation: { default_view: "network" } }, [{ id: "profiles" }]) !== "") {
  throw new Error("An unavailable declared tab must fall back to the caller's first enabled tab.");
}

console.log("viewer_mode_smoke_ok");
