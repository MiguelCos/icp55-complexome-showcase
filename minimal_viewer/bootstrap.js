import { mountComplexomeViewer } from "../shared/viewer-core.js?v=cv-20261126.2-icp55.1";

const query = new URLSearchParams(window.location.search);
mountComplexomeViewer(document.getElementById("complexome-viewer-root"), {
  manifestUrl: query.get("manifest") || "../viewer_manifest.json",
  mode: "minimal",
  updateDocumentTitle: true,
  initialProtein: query.get("protein"),
  initialTab: query.get("tab")
});
