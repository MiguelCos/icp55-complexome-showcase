"""Bounded fixtures for immutable, viewer-only asset rebuilds."""

import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).absolute().parents[1] / "scripts" / "rebuild_static_viewer_assets.py"
SPEC = importlib.util.spec_from_file_location("rebuild_static_viewer_assets", SCRIPT)
BUILDER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BUILDER)


class AssetRebuildTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="complexome_assets_toy_")
        self.root = Path(self.temporary.name).absolute()
        self.source = self.root / "pipeline"
        self.parent = self.root / "parent" / "data_viewer"
        self.source.mkdir()
        self.parent.mkdir(parents=True)
        self.parent_reports = self.root / "parent" / "reports"
        self.parent_reports.mkdir()
        self.receipt = self.parent_reports / "viewer_export_provenance.json"
        self.parent_data = {
            "browser/data.json": b'{"protein_id":"P","profile":[1.25,0,3]}\n',
            "canonical/profiles.parquet": b"\x00\x01frozen-parquet-fixture\xff",
            "index.html": b'<a href="minimal_viewer/index.html">Dataset</a>\n',
            "viewer_bundle.schema.json": b'{"additionalProperties":true}\n',
        }
        old_assets = {
            "shared/viewer-core.js": b"export const version='old';\n",
            "shared/obsolete.js": b"obsolete runtime\n",
        }
        for folder in ("minimal_viewer", "extended_viewer"):
            old_assets[f"{folder}/index.html"] = b'<main data-viewer-build="cv-old"></main>\n'
            self.write_source(f"{folder}/index.html", '<main data-viewer-build="cv-test"></main>\n')
            self.write_source(f"{folder}/bootstrap.js", 'import "../shared/viewer-core.js?v=cv-test";\n')
        self.write_source("shared/viewer-core.js", "export const version='new';\n")
        self.write_source("shared/data-client.js", "export const client='canonical';\n")
        self.write_source("shared/viewer.css", "body { color: black; }\n")
        for relative, content in {**self.parent_data, **old_assets}.items():
            path = self.parent / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        self.manifest = {
            "schema_version": "complexome-viewer-v1",
            "project": {"id": "frozen_scientific_run", "title": "Dataset"},
            "presentation": {"application_entrypoint": "minimal_viewer"},
            "files": {"data": "browser/data.json"},
            "canonical_tables": {"profiles": "canonical/profiles.parquet"},
            "counts": {"proteins": 1},
            "checksums": {
                relative: "sha256:" + hashlib.sha256(content).hexdigest()
                for relative, content in {**self.parent_data, **old_assets}.items()
            },
        }
        BUILDER.write_json(self.parent / "viewer_manifest.json", self.manifest)
        BUILDER.write_json(self.receipt, {
            "status": "complete", "run_id": "parent_export",
            "source_commit": "producer-frozen-commit",
            "scientific_parent_run_ids": ["scientific_parent"],
        })
        BUILDER.write_json(self.parent_reports / "run_artifact_manifest.json", {
            "status": "complete", "zip": {"path": "parent_data.zip", "sha256": "recorded-parent-zip-hash"}
        })
        subprocess.run(["git", "init", "--quiet", str(self.source)], check=True)
        subprocess.run(["git", "-C", str(self.source), "add", "."], check=True)
        subprocess.run([
            "git", "-C", str(self.source), "-c", "user.name=Fixture",
            "-c", "user.email=fixture@example.invalid", "commit", "--quiet", "-m", "Fixture"
        ], check=True)

    def tearDown(self):
        self.temporary.cleanup()

    def write_source(self, relative, text):
        path = self.source / "data_viewer" / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    def build(self, namespace="derived"):
        return BUILDER.rebuild(
            source_bundle=self.parent,
            output_dir=self.root / namespace / "data_viewer",
            reports_dir=self.root / namespace / "reports",
            source_root=self.source,
            run_id=namespace,
            viewer_build="cv-test",
            parent_receipt=self.receipt,
        )

    def test_preserves_data_installs_assets_and_tracks_distinct_sources(self):
        result = self.build()
        output = Path(result["output_dir"])
        for relative, expected in self.parent_data.items():
            self.assertEqual((output / relative).read_bytes(), expected)
        for relative, path in BUILDER.file_inventory(self.source / "data_viewer").items():
            self.assertEqual((output / relative).read_bytes(), path.read_bytes())
        self.assertFalse((output / "shared/obsolete.js").exists())
        manifest = BUILDER.read_json(output / "viewer_manifest.json")
        for key, value in self.manifest.items():
            if key != "checksums":
                self.assertEqual(manifest[key], value)
        for relative, expected in manifest["checksums"].items():
            self.assertEqual("sha256:" + BUILDER.sha256(output / relative), expected)
        upstream = BUILDER.read_json(output / "upstream_manifest.json")
        self.assertEqual(upstream["viewer_build"], "cv-test")
        self.assertEqual(upstream["producer_source_commit"], "producer-frozen-commit")
        self.assertNotEqual(upstream["viewer_source_commit"], upstream["producer_source_commit"])
        self.assertEqual(upstream["scientific_parent_run_ids"], ["scientific_parent"])
        self.assertEqual(upstream["parent"]["portal_zip"]["path"], "parent_data.zip")
        self.assertEqual(set(BUILDER.file_inventory(output)), set(manifest["checksums"]) | {"viewer_manifest.json"})
        provenance = BUILDER.read_json(self.root / "derived/reports/run_provenance.json")
        self.assertEqual(provenance["status"], "complete")
        self.assertEqual(provenance["preserved_files"], len(self.parent_data))
        self.assertEqual(provenance["actual_stages"][-1], "atomic_promote_bundle")
        owner = BUILDER.read_json(self.root / "derived/reports/staging_owner.json")
        self.assertLessEqual(len(Path(owner["staging"]).name), 20)
        self.assertEqual(len(owner["token"]), 32)

    def test_rejects_output_collision(self):
        self.build()
        with self.assertRaises(FileExistsError):
            self.build()
        self.assertEqual((self.root / "derived/data_viewer/browser/data.json").read_bytes(), self.parent_data["browser/data.json"])

    def test_chained_rebuild_keeps_original_data_lineage(self):
        first = self.build()
        for path in BUILDER.file_inventory(self.source / "data_viewer").values():
            text = path.read_text(encoding="utf-8").replace("cv-test", "cv-next")
            path.write_text(text, encoding="utf-8")
        subprocess.run(["git", "-C", str(self.source), "add", "."], check=True)
        subprocess.run([
            "git", "-C", str(self.source), "-c", "user.name=Fixture",
            "-c", "user.email=fixture@example.invalid", "commit", "--quiet", "-m", "Next renderer"
        ], check=True)
        first_receipt = self.root / "derived/reports/run_provenance.json"
        second = BUILDER.rebuild(
            source_bundle=first["output_dir"],
            output_dir=self.root / "next/data_viewer",
            reports_dir=self.root / "next/reports",
            source_root=self.source,
            run_id="next",
            viewer_build="cv-next",
            parent_receipt=first_receipt,
        )
        upstream = BUILDER.read_json(Path(second["output_dir"]) / "upstream_manifest.json")
        first_upstream = BUILDER.read_json(Path(first["output_dir"]) / "upstream_manifest.json")
        self.assertNotEqual(upstream["viewer_source_commit"], first_upstream["viewer_source_commit"])
        self.assertEqual(upstream["producer_source_commit"], "producer-frozen-commit")
        self.assertEqual(upstream["scientific_parent_run_ids"], ["scientific_parent"])
        self.assertEqual(upstream["parent"]["portal_zip"], first_upstream["parent"]["portal_zip"])
        self.assertEqual(upstream["parent"]["run_id"], "derived")
        self.assertEqual(upstream["parent"]["receipt_path"], str(first_receipt))
        self.assertEqual(upstream["parent"]["manifest_path"], str(Path(first["output_dir"]) / "viewer_manifest.json"))
        receipt = BUILDER.read_json(self.root / "next/reports/run_provenance.json")
        self.assertNotIn("upstream_manifest.json", receipt["removed_runtime_assets"])
        for relative, expected in self.parent_data.items():
            self.assertEqual((Path(second["output_dir"]) / relative).read_bytes(), expected)

    def test_tamper_fails_and_cleans_only_owned_staging(self):
        (self.parent / "browser/data.json").write_bytes(b"changed input")
        sentinel = self.root / ".unrelated-staging"
        sentinel.mkdir()
        with self.assertRaisesRegex(ValueError, "checksum"):
            self.build()
        self.assertFalse((self.root / "derived/data_viewer").exists())
        self.assertEqual(list((self.root / "derived").glob(".vas-*")), [])
        self.assertTrue(sentinel.is_dir())
        self.assertEqual(BUILDER.read_json(self.root / "derived/reports/run_provenance.json")["status"], "failed")

    def test_rejects_unsafe_manifest_paths(self):
        self.manifest["checksums"]["../escape"] = "sha256:" + "0" * 64
        BUILDER.write_json(self.parent / "viewer_manifest.json", self.manifest)
        with self.assertRaisesRegex(ValueError, "Unsafe"):
            self.build()
        self.assertFalse((self.root / "escape").exists())

    def test_requires_completed_parent_receipt(self):
        BUILDER.write_json(self.receipt, {"status": "running"})
        with self.assertRaisesRegex(ValueError, "status complete"):
            self.build()

    def test_cli_uses_normal_entrypoint(self):
        completed = subprocess.run([
            sys.executable, str(SCRIPT), "--source-bundle", str(self.parent),
            "--output-dir", str(self.root / "cli/data_viewer"),
            "--reports-dir", str(self.root / "cli/reports"),
            "--source-root", str(self.source), "--run-id", "cli",
            "--viewer-build", "cv-test", "--parent-receipt", str(self.receipt)
        ], capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(completed.stdout)["status"], "complete")


if __name__ == "__main__":
    unittest.main()
