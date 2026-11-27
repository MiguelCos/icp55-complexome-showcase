"""Exercise committed-asset installation across Windows/Linux line endings."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).absolute().parents[1] / "scripts/sync_viewer_assets.py"


class SyncViewerAssetsTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="complexome_sync_fixture_")
        self.root = Path(self.temporary.name)
        self.source = self.root / "pipeline"
        self.portal = self.root / "portal"
        self.source.mkdir()
        (self.source / "scripts").mkdir()
        self.script = self.source / "scripts/sync_viewer_assets.py"
        shutil.copyfile(SCRIPT, self.script)
        (self.source / ".gitattributes").write_bytes(b"data_viewer/** text eol=lf\n")
        (self.portal / "functions").mkdir(parents=True)
        (self.portal / "functions/complexome_materialize.py").write_bytes(b"# fixture\n")
        self.target = self.portal / "static_viewers/complexome_explorer_app"
        self.files = {
            "shared/viewer-core.js": "shared/viewer-core.js",
            "shared/data-client.js": "shared/data-client.js",
            "shared/viewer.css": "shared/viewer.css",
            "schema/viewer_bundle.schema.json": "viewer_bundle.schema.json",
            "schema/portal_bundle.schema.json": "portal_bundle.schema.json",
            "schema/portal_data_dictionary.schema.json": "schema/portal_data_dictionary.schema.json",
            "schema/portal_data_dictionary_v1.0.0.json": "schema/portal_data_dictionary_v1.0.0.json",
        }
        for folder in ("minimal_viewer", "quant_viewer", "extended_viewer"):
            self.files[f"{folder}/index.html"] = f"{folder}/index.html"
            self.files[f"{folder}/bootstrap.js"] = f"{folder}/bootstrap.js"
        for destination, relative in self.files.items():
            path = self.source / "data_viewer" / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            if relative.endswith("index.html"):
                content = '<main data-viewer-build="cv-test"></main>\n'
            elif relative.endswith(".json"):
                content = '{"fixture":true}\n'
            else:
                content = f"/* {destination} */\n"
            path.write_bytes(content.replace("\n", "\r\n").encode("utf-8"))
        self.git("init", "--quiet")
        self.git("config", "core.autocrlf", "false")
        self.git("add", ".")
        self.git(
            "-c", "user.name=Fixture", "-c", "user.email=fixture@example.invalid",
            "commit", "--quiet", "-m", "Canonical LF assets",
        )
        self.revision = self.git("rev-parse", "HEAD").decode().strip()

    def tearDown(self):
        self.temporary.cleanup()

    def git(self, *arguments):
        return subprocess.run(
            ["git", *arguments], cwd=self.source, capture_output=True, check=True,
        ).stdout

    def sync(self):
        return subprocess.run(
            [sys.executable, str(self.script), str(self.portal)],
            cwd=self.source, capture_output=True, text=True,
        )

    def test_installs_committed_bytes_and_records_matching_hashes(self):
        core = self.source / "data_viewer/shared/viewer-core.js"
        self.assertIn(b"\r\n", core.read_bytes())
        self.assertEqual(self.git("status", "--porcelain", "--", "data_viewer"), b"")
        completed = self.sync()
        self.assertEqual(completed.returncode, 0, completed.stderr)
        manifest = json.loads((self.target / "upstream_manifest.json").read_bytes())
        self.assertEqual(manifest["pipeline_commit"], self.revision)
        self.assertEqual(manifest["viewer_build"], "cv-test")
        self.assertEqual(set(manifest["assets_sha256"]), set(self.files))
        for destination, relative in self.files.items():
            with self.subTest(asset=destination):
                committed = self.git("cat-file", "blob", f"HEAD:data_viewer/{relative}")
                self.assertNotIn(b"\r\n", committed)
                self.assertEqual((self.target / destination).read_bytes(), committed)
                self.assertEqual(
                    manifest["assets_sha256"][destination],
                    hashlib.sha256(committed).hexdigest(),
                )
        summary = json.loads(completed.stdout)
        self.assertEqual(summary["pipeline_commit"], self.revision)
        self.assertEqual(summary["viewer_build"], "cv-test")
        self.assertEqual(summary["assets"], len(self.files))

    def test_dirty_canonical_source_rejects_before_target_mutation(self):
        self.target.mkdir(parents=True)
        installed = self.target / "shared/viewer-core.js"
        installed.parent.mkdir()
        installed.write_bytes(b"previous installed renderer\n")
        manifest = self.target / "upstream_manifest.json"
        manifest.write_bytes(b'{"viewer_build":"previous"}\n')
        before = {
            path.relative_to(self.target).as_posix(): path.read_bytes()
            for path in self.target.rglob("*") if path.is_file()
        }
        core = self.source / "data_viewer/shared/viewer-core.js"
        core.write_bytes(core.read_bytes() + b"/* uncommitted behavior */\r\n")
        completed = self.sync()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("Commit the canonical viewer changes", completed.stderr)
        after = {
            path.relative_to(self.target).as_posix(): path.read_bytes()
            for path in self.target.rglob("*") if path.is_file()
        }
        self.assertEqual(after, before)


if __name__ == "__main__":
    unittest.main()
