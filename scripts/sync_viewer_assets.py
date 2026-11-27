"""Install the canonical viewer and record its exact Git and asset provenance."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("portal_repository", type=Path)
    args = parser.parse_args()
    repository = Path(__file__).resolve().parents[1]
    source = repository / "data_viewer"
    target = args.portal_repository.resolve() / "static_viewers" / "complexome_explorer_app"
    if not (args.portal_repository / "functions" / "complexome_materialize.py").is_file():
        parser.error("The target must be a Proteomics-Dash-UM repository.")
    dirty = subprocess.check_output(
        ["git", "status", "--porcelain", "--", "data_viewer"], cwd=repository, text=True
    )
    if dirty.strip():
        parser.error("Commit the canonical viewer changes before installing assets.")
    revision = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=repository, text=True
    ).strip()
    files = {}
    for folder in ("shared", "minimal_viewer", "quant_viewer", "extended_viewer"):
        for path in (source / folder).rglob("*"):
            if path.is_file():
                files[path.relative_to(source).as_posix()] = path
    files.update({
        "schema/viewer_bundle.schema.json": source / "viewer_bundle.schema.json",
        "schema/portal_bundle.schema.json": source / "portal_bundle.schema.json",
        "schema/portal_data_dictionary.schema.json": source / "schema/portal_data_dictionary.schema.json",
        "schema/portal_data_dictionary_v1.0.0.json": source / "schema/portal_data_dictionary_v1.0.0.json",
    })
    hashes = {}
    for relative, path in sorted(files.items()):
        destination = target / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        # Git blobs retain the exact bytes that a Linux deployment checks out.
        source_path = path.relative_to(repository).as_posix()
        content = subprocess.check_output(
            ["git", "show", f"{revision}:{source_path}"], cwd=repository
        )
        destination.write_bytes(content)
        hashes[relative] = hashlib.sha256(content).hexdigest()
    build = re.search(
        r'data-viewer-build="([^"]+)"',
        (target / "minimal_viewer/index.html").read_text(encoding="utf-8"),
    ).group(1)
    manifest = {"pipeline_commit": revision, "viewer_build": build, "assets_sha256": hashes}
    (target / "upstream_manifest.json").write_bytes(
        (json.dumps(manifest, indent=2) + "\n").encode("utf-8")
    )
    print(json.dumps({"pipeline_commit": revision, "viewer_build": build, "assets": len(hashes)}))


if __name__ == "__main__":
    main()
