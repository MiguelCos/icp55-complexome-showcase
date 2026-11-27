"""Rebuild runtime assets while preserving completed scientific/browser data.

The optional viewer_build and viewer_rebuild manifest fields identify this
display-only derivation. Existing scientific metadata and relative file URLs
are preserved. Portal packages remain separate artifacts of the parent run.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shutil
import stat
import subprocess
import sys
import uuid


CHUNK_BYTES = 1024 * 1024
RUNTIME_DIRECTORIES = ("shared", "minimal_viewer", "quant_viewer", "extended_viewer")


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def absolute_path(value):
    # Preserve mapped drive paths. resolve() expands SMB mappings and MAXPATH.
    path = Path(value).expanduser().absolute()
    if ".." in path.parts:
        raise ValueError(f"Parent traversal is not accepted in a path: {path}")
    return path


def reject_link(path):
    attributes = path.lstat()
    reparse = getattr(attributes, "st_file_attributes", 0) & 0x400
    if stat.S_ISLNK(attributes.st_mode) or reparse:
        raise ValueError(f"Links and reparse points are not supported: {path}")


def relative_path(value):
    if not isinstance(value, str) or not value or any(char in value for char in '\\:\0<>"|?*'):
        raise ValueError(f"Unsafe bundle-relative path: {value!r}")
    path = PurePosixPath(value)
    reserved = {"CON", "PRN", "AUX", "NUL"}
    reserved.update(f"{prefix}{number}" for prefix in ("COM", "LPT") for number in range(1, 10))
    if not path.parts or path.is_absolute() or path.as_posix() != value:
        raise ValueError(f"Unsafe bundle-relative path: {value!r}")
    for part in path.parts:
        if part in (".", "..") or part.endswith((".", " ")) or part.split(".")[0].upper() in reserved:
            raise ValueError(f"Unsafe bundle-relative path: {value!r}")
    return Path(*path.parts)


def file_inventory(root):
    reject_link(root)
    files = {}
    case_names = set()
    for directory, folders, names in os.walk(root, followlinks=False):
        for name in folders + names:
            path = Path(directory) / name
            reject_link(path)
            relative = path.relative_to(root).as_posix()
            relative_path(relative)
            if path.is_file():
                if relative.casefold() in case_names:
                    raise ValueError(f"Case-colliding bundle paths: {relative}")
                files[relative] = path
                case_names.add(relative.casefold())
    return files


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(CHUNK_BYTES):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def read_json(path):
    def unique_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate JSON key {key!r} in {path}")
            result[key] = value
        return result

    return json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=unique_keys)


def git_snapshot(root, reports):
    def git(*arguments):
        return subprocess.check_output(
            ["git", "-C", str(root), *arguments], text=True, encoding="utf-8"
        )

    revision = git("rev-parse", "HEAD").strip()
    status = git("status", "--porcelain=v1", "--untracked-files=normal")
    (reports / "source_git_status.txt").write_text(status, encoding="utf-8")
    patch = subprocess.check_output(["git", "-C", str(root), "diff", "--binary", "HEAD"])
    (reports / "source_git_patch.diff").write_bytes(patch)
    return {
        "repository": str(root),
        "commit": revision,
        "branch": git("rev-parse", "--abbrev-ref", "HEAD").strip(),
        "dirty": bool(status.strip()),
        "status_path": str(reports / "source_git_status.txt"),
        "patch_path": str(reports / "source_git_patch.diff"),
    }


def copy_verified(source, destination, expected):
    destination.parent.mkdir(parents=True, exist_ok=True)
    observed = hashlib.sha256()
    with source.open("rb") as reader, destination.open("xb") as writer:
        while chunk := reader.read(CHUNK_BYTES):
            writer.write(chunk)
            observed.update(chunk)
    if observed.hexdigest() != expected or sha256(destination) != expected:
        raise ValueError(f"File checksum does not match the recorded input: {source}")


def source_assets(source_root, parent_files, viewer_build):
    source = source_root / "data_viewer"
    assets = {}
    folders = ["shared"]
    folders.extend(folder for folder in RUNTIME_DIRECTORIES[1:] if any(
        relative.startswith(folder + "/") for relative in parent_files
    ))
    if len(folders) == 1:
        raise ValueError("The parent bundle has no supported viewer entrypoint.")
    for folder in folders:
        for relative, path in file_inventory(source / folder).items():
            assets[f"{folder}/{relative}"] = path
        if folder != "shared":
            html = (source / folder / "index.html").read_text(encoding="utf-8")
            build = re.search(r'data-viewer-build="([^"]+)"', html)
            if not build or build.group(1) != viewer_build:
                raise ValueError(f"Canonical {folder} build must be {viewer_build}.")
    for relative, path in assets.items():
        if path.suffix in (".html", ".js"):
            cache_builds = re.findall(r"\?v=(cv-[A-Za-z0-9._-]+)", path.read_text(encoding="utf-8"))
            if any(build != viewer_build for build in cache_builds):
                raise ValueError(f"Canonical cache token differs from {viewer_build}: {relative}")
    required = {f"shared/{name}" for name in ("viewer-core.js", "data-client.js", "viewer.css")}
    required.update(f"{folder}/{name}" for folder in folders[1:] for name in ("index.html", "bootstrap.js"))
    if not required.issubset(assets):
        raise ValueError(f"Canonical runtime files are missing: {sorted(required - assets.keys())}")
    return assets


def rebuild(source_bundle, output_dir, reports_dir, source_root, run_id, viewer_build, parent_receipt=None):
    source_bundle, output_dir, reports_dir, source_root = map(
        absolute_path, (source_bundle, output_dir, reports_dir, source_root)
    )
    for path in (source_bundle, source_root):
        reject_link(path)
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", run_id):
        raise ValueError("The run ID must contain only letters, numbers, dots, underscores and hyphens.")
    if not re.fullmatch(r"cv-[A-Za-z0-9._-]+", viewer_build):
        raise ValueError("The viewer build must use a cv- identifier.")
    if output_dir.exists() or reports_dir.exists():
        raise FileExistsError("Output and report directories must both be new run locations.")
    for target in (output_dir, reports_dir):
        if target == target.parent or target.is_relative_to(source_bundle):
            raise ValueError("Output and reports must be outside the immutable source bundle.")
    if reports_dir.is_relative_to(output_dir) or output_dir.is_relative_to(reports_dir):
        raise ValueError("Output and report directories must be separate siblings or trees.")
    # Reject existing symlink/junction ancestors before any directory creation.
    for target in (output_dir, reports_dir, source_bundle, source_root):
        for ancestor in target.parents:
            if ancestor.exists():
                reject_link(ancestor)

    reports_dir.mkdir(parents=True, exist_ok=False)
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    token = uuid.uuid4().hex
    staging_name = f".vas-{token[:12]}"
    staging = output_dir.parent / staging_name
    owner = {"run_id": run_id, "token": token, "staging": str(staging)}
    owner_path = reports_dir / "staging_owner.json"
    provenance = {
        "schema_version": "complexome-static-assets-rebuild-v1",
        "run_id": run_id,
        "run_kind": "viewer_assets_only",
        "status": "running",
        "started_at": timestamp(),
        "invocation": [sys.executable, *sys.argv],
        "source_bundle": str(source_bundle),
        "output_dir": str(output_dir),
        "reports_dir": str(reports_dir),
        "viewer_build": viewer_build,
        "actual_stages": [],
        "runtime": {"python": sys.version, "platform": platform.platform(), "pid": os.getpid()},
    }
    receipt_path = reports_dir / "run_provenance.json"
    promoted = False
    try:
        provenance["source"] = git_snapshot(source_root, reports_dir)
        provenance["runner_sha256"] = sha256(Path(__file__).absolute())
        manifest_path = source_bundle / "viewer_manifest.json"
        manifest_hash = sha256(manifest_path)
        manifest = read_json(manifest_path)
        parent_files = file_inventory(source_bundle)
        checksums = manifest.get("checksums")
        if not isinstance(checksums, dict) or not checksums:
            raise ValueError("A completed parent bundle with populated checksums is required.")
        for relative, expected in checksums.items():
            relative_path(relative)
            if not isinstance(expected, str) or not re.fullmatch(r"sha256:[0-9a-f]{64}", expected):
                raise ValueError(f"Invalid checksum for {relative}.")
        if set(parent_files) != set(checksums) | {"viewer_manifest.json"}:
            raise ValueError("The parent file inventory differs from its checksummed manifest.")
        parent_builds = set()
        for relative, path in parent_files.items():
            if relative.endswith("/index.html") and relative.split("/")[0] in RUNTIME_DIRECTORIES:
                parent_builds.update(re.findall(r'data-viewer-build="([^"]+)"', path.read_text(encoding="utf-8")))
        if viewer_build in parent_builds:
            raise ValueError("Use a new canonical viewer build to invalidate the parent runtime cache.")
        parent_info = {"manifest_path": str(manifest_path), "manifest_sha256": manifest_hash}
        receipt_hash = None
        parent_artifact_path = None
        parent_artifact_hash = None
        if parent_receipt is not None:
            parent_receipt = absolute_path(parent_receipt)
            reject_link(parent_receipt)
            parent_status = read_json(parent_receipt)
            if parent_status.get("status") != "complete":
                raise ValueError("The supplied parent receipt must have status complete.")
            receipt_hash = sha256(parent_receipt)
            parent_info.update({"receipt_path": str(parent_receipt), "receipt_sha256": receipt_hash, "run_id": parent_status.get("run_id")})
            if parent_status.get("run_kind") == "viewer_assets_only":
                # A new renderer keeps the previous scientific producer lineage.
                lineage = parent_status.get("parent", {})
                parent_info["producer_source_commit"] = lineage.get("producer_source_commit")
                parent_info["scientific_parent_run_ids"] = lineage.get("scientific_parent_run_ids", [])
                if "portal_zip" in lineage:
                    parent_info["portal_zip"] = lineage["portal_zip"]
            else:
                parent_info["producer_source_commit"] = parent_status.get("source_commit") or parent_status.get("source", {}).get("commit")
                parent_info["scientific_parent_run_ids"] = parent_status.get("scientific_parent_run_ids", [])
            parent_artifact_path = parent_receipt.parent / "run_artifact_manifest.json"
            if parent_artifact_path.is_file():
                reject_link(parent_artifact_path)
                artifact_manifest = read_json(parent_artifact_path)
                if artifact_manifest.get("status") != "complete":
                    raise ValueError("The parent artifact manifest must have status complete.")
                parent_artifact_hash = sha256(parent_artifact_path)
                parent_info.update({"artifact_manifest_path": str(parent_artifact_path), "artifact_manifest_sha256": parent_artifact_hash})
                if "zip" in artifact_manifest:
                    parent_info["portal_zip"] = artifact_manifest["zip"]
        assets = source_assets(source_root, parent_files, viewer_build)
        asset_hashes = {relative: sha256(path) for relative, path in assets.items()}
        provenance.update({"parent": parent_info, "source_assets_sha256": asset_hashes})
        provenance["actual_stages"].append("validate_inputs")
        write_json(receipt_path, provenance)
        staging.mkdir(exist_ok=False)
        write_json(owner_path, owner)
        preserved = {}
        removed = []
        new_checksums = {}
        for relative, expected in sorted(checksums.items()):
            source = parent_files[relative]
            runtime = relative.split("/")[0] in RUNTIME_DIRECTORIES or relative == "upstream_manifest.json"
            if runtime:
                if sha256(source) != expected[7:]:
                    raise ValueError(f"Parent asset checksum does not match: {relative}")
                if relative not in assets and relative != "upstream_manifest.json":
                    removed.append(relative)
                continue
            destination = staging / relative_path(relative)
            copy_verified(source, destination, expected[7:])
            preserved[relative] = expected
            new_checksums[relative] = expected
        provenance["actual_stages"].append("copy_and_verify_unchanged_data")
        for relative, source in sorted(assets.items()):
            copy_verified(source, staging / relative_path(relative), asset_hashes[relative])
            new_checksums[relative] = "sha256:" + asset_hashes[relative]
        provenance["actual_stages"].append("install_canonical_assets")
        upstream = {
            "pipeline_commit": provenance["source"]["commit"],
            "viewer_source_commit": provenance["source"]["commit"],
            "producer_source_commit": parent_info.get("producer_source_commit"),
            "scientific_parent_run_ids": parent_info.get("scientific_parent_run_ids", []),
            "viewer_build": viewer_build,
            "assets_sha256": asset_hashes,
            "viewer_rebuild_run_id": run_id,
            "parent": parent_info,
            "application_specific_deltas": [],
        }
        write_json(staging / "upstream_manifest.json", upstream)
        new_checksums["upstream_manifest.json"] = "sha256:" + sha256(staging / "upstream_manifest.json")
        manifest["checksums"] = dict(sorted(new_checksums.items()))
        manifest["viewer_build"] = viewer_build
        manifest["viewer_rebuild"] = {"run_id": run_id, "created_at": timestamp(), "parent": parent_info}
        write_json(staging / "viewer_manifest.json", manifest)
        provenance["actual_stages"].append("regenerate_manifest_checksums")
        if sha256(manifest_path) != manifest_hash or (parent_receipt and sha256(parent_receipt) != receipt_hash):
            raise ValueError("The parent manifest or receipt changed during the rebuild.")
        if parent_artifact_hash and sha256(parent_artifact_path) != parent_artifact_hash:
            raise ValueError("The parent artifact manifest changed during the rebuild.")
        if any(sha256(path) != asset_hashes[relative] for relative, path in assets.items()):
            raise ValueError("Canonical source assets changed during the rebuild.")
        if sha256(Path(__file__).absolute()) != provenance["runner_sha256"]:
            raise ValueError("The asset-rebuild runner changed during execution.")
        staging.rename(output_dir)
        promoted = True
        provenance["actual_stages"].extend(["verify_input_stability", "atomic_promote_bundle"])
        provenance.update({
            "status": "complete", "finished_at": timestamp(),
            "preserved_files": len(preserved), "installed_assets": len(assets),
            "removed_runtime_assets": removed,
            "preserved_data_checksums": preserved,
            "output_manifest_sha256": sha256(output_dir / "viewer_manifest.json"),
            "upstream_manifest_sha256": sha256(output_dir / "upstream_manifest.json"),
            "metadata_fields_changed": ["checksums", "viewer_build", "viewer_rebuild"],
        })
        write_json(receipt_path, provenance)
        result = {"run_id": run_id, "status": "complete", "output_dir": str(output_dir), "viewer_build": viewer_build, "parent": parent_info}
        write_json(reports_dir / "result.json", result)
        report_hashes = {relative: sha256(path) for relative, path in file_inventory(reports_dir).items()}
        write_json(reports_dir / "run_artifact_manifest.json", {"status": "complete", "run_id": run_id, "reports_sha256": report_hashes, "viewer_manifest_sha256": provenance["output_manifest_sha256"]})
        return result
    except Exception as error:
        provenance.update({"status": "failed", "finished_at": timestamp(), "error": str(error), "output_promoted": promoted})
        write_json(receipt_path, provenance)
        if staging.exists() and not promoted:
            reject_link(staging)
            safe = staging.parent == output_dir.parent and staging.name == staging_name
            if not safe or not owner_path.is_file() or read_json(owner_path) != owner:
                raise RuntimeError(f"Refusing cleanup of unverified staging directory: {staging}") from error
            shutil.rmtree(staging)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source-bundle", "output-dir", "reports-dir", "source-root"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--viewer-build", required=True)
    parser.add_argument("--parent-receipt", type=Path)
    arguments = parser.parse_args()
    result = rebuild(**vars(arguments))
    print(json.dumps(result, ensure_ascii=False))


if __name__ == "__main__":
    main()
