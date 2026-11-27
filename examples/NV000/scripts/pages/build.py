"""Build the public ICP55 viewer from the recorded NV000 export. Python 3.9+."""
import argparse
import csv
import hashlib
import html
import json
import re
from pathlib import Path
from string import Template
from urllib.parse import urlencode

from cleavage_index import write_index

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
REPO = STUDY.parents[1]
RELEASE = json.loads((REPO / "release.json").read_bytes())
PUBLIC = RELEASE["public_viewer"]
SOURCE_MANIFEST_HASH = "399b70b53b0a12eb632154d1824213493dc1d93efbe4c1d9bd115829335d2aa8"
EXCLUDED_FILES = ("cleavage_prioritized_network", "cleavage_network_shards", "cleavage_network_lane_shards")
EXCLUDED_TABLES = ("prioritized_network", "network", "network_lanes")
ASSETS = ("shared/cleavage-features.js", "shared/viewer-core.js", "shared/data-client.js", "shared/viewer.css",
          "quant_viewer/bootstrap.js", "quant_viewer/index.html", "minimal_viewer/bootstrap.js", "minimal_viewer/index.html")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def write_json(path, value):
    path.write_bytes((json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode())


def write_landing(site, keys):
    hits = []
    with (STUDY / "data/NV000/showcase/panels.tsv").open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            gene, protein = row["gene"], row["protein_id"]
            query = urlencode({"protein": protein, "tab": "cleavage-features", "cleavage": keys[protein, row["mature"]]})
            cleavage = "quant_viewer/index.html?" + html.escape(query)
            peptide_map = "quant_viewer/index.html?" + html.escape(urlencode({"protein": protein, "tab": "peptide-map"}))
            figure = f"figures/{gene}.svg"
            (site / figure).write_bytes((STUDY / "figures/NV000" / f"{gene}.svg").read_bytes())
            hits.append(f'<tr><th scope="row">{gene} <small>{protein}</small></th><td>{html.escape(row["site"])}</td>'
                        f'<td><a href="{cleavage}">Mature peptide</a> · <a href="{peptide_map}">Peptide map</a></td>'
                        f'<td><a href="{figure}">{gene} profiles</a></td></tr>')
    page = Template((HERE / "index.html").read_text(encoding="utf-8"))
    (site / "index.html").write_bytes(page.substitute(title=html.escape(RELEASE["project"]), hits="\n".join(hits)).encode())


def data_paths(manifest, checksums):
    # Only copy datasets advertised by this public manifest.
    paths = set(manifest["canonical_tables"].values()) | set(manifest["cleavage_features"]["downloads"].values())
    for descriptor in manifest["files"].values():
        if isinstance(descriptor, str):
            paths.add(descriptor)
        elif descriptor:
            for field in ("path_template", "part_path_template"):
                if descriptor.get(field):
                    pattern = re.escape(descriptor[field]).replace(r"\{bucket\}", "[0-9]+").replace(r"\{part\}", "[0-9]+")
                    paths.update(name for name in checksums if re.fullmatch(pattern, name))
    return paths


def build(source, site):
    manifest_bytes = (source / "viewer_manifest.json").read_bytes()
    if digest(manifest_bytes) != SOURCE_MANIFEST_HASH:
        raise ValueError("Expected the frozen nv000_cv06_20261126 viewer manifest")
    manifest = json.loads(manifest_bytes)
    parent_build = manifest["viewer_build"]
    if parent_build != PUBLIC["parent_viewer_build"] or manifest["counts"]["proteins"] != 904:
        raise ValueError("Unexpected viewer source")
    site.mkdir(parents=True, exist_ok=False)
    for path in ("browser", "cleavage", "figures"):
        (site / path).mkdir()
    parent_checksums = manifest.pop("checksums")
    manifest.pop("viewer_rebuild")
    manifest["project"]["title"] = RELEASE["project"]
    manifest["viewer_build"] = PUBLIC["build"]
    manifest["capabilities"]["cleavage_network"] = False
    for name in EXCLUDED_FILES:
        del manifest["files"][name]
    for name in EXCLUDED_TABLES:
        for section in ("downloads", "counts"):
            del manifest["cleavage_features"][section][name]

    for name in sorted(data_paths(manifest, parent_checksums) | {"viewer_bundle.schema.json"}):
        if re.search(r"cleavage[-/](?:(?:prioritized[-_])?network)", name):
            raise ValueError("Unexpected focused network file: " + name)
        data = (source / name).read_bytes()
        if "sha256:" + digest(data) != parent_checksums[name]:
            raise ValueError("Source checksum mismatch: " + name)
        if name in ("browser/cleavage-index.json", "cleavage/index.tsv"):
            continue
        destination = site / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        if name == "browser/metadata.json":
            meta = json.loads(data)
            old_title = meta["title"]
            meta["title"] = meta["project"]["title"] = RELEASE["project"]
            meta["comments"] = meta["comments"].replace(old_title, RELEASE["project"])
            for key in ("source_profile_tsv", "source_profile_tsvs", "source_metadata_jsons"):
                meta.pop(key, None)
            annotation = meta["protein_annotation"]
            annotation["source_fasta"] = Path(annotation["source_fasta"].replace("\\", "/")).name
            write_json(destination, meta)
        else:
            destination.write_bytes(data)
    keys = write_index(source, site)
    for name in ASSETS:
        path = site / name
        path.parent.mkdir(parents=True, exist_ok=True)
        text = (REPO / "data_viewer" / name).read_text(encoding="utf-8").replace(parent_build, PUBLIC["build"])
        if name.endswith(".html"):
            text = re.sub(r"<title>.*?</title>", "<title>" + html.escape(RELEASE["project"]) + "</title>", text)
        path.write_bytes(text.encode())
    write_landing(site, keys)
    (site / ".nojekyll").touch()
    (site / ".gitattributes").write_bytes(b"* -text\n")
    (site / "LICENSE.md").write_bytes((REPO / "LICENSE.md").read_bytes())
    write_json(site / "showcase-source.json", {
        "title": RELEASE["project"], "source_run": PUBLIC["parent_run"], "source_build": parent_build,
        "source_manifest_sha256": SOURCE_MANIFEST_HASH, "public_build": PUBLIC["build"],
        "viewer_source_commit": RELEASE["source_commit"], "scientific_profile_parent": manifest["project"]["id"],
        "profile_figure_parent": "nv000_20261123_r5", "cleavage_network": False,
    })
    files = sorted(p for p in site.rglob("*") if p.is_file())
    manifest["checksums"] = {p.relative_to(site).as_posix(): "sha256:" + digest(p.read_bytes()) for p in files}
    write_json(site / "viewer_manifest.json", manifest)
    print(f"{len(files)+1} files, {sum(p.stat().st_size for p in files)+(site/'viewer_manifest.json').stat().st_size:,} bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="nv000_cv06_20261126/data_viewer")
    parser.add_argument("output", type=Path, help="New static site directory")
    args = parser.parse_args()
    build(args.source, args.output)
