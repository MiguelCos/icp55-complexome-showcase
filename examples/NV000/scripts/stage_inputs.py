"""Stage the six original R5 inputs into a fresh analysis directory and check their digests."""
import argparse
import csv
import gzip
import hashlib
import shutil
from pathlib import Path

study = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("destination", type=Path)
parser.add_argument("--native-cleavage", action="store_true", help="Stage the current paired cleavage-stage recipe")
args = parser.parse_args()
args.destination.mkdir(parents=True, exist_ok=False)
with (study / "config/r5-inputs.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        relative = Path(row["relative_project_path"])
        source = study / "data/NV000/r5-inputs" / relative.relative_to("data")
        dest = args.destination / relative
        dest.parent.mkdir(parents=True, exist_ok=True)
        compressed = source.with_name(source.name + ".gz")
        opener = gzip.open(compressed, "rb") if compressed.exists() else source.open("rb")
        digest = hashlib.sha256()
        with opener as src, dest.open("xb") as dst:
            for chunk in iter(lambda: src.read(1024 * 1024), b""):
                digest.update(chunk)
                dst.write(chunk)
        if digest.hexdigest() != row["sha256"] or dest.stat().st_size != int(row["bytes"]):
            raise SystemExit("Input identity mismatch: " + str(relative))
        print(digest.hexdigest(), relative)
run_id = "nv000_native_cleavage" if args.native_cleavage else "nv000_20261123_r5"
recipe = "native-cleavage.yaml" if args.native_cleavage else "r5.yaml"
run = args.destination / "runs" / run_id
run.mkdir(parents=True)
shutil.copyfile(study / "config" / recipe, run / "pipeline.yaml")
print("Configured", run / "pipeline.yaml")
