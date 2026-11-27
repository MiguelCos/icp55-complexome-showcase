"""Verify the size and SHA-256 of every included object in the publication package."""
import csv
import hashlib
from pathlib import Path

study = Path(__file__).resolve().parents[1]
checked = 0
with (study / "data/metadata/objects.tsv").open(encoding="utf-8") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["location"] != "included":
            continue
        path = (study / row["path"]).resolve()
        if study not in path.parents:
            raise SystemExit("Invalid included path: " + row["path"])
        if not path.is_file() or path.stat().st_size != int(row["bytes"]):
            raise SystemExit("Missing or different-sized object: " + row["path"])
        digest = hashlib.sha256()
        with path.open("rb") as obj:
            for chunk in iter(lambda: obj.read(1024 * 1024), b""):
                digest.update(chunk)
        if digest.hexdigest() != row["sha256"]:
            raise SystemExit("SHA-256 mismatch: " + row["path"])
        checked += 1
print(f"Verified {checked} included objects.")
