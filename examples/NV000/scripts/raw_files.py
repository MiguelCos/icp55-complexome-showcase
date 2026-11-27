"""List or retrieve the 174 public raw files and prepare portable FragPipe settings."""
import argparse
import csv
import hashlib
import json
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen

study = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--raw-dir", type=Path, help="Directory for selected RAWs")
parser.add_argument("--download", action="store_true", help="Download about 172 GB")
parser.add_argument("--setup", type=Path, help="Create a new FragPipe configuration directory")
parser.add_argument("--fasta", type=Path, help="Original target/decoy/cRAP FASTA for --setup")
args = parser.parse_args()
with (study / "data/metadata/raw_files.tsv").open(encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
print(f'{len(rows)} RAW files, {sum(int(r["bytes"]) for r in rows):,} bytes')
if (args.download or args.setup) and not args.raw_dir:
    parser.error("--raw-dir is required for download or setup")
if args.download:
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    receipt_dir = args.raw_dir / "receipts"
    receipt_dir.mkdir(exist_ok=True)
    for row in rows:
        dest = args.raw_dir / row["filename"]
        expected = int(row["bytes"])
        digest = hashlib.sha256()
        if dest.exists():
            if dest.stat().st_size != expected:
                raise SystemExit(f"Existing file has a different size: {dest}")
            with dest.open("rb") as handle:
                for block in iter(lambda: handle.read(1024 * 1024), b""):
                    digest.update(block)
            action = "present"
        else:
            with tempfile.NamedTemporaryFile(dir=args.raw_dir, suffix=".part", delete=False) as handle:
                part = Path(handle.name)
                try:
                    with urlopen(row["public_url"], timeout=120) as response:
                        for block in iter(lambda: response.read(1024 * 1024), b""):
                            digest.update(block)
                            handle.write(block)
                finally:
                    handle.close()
                if part.stat().st_size != expected:
                    raise SystemExit(f"Incomplete download: {part}")
                part.replace(dest)
            action = "downloaded"
        receipt = {"file": dest.name, "url": row["public_url"], "bytes": expected,
                   "local_sha256": digest.hexdigest(), "action": action,
                   "checked_at": datetime.now(timezone.utc).isoformat()}
        receipt_path = receipt_dir / (dest.name + ".json")
        if receipt_path.exists():
            previous = json.loads(receipt_path.read_text())
            if previous["local_sha256"] != receipt["local_sha256"]:
                raise SystemExit(f"Local bytes differ from previous receipt: {dest}")
        else:
            receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
if args.setup:
    if not args.fasta or not args.fasta.is_file():
        parser.error("--setup requires the logged search FASTA")
    config = study / "config/fragpipe"
    expected = (config / "search-fasta.sha256").read_text().split()[0]
    if hashlib.sha256(args.fasta.read_bytes()).hexdigest() != expected:
        raise SystemExit("Search FASTA digest differs from the February database.")
    raw_paths = [(args.raw_dir / r["filename"]).resolve() for r in rows]
    for row, path in zip(rows, raw_paths):
        if not path.is_file() or path.stat().st_size != int(row["bytes"]):
            raise SystemExit(f"Required acquisition missing or incomplete: {path}")
    args.setup.mkdir(parents=True, exist_ok=False)
    for name in ("full-search.workflow", "requantify.workflow"):
        template = (config / name).read_text(encoding="utf-8")
        (args.setup / name).write_text(template.replace("__SEARCH_FASTA__", args.fasta.resolve().as_posix()), encoding="utf-8")
    manifest = "".join(f"{p.as_posix()}\t\t\tDDA\n" for p in raw_paths)
    (args.setup / "files.fp-manifest").write_text(manifest, encoding="utf-8")
    print("Prepared", args.setup)
