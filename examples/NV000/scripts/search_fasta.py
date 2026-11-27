"""Rebuild the protein search database from the bundled UniProt snapshot and the public CCP cRAP sequences."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
from urllib.request import urlopen

STUDY = Path(__file__).resolve().parents[1]
CRAP_URL = ("https://raw.githubusercontent.com/CambridgeCentreForProteomics/camprotR/"
            "197a44685aba5e490cab3877f4ac7ec3ef3e989a/inst/extdata/cRAP_20190401.fasta.gz")
CRAP_SHA = "9423b82101cbb3c661d5992df61958903f4e9da3cecf298325000edd13e05f96"


def fasta_records(content):
    """Keep complete headers and join wrapped sequence lines."""
    records = {}
    for line in content.splitlines():
        if line.startswith(b">"):
            header = line[1:]
            records[header] = bytearray()
        elif line:
            records[header].extend(line)
    return {name: bytes(sequence) for name, sequence in records.items()}


def search_decoy(sequence):
    """Match the historical Philosopher reverseSeq midpoint and N-terminal Met rules."""
    if not sequence.startswith(b"M"):
        return sequence[::-1]
    reversed_sequence = bytearray(sequence[:1] + sequence[:0:-1])
    if len(sequence) % 2 and len(sequence) > 1:
        center = len(sequence) // 2
        reversed_sequence[center:center + 2] = reversed_sequence[center:center + 2][::-1]
    return bytes(reversed_sequence)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--contaminants", type=Path, help="Optional local copy of the pinned cRAP_20190401.fasta.gz")
args = parser.parse_args()
target = STUDY / "data/NV000/r5-inputs/reference/UP000005640_9606_homo_sapiens_reference_2025_03.fasta.gz"
targets = fasta_records(gzip.decompress(target.read_bytes()))
# This accession is in the March annotation FASTA and absent from the September search FASTA.
omitted = [name for name in targets if name.split(b"|")[1] == b"A0A0A0MTA2"]
if len(omitted) != 1:
    raise ValueError("Unexpected human reference version")
del targets[omitted[0]]
if args.contaminants:
    archive = args.contaminants.read_bytes()
else:
    with urlopen(CRAP_URL, timeout=60) as response:
        archive = response.read()
if hashlib.sha256(archive).hexdigest() != CRAP_SHA:
    raise ValueError("Contaminant archive digest mismatch")
sequences = fasta_records(gzip.decompress(archive))
by_digest = {hashlib.sha256(seq).hexdigest(): seq for seq in sequences.values()}
with (STUDY / "config/fragpipe/contaminant-headers.tsv").open(encoding="utf-8") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        targets[row["search_header"].encode()] = by_digest[row["sequence_sha256"]]
database = {b"rev_" + header: search_decoy(seq) for header, seq in targets.items()}
database.update(targets)
content = b"".join(b">" + name + b"\n" + database[name] + b"\n" for name in sorted(database))
digest = hashlib.sha256(content).hexdigest()
expected = (STUDY / "config/fragpipe/search-fasta.sha256").read_text().split()[0]
if digest != expected:
    raise ValueError("Reconstructed database differs from the NV000 search FASTA")
args.output.parent.mkdir(parents=True, exist_ok=True)
with args.output.open("xb") as handle:
    handle.write(content)
print(len(database), "sequences", digest, args.output)
