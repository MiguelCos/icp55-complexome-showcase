"""Extract the four showcase pairs, independent protein profiles and positive source cells from an R5 run."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("run", type=Path, help="Conventional R5 directory containing data/output")
parser.add_argument("output", type=Path, help="New lane_profiles.tsv file")
args = parser.parse_args()
study = Path(__file__).resolve().parents[2]
root = args.run / "data/output"
viewer = root / "viewer"


def unique_file(pattern):
    matches = list(viewer.glob(pattern))
    if len(matches) != 1:
        raise ValueError(f"Expected one {pattern} in {viewer}, found {len(matches)}")
    return matches[0]


with (study / "data/NV000/showcase/panels.tsv").open(encoding="utf-8") as handle:
    panels = list(csv.DictReader(handle, delimiter="\t"))
forms = {}
for panel in panels:
    for form in ("longer", "mature", "protein"):
        accession = panel["protein_id"]
        entity = accession if form == "protein" else panel[form]
        forms[accession, entity] = (panel["gene"], form)
metadata = json.loads(unique_file("*combined_meta*.json").read_bytes())
mass = list(map(float, metadata["MW"]))
if metadata["N_FRACTIONS"] != 44:
    raise ValueError("Expected the native NV000 axis of 44 fractions")
design = []
with (study / "data/NV000/r5-inputs/fraction_annotation.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        lane = row["condition"] + row["replicate"]
        fraction = int(row["fraction_number"])
        design.append((row["condition"], int(row["replicate"]), fraction, f"{lane}|{fraction}"))

# Values drawn in the viewer come from the two conventional terminal exports.
profiles = {}
for kind, pattern in (("protein", "*combined_profiles*.tsv"), ("peptide", "*pep_profiles*.tsv")):
    with unique_file(pattern).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if kind == "protein":
            profile_columns = [name for name in reader.fieldnames if "|" in name]
            if len(profile_columns) != len(mass) or set(profile_columns) != {col for _, _, _, col in design}:
                raise ValueError("Calibrated axis and native profile columns differ")
            mass_by_column = dict(zip(profile_columns, mass))
        for row in reader:
            key = row["protein_id"], row["Viewer_ID"]
            if key not in forms or (kind == "protein") != (forms[key][1] == "protein"):
                continue
            if kind == "protein" and row["feature_type"] != "protein":
                continue
            if key in profiles:
                raise ValueError(f"Multiple terminal profiles for {key}")
            profiles[key] = {col: row[col] if row[col] not in ("NA", "NaN") else "" for _, _, _, col in design}
if set(profiles) != set(forms):
    raise ValueError("One or more showcase profiles are unavailable")

# Positive normalized measurements determine detection independently of the rendered profiles.
positive = {}
normalized = root / "normalized/diann_normalized_input_long_loess.tsv.gz"
with gzip.open(normalized, "rt", encoding="utf-8-sig", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        key = row["protein_id"], row["peptide_id"]
        if key not in forms:
            continue
        value = row["Intensity_loess"]
        if value in ("", "NA", "NaN") or not math.isfinite(float(value)) or float(value) <= 0:
            continue
        cell = key, row["profile_col"]
        if cell in positive:
            raise ValueError(f"Duplicate source measurement for {cell}")
        positive[cell] = value

args.output.parent.mkdir(parents=True, exist_ok=True)
with args.output.open("x", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["gene", "protein_id", "form", "entity_id", "condition", "replicate",
                     "fraction", "mw_kda", "profile_intensity", "source_intensity"])
    for key, (gene, form) in forms.items():
        for condition, replicate, fraction, column in design:
            writer.writerow([gene, key[0], form, key[1], condition, replicate, fraction,
                             mass_by_column[column], profiles[key][column], positive.get((key, column), "")])
