"""Project native cleavage evidence into the public index and its TSV download."""
import csv
import json
from collections import defaultdict

# Order and labels mirror cleavage_feature_priority() in cleavage_feature_evidence.R.
REASONS = [
    ("motif_supported", "supported pattern"),
    ("pair_supported", "supported adjacent pair"),
    ("one_condition", "reproducible in one condition only"),
    ("measured_change", "concordant measured abundance change"),
    ("native_da_significant", "native peptide differential test"),
]
EDGE_FIELDS = {"network_priority", "n_nearby_candidates", "n_evaluable", "n_prioritized", "n_exclusive"}
DISPLAY_FIELDS = ("priority_reasons", "priority_rank", "priority_tier", "prioritized",
                  "context_only", "prioritized_context", "family_rank", "family_order")


def public_order(rows):
    families = defaultdict(list)
    for row in rows:
        reasons = [(rank, name) for rank, (field, name) in enumerate(REASONS, 1) if row[field]]
        # The native stage assigns extra adjacent context after family priority is known.
        context = row["specificity"] == "specific" and not row["pair_supported"] and not row["digest_compatible"]
        row["context_only"] = context
        row["priority_reasons"] = "; ".join(name for _, name in reasons)
        row["prioritized"] = bool(reasons) and not row["digest_compatible"] and not context
        if row["digest_compatible"]:
            rank, tier = 10, "digest-compatible singleton"
        elif row["prioritized"]:
            rank, tier = reasons[0]
        elif not context and row["n_peak_conditions"] > 0:
            rank, tier = 7, "reproducible migration peak"
        elif not context and row["n_supported_conditions"] > 0:
            rank, tier = 8, "reproducible measurement"
        else:
            rank, tier = 9, "observed or adjacent context"
        row.update(priority_rank=rank, priority_tier=tier)
        families[row["family_id"]].append(row)
    for family in families.values():
        family_rank = min(row["priority_rank"] for row in family)
        any_priority = any(row["prioritized"] for row in family)
        for row in family:
            row["family_rank"] = family_rank
            row["prioritized_context"] = any_priority and not row["prioritized"]
            if row["pair_count"] and not row["n_supported_conditions"] and row["prioritized_context"]:
                row["context_only"] = True
    rows.sort(key=lambda r: (r["family_rank"], -r["family_peak_conditions"], -r["family_supported_conditions"],
                             -r["family_supported_lanes"], -r["family_measured_fractions"], r["gene_name"] or "",
                             r["protein_id"], r["family_id"], r["start"], -r["end"], r["peptide_id"]))
    for family in families.values():
        family.sort(key=lambda r: (r["start"], -r["end"], r["peptide_id"]))
        for order, row in enumerate(family, 1):
            row["family_order"] = order


def write_index(source, site):
    browser = "browser/cleavage-index.json"
    download = "cleavage/index.tsv"
    payload = json.loads((source / browser).read_bytes())
    original = payload["columns"]
    if payload["layout"] != "columnar-v1" or not EDGE_FIELDS <= set(original):
        raise ValueError("Unexpected frozen index format")
    rows = [dict(zip(original, values)) for values in zip(*payload["data"])]
    with (source / download).open(encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        tsv_fields = [name for name in table.fieldnames if name not in EDGE_FIELDS]
        source_cells = {row["feature_key"]: row for row in table}
    if len(rows) != 6677 or len(source_cells) != len(rows):
        raise ValueError("Unexpected NV000 cleavage index size")
    public_order(rows)
    columns = [name for name in original if name not in EDGE_FIELDS]
    payload.update(columns=columns, data=[[row[name] for row in rows] for name in columns])
    (site / browser).write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    with (site / download).open("w", encoding="utf-8", newline="") as handle:
        table = csv.DictWriter(handle, tsv_fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        table.writeheader()
        for row in rows:
            cells = source_cells.pop(row["feature_key"])
            for field in DISPLAY_FIELDS:
                value = row[field]
                cells[field] = str(value).upper() if isinstance(value, bool) else value
            table.writerow(cells)
    return {(r["protein_id"], r["peptide_id"]): r["feature_key"] for r in rows}
