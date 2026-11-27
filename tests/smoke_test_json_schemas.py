#!/usr/bin/env python3
"""Validate viewer JSON Schemas and representative manifests with Draft 2020-12."""

from __future__ import annotations

import copy
import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Callable

try:
    from jsonschema import Draft202012Validator, FormatChecker
    from jsonschema.exceptions import SchemaError, ValidationError
    from jsonschema.validators import validator_for
except ModuleNotFoundError as exc:
    print(
        "ERROR: tests/smoke_test_json_schemas.py requires the Python package "
        "'jsonschema' with Draft 2020-12 support. Install it with: "
        "python3 -m pip install 'jsonschema>=4.10,<5'",
        file=sys.stderr,
    )
    raise SystemExit(2) from exc


ROOT = Path(__file__).resolve().parents[1]
DRAFT_2020_12 = "https://json-schema.org/draft/2020-12/schema"
PORTAL_SCHEMA_PATH = ROOT / "data_viewer" / "portal_bundle.schema.json"
VIEWER_SCHEMA_PATH = ROOT / "data_viewer" / "viewer_bundle.schema.json"
DICTIONARY_SCHEMA_PATH = (
    ROOT / "data_viewer" / "schema" / "portal_data_dictionary.schema.json"
)
DICTIONARY_PATH = (
    ROOT / "data_viewer" / "schema" / "portal_data_dictionary_v1.0.0.json"
)


def read_json(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, UnicodeError, json.JSONDecodeError) as exc:
        raise AssertionError(f"Could not read JSON document {path}: {exc}") from exc
    if not isinstance(value, dict):
        raise AssertionError(f"Expected a JSON object in {path}")
    return value


def json_path(parts: list[Any]) -> str:
    if not parts:
        return "$"
    rendered = "$"
    for part in parts:
        rendered += f"[{part}]" if isinstance(part, int) else f".{part}"
    return rendered


def schema_validator(path: Path) -> Draft202012Validator:
    schema = read_json(path)
    if schema.get("$schema") != DRAFT_2020_12:
        raise AssertionError(
            f"{path} must declare {DRAFT_2020_12!r} in '$schema'; "
            f"found {schema.get('$schema')!r}"
        )
    selected = validator_for(schema)
    if selected is not Draft202012Validator:
        raise AssertionError(
            f"{path} selected {selected.__name__}, not Draft202012Validator"
        )
    try:
        Draft202012Validator.check_schema(schema)
    except SchemaError as exc:
        raise AssertionError(f"Invalid Draft 2020-12 schema {path}: {exc.message}") from exc
    return Draft202012Validator(schema, format_checker=FormatChecker())


def validation_errors(
    validator: Draft202012Validator, instance: dict[str, Any]
) -> list[ValidationError]:
    return sorted(
        validator.iter_errors(instance),
        key=lambda error: (list(error.absolute_path), error.message),
    )


def assert_valid(
    name: str, validator: Draft202012Validator, instance: dict[str, Any]
) -> None:
    errors = validation_errors(validator, instance)
    if errors:
        details = "\n".join(
            f"  - {json_path(list(error.absolute_path))}: {error.message}"
            for error in errors[:12]
        )
        suffix = "\n  - ..." if len(errors) > 12 else ""
        raise AssertionError(f"{name} did not validate:\n{details}{suffix}")


def assert_invalid(
    name: str,
    validator: Draft202012Validator,
    base: dict[str, Any],
    mutate: Callable[[dict[str, Any]], None],
) -> None:
    candidate = copy.deepcopy(base)
    mutate(candidate)
    if not validation_errors(validator, candidate):
        raise AssertionError(f"Negative mutation unexpectedly validated: {name}")


def portal_manifest(mode: str) -> dict[str, Any]:
    is_network = mode == "network"
    files: dict[str, Any] = {
        "metadata": "metadata.json",
        "profiles": "profiles.tsv",
    }
    if is_network:
        files["network_edges"] = "network_edges.tsv"
    else:
        files["differential_abundance"] = "differential_abundance.tsv"
    capabilities = {
        "profiles": True,
        "network": is_network,
        "network_nodes": False,
        "differential_abundance": not is_network,
        "differential_profile": False,
        "peptide_map": False,
        "point_stats": False,
        "peptide_evidence": False,
        "sample_annotations": False,
    }
    return {
        "viewer": "extended_complexome_viewer",
        "contract_version": "1.0",
        "data_dictionary": {
            "id": "https://complexome.dev/schema/portal-data-dictionary/1.0.0",
            "version": "1.0.0",
            "sha256": "sha256:"
            + hashlib.sha256(DICTIONARY_PATH.read_bytes()).hexdigest(),
        },
        "dataset_id": f"schema_smoke_{mode}",
        "dataset_mode": mode,
        "presentation": {
            "default_view": mode,
            "application": "shared_web_viewer",
            "compatibility_entrypoint": (
                "minimal_viewer" if is_network else "quant_viewer"
            ),
        },
        "created_at": "2026-08-04T12:00:00+00:00",
        "files": files,
        "capabilities": capabilities,
        "id_column": "Viewer_ID",
        "profile_columns": ["sample_a|1", "sample_a|2"],
        "rows": {
            "profiles": 1,
            "network_edges" if is_network else "differential_abundance": 1,
        },
        "checksums": {
            "metadata.json": f"sha256:{'0' * 64}",
            "profiles.tsv": f"sha256:{'1' * 64}",
        },
        "evidence_sharding": None,
    }


def viewer_manifest(mode: str) -> dict[str, Any]:
    is_network = mode == "network"
    capabilities = {
        "profiles": True,
        "network": is_network,
        "differential_results": not is_network,
    }
    return {
        "schema_version": "complexome-viewer-v1",
        "created_at": "2026-08-04T12:00:00+00:00",
        "project": {"id": f"schema-smoke-{mode}", "title": "Schema smoke"},
        "presentation": {
            "dataset_mode": mode,
            "default_view": mode,
            "application_entrypoint": "minimal_viewer" if is_network else "quant_viewer",
        },
        "capabilities": capabilities,
        "files": {
            "metadata": "browser/metadata.json",
            "fractions": "browser/fractions.json",
            "protein_index": "browser/protein-index.json",
            "profile_shards": {
                "path_template": "browser/profiles-{bucket}.json",
                "present_buckets": [0],
            },
        },
        "sharding": {
            "algorithm": "utf8-sum-v1",
            "bucket_count": 1,
            "max_uncompressed_bytes": 1024,
        },
        "counts": {"entities": 1},
        "checksums": {"browser/metadata.json": f"sha256:{'2' * 64}"},
    }


def run_portal_tests(validator: Draft202012Validator) -> int:
    network = portal_manifest("network")
    quantitative = portal_manifest("quantitative")
    assert_valid("portal network fixture", validator, network)
    assert_valid("portal quantitative fixture", validator, quantitative)

    mutations: list[tuple[str, dict[str, Any], Callable[[dict[str, Any]], None]]] = [
        ("missing dataset_id", network, lambda value: value.pop("dataset_id")),
        (
            "wrong dictionary version",
            network,
            lambda value: value["data_dictionary"].__setitem__("version", "1.0.1"),
        ),
        (
            "noncanonical mode alias",
            quantitative,
            lambda value: value.__setitem__("dataset_mode", "quant"),
        ),
        (
            "network capability disabled",
            network,
            lambda value: value["capabilities"].__setitem__("network", False),
        ),
        (
            "quantitative presentation mismatch",
            quantitative,
            lambda value: value["presentation"].__setitem__("default_view", "network"),
        ),
        (
            "peptide evidence lacks shards",
            network,
            lambda value: value["capabilities"].__setitem__("peptide_evidence", True),
        ),
        (
            "zero fraction profile column",
            network,
            lambda value: value.__setitem__("profile_columns", ["sample_a|0"]),
        ),
        (
            "md5 checksum",
            network,
            lambda value: value["checksums"].__setitem__("metadata.json", f"md5:{'0' * 32}"),
        ),
        (
            "unexpected top-level property",
            network,
            lambda value: value.__setitem__("unexpected", True),
        ),
    ]
    for name, base, mutate in mutations:
        assert_invalid(name, validator, base, mutate)
    return 2 + len(mutations)


def run_viewer_tests(validator: Draft202012Validator) -> int:
    network = viewer_manifest("network")
    quantitative = viewer_manifest("quantitative")
    multi_condition_network = viewer_manifest("network")
    multi_condition_network["capabilities"]["multi_condition_profiles"] = True
    multi_condition_network["presentation"]["profile_x_axis"] = {
        "display_direction": "high_mw_left",
        "source_coordinate": "fraction_order",
        "derived_coordinate": "calibrated_mw_kda",
        "calibration_scope": "profile_column",
        "behavior_when_mw_unavailable": "increasing_fraction_left_to_right",
        "mirror_profiles": True,
    }
    assert_valid("static network fixture", validator, network)
    assert_valid("static quantitative fixture", validator, quantitative)
    assert_valid(
        "static multi-condition network fixture without differential results",
        validator,
        multi_condition_network,
    )

    mutations: list[tuple[str, dict[str, Any], Callable[[dict[str, Any]], None]]] = [
        ("missing presentation", network, lambda value: value.pop("presentation")),
        (
            "network capability disabled",
            network,
            lambda value: value["capabilities"].__setitem__("network", False),
        ),
        (
            "quantitative results disabled",
            quantitative,
            lambda value: value["capabilities"].__setitem__("differential_results", False),
        ),
        (
            "presentation entrypoint mismatch",
            network,
            lambda value: value["presentation"].__setitem__("application_entrypoint", "quant_viewer"),
        ),
        (
            "unknown sharding algorithm",
            network,
            lambda value: value["sharding"].__setitem__("algorithm", "unknown"),
        ),
        (
            "invalid checksum",
            network,
            lambda value: value["checksums"].__setitem__("browser/metadata.json", "sha256:abc"),
        ),
        (
            "profile mirroring is not boolean",
            multi_condition_network,
            lambda value: value["presentation"]["profile_x_axis"].__setitem__("mirror_profiles", "true"),
        ),
        (
            "invalid calibration scope",
            multi_condition_network,
            lambda value: value["presentation"]["profile_x_axis"].__setitem__("calibration_scope", "fraction_order"),
        ),
    ]
    for name, base, mutate in mutations:
        assert_invalid(name, validator, base, mutate)
    return 3 + len(mutations)


def mutate_first_dictionary_field_type(value: dict[str, Any]) -> None:
    for artifact in value["artifacts"].values():
        columns = artifact.get("columns", {})
        if columns:
            next(iter(columns.values()))["type"] = "float"
            return
    raise AssertionError("Dictionary fixture has no tabular field to mutate")


def run_dictionary_tests(validator: Draft202012Validator) -> int:
    dictionary = read_json(DICTIONARY_PATH)
    declared_meta_schema = (DICTIONARY_PATH.parent / dictionary["$schema"]).resolve()
    if declared_meta_schema != DICTIONARY_SCHEMA_PATH.resolve():
        raise AssertionError(
            "The dictionary '$schema' does not resolve to its version-controlled "
            f"meta-schema: {declared_meta_schema}"
        )
    declared_manifest_schema = (
        DICTIONARY_PATH.parent / dictionary["manifest_schema"]
    ).resolve()
    if declared_manifest_schema != PORTAL_SCHEMA_PATH.resolve():
        raise AssertionError(
            "The dictionary manifest_schema does not resolve to the portal manifest "
            f"schema: {declared_manifest_schema}"
        )
    assert_valid("portal data dictionary v1", validator, dictionary)

    mutations: list[tuple[str, Callable[[dict[str, Any]], None]]] = [
        ("missing dictionary version", lambda value: value.pop("dictionary_version")),
        (
            "wrong transfer contract version",
            lambda value: value.__setitem__("contract_version", "2.0"),
        ),
        (
            "incomplete dataset modes",
            lambda value: value.__setitem__("dataset_modes", ["network"]),
        ),
        (
            "wrong serialization encoding",
            lambda value: value["serialization"].__setitem__("encoding", "UTF-16"),
        ),
        (
            "incomplete forbidden character set",
            lambda value: value["serialization"].__setitem__(
                "forbidden_field_characters", ["U+0009", "U+000A"]
            ),
        ),
        (
            "missing required artifact",
            lambda value: value["artifacts"].pop("profiles"),
        ),
        (
            "unknown artifact format",
            lambda value: value["artifacts"]["profiles"].__setitem__(
                "format", "parquet"
            ),
        ),
        (
            "unknown capability",
            lambda value: value["artifacts"]["profiles"]["presence"].__setitem__(
                "capability", "unknown"
            ),
        ),
        (
            "column missing nullable declaration",
            lambda value: value["artifacts"]["profiles"]["columns"][
                "Viewer_ID"
            ].pop("nullable"),
        ),
        (
            "column missing required declaration",
            lambda value: value["artifacts"]["profiles"]["columns"][
                "Viewer_ID"
            ].pop("required"),
        ),
        ("unknown field type", mutate_first_dictionary_field_type),
        (
            "invalid dynamic-column regular expression",
            lambda value: value["artifacts"]["profiles"]["dynamic_columns"][
                0
            ].__setitem__("name_pattern", "["),
        ),
        (
            "tsv artifact missing columns",
            lambda value: value["artifacts"]["profiles"].pop("columns"),
        ),
        (
            "empty primary key",
            lambda value: value["artifacts"]["profiles"].__setitem__(
                "primary_key", []
            ),
        ),
        (
            "evidence shards missing sharding declaration",
            lambda value: value["artifacts"]["profile_peptide_evidence"].pop(
                "sharding"
            ),
        ),
        (
            "unexpected artifact property",
            lambda value: value["artifacts"]["profiles"].__setitem__(
                "unexpected", True
            ),
        ),
        (
            "wrong dictionary schema declaration",
            lambda value: value.__setitem__("$schema", "unknown.schema.json"),
        ),
        (
            "unexpected dictionary property",
            lambda value: value.__setitem__("unexpected", True),
        ),
    ]
    for name, mutate in mutations:
        assert_invalid(name, validator, dictionary, mutate)
    return 3 + len(mutations)


def validate_generated_manifests(
    portal_validator: Draft202012Validator,
    viewer_validator: Draft202012Validator,
) -> tuple[int, int]:
    root = ROOT / "test_project_folders"
    if not root.is_dir():
        return 0, 0

    validated = 0
    legacy = 0
    for path in sorted(root.rglob("viewer_manifest.json")):
        manifest = read_json(path)
        if (
            manifest.get("viewer") == "extended_complexome_viewer"
            and manifest.get("contract_version") == "1.0"
        ):
            assert_valid(str(path.relative_to(ROOT)), portal_validator, manifest)
            validated += 1
        elif (
            manifest.get("schema_version") == "complexome-viewer-v1"
            and "presentation" in manifest
        ):
            assert_valid(str(path.relative_to(ROOT)), viewer_validator, manifest)
            validated += 1
        else:
            legacy += 1
    return validated, legacy


def main() -> int:
    portal_validator = schema_validator(PORTAL_SCHEMA_PATH)
    viewer_validator = schema_validator(VIEWER_SCHEMA_PATH)
    dictionary_validator = schema_validator(DICTIONARY_SCHEMA_PATH)
    assertions = (
        run_portal_tests(portal_validator)
        + run_viewer_tests(viewer_validator)
        + run_dictionary_tests(dictionary_validator)
    )
    generated, legacy = validate_generated_manifests(portal_validator, viewer_validator)
    print(
        "json_schema_smoke_ok "
        f"draft=2020-12 schemas=3 assertions={assertions} "
        f"generated_manifests={generated} legacy_manifests_not_applicable={legacy}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
