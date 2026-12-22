"""Default EFI annotation schema definition and overlay loader."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import yaml

from .metadata import AnnotationField, FieldValueType, MetadataFieldSpec, MetadataSchema

# Canonical field order matching legacy EFI::Annotations::get_annotation_fields().
DEFAULT_ANNOTATION_SCHEMA = MetadataSchema(
    fields=(
        MetadataFieldSpec(AnnotationField.ORGANISM, "o", FieldValueType.STR),
        MetadataFieldSpec(AnnotationField.DESCRIPTION, "d", FieldValueType.STR),
        MetadataFieldSpec(AnnotationField.REVIEWED_DESCRIPTION, "spd", FieldValueType.STR),
        MetadataFieldSpec(AnnotationField.GN_GENE, "gn", FieldValueType.STR),
        MetadataFieldSpec(AnnotationField.PDB, "pdb", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.EC_CODE, "ec", FieldValueType.STR),
        MetadataFieldSpec(AnnotationField.BRENDA, "br", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.CAZY, "ca", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.GO, "go", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.KEGG, "ke", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.PATRIC, "pa", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.PROTEOMES, "pr", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.STRING, "st", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.HMP_SITE, "hs", FieldValueType.STR),
        MetadataFieldSpec(AnnotationField.HMP_OXYGEN, "ho", FieldValueType.STR),
        MetadataFieldSpec(
            AnnotationField.GDNA,
            "gd",
            FieldValueType.STR,
            omit_zero_when_packed=True,
        ),
        MetadataFieldSpec(AnnotationField.RHEA, "rh", FieldValueType.ARRAY),
        MetadataFieldSpec(AnnotationField.ALPHAFOLD, "af", FieldValueType.STR),
    ),
)


def _load_mapping_file(path: Path) -> Mapping[str, Any]:
    """
    Load a YAML or JSON schema file and validate it is a top-level mapping.

    Parameters
    ----------
        path
            Filesystem path to the YAML or JSON schema document

    Returns
    -------
        Top-level key-value mapping (empty dict for an empty YAML/JSON document)
    """
    with open(path, "rt", encoding="utf-8") as fh:
        raw_text = fh.read()

    if path.suffix.lower() == ".json":
        loaded = json.loads(raw_text)
    else:
        loaded = yaml.safe_load(raw_text)

    if loaded is None:
        return {}
    if not isinstance(loaded, Mapping):
        raise ValueError(f"Annotation schema file {path} must define a mapping at top level")

    return loaded


def get_schema(
    *,
    overlay_path: str | Path | None = None,
    overrides: Mapping[str, Any] | None = None,
) -> MetadataSchema:
    """
    Resolve an annotation ``MetadataSchema`` from optional YAML/JSON overlays and overrides.

    Parameters
    ----------
        overlay_path
            Optional YAML/JSON schema or overlay file path
        overrides
            Optional runtime mapping containing ``active_fields``, ``disabled_fields``,
            or ``extra_fields``/``fields``

    Returns
    -------
        Resolved immutable ``MetadataSchema``
    """
    schema = DEFAULT_ANNOTATION_SCHEMA

    if overlay_path is not None:
        data = _load_mapping_file(Path(overlay_path))

        # Overlay files extend the built-in schema while standalone schemas define fields from scratch
        if data.get("extends") == "default" or data.get("overlay") is True:
            schema = DEFAULT_ANNOTATION_SCHEMA.with_overrides(
                active_fields=data.get("active_fields"),
                disabled_fields=data.get("disabled_fields"),
                extra_fields=data.get("fields", ()),
            )
        else:
            schema = MetadataSchema.from_yaml_dict(
                data,
                active_fields=data.get("active_fields"),
            )
            if data.get("disabled_fields"):
                schema = schema.with_overrides(disabled_fields=data.get("disabled_fields"))

    if overrides:
        extra = overrides.get("extra_fields")
        if extra is None:
            extra = overrides.get("fields", ())
        schema = schema.with_overrides(
            active_fields=overrides.get("active_fields"),
            disabled_fields=overrides.get("disabled_fields"),
            extra_fields=extra,
        )

    return schema
