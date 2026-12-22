"""Centralized EFI annotation schema and metadata serialization helpers."""

from .metadata import AnnotationField, FieldValueType, MetadataFieldSpec, MetadataSchema
from .schema import DEFAULT_ANNOTATION_SCHEMA, get_schema

__all__ = [
    "AnnotationField",
    "DEFAULT_ANNOTATION_SCHEMA",
    "FieldValueType",
    "MetadataFieldSpec",
    "MetadataSchema",
    "get_schema",
]
