"""Typed annotation metadata schema definitions shared across EFI tools."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from enum import Enum
from types import MappingProxyType
from typing import Any


class FieldValueType(str, Enum):
    """Supported scalar/array representations inside packed annotation JSON."""

    STR = "str"
    ARRAY = "array"


class AnnotationField(str, Enum):
    """Canonical EFI UniProt annotation field names."""

    ORGANISM = "organism"
    DESCRIPTION = "description"
    REVIEWED_DESCRIPTION = "reviewed_description"
    GN_GENE = "gn_gene"
    PDB = "pdb"
    EC_CODE = "ec_code"
    BRENDA = "brenda"
    CAZY = "cazy"
    GO = "go"
    KEGG = "kegg"
    PATRIC = "patric"
    PROTEOMES = "proteomes"
    STRING = "string"
    HMP_SITE = "hmp_site"
    HMP_OXYGEN = "hmp_oxygen"
    GDNA = "gdna"
    RHEA = "rhea"
    ALPHAFOLD = "alphafold"

    def __str__(self) -> str:
        return self.value


@dataclass(frozen=True)
class MetadataFieldSpec:
    """
    Definition for a single annotation metadata field.

    Parameters
    ----------
        name
            Canonical long field name
        short_name
            Compact key used when ``pack_json=True``
        value_type
            Scalar (``"str"``) or comma-joined array (``"array"``)
        display_name
            Optional human-readable display label
        enabled
            Whether the field is active in encoded rows
        omit_empty_when_packed
            Whether empty strings are omitted under ``pack_json=True``
        omit_zero_when_packed
            Whether literal ``"0"`` is omitted under ``pack_json=True``
    """

    name: str
    short_name: str
    value_type: FieldValueType = FieldValueType.STR
    display_name: str | None = None
    enabled: bool = True
    omit_empty_when_packed: bool = True
    omit_zero_when_packed: bool = False

    def __post_init__(self) -> None:
        # Store plain str values so Enum subclasses behave identically to strings.
        object.__setattr__(self, "name", str(self.name))
        object.__setattr__(self, "short_name", str(self.short_name))

    def format_value(self, raw_val: Any) -> str:
        """
        Convert a raw Python metadata value into serialized string form.

        Parameters
        ----------
            raw_val
                Scalar value or iterable of items to format

        Returns
        -------
            Serialized string representation (comma-joined for arrays)
        """
        if raw_val is None:
            return ""

        if self.value_type is FieldValueType.ARRAY:
            if isinstance(raw_val, str):
                return raw_val
            return ",".join(str(v) for v in raw_val if v is not None)

        return str(raw_val)

    def should_omit_packed(
        self,
        formatted_val: str,
        *,
        allow_omit_zero: bool = True,
    ) -> bool:
        """
        Determine whether ``formatted_val`` should be omitted under ``--pack-json``.

        Parameters
        ----------
            formatted_val
                Already-formatted string value for the field
            allow_omit_zero
                When False, ``omit_zero_when_packed`` is suppressed (``--keep-zero-gdna``)

        Returns
        -------
            True if the key should be excluded from packed JSON output
        """
        if not formatted_val and self.omit_empty_when_packed:
            return True

        if allow_omit_zero and self.omit_zero_when_packed and formatted_val == "0":
            return True

        return False

    @classmethod
    def from_mapping(
        cls,
        entry: Mapping[str, Any],
        *,
        default_spec: MetadataFieldSpec | None = None,
    ) -> MetadataFieldSpec | None:
        """
        Construct a ``MetadataFieldSpec`` from a schema YAML/JSON field mapping.

        Returns ``None`` when no JSON short name is present (and no ``default_spec``
        supplies one), allowing tables with non-JSON core columns to omit them.

        Parameters
        ----------
            entry
                Mapping parsed from a schema definition entry
            default_spec
                Optional fallback spec supplying defaults for omitted attributes

        Returns
        -------
            Constructed ``MetadataFieldSpec`` or None if no short_name is available
        """
        db = entry.get("db") or {}
        short_name = db.get("json_name") or entry.get("short_name")
        if not short_name and default_spec is not None:
            short_name = default_spec.short_name
        if not short_name:
            return None

        name = str(entry["name"])
        raw_type = db.get("json_type") or entry.get("value_type")
        if raw_type is None and default_spec is not None:
            ftype = default_spec.value_type
        elif str(raw_type) == FieldValueType.ARRAY.value:
            ftype = FieldValueType.ARRAY
        else:
            ftype = FieldValueType.STR

        display_default = default_spec.display_name if default_spec is not None else None
        enabled_default = default_spec.enabled if default_spec is not None else True
        omit_empty_default = (
            default_spec.omit_empty_when_packed if default_spec is not None else True
        )
        omit_zero_default = (
            default_spec.omit_zero_when_packed if default_spec is not None else False
        )

        return cls(
            name=name,
            short_name=str(short_name),
            value_type=ftype,
            display_name=entry.get("display", entry.get("display_name", display_default)),
            enabled=bool(entry.get("enabled", enabled_default)),
            omit_empty_when_packed=bool(
                db.get(
                    "omit_empty_when_packed",
                    entry.get("omit_empty_when_packed", omit_empty_default),
                ),
            ),
            omit_zero_when_packed=bool(
                db.get(
                    "omit_zero_when_packed",
                    entry.get("omit_zero_when_packed", omit_zero_default),
                ),
            ),
        )


@dataclass(frozen=True)
class MetadataSchema:
    """
    Ordered, immutable collection of annotation metadata field specs.

    Parameters
    ----------
        fields
            Ordered tuple of ``MetadataFieldSpec`` definitions
    """

    fields: tuple[MetadataFieldSpec, ...]
    by_name: Mapping[str, MetadataFieldSpec] = field(init=False)
    by_short_name: Mapping[str, MetadataFieldSpec] = field(init=False)

    def __post_init__(self) -> None:
        by_name: dict[str, MetadataFieldSpec] = {}
        by_short: dict[str, MetadataFieldSpec] = {}

        for spec in self.fields:
            if not spec.name or not spec.short_name:
                raise ValueError(f"Field name and short_name must be non-empty: {spec!r}")
            if spec.name in by_name:
                raise ValueError(f"Duplicate metadata field name: {spec.name!r}")
            if spec.short_name in by_short:
                raise ValueError(f"Duplicate metadata short_name: {spec.short_name!r}")

            by_name[spec.name] = spec
            by_short[spec.short_name] = spec

        object.__setattr__(self, "by_name", MappingProxyType(by_name))
        object.__setattr__(self, "by_short_name", MappingProxyType(by_short))

    @classmethod
    def from_yaml_dict(
        cls,
        data: Mapping[str, Any],
        *,
        active_fields: Iterable[str] | None = None,
        extra_fields: Iterable[MetadataFieldSpec] = (),
    ) -> MetadataSchema:
        """
        Build a ``MetadataSchema`` from a parsed YAML/JSON mapping.

        Parameters
        ----------
            data
                Parsed top-level schema mapping containing ``"fields"``
            active_fields
                Optional allowlist of field names to retain
            extra_fields
                Additional ``MetadataFieldSpec`` entries appended after ``data["fields"]``

        Returns
        -------
            Constructed immutable ``MetadataSchema``
        """
        allowed = {str(x) for x in active_fields} if active_fields is not None else None
        specs: list[MetadataFieldSpec] = []

        for entry in data.get("fields", ()):
            spec = MetadataFieldSpec.from_mapping(entry)
            if spec is None:
                continue
            if allowed is not None and spec.name not in allowed:
                continue
            if not spec.enabled:
                continue
            specs.append(spec)

        for extra in extra_fields:
            if allowed is None or extra.name in allowed:
                specs.append(extra)

        return cls(tuple(specs))

    def with_overrides(
        self,
        *,
        active_fields: Iterable[str] | None = None,
        disabled_fields: Iterable[str] | None = None,
        extra_fields: Iterable[MetadataFieldSpec | Mapping[str, Any]] = (),
    ) -> MetadataSchema:
        """
        Return a new schema with active/disabled filters and field additions/replacements.

        Parameters
        ----------
            active_fields
                Optional allowlist restricting retained field names
            disabled_fields
                Optional blocklist removing field names
            extra_fields
                Field specs or raw mappings added or replacing same-named fields in place

        Returns
        -------
            New ``MetadataSchema`` incorporating the requested overrides
        """
        specs: list[MetadataFieldSpec] = list(self.fields)
        index_by_name = {spec.name: idx for idx, spec in enumerate(specs)}

        for item in extra_fields:
            if isinstance(item, MetadataFieldSpec):
                spec = item
            else:
                name = str(item["name"])
                spec_opt = MetadataFieldSpec.from_mapping(
                    item,
                    default_spec=self.by_name.get(name),
                )
                if spec_opt is None:
                    raise ValueError(
                        f"Override field {name!r} is missing short_name/json_name",
                    )
                spec = spec_opt

            if spec.name in index_by_name:
                specs[index_by_name[spec.name]] = spec
            else:
                index_by_name[spec.name] = len(specs)
                specs.append(spec)

        if active_fields is not None:
            allowed = {str(x) for x in active_fields}
            specs = [spec for spec in specs if spec.name in allowed]

        if disabled_fields is not None:
            disabled = {str(x) for x in disabled_fields}
            specs = [spec for spec in specs if spec.name not in disabled]

        return MetadataSchema(tuple(specs))

    def encode_row(
        self,
        meta_values: Mapping[str, Any],
        *,
        pack_json: bool = False,
        include_tab: bool = True,
        allow_omit_zero: bool = True,
    ) -> tuple[dict[str, str], list[str]]:
        """
        Serialize one record's metadata into JSON dict and optional ordered tab values.

        Parameters
        ----------
            meta_values
                Mapping of field name to raw scalar or iterable value
            pack_json
                When True, use ``short_name`` keys and omit empty/configured zero values
            include_tab
                When True, also collect ordered formatted values for tab output
            allow_omit_zero
                When False, prevent omitting ``"0"`` on ``omit_zero_when_packed`` fields

        Returns
        -------
            JSON key-value mapping for the metadata column
            Ordered list of formatted column strings when ``include_tab=True``
        """
        json_row: dict[str, str] = {}
        tab_row: list[str] = []

        for spec in self.fields:
            if not spec.enabled:
                continue

            val = spec.format_value(meta_values.get(spec.name, ""))
            key = spec.short_name if pack_json else spec.name

            if pack_json:
                if not spec.should_omit_packed(val, allow_omit_zero=allow_omit_zero):
                    json_row[key] = val
            else:
                json_row[key] = val

            if include_tab:
                tab_row.append(val)

        return json_row, tab_row

    def decode_packed_json(
        self,
        packed: Mapping[str, Any],
        *,
        split_arrays: bool = False,
    ) -> dict[str, Any]:
        """
        Decode packed or long-key JSON into canonical long field names.

        Mirrors ``EFI::Annotations::decode_meta_struct`` for Python consumers.

        Parameters
        ----------
            packed
                JSON object mapping short or long keys to serialized values
            split_arrays
                When True, split comma-joined strings for array-typed fields into lists

        Returns
        -------
            Dictionary keyed by canonical long field names
        """
        decoded: dict[str, Any] = {}

        for key, value in packed.items():
            spec = self.by_short_name.get(key) or self.by_name.get(key)
            target_name = spec.name if spec is not None else key

            if (
                split_arrays
                and spec is not None
                and spec.value_type is FieldValueType.ARRAY
                and isinstance(value, str)
            ):
                decoded[target_name] = (
                    [part for part in value.split(",") if part] if value else []
                )
            else:
                decoded[target_name] = value

        return decoded
