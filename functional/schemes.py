"""Discover and resolve registered MLST and cgMLST schemes for functional typing."""

import tomllib
from dataclasses import dataclass
from pathlib import Path

from functional.cache import (
    FileChecksumCache,
    SchemeContentFingerprint,
    create_scheme_content_fingerprint,
)

__all__ = [
    "RegisteredCgMLSTScheme",
    "RegisteredTypingScheme",
    "ResolvedCgMLSTScheme",
    "ResolvedTypingScheme",
    "load_registered_cgmlst_schemes",
    "load_registered_typing_schemes",
    "resolve_registered_cgmlst_scheme",
    "resolve_registered_typing_scheme",
]


@dataclass(frozen=True)
class RegisteredTypingScheme:
    """One MLST or cgMLST source-inventory record available for typing."""

    scheme_id: str
    organism_label: str
    archive_path: Path
    inventory_record: tuple[tuple[str, object], ...]
    placeholder_fields: tuple[str, ...]
    scheme_type: str = "cgMLST"


@dataclass(frozen=True)
class ResolvedTypingScheme:
    """A registered typing scheme with a strong archive-content identity."""

    registered_scheme: RegisteredTypingScheme
    content_fingerprint: SchemeContentFingerprint

    @property
    def scheme_id(self) -> str:
        """Return the stable source-inventory identifier."""
        return self.registered_scheme.scheme_id

    @property
    def archive_path(self) -> Path:
        """Return the resolved source archive path."""
        return self.registered_scheme.archive_path

    @property
    def content_sha256(self) -> str:
        """Return the stored archive-byte SHA-256 identity."""
        return self.content_fingerprint.content_sha256


def _contains_placeholder(value: object) -> bool:
    """Return whether an inventory value is explicitly unfinished."""
    return isinstance(value, str) and "TODO" in value.upper()


def load_registered_typing_schemes(
    inventory_file_path: str | Path,
    repository_root_directory_path: str | Path,
    *,
    include_mlst: bool = True,
) -> tuple[RegisteredTypingScheme, ...]:
    """Load unique registered typing archives in stable display order."""
    accepted_types = {"cgmlst": "cgMLST"}
    if include_mlst:
        accepted_types["mlst"] = "MLST"
    resolved_inventory_file_path = Path(inventory_file_path).expanduser().resolve()
    resolved_repository_root_directory_path = (
        Path(repository_root_directory_path).expanduser().resolve()
    )
    inventory = tomllib.loads(
        resolved_inventory_file_path.read_text(encoding="utf-8")
    )
    raw_schemes = inventory.get("schemes", ())
    if not isinstance(raw_schemes, list):
        raise TypeError("scheme source inventory 'schemes' must be an array")

    registered_schemes: list[RegisteredTypingScheme] = []
    seen_scheme_ids: set[str] = set()
    for raw_scheme in raw_schemes:
        if not isinstance(raw_scheme, dict):
            raise TypeError("each scheme source record must be a table")
        scheme_type = accepted_types.get(
            str(raw_scheme.get("scheme_type", "")).strip().casefold()
        )
        if scheme_type is None:
            continue
        scheme_id = str(raw_scheme.get("scheme_id", "")).strip()
        organism_label = str(raw_scheme.get("organism_label", "")).strip()
        archive_path_text = str(raw_scheme.get("archive_path", "")).strip()
        if not scheme_id or not organism_label or not archive_path_text:
            raise ValueError(
                f"{scheme_type} records require scheme_id, organism_label, and archive_path"
            )
        if scheme_id in seen_scheme_ids:
            raise ValueError(f"Duplicate registered scheme identifier: {scheme_id}")
        archive_path = (
            resolved_repository_root_directory_path / archive_path_text
        ).resolve()
        try:
            archive_path.relative_to(resolved_repository_root_directory_path)
        except ValueError as error:
            raise ValueError(
                f"Registered archive escapes the repository root: {archive_path_text}"
            ) from error
        if not archive_path.is_file():
            raise FileNotFoundError(f"Registered scheme archive is missing: {archive_path}")

        inventory_record = tuple(
            sorted((str(key), value) for key, value in raw_scheme.items())
        )
        placeholder_fields = tuple(
            sorted(
                str(key)
                for key, value in raw_scheme.items()
                if _contains_placeholder(value)
            )
        )
        registered_schemes.append(
            RegisteredTypingScheme(
                scheme_id=scheme_id,
                organism_label=organism_label,
                archive_path=archive_path,
                inventory_record=inventory_record,
                placeholder_fields=placeholder_fields,
                scheme_type=scheme_type,
            )
        )
        seen_scheme_ids.add(scheme_id)

    return tuple(
        sorted(
            registered_schemes,
            key=lambda scheme: (scheme.organism_label.casefold(), scheme.scheme_id),
        )
    )


def resolve_registered_typing_scheme(
    registered_scheme: RegisteredTypingScheme,
    *,
    checksum_cache: FileChecksumCache | None = None,
    force_rehash: bool = False,
) -> ResolvedTypingScheme:
    """Calculate or reuse the strong identity for one registered archive."""
    return ResolvedTypingScheme(
        registered_scheme=registered_scheme,
        content_fingerprint=create_scheme_content_fingerprint(
            registered_scheme.archive_path,
            checksum_cache=checksum_cache,
            force_recompute=force_rehash,
        ),
    )


# Preserve the existing cgMLST registry API for library callers.
RegisteredCgMLSTScheme = RegisteredTypingScheme
ResolvedCgMLSTScheme = ResolvedTypingScheme
resolve_registered_cgmlst_scheme = resolve_registered_typing_scheme


def load_registered_cgmlst_schemes(
    inventory_file_path: str | Path,
    repository_root_directory_path: str | Path,
) -> tuple[RegisteredTypingScheme, ...]:
    """Load only the registered cgMLST archives."""
    return load_registered_typing_schemes(
        inventory_file_path, repository_root_directory_path, include_mlst=False
    )
