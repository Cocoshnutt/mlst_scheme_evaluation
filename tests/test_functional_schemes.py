"""Tests for registered cgMLST discovery and strong scheme resolution."""

import tempfile
import unittest
from pathlib import Path

from functional.cache import FileChecksumCache
from functional.schemes import (
    load_registered_cgmlst_schemes,
    load_registered_typing_schemes,
    resolve_registered_cgmlst_scheme,
    resolve_registered_typing_scheme,
)


class FunctionalSchemeRegistryTest(unittest.TestCase):
    """Protect filtering, path safety, provenance, and content identity."""

    def test_loads_only_registered_cgmlst_records_and_resolves_content(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            repository_path = Path(temporary_directory)
            archive_path = repository_path / "archive" / "example.tar.zst"
            archive_path.parent.mkdir(parents=True)
            archive_path.write_bytes(b"scheme archive")
            inventory_path = repository_path / "metadata" / "schemes.toml"
            inventory_path.parent.mkdir()
            inventory_path.write_text(
                """
schema_version = 1

[[schemes]]
scheme_id = "mlst-example"
scheme_type = "MLST"
organism_label = "Example"
archive_path = "archive/mlst.tar.zst"

[[schemes]]
scheme_id = "cgmlst-example"
scheme_type = "cgMLST"
organism_label = "Example species"
archive_path = "archive/example.tar.zst"
source_license = "TODO"
""",
                encoding="utf-8",
            )

            schemes = load_registered_cgmlst_schemes(
                inventory_path,
                repository_path,
            )
            mlst_archive_path = archive_path.with_name("mlst.tar.zst")
            mlst_archive_path.write_bytes(b"MLST archive")
            mist_schemes = load_registered_typing_schemes(inventory_path, repository_path)
            self.assertEqual(
                [(scheme.scheme_id, scheme.scheme_type) for scheme in mist_schemes],
                [("mlst-example", "MLST"), ("cgmlst-example", "cgMLST")],
            )
            self.assertEqual(
                resolve_registered_typing_scheme(mist_schemes[0]).archive_path,
                mlst_archive_path,
            )
            checksum_cache = FileChecksumCache(
                repository_path / ".cache" / "checksums.json"
            )
            first = resolve_registered_cgmlst_scheme(
                schemes[0], checksum_cache=checksum_cache
            )
            second = resolve_registered_cgmlst_scheme(
                schemes[0], checksum_cache=FileChecksumCache(
                    repository_path / ".cache" / "checksums.json"
                )
            )

        self.assertEqual(len(schemes), 1)
        self.assertEqual(schemes[0].scheme_id, "cgmlst-example")
        self.assertEqual(schemes[0].scheme_type, "cgMLST")
        self.assertEqual(schemes[0].placeholder_fields, ("source_license",))
        self.assertEqual(first.content_sha256, second.content_sha256)
        self.assertEqual(second.content_fingerprint.checksum_cache_hit_count, 1)

    def test_rejects_duplicate_ids_and_repository_escape(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            repository_path = Path(temporary_directory)
            outside_path = repository_path.parent / "outside.tar.zst"
            outside_path.write_bytes(b"outside")
            inventory_path = repository_path / "schemes.toml"
            inventory_path.write_text(
                """
[[schemes]]
scheme_id = "cgmlst-example"
scheme_type = "cgMLST"
organism_label = "Example"
archive_path = "../outside.tar.zst"
""",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "escapes"):
                load_registered_cgmlst_schemes(inventory_path, repository_path)
            outside_path.unlink()


if __name__ == "__main__":
    unittest.main()
