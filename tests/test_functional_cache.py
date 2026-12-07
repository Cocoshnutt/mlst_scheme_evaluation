"""Tests for persistent functional content and operation caches."""

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from functional.cache import (
    FileChecksumCache,
    FunctionalOperationIdentity,
    FunctionalResultCache,
    clear_functional_cache,
    create_scheme_content_fingerprint,
    run_cached_operation,
)
from scheme.cache import clear_cache as clear_intrinsic_cache


def _operation_identity(
    *,
    input_scope: str = "dataset",
    input_sha256: str = "a" * 64,
    scheme_sha256: str = "b" * 64,
    tool_version: str = "1.0",
    parameters: dict[str, object] | None = None,
    method_identifier: str = "example-typing-v1",
    cache_version: int = 1,
) -> FunctionalOperationIdentity:
    """Return one complete operation identity for cache tests."""
    return FunctionalOperationIdentity.create(
        operation_namespace="example-typing",
        operation_cache_version=cache_version,
        method_identifier=method_identifier,
        input_scope=input_scope,
        input_content_sha256=input_sha256,
        scheme_content_sha256=scheme_sha256,
        tool_versions={"example-tool": tool_version},
        scientific_parameters=parameters or {"minimum_identity": 0.9},
    )


class FileChecksumCacheTest(unittest.TestCase):
    """Protect persistent digest reuse and conservative invalidation."""

    def test_digest_persists_and_changed_content_invalidates_reuse(self) -> None:
        """Reuse unchanged bytes across instances but detect a restored mtime."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            file_path = directory_path / "assembly.fa"
            cache_path = directory_path / "file-checksums.json"
            file_path.write_text(">contig\nAAAA\n", encoding="utf-8")

            first_cache = FileChecksumCache(cache_path)
            first = first_cache.get_checksum(file_path)
            self.assertTrue(first_cache.checkpoint())
            second = FileChecksumCache(cache_path).get_checksum(file_path)

            original_status = file_path.stat()
            file_path.write_text(">contig\nTTTT\n", encoding="utf-8")
            os.utime(
                file_path,
                ns=(original_status.st_atime_ns, original_status.st_mtime_ns),
            )
            changed = FileChecksumCache(cache_path).get_checksum(file_path)

        self.assertEqual(first.status, "miss")
        self.assertEqual(second.status, "hit")
        self.assertEqual(changed.status, "miss")
        self.assertNotEqual(first.sha256, changed.sha256)

    def test_force_recompute_and_explicit_invalidation(self) -> None:
        """Support intentional digest refresh and exact entry removal."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            file_path = directory_path / "assembly.fa"
            cache_path = directory_path / "file-checksums.json"
            file_path.write_text(">contig\nACGT\n", encoding="utf-8")
            checksum_cache = FileChecksumCache(cache_path)
            checksum_cache.get_checksum(file_path)
            checksum_cache.checkpoint()

            forced = checksum_cache.get_checksum(
                file_path,
                force_recompute=True,
            )
            checksum_cache.checkpoint()
            invalidated = checksum_cache.invalidate(file_path)
            after_invalidation = FileChecksumCache(cache_path).get_checksum(file_path)

        self.assertEqual(forced.status, "forced_recompute")
        self.assertTrue(invalidated)
        self.assertEqual(after_invalidation.status, "miss")

    def test_invalid_index_rebuilds_and_write_failure_is_nonfatal(self) -> None:
        """Recalculate around corrupt or read-only checksum persistence."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            file_path = directory_path / "assembly.fa"
            cache_path = directory_path / "file-checksums.json"
            file_path.write_text(">contig\nACGT\n", encoding="utf-8")
            cache_path.write_text("not json", encoding="utf-8")
            checksum_cache = FileChecksumCache(cache_path)

            result = checksum_cache.get_checksum(file_path)
            with mock.patch(
                "functional.cache.write_json_atomically",
                side_effect=PermissionError("read-only"),
            ):
                persisted = checksum_cache.checkpoint()

        self.assertEqual(result.status, "miss")
        self.assertEqual(checksum_cache.load_status, "invalid")
        self.assertFalse(persisted)
        self.assertIn("read-only", checksum_cache.last_write_error)


class FunctionalCacheClearingTest(unittest.TestCase):
    """Protect the independent functional and intrinsic cache boundaries."""

    def test_functional_clear_preserves_intrinsic_cache(self) -> None:
        """Remove the exact functional tree without touching scheme caches."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            cache_directory_path = Path(temporary_directory) / ".cache"
            functional_cache_path = cache_directory_path / "functional"
            intrinsic_cache_path = cache_directory_path / "schemes"
            functional_cache_path.mkdir(parents=True)
            intrinsic_cache_path.mkdir(parents=True)
            (functional_cache_path / "result.json").write_text(
                "functional", encoding="utf-8"
            )
            intrinsic_marker_path = intrinsic_cache_path / "scheme-result.json"
            intrinsic_marker_path.write_text("intrinsic", encoding="utf-8")

            clear_functional_cache(functional_cache_path)

            self.assertFalse(functional_cache_path.exists())
            self.assertEqual(
                intrinsic_marker_path.read_text(encoding="utf-8"),
                "intrinsic",
            )

    def test_intrinsic_clear_preserves_functional_cache(self) -> None:
        """Keep functional results when the separate scheme cache is cleared."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            cache_directory_path = Path(temporary_directory) / ".cache"
            functional_cache_path = cache_directory_path / "functional"
            intrinsic_cache_path = cache_directory_path / "schemes"
            functional_cache_path.mkdir(parents=True)
            intrinsic_cache_path.mkdir(parents=True)
            functional_marker_path = functional_cache_path / "result.json"
            functional_marker_path.write_text("functional", encoding="utf-8")
            (intrinsic_cache_path / "scheme-result.json").write_text(
                "intrinsic", encoding="utf-8"
            )

            clear_intrinsic_cache(intrinsic_cache_path)

            self.assertFalse(intrinsic_cache_path.exists())
            self.assertEqual(
                functional_marker_path.read_text(encoding="utf-8"),
                "functional",
            )

    def test_functional_clear_rejects_broad_paths(self) -> None:
        """Refuse filesystem-root and current-directory deletion targets."""
        with self.assertRaisesRegex(ValueError, "unsafe functional cache path"):
            clear_functional_cache(Path(Path.cwd().anchor))
        with self.assertRaisesRegex(ValueError, "unsafe functional cache path"):
            clear_functional_cache(Path.cwd())


class SchemeContentFingerprintTest(unittest.TestCase):
    """Protect path-independent, FASTA-only scheme identities."""

    def test_directory_identity_reuses_checksums_and_tracks_content(self) -> None:
        """Ignore root paths and analysis files while retaining locus mapping."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            base_path = Path(temporary_directory)
            first_scheme = base_path / "first"
            second_scheme = base_path / "second"
            for scheme_path in (first_scheme, second_scheme):
                (scheme_path / "nested").mkdir(parents=True)
                (scheme_path / "nested" / "locus.fa").write_text(
                    ">allele\nACGT\n",
                    encoding="utf-8",
                )
                (scheme_path / ".analysis-cache.json").write_text(
                    "different cache data",
                    encoding="utf-8",
                )
            checksum_path = base_path / "file-checksums.json"

            first = create_scheme_content_fingerprint(
                first_scheme,
                checksum_cache=FileChecksumCache(checksum_path),
            )
            repeated = create_scheme_content_fingerprint(
                first_scheme,
                checksum_cache=FileChecksumCache(checksum_path),
            )
            moved = create_scheme_content_fingerprint(second_scheme)
            (second_scheme / "nested" / "locus.fa").write_text(
                ">allele\nTGCA\n",
                encoding="utf-8",
            )
            changed = create_scheme_content_fingerprint(second_scheme)

        self.assertEqual(first.content_sha256, moved.content_sha256)
        self.assertEqual(repeated.checksum_cache_hit_count, 1)
        self.assertEqual(repeated.checksum_cache_miss_count, 0)
        self.assertNotEqual(moved.content_sha256, changed.content_sha256)

    def test_archive_identity_does_not_depend_on_filename(self) -> None:
        """Treat identical archive bytes as one scheme content identity."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory_path = Path(temporary_directory)
            first_path = directory_path / "first.tar.gz"
            second_path = directory_path / "renamed.tar.gz"
            first_path.write_bytes(b"archive bytes")
            second_path.write_bytes(b"archive bytes")

            first = create_scheme_content_fingerprint(first_path)
            second = create_scheme_content_fingerprint(second_path)

        self.assertEqual(first.content_sha256, second.content_sha256)


class FunctionalOperationIdentityTest(unittest.TestCase):
    """Protect complete cache-key separation and parameter boundaries."""

    def test_every_scientific_dimension_changes_the_cache_key(self) -> None:
        """Never mix datasets, schemes, methods, tools, versions, or parameters."""
        baseline = _operation_identity()
        variants = (
            _operation_identity(input_sha256="c" * 64),
            _operation_identity(input_scope="assembly"),
            _operation_identity(scheme_sha256="d" * 64),
            _operation_identity(tool_version="2.0"),
            _operation_identity(parameters={"minimum_identity": 0.95}),
            _operation_identity(method_identifier="example-typing-v2"),
            _operation_identity(cache_version=2),
        )

        self.assertEqual(len({baseline.cache_key, *(item.cache_key for item in variants)}), 8)

    def test_parameter_order_is_canonical_and_workers_are_excluded(self) -> None:
        """Stabilize scientific settings and reject scheduling contamination."""
        first = _operation_identity(parameters={"evalue": 0.001, "method": "blast"})
        second = _operation_identity(parameters={"method": "blast", "evalue": 0.001})

        self.assertEqual(first.cache_key, second.cache_key)
        with self.assertRaisesRegex(ValueError, "scheduling"):
            _operation_identity(parameters={"workers": 8})
        with self.assertRaisesRegex(ValueError, "operation_namespace"):
            FunctionalOperationIdentity.create(
                operation_namespace="../unsafe",
                operation_cache_version=1,
                method_identifier="method",
                input_scope="dataset",
                input_content_sha256="a" * 64,
                scheme_content_sha256="b" * 64,
                tool_versions={"tool": "1"},
                scientific_parameters={},
            )


class FunctionalResultCacheTest(unittest.TestCase):
    """Protect persistence, reuse, recovery, and intentional recomputation."""

    def test_result_persists_across_instances_and_force_bypasses_it(self) -> None:
        """Skip compatible expensive work until recomputation is requested."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            cache_root = Path(temporary_directory) / "functional"
            identity = _operation_identity()
            calculation_count = 0

            def calculate() -> dict[str, int]:
                nonlocal calculation_count
                calculation_count += 1
                return {"calculation": calculation_count}

            first = run_cached_operation(
                identity=identity,
                calculate_result=calculate,
                serialize_result=lambda result: result,
                deserialize_result=lambda payload: dict(payload),
                result_cache=FunctionalResultCache(cache_root),
            )
            second = run_cached_operation(
                identity=identity,
                calculate_result=calculate,
                serialize_result=lambda result: result,
                deserialize_result=lambda payload: dict(payload),
                result_cache=FunctionalResultCache(cache_root),
            )
            forced = run_cached_operation(
                identity=identity,
                calculate_result=calculate,
                serialize_result=lambda result: result,
                deserialize_result=lambda payload: dict(payload),
                result_cache=FunctionalResultCache(cache_root),
                force_recompute=True,
            )

        self.assertEqual(first.cache_status, "miss")
        self.assertEqual(second.cache_status, "hit")
        self.assertTrue(second.reused_from_cache)
        self.assertEqual(forced.cache_status, "forced_recompute")
        self.assertEqual(calculation_count, 2)

    def test_invalid_cache_recomputes_and_failed_calculation_is_not_stored(self) -> None:
        """Recover from corruption while leaving tool failures retryable."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            result_cache = FunctionalResultCache(temporary_directory)
            identity = _operation_identity()
            cache_path = result_cache.cache_file_path(identity)
            cache_path.parent.mkdir(parents=True)
            cache_path.write_text("not json", encoding="utf-8")

            recovered = run_cached_operation(
                identity=identity,
                calculate_result=lambda: {"value": 1},
                serialize_result=lambda result: result,
                deserialize_result=lambda payload: dict(payload),
                result_cache=result_cache,
            )
            result_cache.invalidate(identity)
            with self.assertRaisesRegex(RuntimeError, "tool failed"):
                run_cached_operation(
                    identity=identity,
                    calculate_result=lambda: (_ for _ in ()).throw(
                        RuntimeError("tool failed")
                    ),
                    serialize_result=lambda result: result,
                    deserialize_result=lambda payload: payload,
                    result_cache=result_cache,
                )

        self.assertEqual(recovered.cache_status, "invalid_recompute")
        self.assertFalse(cache_path.exists())

    def test_write_failure_returns_calculated_result_and_namespace_can_clear(self) -> None:
        """Keep computation usable on read-only caches and support scoped clearing."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            result_cache = FunctionalResultCache(temporary_directory)
            identity = _operation_identity()
            with mock.patch(
                "functional.cache.write_json_atomically",
                side_effect=PermissionError("read-only"),
            ):
                result = run_cached_operation(
                    identity=identity,
                    calculate_result=lambda: {"value": 1},
                    serialize_result=lambda value: value,
                    deserialize_result=lambda payload: payload,
                    result_cache=result_cache,
                )
            result_cache.store(identity, {"value": 1})
            removed_count = result_cache.clear_namespace("example-typing")

        self.assertEqual(result.result, {"value": 1})
        self.assertFalse(result.persisted)
        self.assertIn("read-only", result.message)
        self.assertEqual(removed_count, 1)

    def test_envelope_records_complete_identity(self) -> None:
        """Persist inspectable provenance beside each opaque scientific payload."""
        with tempfile.TemporaryDirectory() as temporary_directory:
            result_cache = FunctionalResultCache(temporary_directory)
            identity = _operation_identity()
            result_cache.store(identity, {"value": 1})

            envelope = json.loads(
                result_cache.cache_file_path(identity).read_text(encoding="utf-8")
            )

        self.assertEqual(envelope["cache_key"], identity.cache_key)
        self.assertEqual(envelope["identity"], identity.as_json_object())
        self.assertEqual(envelope["payload"], {"value": 1})


if __name__ == "__main__":
    unittest.main()
