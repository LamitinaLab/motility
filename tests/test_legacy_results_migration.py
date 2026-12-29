from pathlib import Path

import pytest

from legacy_results_migration import (
    _safe_descendant, inventory_tree, migrate, sha256_file,
)


def test_migration_moves_only_results_and_keeps_archive_byte_identical(tmp_path):
    results = tmp_path / "results"
    archive = tmp_path / "Data" / "Archive" / "historical"
    source = results / "figures" / "old.svg"
    source.parent.mkdir(parents=True)
    source.write_bytes(b"legacy graphic")
    archive.mkdir(parents=True)
    historical = archive / "manifest.json"
    historical.write_bytes(b"untouchable")
    archive_before = inventory_tree(tmp_path / "Data" / "Archive")
    destination = tmp_path / "legacy_storage" / "run" / "figures" / "old.svg"
    row = {
        "original_path": str(source),
        "destination_path": str(destination),
        "file_size": source.stat().st_size,
        "sha256": "",
        "migration_status": "planned",
    }
    rows = migrate(tmp_path, [row], archive_before, tmp_path / "validation" / "migration.csv")
    assert not source.exists()
    assert destination.read_bytes() == b"legacy graphic"
    assert rows[0]["sha256"] == sha256_file(destination)
    assert rows[0]["migration_status"] == "verified"
    assert historical.read_bytes() == b"untouchable"
    assert inventory_tree(tmp_path / "Data" / "Archive") == archive_before


def test_migration_rejects_existing_destination_without_overwrite(tmp_path):
    results = tmp_path / "results"
    source = results / "old.csv"
    source.parent.mkdir()
    source.write_bytes(b"old")
    archive = tmp_path / "Data" / "Archive"
    archive.mkdir(parents=True)
    destination = tmp_path / "legacy_storage" / "run" / "old.csv"
    destination.parent.mkdir(parents=True)
    destination.write_bytes(b"existing")
    row = {
        "original_path": str(source), "destination_path": str(destination),
        "file_size": 3, "sha256": "", "migration_status": "planned",
    }
    with pytest.raises(ValueError, match="Destination already exists"):
        migrate(tmp_path, [row], inventory_tree(archive), tmp_path / "validation" / "migration.csv")
    assert source.read_bytes() == b"old"
    assert destination.read_bytes() == b"existing"


def test_migration_path_guard_rejects_escape_and_reparse(tmp_path):
    results = tmp_path / "results"
    results.mkdir()
    with pytest.raises(ValueError, match="strict descendant"):
        _safe_descendant(tmp_path / "Data" / "Archive" / "old", results)
    link = results / "redirect"
    try:
        link.symlink_to(tmp_path, target_is_directory=True)
    except OSError:
        pytest.skip("Windows symlink privilege is unavailable")
    with pytest.raises(ValueError, match="Reparse point"):
        _safe_descendant(link / "old.csv", results)


def test_migration_rejects_source_changed_since_approved_hash(tmp_path):
    results = tmp_path / "results"
    results.mkdir()
    source = results / "old.csv"
    source.write_bytes(b"changed")
    archive = tmp_path / "Data" / "Archive"
    archive.mkdir(parents=True)
    destination = tmp_path / "legacy_storage" / "run" / "old.csv"
    row = {
        "original_path": str(source), "destination_path": str(destination),
        "file_size": source.stat().st_size, "sha256": "0" * 64,
        "migration_status": "approved_preflight",
    }
    with pytest.raises(ValueError, match="approved SHA-256"):
        migrate(tmp_path, [row], inventory_tree(archive), tmp_path / "validation" / "migration.csv")
    assert source.read_bytes() == b"changed"
    assert not destination.exists()
