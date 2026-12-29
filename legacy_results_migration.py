"""One-time, fail-closed migration of inventoried legacy results.

Only paths under the active results directory are eligible. No historical
archive path is opened for writing. The caller supplies the reviewed inventory.
"""

import csv
import hashlib
import os
from pathlib import Path
import shutil
import time

REPARSE_POINT = 0x400
DEVELOPMENT_RUNS = {
    "notebook02_full_execution_20261228",
    "notebook02_secondary_multivariate_20261228",
    "notebook02_secondary_multivariate_validated_20261228",
    "notebook02_summary_review_20261228",
}


def _assert_plain_path(path: Path, *, stop: Path):
    """Reject every existing reparse-point component through stop, inclusive."""
    path = Path(os.path.abspath(path))
    stop = Path(os.path.abspath(stop))
    if path != stop and stop not in path.parents:
        raise ValueError(f"Path escapes its approved root: {path}")
    current = stop
    for part in (None, *path.relative_to(stop).parts):
        if part is not None:
            current = current / part
        if current.exists() or current.is_symlink():
            if current.is_symlink() or (current.stat(follow_symlinks=False).st_file_attributes & REPARSE_POINT):
                raise ValueError(f"Reparse point is forbidden: {current}")


def _safe_descendant(path: Path, root: Path):
    path = Path(os.path.abspath(path))
    root = Path(os.path.abspath(root))
    if path == root or root not in path.parents:
        raise ValueError(f"Expected a strict descendant of {root}: {path}")
    _assert_plain_path(path, stop=root)
    return path


def inventory_tree(root: Path):
    root = Path(root)
    _assert_plain_path(root, stop=root)
    rows = []
    for current, directories, files in os.walk(root, followlinks=False):
        parent = Path(current)
        for name in sorted(directories + files):
            path = parent / name
            info = path.stat(follow_symlinks=False)
            if path.is_symlink() or info.st_file_attributes & REPARSE_POINT:
                raise ValueError(f"Reparse point is forbidden: {path}")
            is_directory = path.is_dir()
            # SMB directory mtimes may settle after a preceding file creation.
            # Archive protection compares the directory path and every file's
            # size and mtime, without treating delayed directory metadata as a
            # content change.
            rows.append((path.relative_to(root).as_posix(), is_directory,
                         0 if is_directory else info.st_size,
                         0 if is_directory else info.st_mtime_ns))
    return sorted(rows)


def sha256_file(path: Path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def inventory_matches(results: Path, inventory_csv: Path):
    with inventory_csv.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    expected = {row["current_path_under_results"]: int(row["bytes"]) for row in rows}
    if len(expected) != len(rows):
        raise ValueError("The reviewed inventory contains duplicate source paths.")
    current = {}
    for relative, is_dir, size, _ in inventory_tree(results):
        if not is_dir:
            current[relative] = size
    if current != expected:
        missing = sorted(set(expected) - set(current))
        extra = sorted(set(current) - set(expected))
        changed = sorted(k for k in expected.keys() & current.keys() if expected[k] != current[k])
        raise ValueError(f"Reviewed results inventory changed: missing={missing[:8]}, extra={extra[:8]}, size_changed={changed[:8]}")
    return rows


def plan_migration(project: Path, inventory_csv: Path, legacy_name: str):
    project = Path(project).resolve()
    results = project / "results"
    archive = project / "Data" / "Archive"
    validation = project / "validation"
    legacy = project / "legacy_storage" / legacy_name
    _assert_plain_path(project, stop=project)
    for root in (results, archive, validation):
        _safe_descendant(root, project)
    _safe_descendant(legacy, project)
    if not archive.is_dir() or legacy.exists():
        raise ValueError("Historical archive must exist and the protected legacy destination must be new.")
    rows = inventory_matches(results, inventory_csv)
    before_archive = inventory_tree(archive)
    planned = []
    for row in rows:
        relative = Path(row["current_path_under_results"])
        source = _safe_descendant(results / relative, results)
        if not source.is_file():
            raise ValueError(f"Expected inventoried source file: {source}")
        category = row["category"]
        if category == "Current production path":
            continue
        if relative.parts[0] in DEVELOPMENT_RUNS:
            destination = validation / "legacy_runs" / relative
            allowed_root = validation
        else:
            destination = legacy / relative
            allowed_root = project / "legacy_storage"
        _safe_descendant(destination, allowed_root)
        if destination.exists() or destination.is_symlink():
            raise ValueError(f"Destination already exists: {destination}")
        planned.append({
            "original_path": str(source),
            "destination_path": str(destination),
            "file_size": int(row["bytes"]),
            "sha256": "",
            "migration_status": "planned",
        })
    if len(rows) != 616:
        raise ValueError(f"Expected reviewed 616-file inventory; found {len(rows)}.")
    if sum(r["original_path"].startswith(str(results / name)) for r in planned for name in DEVELOPMENT_RUNS) != 460:
        raise ValueError("The four development-run inventories no longer contain 460 files.")
    return planned, before_archive


def write_manifest(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ("original_path", "destination_path", "file_size", "sha256", "migration_status")
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    # Some SMB servers release a just-closed destination handle a moment
    # after close; retry a short-lived Windows sharing violation.
    for attempt in range(10):
        try:
            os.replace(temporary, path)
            break
        except PermissionError:
            if attempt == 9:
                raise
            time.sleep(0.1 * (attempt + 1))


def migrate(project: Path, rows, archive_before, manifest: Path):
    project = Path(project).resolve()
    results = project / "results"
    archive = project / "Data" / "Archive"
    if manifest.exists():
        raise ValueError("Refusing to overwrite an existing migration manifest.")
    write_manifest(manifest, rows)
    # Move the four complete previous runs as directories only after every file
    # and destination has passed preflight. Preserve all nested relative paths.
    try:
        for run in sorted(DEVELOPMENT_RUNS):
            run_rows = [r for r in rows if Path(r["original_path"]).relative_to(results).parts[0] == run]
            if not run_rows:
                continue
            source_dir = results / run
            dest_dir = project / "validation" / "legacy_runs" / run
            _safe_descendant(source_dir, results)
            _safe_descendant(dest_dir, project / "validation")
            if dest_dir.exists():
                raise ValueError(f"Destination already exists: {dest_dir}")
            for row in run_rows:
                source = Path(row["original_path"])
                _safe_descendant(source, results)
                actual_hash = sha256_file(source)
                if row["sha256"] and row["sha256"] != actual_hash:
                    raise ValueError(f"Source differs from the approved SHA-256: {source}")
                row["sha256"] = actual_hash
                if source.stat().st_size != row["file_size"]:
                    raise ValueError(f"File size changed during migration: {source}")
            dest_dir.parent.mkdir(parents=True, exist_ok=True)
            source_dir.rename(dest_dir)
            for row in run_rows:
                destination = Path(row["destination_path"])
                if not destination.is_file() or sha256_file(destination) != row["sha256"]:
                    row["migration_status"] = "verification_failed"
                    raise ValueError(f"Moved file failed SHA-256 verification: {destination}")
                row["migration_status"] = "verified"
            write_manifest(manifest, rows)
        others = [r for r in rows if Path(r["original_path"]).relative_to(results).parts[0] not in DEVELOPMENT_RUNS]
        for i, row in enumerate(others, 1):
            source = Path(row["original_path"])
            destination = Path(row["destination_path"])
            _safe_descendant(source, results)
            _safe_descendant(destination, project / "legacy_storage")
            if destination.exists() or destination.is_symlink():
                raise ValueError(f"Destination already exists: {destination}")
            digest = sha256_file(source)
            if row["sha256"] and row["sha256"] != digest:
                raise ValueError(f"Source differs from the approved SHA-256: {source}")
            if source.stat().st_size != row["file_size"]:
                raise ValueError(f"File size changed during migration: {source}")
            destination.parent.mkdir(parents=True, exist_ok=True)
            source.rename(destination)
            row["sha256"] = digest
            if not destination.is_file() or destination.stat().st_size != row["file_size"] or sha256_file(destination) != digest:
                row["migration_status"] = "verification_failed"
                raise ValueError(f"Moved file failed SHA-256 verification: {destination}")
            row["migration_status"] = "verified"
            if i % 10 == 0:
                write_manifest(manifest, rows)
        write_manifest(manifest, rows)
        # Remove only now-empty old results directories after every file was verified.
        for current, _, _ in os.walk(results, topdown=False):
            directory = Path(current)
            if directory != results and not any(directory.iterdir()):
                _safe_descendant(directory, results)
                directory.rmdir()
        if inventory_tree(archive) != archive_before:
            raise ValueError("Historical archive inventory changed during migration.")
        return rows
    finally:
        write_manifest(manifest, rows)
