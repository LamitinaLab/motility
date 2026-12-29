"""Shared raw-recording discovery, archive verification, and safe cleanup authorization."""
from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import stat
from typing import Callable, Iterable, Mapping

import pandas as pd

def rank_biserial_from_u(u_statistic: float, n_group1: int, n_group2: int) -> float:
    if n_group1 <= 0 or n_group2 <= 0: raise ValueError("Both groups must contain observations.")
    return 2.0 * float(u_statistic) / (float(n_group1) * float(n_group2)) - 1.0

def holm_adjust_pvalues(p_values: Iterable[float], n_planned: int | None = None) -> list[float]:
    values=[float(x) for x in p_values]; m=int(n_planned if n_planned is not None else len(values))
    if m < len(values): raise ValueError("n_planned is too small")
    out=[float("nan")]*len(values); running=0.0
    for rank,i in enumerate(sorted(range(len(values)), key=lambda j: values[j])):
        running=max(running,min(1.0,(m-rank)*values[i])); out[i]=running
    return out

_REPLICATE_NAME = re.compile(r"[0-9]{4}\Z", re.ASCII)
_MANIFEST_VERSION = 1
_REQUIRED_ARCHIVE_DIRS = ("raw_data", "processed_data", "results", "figures", "metadata", "notebooks")


def discover_replicate_dirs(genotype_dir: Path) -> list[Path]:
    """Return valid four-digit replicate directories in numeric order."""
    paths = [path for path in Path(genotype_dir).iterdir()
             if path.is_dir() and _REPLICATE_NAME.fullmatch(path.name)]
    return sorted(paths, key=lambda path: int(path.name))


def inventory_raw_recordings(raw_data_dir: Path):
    """Build an independent recording inventory from directory names only."""
    rows = []
    for date_dir in sorted(path for path in Path(raw_data_dir).iterdir() if path.is_dir()):
        for genotype_dir in sorted(path for path in date_dir.iterdir() if path.is_dir()):
            for replicate_dir in discover_replicate_dirs(genotype_dir):
                rows.append({"date": date_dir.name, "genotype": genotype_dir.name,
                             "video_id": replicate_dir.name, "recording_path": str(replicate_dir)})
    return pd.DataFrame(rows, columns=["date", "genotype", "video_id", "recording_path"])


class CompletenessAuditError(RuntimeError):
    """Raised when a raw recording is not accounted for downstream."""


class CleanupSafetyError(RuntimeError):
    """Raised when archive verification or cleanup safety checks fail."""


class CleanupAuthorizationError(CleanupSafetyError):
    """Raised when interactive cleanup authorization is absent or invalid."""


class AuthorizationAborted(CleanupAuthorizationError):
    """Raised when interactive input is cancelled or unavailable."""


def reconcile_recordings(raw_inventory, ingested_by_source: Mapping[str, Iterable[tuple[str, str, str]]],
                         final_recordings: Iterable[tuple[str, str, str]] = (),
                         qc_exclusions: Mapping[tuple[str, str, str], str] | None = None,
                         expected_counts: Mapping[tuple[str, str], int] | None = None,
                         *, raise_on_unexplained: bool = True):
    """Reconcile raw recordings with source ingestion and final output."""
    key_columns = ["date", "genotype", "video_id"]
    raw = raw_inventory[key_columns].drop_duplicates().copy()
    raw_keys = set(map(tuple, raw[key_columns].astype(str).itertuples(index=False, name=None)))
    qc_exclusions = dict(qc_exclusions or {})
    final_keys = set(map(tuple, final_recordings))
    source_keys = {name: set(values) for name, values in ingested_by_source.items()}
    rows = []
    for key in sorted(raw_keys):
        date, genotype, video_id = key
        missing_sources = [name for name, keys in source_keys.items() if key not in keys]
        row = {"date": date, "genotype": genotype, "video_id": video_id}
        for source_name, keys in source_keys.items():
            row[f"ingested_{source_name}"] = key in keys
        row["represented_in_final"] = key in final_keys
        row["qc_exclusion_reason"] = qc_exclusions.get(key, "")
        row["missing_sources"] = ",".join(missing_sources)
        row["status"] = ("qc_excluded" if key in qc_exclusions else
                          "complete" if not missing_sources and key in final_keys else
                          "missing_source" if missing_sources else "missing_final_representation")
        rows.append(row)
    audit = pd.DataFrame(rows)
    if expected_counts:
        expected = pd.DataFrame([{"date": date, "genotype": genotype,
                                  "expected_recordings": count}
                                 for (date, genotype), count in expected_counts.items()])
        audit = audit.merge(expected, on=["date", "genotype"], how="left")
    else:
        audit["expected_recordings"] = pd.NA
    unexplained = audit[audit["status"].isin(["missing_source", "missing_final_representation"])]
    if raise_on_unexplained and not unexplained.empty:
        details = unexplained[["date", "genotype", "video_id", "status", "missing_sources"]]
        raise CompletenessAuditError("Unexplained recording omissions:\n" + details.to_string(index=False))
    totals = audit.groupby("genotype", dropna=False).size().rename("raw_recordings").reset_index()
    return audit, totals


def _resolved(path: Path) -> Path:
    return Path(path).expanduser().resolve(strict=False)


def _path_key(path: Path) -> str:
    return os.path.normcase(str(_resolved(path))).casefold()


def _is_reparse_point(path: Path) -> bool:
    try:
        if path.is_symlink() or os.path.islink(path):
            return True
        attributes = getattr(path.stat(), "st_file_attributes", 0)
        return bool(attributes & getattr(stat, "FILE_ATTRIBUTE_REPARSE_POINT", 0x400))
    except OSError as exc:
        raise CleanupSafetyError(f"Cannot inspect filesystem redirection: {path}") from exc


def validate_cleanup_targets(cleanup_targets: Mapping[str, Path], archive_dir: Path,
                             base_dir: Path) -> dict[str, Path]:
    """Validate exact active targets and reject roots, overlap, archive paths, and links."""
    declared_targets = {
        "raw_data": Path(base_dir) / "Data" / "Raw",
        "processed_data": Path(base_dir) / "Data" / "Processed",
        "results": Path(base_dir) / "results",
    }
    expected = {name: _resolved(path) for name, path in declared_targets.items()}
    if any(_is_reparse_point(Path(path)) for path in (*declared_targets.values(), *cleanup_targets.values())):
        raise CleanupSafetyError("An active cleanup target is a symbolic link or junction.")
    if set(cleanup_targets) != set(expected):
        raise CleanupSafetyError("Cleanup targets must be exactly raw_data, processed_data, and results.")
    normalized = {name: _resolved(path) for name, path in cleanup_targets.items()}
    archive = _resolved(archive_dir)
    project = _resolved(base_dir)
    if _path_key(project).split(os.sep)[-1] == "":
        raise CleanupSafetyError("Project root cannot be a cleanup target.")
    for name, target in normalized.items():
        if _path_key(target) != _path_key(expected[name]):
            raise CleanupSafetyError(f"Unexpected cleanup target for {name}: {target}")
        if target == target.parent or _path_key(target) == _path_key(project):
            raise CleanupSafetyError(f"Filesystem/project root cannot be cleaned: {target}")
        if _is_reparse_point(target):
            raise CleanupSafetyError(f"Cleanup target is a symbolic link/junction: {target}")
        if (_path_key(target) == _path_key(archive) or
                _path_key(archive).startswith(_path_key(target) + os.sep) or
                _path_key(target).startswith(_path_key(archive) + os.sep)):
            raise CleanupSafetyError(f"Cleanup target overlaps archive directory: {target}")
    validation = _path_key(Path(base_dir) / "validation")
    for target in normalized.values():
        key = _path_key(target)
        if key == validation or key.startswith(validation + os.sep) or validation.startswith(key + os.sep):
            raise CleanupSafetyError(f"Cleanup target overlaps the validation directory: {target}")
    keys = list(normalized.values())
    for left in keys:
        for right in keys:
            if left != right and (_path_key(left).startswith(_path_key(right) + os.sep) or
                                  _path_key(right).startswith(_path_key(left) + os.sep)):
                raise CleanupSafetyError("Cleanup targets overlap.")
    return normalized


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise CleanupSafetyError(f"Cannot read file for verification: {path}") from exc
    return digest.hexdigest()


def _walk_tree(root: Path):
    if not root.exists():
        return [], []
    if _is_reparse_point(root):
        raise CleanupSafetyError(f"Filesystem redirection is not allowed: {root}")
    files, directories = [], []
    try:
        entries = list(root.rglob("*"))
    except OSError as exc:
        raise CleanupSafetyError(f"Cannot enumerate cleanup path: {root}") from exc
    for path in entries:
        if _is_reparse_point(path):
            raise CleanupSafetyError(f"Filesystem redirection is not allowed: {path}")
        relative = path.relative_to(root).as_posix()
        if path.is_file():
            try:
                size = path.stat().st_size
            except OSError as exc:
                raise CleanupSafetyError(f"Cannot stat file: {path}") from exc
            files.append({"relative_path": relative, "size": size, "sha256": _sha256(path)})
        elif path.is_dir():
            directories.append(relative)
    return sorted(files, key=lambda item: item["relative_path"]), sorted(directories)


def _active_snapshot(cleanup_targets: Mapping[str, Path]):
    files, directories = [], []
    for target_name, root in cleanup_targets.items():
        root = _resolved(root)
        current_files, current_dirs = _walk_tree(root)
        for item in current_files:
            item = dict(item); item["target"] = target_name; files.append(item)
        directories.extend({"target": target_name, "relative_path": item} for item in current_dirs)
    return sorted(files, key=lambda item: (item["target"], item["relative_path"])), sorted(directories, key=lambda item: (item["target"], item["relative_path"]))


def recording_key_set(dataframe: pd.DataFrame) -> set[tuple[str, str, str]]:
    """Normalize recording keys, preserving four-digit numeric video IDs after CSV reads."""
    required = ["date", "genotype", "video_id"]
    if not set(required).issubset(dataframe.columns):
        raise CleanupSafetyError("Recording table is missing date/genotype/video_id columns.")
    keys = set()
    for date, genotype, video_id in dataframe[required].itertuples(index=False, name=None):
        video_text = str(video_id).strip()
        if video_text.isdigit():
            video_text = video_text.zfill(4)
        keys.add((str(date), str(genotype), video_text))
    return keys


def dataset_identity(raw_data_dir: Path, completeness_audit: pd.DataFrame) -> tuple[str, str]:
    """Return (experimental date, stable dataset identifier) from current metadata."""
    inventory = inventory_raw_recordings(raw_data_dir)
    dates = sorted(inventory["date"].astype(str).unique().tolist()) if not inventory.empty else []
    experimental_date = dates[0] if len(dates) == 1 else "MULTI_DATE"
    keys = sorted(map(tuple, inventory[["date", "genotype", "video_id"]].astype(str).itertuples(index=False, name=None)))
    audit_status = sorted(completeness_audit.get("status", pd.Series(dtype=str)).astype(str).tolist())
    payload = json.dumps({"keys": keys, "audit_status": audit_status}, separators=(",", ":"), ensure_ascii=True)
    return experimental_date, hashlib.sha256(payload.encode("utf-8")).hexdigest()


def validate_completeness_audit(raw_data_dir: Path, audit_path: Path) -> tuple[pd.DataFrame, str, str]:
    if not Path(audit_path).is_file():
        raise CleanupSafetyError(f"Completeness audit is missing: {audit_path}")
    try:
        audit = pd.read_csv(audit_path)
    except Exception as exc:
        raise CleanupSafetyError(f"Completeness audit cannot be read: {audit_path}") from exc
    required = {"date", "genotype", "video_id", "status"}
    if not required.issubset(audit.columns):
        raise CleanupSafetyError("Completeness audit has an invalid schema.")
    raw_keys = recording_key_set(inventory_raw_recordings(raw_data_dir))
    audit_keys = recording_key_set(audit)
    if raw_keys != audit_keys:
        raise CleanupSafetyError("Completeness audit is stale relative to the active raw inventory.")
    if audit["status"].isin(["missing_source", "missing_final_representation"]).any():
        raise CleanupSafetyError("Completeness audit contains unexplained omissions.")
    experimental_date, dataset_id = dataset_identity(raw_data_dir, audit)
    return audit, experimental_date, dataset_id


def validate_production_results(root: Path) -> tuple[str, ...]:
    """Require the exact production inventory before any experimental archive copy."""
    from motility_outputs import PRODUCTION_CSV_FILES, PRODUCTION_RELATIVE_FILES

    root = Path(root)
    if not root.is_dir() or _is_reparse_point(root):
        raise CleanupSafetyError(f"Production results directory is missing or redirected: {root}")
    found = set()
    unexpected = []
    for entry in root.iterdir():
        if _is_reparse_point(entry):
            unexpected.append(entry.name + " (redirected)")
        elif entry.is_dir() and entry.name in PRODUCTION_CSV_FILES:
            for child in entry.iterdir():
                relative = child.relative_to(root).as_posix()
                if child.is_file() and not _is_reparse_point(child):
                    found.add(relative)
                else:
                    unexpected.append(relative)
        elif entry.is_file():
            found.add(entry.name)
        else:
            unexpected.append(entry.name + ("/" if entry.is_dir() else ""))
    unexpected.extend(found - PRODUCTION_RELATIVE_FILES)
    missing = PRODUCTION_RELATIVE_FILES - found
    if unexpected or missing:
        details = []
        if unexpected:
            details.append("Unexpected entries:\n  " + "\n  ".join(sorted(unexpected)))
        if missing:
            details.append("Missing production files:\n  " + "\n  ".join(sorted(missing)))
        raise CleanupSafetyError(
            f"Archive blocked by the production results inventory at {root}.\n" + "\n".join(details)
        )
    return tuple(sorted(found))


def copy_production_results(source: Path, destination: Path) -> tuple[str, ...]:
    """Copy the validated inventory to an archive results directory as-is."""
    from shutil import copy2

    relative_paths = validate_production_results(source)
    for relative in relative_paths:
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        copy2(source / relative, target)
    validate_production_results(destination)
    return relative_paths


def _archive_directories(production_results: bool):
    return tuple(name for name in _REQUIRED_ARCHIVE_DIRS if not production_results or name != "figures")


def create_archive_manifest(archive_dir: Path, cleanup_targets: Mapping[str, Path],
                            base_dir: Path, completeness_audit: pd.DataFrame, *,
                            production_results: bool = False) -> tuple[Path, str]:
    """Create a versioned manifest with active and archived file hashes."""
    targets = validate_cleanup_targets(cleanup_targets, archive_dir, base_dir)
    archive = _resolved(archive_dir)
    if production_results:
        validate_production_results(targets["results"])
        validate_production_results(archive / "results")
    for name in _archive_directories(production_results):
        if not (archive / name).is_dir():
            raise CleanupSafetyError(f"Required archive directory is missing: {archive / name}")
    _, dataset_id = dataset_identity(targets["raw_data"], completeness_audit)
    active_files, active_dirs = _active_snapshot(targets)
    archive_files = []
    for path in sorted(archive.rglob("*")):
        if path == archive / "archive_manifest.json":
            continue
        if _is_reparse_point(path):
            raise CleanupSafetyError(f"Archive contains filesystem redirection: {path}")
        if path.is_file():
            archive_files.append({"relative_path": path.relative_to(archive).as_posix(),
                                  "size": path.stat().st_size, "sha256": _sha256(path)})
    mapping = {"raw_data": "raw_data", "processed_data": "processed_data", "results": "results"}
    for item in active_files:
        rel = item["relative_path"]
        archive_root = mapping[item["target"]]
        if not production_results and item["target"] == "results" and rel.startswith("figures/"):
            archive_root = "figures"
            rel = rel[len("figures/"):]
        item["archive_relative_path"] = f"{archive_root}/{rel}"
    if production_results:
        from motility_outputs import PRODUCTION_RELATIVE_FILES
        if {item["relative_path"] for item in active_files if item["target"] == "results"} != PRODUCTION_RELATIVE_FILES:
            raise CleanupSafetyError("The production results inventory changed during archive capture.")
        archived_lookup = {item["relative_path"]: (item["size"], item["sha256"]) for item in archive_files}
        for item in active_files:
            if archived_lookup.get(item["archive_relative_path"]) != (item["size"], item["sha256"]):
                raise CleanupSafetyError(f"Active file is not represented identically in archive: {item}")
    manifest = {
        "manifest_version": _MANIFEST_VERSION,
        "production_results_layout": production_results,
        "created_at": datetime.now(timezone.utc).isoformat(),
        "archive_dir": str(archive),
        "experimental_date": sorted(completeness_audit["date"].astype(str).unique())[0] if completeness_audit["date"].nunique() == 1 else "MULTI_DATE",
        "dataset_id": dataset_id,
        "active_files": active_files,
        "active_directories": active_dirs,
        "archive_files": sorted(archive_files, key=lambda item: item["relative_path"]),
    }
    manifest_path = archive / "archive_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")
    return manifest_path, hashlib.sha256(manifest_path.read_bytes()).hexdigest()


def _load_manifest(manifest_path: Path) -> tuple[dict, str]:
    try:
        raw = manifest_path.read_bytes()
        manifest = json.loads(raw.decode("utf-8"))
    except Exception as exc:
        raise CleanupSafetyError(f"Archive manifest cannot be read: {manifest_path}") from exc
    if manifest.get("manifest_version") != _MANIFEST_VERSION:
        raise CleanupSafetyError("Archive manifest version is unsupported.")
    return manifest, hashlib.sha256(raw).hexdigest()


def verify_archive_preflight(*, cleanup_targets: Mapping[str, Path], archive_dir: Path,
                             base_dir: Path, completeness_audit_path: Path,
                             manifest_path: Path | None = None, require_production_results: bool = False) -> dict:
    """Verify archive, active snapshot, completeness, paths, and dataset identity."""
    targets = validate_cleanup_targets(cleanup_targets, archive_dir, base_dir)
    archive = _resolved(archive_dir)
    if not archive.is_dir():
        raise CleanupSafetyError(f"Archive directory is missing: {archive}")
    manifest_path = _resolved(manifest_path or (archive / "archive_manifest.json"))
    manifest, fingerprint = _load_manifest(manifest_path)
    production_results = manifest.get("production_results_layout") is True
    if require_production_results and not production_results:
        raise CleanupSafetyError("The manifest does not describe the production results layout.")
    if production_results:
        validate_production_results(targets["results"])
        validate_production_results(archive / "results")
    audit, experimental_date, dataset_id = validate_completeness_audit(targets["raw_data"], completeness_audit_path)
    if manifest.get("dataset_id") != dataset_id or manifest.get("experimental_date") != experimental_date:
        raise CleanupSafetyError("Archive does not correspond to the current active dataset.")
    for required in _archive_directories(production_results):
        if not (archive / required).is_dir():
            raise CleanupSafetyError(f"Required archive directory is missing: {archive / required}")
    archive_by_path = {item["relative_path"]: item for item in manifest.get("archive_files", [])}
    if production_results:
        archive_entries, _ = _walk_tree(archive)
        actual = {item["relative_path"]: item for item in archive_entries if item["relative_path"] != "archive_manifest.json"}
        if actual != archive_by_path:
            raise CleanupSafetyError("Archive files or hashes differ from the production manifest inventory.")
    else:
        for item in manifest.get("archive_files", []):
            path = archive / item["relative_path"]
            if not path.is_file() or _is_reparse_point(path) or path.stat().st_size != item["size"] or _sha256(path) != item["sha256"]:
                raise CleanupSafetyError(f"Archive file failed verification: {path}")
    for item in manifest.get("active_files", []):
        archived = archive_by_path.get(item.get("archive_relative_path"))
        if archived is None or archived["size"] != item["size"] or archived["sha256"] != item["sha256"]:
            raise CleanupSafetyError(f"Active file is not represented identically in archive: {item}")
    current_files, current_dirs = _active_snapshot(targets)
    manifest_active = [
        {key: value for key, value in item.items() if key != "archive_relative_path"}
        for item in manifest.get("active_files", [])
    ]
    if current_files != sorted(manifest_active, key=lambda item: (item["target"], item["relative_path"])):
        raise CleanupSafetyError("Active files differ from the verified archive manifest.")
    if current_dirs != sorted(manifest.get("active_directories", []), key=lambda item: (item["target"], item["relative_path"])):
        raise CleanupSafetyError("Active directories differ from the verified archive manifest.")
    total_size = sum(item["size"] for item in current_files)
    return {"status": "verified", "archive_dir": archive, "manifest_path": manifest_path,
            "manifest": manifest, "manifest_fingerprint": fingerprint,
            "experimental_date": experimental_date, "dataset_id": dataset_id,
            "audit": audit, "cleanup_targets": targets,
            "file_count": len(current_files), "directory_count": len(current_dirs),
            "total_size": total_size, "archive_created_at": manifest.get("created_at")}


@dataclass
class CleanupSession:
    dataset_id: str
    experimental_date: str
    archive_dir: Path
    manifest_fingerprint: str
    cleanup_targets: dict[str, Path]
    primary_granted: bool = False
    secondary_granted: bool = False
    consumed: bool = False
    session_nonce: str = ""


def _prompt(prompt: str, input_fn: Callable[[str], str]) -> str:
    try:
        value = input_fn(prompt)
    except (EOFError, KeyboardInterrupt, TypeError) as exc:
        raise AuthorizationAborted("Interactive authorization was cancelled or unavailable.") from exc
    if not isinstance(value, str) or not value.strip():
        raise AuthorizationAborted("Blank or unavailable authorization input.")
    return value.strip()


def request_primary_clearance(preflight: dict, *, input_fn: Callable[[str], str] = input) -> CleanupSession:
    phrase = f"AUTHORIZE CLEANUP {preflight['experimental_date']}"
    entered = _prompt(f"Type exactly: {phrase}\n> ", input_fn)
    if entered != phrase:
        raise CleanupAuthorizationError("Primary cleanup authorization was not accepted.")
    return CleanupSession(preflight["dataset_id"], preflight["experimental_date"],
                          preflight["archive_dir"], preflight["manifest_fingerprint"],
                          preflight["cleanup_targets"], primary_granted=True,
                          session_nonce=secrets.token_hex(16))


def request_secondary_clearance(session: CleanupSession, reverify: Callable[[], dict],
                                *, input_fn: Callable[[str], str] = input) -> CleanupSession:
    if not isinstance(session, CleanupSession) or not session.primary_granted or session.consumed:
        raise CleanupAuthorizationError("Secondary clearance requires an active primary clearance.")
    try:
        current = reverify()
        if (current["dataset_id"], current["manifest_fingerprint"]) != (session.dataset_id, session.manifest_fingerprint):
            raise CleanupAuthorizationError("Dataset or archive changed after primary clearance.")
        phrase = f"DELETE ACTIVE DATA {session.experimental_date}"
        print("WARNING: This will permanently remove active raw data, processed data, and results.")
        entered = _prompt(f"Type exactly: {phrase}\n> ", input_fn)
        if entered != phrase:
            raise CleanupAuthorizationError("Secondary cleanup authorization was not accepted.")
    except Exception:
        session.consumed = True
        raise
    session.secondary_granted = True
    return session


def perform_authorized_cleanup(session: CleanupSession, reverify: Callable[[], dict],
                               audit_root: Path) -> dict:
    """Independently validate a single-use session and delete manifest-listed entries only."""
    if not isinstance(session, CleanupSession) or not session.primary_granted or not session.secondary_granted or session.consumed:
        raise CleanupAuthorizationError("Valid primary and secondary clearances are required.")
    current = reverify()
    if (current["dataset_id"], current["manifest_fingerprint"]) != (session.dataset_id, session.manifest_fingerprint):
        raise CleanupAuthorizationError("Dataset or archive changed before cleanup.")
    if current["cleanup_targets"] != session.cleanup_targets:
        raise CleanupSafetyError("Cleanup targets changed before deletion.")
    deleted, skipped, errors = [], [], []
    manifest_files = current["manifest"].get("active_files", [])
    manifest_dirs = current["manifest"].get("active_directories", [])
    try:
        for item in manifest_files:
            target = current["cleanup_targets"][item["target"]]
            path = target / item["relative_path"]
            if not path.is_file() or _is_reparse_point(path) or path.stat().st_size != item["size"] or _sha256(path) != item["sha256"]:
                raise CleanupSafetyError(f"Entry changed before deletion: {path}")
            path.unlink()
            deleted.append(str(path))
        for item in sorted(manifest_dirs, key=lambda x: (x["target"], x["relative_path"].count("/")), reverse=True):
            target = current["cleanup_targets"][item["target"]]
            path = target / item["relative_path"]
            if path.exists():
                if _is_reparse_point(path) or not path.is_dir() or any(path.iterdir()):
                    raise CleanupSafetyError(f"Directory is not safely empty: {path}")
                path.rmdir()
                deleted.append(str(path))
        session.consumed = True
        status = "success"
    except Exception as exc:
        errors.append(f"{type(exc).__name__}: {exc}")
        status = "partial_failure" if deleted else "failed"
        session.consumed = True
    audit_dir = _resolved(audit_root)
    if (any(_path_key(audit_dir).startswith(_path_key(target) + os.sep) for target in current["cleanup_targets"].values()) or
            _path_key(audit_dir).startswith(_path_key(current["archive_dir"]) + os.sep) or
            _path_key(current["archive_dir"]).startswith(_path_key(audit_dir) + os.sep)):
        raise CleanupSafetyError("Cleanup audit must be outside cleanup targets and archive.")
    audit_dir.mkdir(parents=True, exist_ok=True)
    audit_path = audit_dir / f"cleanup_{datetime.now().strftime('%Y%m%d_%H%M%S_%f')}.json"
    record = {"timestamp": datetime.now(timezone.utc).isoformat(), "status": status,
              "dataset_id": session.dataset_id, "experimental_date": session.experimental_date,
              "archive_dir": str(session.archive_dir), "manifest_fingerprint": session.manifest_fingerprint,
              "preflight_status": current["status"], "primary_clearance": True,
              "secondary_clearance": True, "deleted": deleted, "skipped": skipped, "errors": errors}
    audit_path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    if errors:
        raise CleanupSafetyError(f"Cleanup did not complete; audit written to {audit_path}")
    return {"status": status, "audit_path": audit_path, "deleted": deleted, "skipped": skipped}
