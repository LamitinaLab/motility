import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import shutil
from pathlib import Path

import pandas as pd
import pytest

from motility_pipeline import (
    AuthorizationAborted,
    CleanupAuthorizationError,
    CleanupSafetyError,
    create_archive_manifest,
    perform_authorized_cleanup,
    request_primary_clearance,
    request_secondary_clearance,
    validate_cleanup_targets,
    verify_archive_preflight,
)


def make_case(tmp_path):
    base = tmp_path / "project"
    raw = base / "Data" / "Raw" / "261227" / "G" / "0001"
    processed = base / "Data" / "Processed"
    results = base / "results" / "figures"
    archive = base / "Data" / "Archive" / "archive_test"
    for directory in [raw, processed, results, archive / "raw_data" / "261227" / "G" / "0001",
                      archive / "processed_data", archive / "results", archive / "figures",
                      archive / "metadata", archive / "notebooks"]:
        directory.mkdir(parents=True, exist_ok=True)
    (raw / "position.csv").write_text("raw", encoding="utf-8")
    (processed / "track.csv").write_text("processed", encoding="utf-8")
    (results / "plot.png").write_text("figure", encoding="utf-8")
    shutil.copy2(raw / "position.csv", archive / "raw_data" / "261227" / "G" / "0001" / "position.csv")
    shutil.copy2(processed / "track.csv", archive / "processed_data" / "track.csv")
    shutil.copy2(results / "plot.png", archive / "figures" / "plot.png")
    audit_path = processed / "raw_recording_completeness_audit.csv"
    pd.DataFrame([{"date": "261227", "genotype": "G", "video_id": "0001", "status": "complete"}]).to_csv(audit_path, index=False)
    shutil.copy2(audit_path, archive / "processed_data" / "raw_recording_completeness_audit.csv")
    targets = {"raw_data": base / "Data" / "Raw", "processed_data": processed, "results": base / "results"}
    manifest_path, _ = create_archive_manifest(archive, targets, base, pd.read_csv(audit_path))
    return base, targets, archive, audit_path, manifest_path


def preflight(case):
    base, targets, archive, audit, manifest = case
    return verify_archive_preflight(cleanup_targets=targets, archive_dir=archive, base_dir=base,
                                    completeness_audit_path=audit, manifest_path=manifest)


def authorize(case):
    checked = preflight(case)
    session = request_primary_clearance(checked, input_fn=lambda prompt: "AUTHORIZE CLEANUP 261227")
    session = request_secondary_clearance(session, lambda: preflight(case),
                                          input_fn=lambda prompt: "DELETE ACTIVE DATA 261227")
    return session


def test_missing_archive_blocks(tmp_path):
    case = make_case(tmp_path)
    case[2].joinpath("archive_manifest.json").unlink()
    with pytest.raises(CleanupSafetyError): preflight(case)


def test_corrupt_archive_blocks(tmp_path):
    case = make_case(tmp_path)
    (case[2] / "raw_data" / "261227" / "G" / "0001" / "position.csv").write_text("corrupt", encoding="utf-8")
    with pytest.raises(CleanupSafetyError): preflight(case)


def test_modified_or_new_active_file_blocks(tmp_path):
    case = make_case(tmp_path)
    (case[1]["processed_data"] / "track.csv").write_text("changed", encoding="utf-8")
    with pytest.raises(CleanupSafetyError): preflight(case)
    case = make_case(tmp_path / "new")
    (case[1]["processed_data"] / "unexpected.csv").write_text("new", encoding="utf-8")
    with pytest.raises(CleanupSafetyError): preflight(case)


def test_stale_completeness_audit_blocks(tmp_path):
    case = make_case(tmp_path)
    (case[1]["raw_data"] / "261227" / "G" / "0002").mkdir()
    with pytest.raises(CleanupSafetyError): preflight(case)


def test_primary_secondary_and_cancellation_are_fail_closed(tmp_path):
    case = make_case(tmp_path); checked = preflight(case)
    with pytest.raises(CleanupAuthorizationError): request_primary_clearance(checked, input_fn=lambda prompt: "wrong")
    with pytest.raises(AuthorizationAborted): request_primary_clearance(checked, input_fn=lambda prompt: (_ for _ in ()).throw(EOFError()))
    with pytest.raises(CleanupAuthorizationError): request_secondary_clearance(object(), lambda: checked, input_fn=lambda prompt: "DELETE ACTIVE DATA 261227")
    with pytest.raises(CleanupAuthorizationError): request_secondary_clearance(request_primary_clearance(checked, input_fn=lambda prompt: "AUTHORIZE CLEANUP 261227"), lambda: checked, input_fn=lambda prompt: "wrong")


def test_successful_cleanup_is_single_use_and_preserves_archive(tmp_path):
    case = make_case(tmp_path); session = authorize(case)
    result = perform_authorized_cleanup(session, lambda: preflight(case), case[0] / "Data" / "Cleanup_Audit")
    assert result["status"] == "success"
    assert case[2].exists() and (case[2] / "archive_manifest.json").exists()
    assert case[1]["raw_data"].exists() and case[1]["processed_data"].exists() and case[1]["results"].exists()
    assert not (case[1]["raw_data"] / "261227").exists()
    with pytest.raises(CleanupAuthorizationError): perform_authorized_cleanup(session, lambda: preflight(case), case[0] / "Data" / "Cleanup_Audit")
    assert list((case[0] / "Data" / "Cleanup_Audit").glob("cleanup_*.json"))


def test_stale_authorization_after_primary_blocks_secondary(tmp_path):
    case = make_case(tmp_path); checked = preflight(case)
    session = request_primary_clearance(checked, input_fn=lambda prompt: "AUTHORIZE CLEANUP 261227")
    (case[1]["processed_data"] / "new.csv").write_text("new", encoding="utf-8")
    with pytest.raises(CleanupSafetyError): request_secondary_clearance(session, lambda: preflight(case), input_fn=lambda prompt: "DELETE ACTIVE DATA 261227")


def test_path_guards_reject_archive_overlap_and_unexpected_targets(tmp_path):
    case = make_case(tmp_path); base, targets, archive, _, _ = case
    with pytest.raises(CleanupSafetyError): validate_cleanup_targets({"raw_data": archive, "processed_data": targets["processed_data"], "results": targets["results"]}, archive, base)
    with pytest.raises(CleanupSafetyError): validate_cleanup_targets({"raw_data": base / "Data", "processed_data": targets["processed_data"], "results": targets["results"]}, archive, base)
    with pytest.raises(CleanupSafetyError): validate_cleanup_targets({"raw_data": base / "other", "processed_data": targets["processed_data"], "results": targets["results"]}, archive, base)


def test_partial_deletion_is_audited_and_not_reported_successfully(tmp_path, monkeypatch):
    case = make_case(tmp_path); session = authorize(case); original = Path.unlink
    def fail_on_processed(path, *args, **kwargs):
        if path.name == "track.csv": raise OSError("simulated deletion failure")
        return original(path, *args, **kwargs)
    monkeypatch.setattr(Path, "unlink", fail_on_processed)
    with pytest.raises(CleanupSafetyError): perform_authorized_cleanup(session, lambda: preflight(case), case[0] / "Data" / "Cleanup_Audit")
    assert (case[1]["processed_data"] / "track.csv").exists()
    assert 'partial_failure' in (case[0] / "Data" / "Cleanup_Audit").glob("cleanup_*.json").__iter__().__next__().read_text(encoding="utf-8")



def test_symlink_target_blocks(tmp_path):
    case = make_case(tmp_path)
    raw_target = case[1]["raw_data"]
    real_target = case[0] / "real_raw"
    raw_target.rename(real_target)
    try:
        raw_target.symlink_to(real_target, target_is_directory=True)
    except (OSError, NotImplementedError):
        pytest.skip("directory symlinks are unavailable in this environment")
    with pytest.raises(CleanupSafetyError):
        validate_cleanup_targets(case[1], case[2], case[0])
