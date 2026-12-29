import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _notebook(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def _cell_containing(nb, marker):
    return next("".join(cell.get("source", [])) for cell in nb["cells"] if marker in "".join(cell.get("source", [])))


def test_saved_notebook02_uses_shared_recording_validation_and_string_ids():
    source = _cell_containing(_notebook("02_Analysis_and_Plotting.ipynb"), "completeness_path = PROCESSED_DATA_DIR")
    assert "RECORDING_ID_DTYPES = {'date': 'string', 'genotype': 'string', 'video_id': 'string'}" in source
    assert "pd.read_csv(completeness_path, dtype=RECORDING_ID_DTYPES)" in source
    assert "current_keys = recording_key_set(current_inventory)" in source
    assert "audit_keys = recording_key_set(completeness_audit)" in source
    assert "set(map(tuple" not in source
    assert ".astype(str).itertuples" not in source


def test_saved_notebook03_retains_fail_closed_cleanup_gates():
    nb = _notebook("03_Archiving.ipynb")
    source = "\n".join("".join(cell.get("source", [])) for cell in nb["cells"])
    for marker in [
        "create_archive_manifest", "verify_archive_preflight",
        "request_primary_clearance", "request_secondary_clearance",
        "perform_authorized_cleanup", "manifest_fingerprint",
        "Cleanup_Audit",
    ]:
        assert marker in source
    executable = "\n".join(
        "".join(cell.get("source", [])) for cell in nb["cells"]
        if cell.get("cell_type") == "code"
    )
    assert "shutil.rmtree" not in executable
    assert "item.unlink" not in executable
    assert "for item in target_dir" not in executable
