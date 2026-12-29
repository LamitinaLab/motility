import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd
import pytest
from motility_pipeline import CompletenessAuditError, discover_replicate_dirs, inventory_raw_recordings, reconcile_recordings
def test_discovery_accepts_four_digit_ascii_names_and_numeric_order(tmp_path):
    genotype = tmp_path / "G"; genotype.mkdir()
    for name in ["1000", "0010", "0001", "0999", "0013", "0009", "bad", "10000", "１２３４"]: (genotype / name).mkdir()
    assert [p.name for p in discover_replicate_dirs(genotype)] == ["0001", "0009", "0010", "0013", "0999", "1000"]
def test_inventory_handles_unequal_replicate_counts(tmp_path):
    raw = tmp_path / "Raw" / "261227"
    for genotype, reps in {"A": ["0001", "0010"], "B": ["0001", "0013", "0100"]}.items():
        for rep in reps: (raw / genotype / rep).mkdir(parents=True)
    inventory = inventory_raw_recordings(tmp_path / "Raw"); assert len(inventory) == 5; assert inventory.groupby("genotype").size().to_dict() == {"A": 2, "B": 3}
def _inventory(keys): return pd.DataFrame(keys, columns=["date", "genotype", "video_id"]).assign(recording_path="raw")
def test_reconciliation_blocks_shared_missing_recording():
    raw = _inventory([("d", "A", "0001"), ("d", "A", "0010")]); keys = {("d", "A", "0001")}
    with pytest.raises(CompletenessAuditError): reconcile_recordings(raw, {"position": keys, "fit": keys}, keys)
def test_reconciliation_documents_qc_exclusion():
    raw = _inventory([("d", "A", "0001"), ("d", "A", "0010")]); keys = {("d", "A", "0001")}
    audit, totals = reconcile_recordings(raw, {"position": keys, "fit": keys}, keys, qc_exclusions={("d", "A", "0010"): "documented QC exclusion"})
    assert audit.set_index("video_id").loc["0010", "status"] == "qc_excluded"; assert totals.loc[0, "raw_recordings"] == 2
