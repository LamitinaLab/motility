import ast
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest
from pypdf import PdfReader

from motility_figure_report import FigureReport, REPORT_PAGES, configure_report_fonts
from motility_outputs import FIGURES_PDF_NAME, PRODUCTION_RELATIVE_FILES, analysis_output_root
from motility_pipeline import CleanupSafetyError, validate_cleanup_targets, verify_archive_preflight

PROJECT = Path(__file__).parents[1]


def notebook_cells(name):
    return json.loads((PROJECT / name).read_bytes())["cells"]


def code_from(cells):
    return "\n".join("".join(cell["source"]) for cell in cells if cell["cell_type"] == "code")


def test_saved_notebook_registers_only_retained_report_figures_and_canonical_paths():
    notebook = notebook_cells("02_Analysis_and_Plotting.ipynb")
    code = code_from(notebook)
    for retired in ("track_trajectories_all", "kymograph", "centerline_envelope", "wave_efficiency",
                    "uc_sensitivity", "prism", "plot_csv", "write_html"):
        assert retired not in code.lower()
    tree = ast.parse(code)
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)]
    written = {f"{folder}/{node.args[0].right.value}"
               for node in calls if ast.unparse(node.func).endswith(".to_csv")
               for name, folder in {"STATISTICS_DIR":"statistics", "ANALYSIS_DATA_DIR":"data", "QC_DIR":"qc"}.items()
               if ast.unparse(node.args[0].left) == name}
    assert written == {file for file in PRODUCTION_RELATIVE_FILES if file.endswith(".csv")}
    assert not any(ast.unparse(node.func).endswith(".savefig") for node in calls)
    registered = [node.args[0].value for node in calls if ast.unparse(node.func) == "figure_report.add"]
    assert len(registered) == len(set(registered)) == len(REPORT_PAGES)
    assert set(registered) == {key for key, title in REPORT_PAGES}
    assert [key for key, _ in REPORT_PAGES[:4]] == [
        "seven_motility_phenotypes_and_pca_summary", "pc_score_comparisons",
        "multivariate_phenotypic_rescue", "pca_phenotype_loadings",
    ]
    assert "track_trajectories_by_genotype" in registered
    assert "color=color_map[label]" in code
    assert code.count("figure_report.write(") == 1
    assert "recording_key_set(current_inventory)" in code and "current_keys != audit_keys" in code


def test_ordered_vector_pdf_and_atomic_failure(tmp_path, monkeypatch):
    configure_report_fonts()
    report = FigureReport((("first", "First"), ("second", "Second")))
    first, second = plt.figure(figsize=(4, 3)), plt.figure(figsize=(5, 4))
    for figure, title in ((first, "First page"), (second, "Second page")):
        axis = figure.add_subplot()
        axis.plot([0, 1], [1, 0], "o-")
        axis.set_title(title)
    try:
        report.add("second", second)
        destination = tmp_path / FIGURES_PDF_NAME
        with pytest.raises(ValueError, match="Missing report figures"):
            report.write(destination)
        report.add("first", first)
        assert report.write(destination) == 2
        parsed = PdfReader(destination)
        assert "First page" in parsed.pages[0].extract_text()
        assert "Second page" in parsed.pages[1].extract_text()
        assert parsed.pages[0].mediabox.width < parsed.pages[1].mediabox.width
        resources = parsed.pages[0]["/Resources"]
        for font in resources["/Font"].values():
            cid_font = font.get_object()["/DescendantFonts"][0].get_object()
            assert "/FontFile2" in cid_font["/FontDescriptor"]
        assert not list(parsed.pages[0].images)
        assert len(parsed.pages[0].get_contents().get_data()) > 50

        previous = destination.read_bytes()
        def fail_render(*args, **kwargs):
            raise RuntimeError("simulated render failure")

        monkeypatch.setattr(second, "savefig", fail_render)
        with pytest.raises(RuntimeError, match="simulated"):
            report.write(destination)
        assert destination.read_bytes() == previous
        assert list(tmp_path.iterdir()) == [destination]
    finally:
        plt.close(first)
        plt.close(second)


def test_validation_output_cannot_be_an_active_cleanup_target(tmp_path, monkeypatch):
    monkeypatch.delenv("MOTILITY_ANALYSIS_RESULTS_SUBDIR", raising=False)
    assert analysis_output_root(tmp_path) == tmp_path / "results"
    monkeypatch.setenv("MOTILITY_ANALYSIS_RESULTS_SUBDIR", "run-1")
    isolated = analysis_output_root(tmp_path)
    assert isolated == tmp_path / "validation" / "run-1"
    with pytest.raises(CleanupSafetyError):
        validate_cleanup_targets({
            "raw_data": tmp_path / "Data/Raw", "processed_data": tmp_path / "Data/Processed",
            "results": isolated,
        }, tmp_path / "Data/Archive/example", tmp_path)
    monkeypatch.setenv("MOTILITY_ANALYSIS_RESULTS_SUBDIR", "../results")
    with pytest.raises(ValueError, match="single folder"):
        analysis_output_root(tmp_path)


def test_saved_archive_notebook_blocks_legacy_and_archives_exact_synthetic_outputs(tmp_path, monkeypatch):
    notebook = notebook_cells("03_Archiving.ipynb")
    stages = ["".join(cell["source"]) for cell in notebook if cell["cell_type"] == "code"]
    manifest_stage = next(i for i, source in enumerate(stages) if "production_results=True" in source)
    assert "validate_production_results(RESULTS_DIR)" in stages[2]
    assert "ARCHIVE_SESSION_DIR.mkdir" in stages[3]
    raw = tmp_path / "Data/Raw/261228/G/0001"
    raw.mkdir(parents=True)
    (raw / "position.csv").write_text("time,x\n0,0\n", encoding="utf-8")
    processed = tmp_path / "Data/Processed"
    processed.mkdir()
    audit = processed / "raw_recording_completeness_audit.csv"
    audit.write_text("date,genotype,video_id,status\n261228,G,0001,retained\n", encoding="utf-8")
    for filename in ("requirements.txt", "motility_pipeline.py", "motility_outputs.py",
                     "motility_figure_report.py", "secondary_motility.py"):
        (tmp_path / filename).write_text("# synthetic archive source\n", encoding="utf-8")
    (tmp_path / "03_Archiving.ipynb").write_text(json.dumps({"cells": notebook}), encoding="utf-8")
    results = tmp_path / "results"
    for name in PRODUCTION_RELATIVE_FILES:
        destination = results / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text("synthetic\n", encoding="utf-8")
    isolated = tmp_path / "validation/old-run/test.txt"
    isolated.parent.mkdir(parents=True)
    isolated.write_text("validation artifact\n", encoding="utf-8")

    monkeypatch.chdir(tmp_path)
    namespace = {}
    for source in stages[:2]:
        exec(source, namespace)
    legacy = results / "old_analysis"
    legacy.mkdir()
    with pytest.raises(CleanupSafetyError, match="old_analysis"):
        exec(stages[2], namespace)
    assert not (tmp_path / "Data/Archive").exists()
    legacy.rename(tmp_path / "validation/old_analysis")
    for source in stages[2:manifest_stage + 1]:
        exec(source, namespace)
    archive = namespace["ARCHIVE_SESSION_DIR"]
    manifest = json.loads(namespace["archive_manifest_path"].read_bytes())
    assert manifest["production_results_layout"] is True
    assert {row["relative_path"] for row in manifest["archive_files"] if row["relative_path"].startswith("results/")} == {
        f"results/{path}" for path in PRODUCTION_RELATIVE_FILES
    }
    assert all("validation/" not in row["relative_path"] for row in manifest["archive_files"])
    assert isolated.is_file() and (archive/"results"/FIGURES_PDF_NAME).is_file()

    parameters = dict(cleanup_targets=namespace["cleanup_targets"], archive_dir=archive, base_dir=tmp_path,
                      completeness_audit_path=audit, require_production_results=True)
    assert verify_archive_preflight(**parameters)["status"] == "verified"
    extra = results / "data/unknown.csv"
    extra.write_text("unknown", encoding="utf-8")
    with pytest.raises(CleanupSafetyError, match="data/unknown.csv"):
        verify_archive_preflight(**parameters)
