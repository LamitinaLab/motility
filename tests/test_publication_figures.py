import copy
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parents[1]))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from pypdf import PdfReader
from PIL import Image
from scipy.stats import mannwhitneyu
import motility_publication_figures as pub

@pytest.fixture
def context(tmp_path):
    rng=np.random.default_rng(31)
    labels=["N2","CK423","RK218","RK219","RK201"]
    rows=[]
    for i,g in enumerate(labels):
        for j in range(12):
            row={"genotype":g,"track_id":f"{g}_{j:04d}","primary_pca_complete_case":True}
            row.update(dict(zip(pub.METRICS,rng.normal(i,1,7))))
            rows.append(row)
    master=pd.DataFrame(rows)
    scores=master[["track_id","genotype"]].copy()
    for i,m in enumerate(pub.METRICS,1):
        scores[f"PC{i}"]=master[m]
        scores["z_"+m]=master[m]
    loadings=pd.DataFrame(np.eye(7),columns=[f"PC{i}" for i in range(1,8)])
    loadings.insert(0,"phenotype_variable",list(pub.METRICS))
    pairs=[("CK423","RK218"),("CK423","RK219")]
    def stats(metrics, data, key):
        records=[]
        for metric in metrics:
            for a,b in pairs:
                left=data.loc[data.genotype.eq(a),metric]
                right=data.loc[data.genotype.eq(b),metric]
                records.append({key:metric,"group1":a,"group2":b,
                                "n_group1_eligible_worms":len(left),"n_group2_eligible_worms":len(right),
                                "group1_median":left.median(),"group2_median":right.median(),
                                "group1_iqr":left.quantile(.75)-left.quantile(.25),
                                "group2_iqr":right.quantile(.75)-right.quantile(.25),
                                "p_value_adjusted":.03,"significance_stars":"*"})
        return pd.DataFrame(records)
    centroids=scores.groupby("genotype").agg(n_complete_case_worms=("track_id","size"),
        mean_PC1=("PC1","mean"),mean_PC2=("PC2","mean"),mean_PC3=("PC3","mean")).reset_index()
    rescue=pd.DataFrame({"genotype":labels,"n_complete_case_worms":[12]*5,
                         "percent_rescue":[100,0,25,30,95],"percent_rescue_ci_low":[100,0,10,12,85],
                         "percent_rescue_ci_high":[100,0,40,48,105],
                         "perpendicular_distance":[0,0,.3,.4,.2],
                         "perpendicular_distance_ci_low":[0,0,.1,.2,.1],
                         "perpendicular_distance_ci_high":[0,0,.5,.6,.4],
                         "pc1_percent_rescue":[100,0,26,31,96],
                         "pc1_percent_rescue_ci_low":[100,0,11,13,86],
                         "pc1_percent_rescue_ci_high":[100,0,41,49,106],
                         "pc1_rescue_status":["stable"]*5,
                         "pc1_rescue_axis_absolute_cosine":[np.sqrt(.9)]*5,
                         "pc1_rescue_axis_angle_degrees":[18.4]*5,
                         "rescue_axis_squared_fraction_PC1_PC2":[.95]*5})
    for i,x in enumerate([.9,.05,.01,.01,.01,.01,.01],1):
        rescue[f"rescue_axis_squared_fraction_PC{i}"]=x
    tracks=pd.DataFrame([{"track_id":r["track_id"],"genotype":r["genotype"],"Frame":k,
                          "Time":k/14,"X":k+j*.1,"Y":np.sin(k/4)+j*.01}
                         for j,r in enumerate(rows) for k in range(10)])
    tables={"master":master,"scores":scores,"loadings":loadings,"centroids":centroids,
            "variance":pd.DataFrame({"PC":[f"PC{i}" for i in range(1,8)],"explained_variance_ratio":[1/7]*7}),
            "primary_statistics":stats(pub.METRICS,master,"phenotype"),
            "pc_statistics":stats(["PC1","PC2"],scores,"component"),"rescue":rescue,"tracks":tracks}
    return pub.AnalysisContext(tables,labels,dict(zip(labels,["#f77189","#ae9d31","#38a9c5","#cc7af4","#33b07a"])),
                               pairs,{"id":"synthetic"},tmp_path)

def config(kind="primary",**panel):
    return {"mode":"preview","panels":[{"type":kind,**({"metric":"mean_speed"} if kind=="primary" else {}),**panel}]}

@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")

def test_disabled_and_preview_no_side_effects(context,tmp_path):
    before=plt.get_fignums()
    assert pub.generate_publication_figure({"mode":"disabled"},context_factory=lambda c: pytest.fail("context accessed")) is None
    assert plt.get_fignums()==before
    result=pub.generate_publication_figure(config(),context,display=False)
    assert result["bundle"] is None
    assert not list(tmp_path.iterdir())
    assert plt.rcParams["svg.fonttype"]=="path"

@pytest.mark.parametrize("preset,width",[("single_column",3.5),("double_column",7),("presentation",10.5)])
def test_minimal_defaults_presets(context,preset,width):
    cfg=config()
    cfg["layout"]={"preset":preset}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert result["figure"].get_size_inches()[0]==width
    assert result["provenance"]["configuration"]["style"]["distribution"]==["box","observations"]

def test_layout_spans_colors_legend_and_saved_pvalues(context):
    cfg={"mode":"preview","layout":{"nrows":2,"ncols":3},
         "panels":[{"id":"P","type":"primary","metric":"mean_speed","row":0,"col":0,"colspan":2},
                   {"id":"Q","type":"pc1_rescue","row":0,"col":2,"rowspan":2},
                   {"id":"R","type":"rescue_axis_contributions","row":1,"col":0,"colspan":2}]}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert result["axes"]["P"].get_subplotspec().colspan.stop==2
    assert result["axes"]["Q"].get_subplotspec().rowspan.stop==2
    assert [t.get_text() for t in result["figure"].legends[0].texts]==context.genotype_order
    p=result["provenance"]["panels"][0]
    assert p["genotype_order"]==context.genotype_order
    assert [s["adjusted_p"] for s in p["statistical_annotations"]]==[.03,.03]
    from matplotlib.colors import to_rgba
    assert p["colors"]["RK218"]==to_rgba(context.genotype_colors["RK218"])

@pytest.mark.parametrize("kind",list(pub.PANEL_REGISTRY))
def test_all_registry_types(context,kind):
    result=pub.generate_publication_figure(config(kind),context,display=False)
    assert result["provenance"]["panels"][0]["type"]==kind

@pytest.mark.parametrize("layers",[["box"],["violin","observations"],["mean_sem"],["median_iqr"],["observations"],["box","observations","mean_sem"]])
def test_distribution_styles_preserve_stats(context,layers):
    cfg=config()
    cfg["style"]={"distribution":layers}
    before=context.tables["primary_statistics"].copy(deep=True)
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert result["provenance"]["panels"][0]["sample_sizes"]==dict.fromkeys(context.genotype_order,12)
    pd.testing.assert_frame_equal(before,context.tables["primary_statistics"])

def test_determinism_and_representative_selection(context):
    cfg=config()
    first=pub.generate_publication_figure(cfg,context,display=False)
    second=pub.generate_publication_figure(cfg,context,display=False)
    for a,b in zip(first["axes"]["A"].collections,second["axes"]["A"].collections):
        np.testing.assert_array_equal(a.get_offsets(),b.get_offsets())
    cfg=config("trajectories",selection={"mode":"representative","metric":"mean_speed","count":1})
    first=pub.generate_publication_figure(cfg,context,display=False)["provenance"]["panels"][0]
    context.tables["tracks"]=context.tables["tracks"].sample(frac=1,random_state=3)
    context.fingerprints["tracks"]=pub._frame_hash(context.tables["tracks"])
    second=pub.generate_publication_figure(cfg,context,display=False)["provenance"]["panels"][0]
    assert first["plotted_worm_ids"]==second["plotted_worm_ids"]
    assert len(first["representatives"])==5

def test_changed_source_and_mismatched_statistics_rejected(context):
    context.tables["master"].loc[context.tables["master"].genotype.eq("CK423"),"mean_speed"]+=10
    with pytest.raises(ValueError,match="changed after context"):
        pub.generate_publication_figure(config(),context,display=False)
    context.fingerprints["master"]=pub._frame_hash(context.tables["master"])
    # Same n, changed observations: descriptive consistency must still fail.
    with pytest.raises(ValueError,match="observations/metric"):
        pub.generate_publication_figure(config(),context,display=False)

def test_missing_comparisons_and_wrong_significance_rejected(context):
    context.tables["primary_statistics"].loc[0,"significance_stars"]="ns"
    context.fingerprints["primary_statistics"]=pub._frame_hash(context.tables["primary_statistics"])
    with pytest.raises(ValueError,match="significance"):
        pub.generate_publication_figure(config(),context,display=False)
    context.tables["primary_statistics"]=context.tables["primary_statistics"].iloc[1:]
    context.fingerprints["primary_statistics"]=pub._frame_hash(context.tables["primary_statistics"])
    with pytest.raises(ValueError,match="family"):
        pub.generate_publication_figure(config(),context,display=False)

def test_pca_identity_and_numeric_mismatch_rejected(context):
    context.tables["scores"].loc[0,"PC1"]+=1
    context.fingerprints["scores"]=pub._frame_hash(context.tables["scores"])
    with pytest.raises(ValueError,match="coefficients disagree"):
        pub.generate_publication_figure(config("pca_scores"),context,display=False)

def test_subset_preserves_family_and_requires_explicit_omission(context):
    cfg=config()
    cfg["genotypes"]={"select":["N2","CK423","RK218"]}
    with pytest.raises(ValueError,match="excludes saved comparisons"):
        pub.generate_publication_figure(cfg,context,display=False)
    cfg["annotations"]={"allow_omitted_comparisons":True}
    result=pub.generate_publication_figure(cfg,context,display=False)
    stats=result["provenance"]["panels"][0]["statistical_annotations"]
    assert len(stats)==2 and stats[0]["adjusted_p"]==.03 and not stats[1]["displayed"]

def test_configuration_rejects_overlap_unknown_and_clipped_axes(context):
    with pytest.raises(ValueError,match="Unknown configuration"):
        pub.resolve_config({"mode":"preview","typo":1})
    cfg=config()
    cfg["panels"].append({"type":"pc1_rescue","row":0,"col":0})
    with pytest.raises(ValueError,match="overlap"):
        pub.resolve_config(cfg)
    cfg=config()
    cfg["axes"]={"ylim":[0,1]}
    with pytest.raises(ValueError,match="hide plotted"):
        pub.generate_publication_figure(cfg,context,display=False)

def test_bundle_source_export_replay_vector_fonts_and_png(context):
    cfg=config()
    cfg["mode"]="publication"
    cfg["layout"]={"size_inches":[3.5,3]}
    result=pub.generate_publication_figure(cfg,context,display=False)
    bundle=result["bundle"]
    manifest=json.loads((bundle/"provenance.json").read_text())
    assert (bundle/"configuration.json").is_file()
    assert set(manifest["source_data"])=={"master","primary_statistics"}
    assert all(pub._sha(bundle/x["filename"])==x["sha256"] for x in manifest["source_data"].values())
    assert "track_id" in pd.read_csv(bundle/"source_data/master.csv")
    replay=pub.render_from_bundle(bundle,display=False)
    assert replay["provenance"]["panels"]==result["provenance"]["panels"]
    np.testing.assert_array_equal(result["figure"].canvas.buffer_rgba(),replay["figure"].canvas.buffer_rgba())
    pdf=PdfReader(bundle/"figure.pdf")
    assert len(pdf.pages)==1 and not list(pdf.pages[0].images)
    font_objects=[v.get_object() for v in pdf.pages[0]["/Resources"]["/Font"].values()]
    assert any(f.get("/Subtype")=="/Type0" for f in font_objects)
    assert any("/FontFile2" in child.get_object()["/FontDescriptor"].get_object()
               for f in font_objects for child in f.get("/DescendantFonts",[]))
    assert "<text" in (bundle/"figure.svg").read_text()
    with Image.open(bundle/"figure.png") as im:
        assert im.size==(2100,1800)
    source=bundle/"source_data/master.csv"
    source.write_text(source.read_text()+"\n")
    with pytest.raises(ValueError,match="hash/path"):
        pub.render_from_bundle(bundle,display=False)

def test_failed_export_never_publishes_complete_bundle(context,monkeypatch):
    from matplotlib.figure import Figure
    original=Figure.savefig
    def fail_svg(self,path,*args,**kwargs):
        if str(path).endswith(".svg"):
            raise RuntimeError("injected SVG failure")
        return original(self,path,*args,**kwargs)
    monkeypatch.setattr(Figure,"savefig",fail_svg)
    cfg=config()
    cfg["mode"]="publication"
    with pytest.raises(RuntimeError,match="injected"):
        pub.generate_publication_figure(cfg,context,display=False)
    assert not list((context.project/"publication_figures").rglob("provenance.json"))
    assert list((context.project/"publication_figures").rglob("EXPORT_FAILED.txt"))

def test_output_path_protection_and_saved_notebook_default(context):
    cfg=config()
    cfg["mode"]="publication"; cfg["export"]={"root":"results"}
    with pytest.raises(ValueError,match="outputs must be under"):
        pub.generate_publication_figure(cfg,context,display=False)
    root=Path(__file__).parents[1]
    cells=json.loads((root/"02_Analysis_and_Plotting.ipynb").read_text(encoding="utf-8"))["cells"]
    assert cells[-2]["cell_type"]=="markdown"
    source="".join(cells[-1]["source"])
    assert '"mode": "disabled"' in source and '"size_inches": (7, 6.5)' in source
    assert "generate_publication_figure" in source
    assert '"distribution": ["violin", "observations", "median_iqr"]' in source
    assert '"legend": {"shared": False}' in source

@pytest.mark.parametrize("metric",list(pub.METRICS))
def test_each_primary_metric_uses_original_family(context,metric):
    result=pub.generate_publication_figure(config(metric=metric),context,display=False)
    record=result["provenance"]["panels"][0]
    assert record["metric"]==metric
    assert len(record["statistical_annotations"])==2
    assert len(context.tables["primary_statistics"])==14

def test_mismatched_genotype_same_n_rejected(context):
    scores=context.tables["scores"]
    left=scores.index[scores.genotype.eq("N2")][0]
    right=scores.index[scores.genotype.eq("CK423")][0]
    scores.loc[[left,right],"genotype"]=["CK423","N2"]
    context.fingerprints["scores"]=pub._frame_hash(scores)
    with pytest.raises(ValueError,match="worm/genotype"):
        pub.generate_publication_figure(config("pca_scores"),context,display=False)

def test_brackets_do_not_collide_with_n_labels(context):
    result=pub.generate_publication_figure(config(),context,display=False)
    ax=result["axes"]["A"]
    renderer=result["figure"].canvas.get_renderer()
    sample=[text.get_window_extent(renderer) for text in ax.texts if text.get_text().startswith("n=")]
    stars=[text.get_window_extent(renderer) for text in ax.texts if text.get_text()=="*"]
    assert sample and stars
    assert not any(a.overlaps(b) for a in sample for b in stars)

def test_global_order_and_color_override_consistent(context):
    cfg=config()
    order=list(reversed(context.genotype_order))
    cfg["genotypes"]={"order":order,"colors":{"CK423":"#123456"},"labels":{"CK423":"Mutant"}}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert result["provenance"]["panels"][0]["genotype_order"]==order
    assert [t.get_text() for t in result["figure"].legends[0].texts]==[
        "Mutant" if x=="CK423" else x for x in order]

def test_bundle_preview_is_independent_of_original_project(context,tmp_path):
    import shutil
    cfg=config()
    cfg["mode"]="publication"
    result=pub.generate_publication_figure(cfg,context,display=False)
    relocated=tmp_path/"detached"/"bundle"
    shutil.copytree(result["bundle"],relocated)
    replay=pub.render_from_bundle(relocated,display=False)
    assert replay["provenance"]["panels"]==result["provenance"]["panels"]

def test_source_access_disabled_for_bundle():
    assert pub.render_from_bundle("nonexistent-source",mode="disabled") is None

def test_representative_tie_break_uses_identity(context):
    master=context.tables["master"]
    master.loc[master.genotype.eq("CK423"),"mean_speed"]=1
    context.fingerprints["master"]=pub._frame_hash(master)
    cfg=config("trajectories",selection={"mode":"representative","metric":"mean_speed","count":1})
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert "CK423_0000" in result["provenance"]["panels"][0]["plotted_worm_ids"]

def test_panel_typography_override_is_applied(context):
    result=pub.generate_publication_figure(config(style={"font_family":"DejaVu Sans","font_sizes":{"axis":11}}),
                                          context,display=False)
    axis=result["axes"]["A"]
    assert axis.yaxis.label.get_fontfamily()==["DejaVu Sans"]
    assert axis.yaxis.label.get_fontsize()==11
    assert result["provenance"]["panels"][0]["font_used"]=="DejaVu Sans"

def test_cartesian_spines_horizontal_ticks_and_heatmap_borders(context):
    result=pub.generate_publication_figure(config(),context,display=False)
    axis=result["axes"]["A"]
    assert {name:spine.get_visible() for name,spine in axis.spines.items()}=={
        "left":True,"bottom":True,"top":False,"right":False}
    assert all(label.get_rotation()==0 for label in axis.get_xticklabels())
    override=pub.generate_publication_figure(
        config(axes={"spines":{"top":True},"genotype_tick_rotation":30}),context,display=False)
    assert override["axes"]["A"].spines["top"].get_visible()
    assert all(label.get_rotation()==30 for label in override["axes"]["A"].get_xticklabels())
    heatmap=pub.generate_publication_figure(config("pca_loadings"),context,display=False)
    assert all(spine.get_visible() for spine in heatmap["axes"]["A"].spines.values())
    assert heatmap["figure"].axes[1].spines["outline"].get_visible()

def test_independent_fill_and_observation_opacity(context):
    cfg=config(style={"distribution":["box","violin","observations"],"box_alpha":.12,
                      "violin":{"alpha":.23},"observation_alpha":.67})
    result=pub.generate_publication_figure(cfg,context,display=False)
    axis=result["axes"]["A"]
    assert axis.patches[0].get_facecolor()[-1]==pytest.approx(.12)
    assert axis.collections[0].get_alpha()==pytest.approx(.23)
    assert axis.collections[1].get_alpha()==pytest.approx(.67)
    pca=pub.generate_publication_figure(
        config("pca_scores",style={"pca_observation_alpha":.56}),context,display=False)
    assert pca["axes"]["A"].collections[0].get_alpha()==pytest.approx(.56)
    assert pub.DEFAULTS["style"]["box_alpha"]==.35
    assert pub.DEFAULTS["style"]["violin"]["alpha"]==.35
    assert pub.DEFAULTS["style"]["observation_alpha"]==.75
    assert pub.DEFAULTS["style"]["pca_observation_alpha"]==.45

def test_rescue_ci_extends_beyond_anchors_and_references_are_not_effects(context):
    rescue=context.tables["rescue"]
    rescue.loc[rescue.genotype.eq("RK218"),"percent_rescue_ci_low"]=-15.
    rescue.loc[rescue.genotype.eq("RK201"),"percent_rescue_ci_high"]=115.
    context.fingerprints["rescue"]=pub._frame_hash(rescue)
    result=pub.generate_publication_figure(config("multivariate_rescue"),context,display=False)
    xmin,xmax=result["axes"]["A"].get_xlim()
    assert xmin < -15 and xmax > 115
    roles={row["genotype"]:row for row in result["provenance"]["panels"][0]["rescue_display"]}
    assert roles["N2"]["role"]=="fixed_reference" and not roles["N2"]["interval_displayed"]
    assert roles["CK423"]["role"]=="fixed_reference" and not roles["CK423"]["interval_displayed"]
    assert roles["RK218"]["interval_displayed"]
    assert "fixed reference" in result["axes"]["A"].get_xlabel()

def test_centroid_labels_separate_without_moving_coordinates(context):
    from matplotlib.text import Annotation,Text
    centroid=context.tables["centroids"]
    scores=context.tables["scores"]
    # Make N2 and RK201 centroids coincide by a presentation fixture translation.
    first=centroid.loc[centroid.genotype.eq("N2")].iloc[0]
    target=centroid.loc[centroid.genotype.eq("RK201")].iloc[0]
    for pc in ("PC1","PC2","PC3"):
        delta=first["mean_"+pc]-target["mean_"+pc]
        mask=scores.genotype.eq("RK201")
        scores.loc[mask,pc]+=delta
        metric=list(pub.METRICS)[int(pc[-1])-1]
        scores.loc[mask,"z_"+metric]+=delta
        centroid.loc[centroid.genotype.eq("RK201"),"mean_"+pc]=first["mean_"+pc]
    for key in ("scores","centroids"):
        context.fingerprints[key]=pub._frame_hash(context.tables[key])
    before=centroid.copy(deep=True)
    result=pub.generate_publication_figure(config("pca_scores"),context,display=False)
    axis=result["axes"]["A"]
    labels={x.get_text():x for x in axis.texts if isinstance(x,Annotation)}
    renderer=result["figure"].canvas.get_renderer()
    assert not Text.get_window_extent(labels["N2"],renderer).overlaps(
        Text.get_window_extent(labels["RK201"],renderer))
    pd.testing.assert_frame_equal(before,centroid)

@pytest.mark.parametrize("kind",["pc1_rescue","perpendicular_distance"])
def test_all_rescue_views_identify_fixed_references(context,kind):
    result=pub.generate_publication_figure(config(kind),context,display=False)
    rows=result["provenance"]["panels"][0]["rescue_display"]
    references=[row for row in rows if row["role"]=="fixed_reference"]
    assert {row["genotype"] for row in references}=={"N2","CK423"}
    assert not any(row["interval_displayed"] for row in references)
    if kind=="perpendicular_distance":
        assert all(row["value"]==0 for row in references)
    assert "Open squares" in result["axes"]["A"].get_xlabel()
