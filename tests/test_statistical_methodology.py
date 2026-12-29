import json
from pathlib import Path
from motility_pipeline import holm_adjust_pvalues, rank_biserial_from_u
ROOT=Path(__file__).parents[1]
def notebook_source():
 d=json.loads((ROOT/'02_Analysis_and_Plotting.ipynb').read_text(encoding='utf-8'))
 return '\n'.join(''.join(cell.get('source',[])) for cell in d['cells'])
def test_notebook_02_uses_prespecified_worm_level_method():
 s=notebook_source()
 assert "REQUESTED_GENOTYPE_ORDER=['N2','CK423','RK218','RK219','RK201']" in s
 assert "stats.mannwhitneyu(a,b,alternative='two-sided')" in s
 assert 'n_planned=14' in s
 assert 'rank_biserial_from_u' in s
 assert 'primary_worm_level_statistics.to_csv' in s
 assert '_annotate_primary_worm_comparisons(ax, phenotype' in s
 assert 'current_genotype_order = _requested_genotype_order(_all_current_genotypes)' in s
def test_shared_statistical_helpers():
 assert holm_adjust_pvalues([0.001,0.01],n_planned=14)==[0.014,0.13]
 assert rank_biserial_from_u(12,4,4)==0.5

def test_pca_order_regression_uses_centralized_requested_order():
 s=notebook_source()
 present=['CK423','N2','RK201','RK218','RK219']
 requested=['N2','CK423','RK218','RK219','RK201']
 ordered=[g for g in requested if g in present]+[g for g in present if g not in requested]
 pca_panel_genotypes=[g for g in ordered if g in set(present)]
 assert pca_panel_genotypes==requested
 assert "pca_genotypes = _requested_genotype_order(_pca_genotypes_present)" in s
 assert "[pca_control_genotype] + [g for g in _pca_genotypes_present if g != pca_control_genotype]" not in s
