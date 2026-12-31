"""Compact text placement versus strict shared structural geometry."""
import copy

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest

import motility_publication_figures as pub
from test_publication_figures import context, config
from test_publication_alignment import eight_config,spanning_config,assert_alignment,assert_text_clearance,anchors


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


def render(context,mode='local',**options):
    cfg=eight_config()
    cfg['layout']['alignment']={'y_title_alignment':mode,**options}
    return pub.generate_publication_figure(cfg,context,display=False)


def test_local_title_positions_are_default_and_have_exact_own_tick_padding(context):
    result=render(context)
    assert_alignment(result); assert_text_clearance(result)
    opts=result['provenance']['configuration']['layout']['alignment']
    assert opts['y_title_alignment']=='local' and not opts['wrap_axis_titles']
    metrics=result['provenance']['layout_geometry']['composition_metrics']
    assert metrics['y_title_tick_gap_points']
    for gap in metrics['y_title_tick_gap_points'].values(): assert gap==pytest.approx(5,abs=1e-8)
    # Local titles may differ horizontally while cell/letter anchors remain exact.
    points=anchors(result)[1]
    assert len({points[k]['ylabel_x'] for k in ('B','D','F')})>1
    assert 'H' not in metrics['y_title_tick_gap_points']
    assert result['axes']['B'].get_ylabel()==pub.METRICS['median_body_angular_rate_deg_s']
    assert result['axes']['A'].get_ylabel()==pub.METRICS['mean_speed']


@pytest.mark.parametrize('mode',['local','compatible','strict'])
def test_each_title_policy_preserves_structural_alignment(context,mode):
    result=render(context,mode)
    assert_alignment(result); assert_text_clearance(result)
    assert result['provenance']['layout_geometry']['y_title_alignment']==mode
    if mode=='strict':
        p=anchors(result)[1]
        assert p['B']['ylabel_x']==pytest.approx(p['D']['ylabel_x'],abs=1e-10)
        assert p['B']['ylabel_x']==pytest.approx(p['F']['ylabel_x'],abs=1e-10)


def test_compatible_titles_ignore_untitled_categorical_panel(context):
    compatible=render(context,'compatible')
    strict=render(context,'strict')
    compact_gaps=compatible['provenance']['layout_geometry']['composition_metrics']['y_title_tick_gap_points']
    strict_gaps=strict['provenance']['layout_geometry']['composition_metrics']['y_title_tick_gap_points']
    assert max(compact_gaps[k] for k in ('B','D','F'))<=13+1e-8
    assert np.mean([strict_gaps[k] for k in ('B','D','F')])>=np.mean([compact_gaps[k] for k in ('B','D','F')])-1e-8
    # Even strict alignment uses title-bearing axes; H's categorical width is irrelevant.
    assert max(strict_gaps[k] for k in ('B','D','F'))<20


def test_local_axis_padding_and_explicit_grid_spacing_are_configurable(context):
    cfg=eight_config()
    cfg['layout']['alignment']={'column_gap_points':90,'row_gap_points':44}
    cfg['panels'][1]['axes']={'ylabel_padding_points':9}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    metrics=result['provenance']['layout_geometry']['composition_metrics']
    assert metrics['y_title_tick_gap_points']['B']==pytest.approx(9,abs=1e-8)
    assert metrics['y_title_tick_gap_points']['D']==pytest.approx(5,abs=1e-8)
    axes=result['axes']; w,h=result['figure'].get_size_inches()*72
    assert (axes['B']._publication_grid_cell.x0-axes['A']._publication_grid_cell.x1)*w>=90-1e-8
    assert (axes['A']._publication_grid_cell.y0-axes['C']._publication_grid_cell.y1)*h>=44-1e-8


def test_compact_local_improves_utilization_and_title_gaps_over_previous_policy(context):
    previous=render(context,'strict',spacing='configured',wrap_axis_titles=True)
    compact=render(context,'local')
    before=previous['provenance']['layout_geometry']['composition_metrics']
    after=compact['provenance']['layout_geometry']['composition_metrics']
    assert after['mean_y_title_tick_gap_points']<before['mean_y_title_tick_gap_points']
    assert after['plotting_area_utilization']>before['plotting_area_utilization']
    assert after['horizontal_plot_utilization']>before['horizontal_plot_utilization']
    assert after['mean_unused_horizontal_points']<before['mean_unused_horizontal_points']


def test_heatmap_labels_fit_within_span_without_moving_unrelated_data_areas(context):
    cfg=spanning_config()
    cfg['layout']['margins']['left']=.08
    cfg['layout']['margins']['right']=.98
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    axes=result['axes']; tol=1e-10
    assert axes['B'].get_position().x0==pytest.approx(.08,abs=tol)
    assert axes['A'].get_position().x0>axes['B'].get_position().x0+.05
    assert axes['A']._publication_horizontal_group!=axes['B']._publication_horizontal_group
    assert axes['A'].get_position().x1<axes['C'].get_position().x1
    metrics=result['provenance']['layout_geometry']['composition_metrics']
    for gap in metrics['y_title_tick_gap_points'].values(): assert gap==pytest.approx(5,abs=1e-8)


def test_title_wrapping_can_be_enabled_independently_of_tick_wrapping(context):
    cfg=config(axes={'ylabel':'Swimming speed measured in micrometres per second with an explanatory title'})
    cfg['layout']={'size_inches':[7,4],'alignment':{'wrap_axis_titles':True,'wrap_labels':False}}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert '\n' in result['axes']['A'].get_ylabel()
    assert [t.get_text() for t in result['axes']['A'].get_xticklabels()]==context.genotype_order
    assert_alignment(result); assert_text_clearance(result)


@pytest.mark.parametrize('options',[{'y_title_alignment':'all'},{'spacing':'unknown'},
    {'wrap_axis_titles':1},{'title_compatibility_points':-1},{'column_gap_points':-2},
    {'row_gap_points':float('inf')},{'row_clearance_points':-1},{'row_clearance_points':float('nan')},{'row_clearance_points':True}])
def test_invalid_compact_options_fail_clearly(context,options):
    cfg=config(); cfg['layout']={'alignment':options}
    with pytest.raises(ValueError): pub.generate_publication_figure(cfg,context,display=False)



def test_all_title_policies_avoid_cross_row_header_spacing_feedback(context):
    scales={'mean_speed':100.,'median_body_angular_rate_deg_s':200.,
            'duration_weighted_center_wave_frequency_hz':.5,'duration_weighted_center_wavelength_body_lengths':.3}
    master=context.tables['master']; stats=context.tables['primary_statistics']
    for metric,scale in scales.items():
        master[metric]*=scale
        mask=stats.phenotype.eq(metric)
        for column in ('group1_median','group2_median','group1_iqr','group2_iqr'):
            stats.loc[mask,column]*=scale
    for name in ('master','primary_statistics'): context.fingerprints[name]=pub._frame_hash(context.tables[name])
    areas=[]
    for policy in ('local','compatible','strict'):
        result=render(context,policy)
        assert_alignment(result); assert_text_clearance(result)
        area=result['provenance']['layout_geometry']['composition_metrics']['plotting_area_utilization']
        areas.append(area)
        height=result['figure'].get_figheight()*72
        cells=[result['axes'][key]._publication_grid_cell for key in ('A','C','E','G')]
        assert max((a.y0-b.y1)*height for a,b in zip(cells,cells[1:]))<height*.15
    assert min(areas)>.9*areas[0]


@pytest.mark.parametrize('policy',['local','compatible','strict'])
def test_wide_span_labels_and_letters_cannot_change_regular_grid(context,monkeypatch,policy):
    cfg=spanning_config()
    cfg['layout']['size_inches']=[12,9]
    cfg['layout']['margins'].update(left=.08,right=.98)
    cfg['layout']['alignment']={'y_title_alignment':policy,'wrap_labels':False}
    cfg['panels'][0]['axes']={'ylabel':'Spanning measurement description with a tall axis title'}
    baseline=pub.generate_publication_figure(cfg,context,display=False)
    # Display strings only: analytical keys, source frames and observations stay fixed.
    monkeypatch.setattr(pub,'METRICS',{k:'Extended heatmap row measurement '+str(i)+' with wide labels'
                                    for i,k in enumerate(pub.METRICS)})
    wide=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(wide); assert_text_clearance(wide)
    before=baseline['provenance']['layout_geometry']; after=wide['provenance']['layout_geometry']
    for panel in cfg['panels'][1:]:
        key=panel['id']; a=before['panels'][key]; b=after['panels'][key]
        for field in ('plot_bbox','grid_cell_bbox'):
            # Vertical fitting may change; horizontal geometry may not.
            np.testing.assert_allclose(np.asarray(a[field])[[0,2]],np.asarray(b[field])[[0,2]],rtol=0,atol=1e-10)
        assert a['letter_anchor'][0]==pytest.approx(b['letter_anchor'][0],abs=1e-10)
    assert wide['axes']['A'].get_position().x0>baseline['axes']['A'].get_position().x0
    assert after['panels']['A']['horizontal_alignment_group']!=after['panels']['B']['horizontal_alignment_group']
    assert wide['axes']['A']._publication_colorbar.ax.get_position().x0>wide['axes']['A'].get_position().x1
    for group in after['composition_metrics']['alignment_groups'].values():
        assert group['maximum_structural_alignment_error']<1e-9
    if policy=='local':
        assert all(abs(value-5)<1e-8 for value in after['composition_metrics']['y_title_tick_gap_points'].values())


def test_row_clearance_adds_eight_points_and_can_be_disabled(context):
    # Fixed tick locations isolate physical row clearance from automatic locator
    # changes when a plot's height changes.
    cfg={'mode':'preview','layout':{'size_inches':[8,6],'nrows':2,'ncols':2,
                                  'alignment':{'row_clearance_points':0}},
         'axes':{'ylim':[-5,10],'yticks':[0,5,10]},
         'panels':[{'id':key,'type':'primary','metric':'mean_speed'} for key in 'ABCD']}
    tight=pub.generate_publication_figure(cfg,context,display=False)
    del cfg['layout']['alignment']['row_clearance_points']
    default=pub.generate_publication_figure(cfg,context,display=False)
    assert default['provenance']['configuration']['layout']['alignment']['row_clearance_points']==8
    assert_alignment(default); assert_text_clearance(default)
    height=default['figure'].get_figheight()*72
    gaps=lambda result: [(result['axes'][a]._publication_grid_cell.y0-result['axes'][b]._publication_grid_cell.y1)*height
                         for a,b in [('A','C'),('B','D')]]
    np.testing.assert_allclose(np.asarray(gaps(default))-gaps(tight),8,rtol=0,atol=.04)


def test_horizontal_groups_use_occupied_rows_not_panel_names():
    from motility_publication_layout import _horizontal_groups
    panels=[{'id':'wide','row':0,'col':0,'colspan':3,'rowspan':1},
            {'id':'left','row':1,'col':0,'colspan':1,'rowspan':2},
            {'id':'partial','row':1,'col':1,'colspan':2,'rowspan':1},
            {'id':'right','row':2,'col':2,'colspan':1,'rowspan':1},
            {'id':'other-wide','row':3,'col':0,'colspan':3,'rowspan':2}]
    groups=_horizontal_groups(panels)
    assert groups['left']==groups['partial']==groups['right']=='grid'
    assert groups['wide']!=groups['other-wide'] and groups['wide']!='grid'
    reversed_groups=_horizontal_groups(list(reversed(panels)))
    assert groups==reversed_groups


def test_separate_horizontal_margin_configuration_keeps_span_and_expands_grid(context):
    cfg=spanning_config()
    before=pub.generate_publication_figure(cfg,context,display=False)
    cfg['layout']['alignment']={'horizontal_margins':{'grid':{'left':.10,'right':.98}}}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    axes=result['axes']
    assert axes['A']._publication_grid_cell.x0==pytest.approx(.24,abs=1e-10)
    assert axes['A']._publication_grid_cell.x1==pytest.approx(.93,abs=1e-10)
    assert axes['B']._publication_grid_cell.x0==pytest.approx(.10,abs=1e-10)
    assert axes['C']._publication_grid_cell.x1==pytest.approx(.98,abs=1e-10)
    assert axes['B'].get_position().width>before['axes']['B'].get_position().width
    a=before['axes']['A'].get_position(); b=axes['A'].get_position()
    np.testing.assert_allclose([a.x0,a.x1],[b.x0,b.x1],rtol=0,atol=1e-10)
    groups=result['provenance']['layout_geometry']['composition_metrics']['alignment_groups']
    assert set(groups)=={'grid','span_rows:0:1'}
    assert groups['grid']['horizontal_plot_utilization']>groups['span_rows:0:1']['horizontal_plot_utilization']


@pytest.mark.parametrize('options',[
    {'grid':{'left':-.1}}, {'grid':{'right':1.1}}, {'grid':{'left':True}},
    {'spanning':{'left':float('nan')}}, {'grid':{'left':.9,'right':.8}},
    {'unknown':{'left':.1}}, {'grid':{'left':'auto'}}])
def test_invalid_horizontal_margin_configuration_is_rejected(context,options):
    cfg=config(); cfg['layout']={'alignment':{'horizontal_margins':options}}
    with pytest.raises(ValueError):
        pub.generate_publication_figure(cfg,context,display=False)


@pytest.mark.parametrize('span_col',[0,1])
def test_partial_span_wide_labels_do_not_expand_other_rows(context,monkeypatch,span_col):
    cfg={'mode':'preview','layout':{'size_inches':[15,7],'nrows':2,'ncols':3,
         'margins':{'left':.10,'right':.98},'alignment':{'wrap_labels':False}},
         'panels':[{'id':'span','type':'pca_loadings','row':0,'col':span_col,'colspan':2},
                   {'id':'neighbor','type':'pc_distribution','component':'PC1','row':0,'col':2 if span_col==0 else 0},
                   *[{'id':'regular'+str(c),'type':'pc_distribution','component':'PC1','row':1,'col':c} for c in range(3)]]}
    baseline=pub.generate_publication_figure(cfg,context,display=False)
    monkeypatch.setattr(pub,'METRICS',{k:'Unusually wide spanning heatmap measurement '+str(i) for i,k in enumerate(pub.METRICS)})
    wide=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(wide); assert_text_clearance(wide)
    for c in range(3):
        key='regular'+str(c)
        before=baseline['axes'][key].get_position(); after=wide['axes'][key].get_position()
        np.testing.assert_allclose([before.x0,before.x1],[after.x0,after.x1],rtol=0,atol=1e-10)
