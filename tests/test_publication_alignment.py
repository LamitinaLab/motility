"""Rendered-coordinate regression for the general publication grid."""
import copy
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
import pytest

import motility_publication_figures as pub
from test_publication_figures import context, config


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


def eight_config():
    return {'mode':'preview','layout':{'size_inches':[7,8.5],'nrows':4,'ncols':2,
                'margins':{'left':.12,'right':.98,'bottom':.09,'top':.95},'hspace':.48},
            'style':{'distribution':['violin','observations','median_iqr']},
            'legend':{'shared':False},
            'panels':[{'id':'A','type':'primary','metric':'mean_speed','row':0,'col':0},
                      {'id':'B','type':'primary','metric':'median_body_angular_rate_deg_s','row':0,'col':1},
                      {'id':'C','type':'primary','metric':'duration_weighted_center_wave_frequency_hz','row':1,'col':0},
                      {'id':'D','type':'primary','metric':'duration_weighted_center_wavelength_body_lengths','row':1,'col':1},
                      {'id':'E','type':'pca_scores','row':2,'col':0},
                      {'id':'F','type':'pc_distribution','component':'PC1','row':2,'col':1},
                      {'id':'G','type':'pc_distribution','component':'PC2','row':3,'col':0},
                      {'id':'H','type':'multivariate_rescue','row':3,'col':1}]}



def spanning_config():
    return {'mode':'preview','layout':{'size_inches':[10.5,8],'nrows':4,'ncols':2,
              'margins':{'left':.24,'right':.93,'bottom':.10,'top':.96},'hspace':.45,'wspace':.6},
            'panels':[{'id':'A','type':'pca_loadings','row':0,'col':0,'colspan':2},
                      {'id':'B','type':'pc_distribution','component':'PC1','row':1,'col':0},
                      {'id':'C','type':'pc1_rescue','row':1,'col':1},
                      {'id':'D','type':'trajectories','row':2,'col':0,
                       'selection':{'mode':'representative','metric':'mean_speed','count':1}},
                      {'id':'E','type':'rescue_axis_contributions','row':2,'col':1},
                      {'id':'F','type':'perpendicular_distance','row':3,'col':0},
                      {'id':'G','type':'pc_distribution','component':'PC2','row':3,'col':1}]}


def anchors(result):
    figure=result['figure']; inverse=figure.transFigure.inverted()
    panels=result['provenance']['configuration']['panels']; records={}
    letters={t.get_text():t for t in figure.texts if (t.get_gid() or '').startswith('panel-letter-')}
    renderer=figure.canvas.get_renderer()
    for p in panels:
        ax=result['axes'][p['id']]; rect=ax.get_position()
        record={'x0':rect.x0,'x1':rect.x1,'y0':rect.y0,'y1':rect.y1}
        if p['id'] in letters:
            letter=letters[p['id']]
            record.update(letter_x=letter.get_position()[0],letter_y=letter.get_position()[1])
            record.update(letter_left=letter.get_window_extent(renderer).x0/figure.bbox.width,
                          letter_top=letter.get_window_extent(renderer).y1/figure.bbox.height)
        for name,axis in (('x',ax.xaxis),('y',ax.yaxis)):
            if axis.label.get_text():
                point=inverse.transform(axis.label.get_transform().transform(axis.label.get_position()))
                bbox=axis.label.get_window_extent(renderer)
                record[name+'label_x']=point[0]; record[name+'label_y']=point[1]
                record[name+'label_bbox_center_x']=(bbox.x0+bbox.x1)/2/figure.bbox.width
                record[name+'label_bbox_top']=bbox.y1/figure.bbox.height
        records[p['id']]=record
    return panels,records


def assert_alignment(result,tolerance=1e-9):
    panels,records=anchors(result)
    groups={}
    for p in panels:
        key=p['id']; r=records[key]; ax=result['axes'][key]
        cell=ax._publication_grid_cell
        horizontal=getattr(ax,'_publication_horizontal_group','grid')
        # Structural cell edges and letter anchors are strict in every text mode.
        checks=[('cell-left',(horizontal,p['col']),cell.x0),('cell-right',(horizontal,p['col']+p['colspan']-1),cell.x1),
                ('cell-top',p['row'],cell.y1),('cell-bottom',p['row']+p['rowspan']-1,cell.y0)]
        for kind,index,value in checks: groups.setdefault((kind,index),[]).append(value)
        # Only equivalent cell extents require identical data-area boundaries.
        for kind,index,field in [('left',(horizontal,p['col'],p['colspan'],p['rowspan']),'x0'),
             ('right',(horizontal,p['col']+p['colspan']-1,p['colspan'],p['rowspan']),'x1'),
             ('top',(p['row'],p['rowspan'],p['colspan']),'y1'),
             ('bottom',(p['row']+p['rowspan']-1,p['rowspan'],p['colspan']),'y0'),
             ('letter-column',(horizontal,p['col'],p['colspan'],p['rowspan']),'letter_x'),('letter-row',p['row'],'letter_y'),
             ('letter-left',(horizontal,p['col'],p['colspan'],p['rowspan']),'letter_left'),('letter-top',p['row'],'letter_top'),
             ('xlabel',(p['row']+p['rowspan']-1,p['rowspan'],p['colspan']),'xlabel_y'),
             ('xlabel-bbox',(p['row']+p['rowspan']-1,p['rowspan'],p['colspan']),'xlabel_bbox_top')]:
            if field in r: groups.setdefault((kind,index),[]).append(r[field])
        title_group=getattr(ax,'_publication_title_group',None)
        if title_group is not None and 'ylabel_x' in r:
            groups.setdefault(('ylabel',title_group),[]).append(r['ylabel_x'])
            groups.setdefault(('ylabel-bbox',title_group),[]).append(r['ylabel_bbox_center_x'])
    errors={str(k):float(np.ptp(v)) for k,v in groups.items() if len(v)>1}
    assert max(errors.values(),default=0) <= tolerance, errors
    padding={tick.get_pad() for ax in result['axes'].values() for axis in (ax.xaxis,ax.yaxis)
             for tick in [*axis.get_major_ticks(),*axis.get_minor_ticks()]}
    assert padding=={result['provenance']['configuration']['layout']['alignment']['tick_padding_points']}
    return errors


def text_boxes(result):
    figure=result['figure']; renderer=figure.canvas.get_renderer(); items=[]
    for key,ax in result['axes'].items():
        for axis_name,axis in (('x',ax.xaxis),('y',ax.yaxis)):
            low,high=sorted(axis.get_view_interval())
            for location,text in zip(axis.get_majorticklocs(),axis.get_majorticklabels()):
                if low-1e-10<=location<=high+1e-10 and text.get_visible() and text.get_text():
                    items.append((key,axis_name+'tick',text,Text.get_window_extent(text,renderer)))
            if axis.label.get_text(): items.append((key,axis_name+'label',axis.label,Text.get_window_extent(axis.label,renderer)))
        for text in ax.texts:
            if text.get_visible() and text.get_text(): items.append((key,'annotation',text,Text.get_window_extent(text,renderer)))
    for text in figure.texts:
        if text.get_text(): items.append(('figure','letter',text,Text.get_window_extent(text,renderer)))
    for legend in figure.legends:
        for text in legend.texts: items.append(('figure','legend',text,Text.get_window_extent(text,renderer)))
    return items


def assert_text_clearance(result):
    items=text_boxes(result); figure=result['figure']; tolerance=.5
    for panel,kind,text,box in items:
        assert box.x0>=-tolerance and box.y0>=-tolerance and box.x1<=figure.bbox.width+tolerance and box.y1<=figure.bbox.height+tolerance, (panel,kind,text.get_text(),box.bounds)
    for i,(first_panel,first_kind,first,a) in enumerate(items):
        for second_panel,second_kind,second,b in items[i+1:]:
            check=(first_kind=='letter' or second_kind=='letter' or first_panel!=second_panel or
                   (first_kind==second_kind and first_kind in ('xtick','ytick')) or
                   ({first_kind,second_kind} in ({'xlabel','xtick'},{'ylabel','ytick'})))
            overlap=Bbox.intersection(a,b)
            if check and overlap is not None:
                assert overlap.width<=tolerance or overlap.height<=tolerance, (first_panel,first_kind,first.get_text(),second_panel,second_kind,second.get_text(),overlap.bounds)


def test_eight_panel_artist_geometry_and_clearance(context):
    result=pub.generate_publication_figure(eight_config(),context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    panels,records=anchors(result)
    assert max(records[k]['x0'] for k in ('B','D','F','H'))-min(records[k]['x0'] for k in ('B','D','F','H'))<1e-10
    assert result['provenance']['layout_geometry']['converged']
    assert 'layout_engine_sha256' in result['provenance']


def test_spanning_panel_colorbar_and_equal_aspect_trajectory(context):
    result=pub.generate_publication_figure(spanning_config(),context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    p=result['axes']; tol=1e-10
    assert p['A']._publication_horizontal_group!=p['B']._publication_horizontal_group
    assert p['A'].get_position().x0>=p['A']._publication_grid_cell.x0-tol
    assert p['B']._publication_horizontal_group==p['C']._publication_horizontal_group
    assert p['A'].get_position().x1<=p['A']._publication_grid_cell.x1+tol
    assert abs(p['D'].get_position().y0-p['E'].get_position().y0)<tol
    assert abs(p['D'].get_position().y1-p['E'].get_position().y1)<tol
    transform=p['D'].transData
    scale=transform.transform([[0,0],[1,0],[0,1]])
    assert np.linalg.norm(scale[1]-scale[0])==pytest.approx(np.linalg.norm(scale[2]-scale[0]),rel=1e-10)
    bar=p['A']._publication_colorbar.ax
    assert bar.get_position().x0>p['A'].get_position().x1
    assert bar.get_position().y0==pytest.approx(p['A'].get_position().y0,abs=tol)
    assert bar.get_position().y1==pytest.approx(p['A'].get_position().y1,abs=tol)


def test_row_spans_align_outer_edges_and_end_row_titles(context):
    cfg={'mode':'preview','layout':{'size_inches':[8,6],'nrows':2,'ncols':2},
         'panels':[{'id':'A','type':'primary','metric':'mean_speed','row':0,'col':0,'rowspan':2},
                   {'id':'B','type':'pca_scores','row':0,'col':1},
                   {'id':'C','type':'pc_distribution','component':'PC2','row':1,'col':1}]}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    assert result['axes']['A'].get_position().height>result['axes']['B'].get_position().height


@pytest.mark.parametrize('description,size',[('Synthetic strain variant',(7,8.5)),('Synthetic display strain with extended description',(10.5,12))])
def test_long_display_labels_keep_grid_and_analytical_identities(context,description,size):
    labels={g: f'{description} {i}' for i,g in enumerate(context.genotype_order)}
    cfg=eight_config(); cfg['layout']['size_inches']=size
    cfg['genotypes']={'labels':labels}
    # PCA uses compact labels; all other panels exercise long categorical labels.
    cfg['panels'][4]['genotypes']={'labels':{g:g for g in context.genotype_order}}
    original={name:frame.copy(deep=True) for name,frame in context.tables.items()}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    assert result['provenance']['panels'][0]['labels']==labels
    for name,frame in original.items(): pd.testing.assert_frame_equal(frame,context.tables[name])
    assert result['provenance']['planned_comparisons']==context.comparisons
    assert any('\n' in t.get_text() for t in result['axes']['A'].get_xticklabels())


def test_layout_and_text_geometry_replay_with_vector_output(context):
    cfg=eight_config()
    cfg.update(mode='publication',export={'root':'validation/exports'})
    result=pub.generate_publication_figure(cfg,context,display=False)
    replay=pub.render_from_bundle(result['bundle'],display=False)
    assert_alignment(replay); assert_text_clearance(replay)
    assert result['provenance']['layout_geometry']==replay['provenance']['layout_geometry']
    assert result['provenance']['panels']==replay['provenance']['panels']
    np.testing.assert_array_equal(result['figure'].canvas.buffer_rgba(),replay['figure'].canvas.buffer_rgba())
    from pypdf import PdfReader
    pdf=PdfReader(result['bundle']/'figure.pdf')
    assert not list(pdf.pages[0].images)
    svg=(result['bundle']/'figure.svg').read_text()
    assert '<text' in svg and '<image' not in svg


@pytest.mark.parametrize('alignment',[{'enabled':1},{'padding_points':-1},{'wrap_labels':1},{'tick_padding_points':float('nan')}])
def test_invalid_alignment_options_are_rejected(context,alignment):
    cfg=config(); cfg['layout']={'alignment':alignment}
    with pytest.raises(ValueError): pub.generate_publication_figure(cfg,context,display=False)



def test_typography_overrides_keep_row_and_column_anchors(context):
    cfg={'mode':'preview','layout':{'size_inches':[8,6],'nrows':2,'ncols':2},
         'panels':[{'id':'A','type':'primary','metric':'mean_speed'},
                   {'id':'B','type':'pc_distribution','component':'PC1','style':{'font_sizes':{'letter':15,'axis':10,'tick':9}}},
                   {'id':'C','type':'primary','metric':'median_body_angular_rate_deg_s'},
                   {'id':'D','type':'pc_distribution','component':'PC2'}]}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    assert result['provenance']['layout_geometry']['clearance']['structural_overlaps']==0


def test_unfittable_labels_fail_clearly_instead_of_exporting_overlap(context):
    cfg=config(); cfg['layout']={'size_inches':[1,1]}
    cfg['genotypes']={'labels':{g:'Extremely long display name '+g for g in context.genotype_order}}
    with pytest.raises(ValueError,match='fit|plotting space|overlaps|clipped'):
        pub.generate_publication_figure(cfg,context,display=False)


def test_alignment_independent_of_inherited_automatic_layout_style(context):
    with plt.rc_context({'figure.autolayout':True,'figure.constrained_layout.use':True,'xtick.major.pad':12,'ytick.major.pad':9}):
        result=pub.generate_publication_figure(config(),context,display=False)
    assert_alignment(result); assert_text_clearance(result)



def test_rendered_tick_padding_is_constant_despite_inherited_tick_lengths(context):
    with plt.rc_context({'xtick.major.size':11,'ytick.major.size':2,'xtick.major.pad':10,'ytick.major.pad':6}):
        result=pub.generate_publication_figure(config(),context,display=False)
    ax=result['axes']['A']; renderer=result['figure'].canvas.get_renderer()
    opts=result['provenance']['configuration']['layout']['alignment']
    expected=(opts['tick_length_points']+opts['tick_padding_points'])*result['figure'].dpi/72
    visible=text_boxes(result)
    xboxes=[b for p,k,t,b in visible if p=='A' and k=='xtick']
    yboxes=[b for p,k,t,b in visible if p=='A' and k=='ytick']
    assert ax.bbox.y0-max(b.y1 for b in xboxes)==pytest.approx(expected,abs=1e-8)
    assert ax.bbox.x0-max(b.x1 for b in yboxes)==pytest.approx(expected,abs=1e-8)



def test_multiline_axis_titles_notes_and_high_dpi_share_figure_anchors(context):
    cfg={'mode':'preview','layout':{'size_inches':[8,6],'nrows':2,'ncols':2},
         'legend':{'shared':False},'panels':[
             {'id':'A','type':'primary','metric':'mean_speed','axes':{'xlabel':'Genotype'}},
             {'id':'B','type':'primary','metric':'median_body_angular_rate_deg_s',
              'axes':{'xlabel':'Genotype groups\nA longer explanatory figure note'}},
             {'id':'C','type':'pc_distribution','component':'PC1','axes':{'xlabel':'Genotype'}},
             {'id':'D','type':'multivariate_rescue'}]}
    result=pub.generate_publication_figure(cfg,context,display=False)
    assert_alignment(result); assert_text_clearance(result)
    initial=anchors(result)[1]
    with plt.rc_context({'font.family':['Arial'],'mathtext.fontset':'dejavusans'}):
        result['figure'].set_dpi(600); result['figure'].canvas.draw()
    assert_alignment(result); assert_text_clearance(result)
    after=anchors(result)[1]
    for key in initial:
        for name in ('x0','x1','y0','y1','letter_x','letter_y','xlabel_y','ylabel_x'):
            if name in initial[key]: assert after[key][name]==pytest.approx(initial[key][name],abs=1e-12)
