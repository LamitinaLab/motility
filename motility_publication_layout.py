"""Shared publication grid geometry; no analytical data or inference is changed."""
from collections import defaultdict
import re

import numpy as np
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator
from matplotlib.transforms import Bbox


def _visible(text):
    return text.get_visible() and bool(text.get_text().strip())


def _box(text, renderer):
    # Annotation.get_window_extent also includes its connector; measure text only.
    return Text.get_window_extent(text, renderer)


def _wrap(text, width, artist, renderer):
    """Wrap display text without splitting math expressions or changing stored labels."""
    if not text or width <= 0:
        return text
    properties = artist.get_fontproperties()

    def measure(value):
        return renderer.get_text_width_height_descent(value, properties, ismath='$' in value)[0]

    lines = []
    for paragraph in text.split('\n'):
        if measure(paragraph) <= width:
            lines.append(paragraph)
            continue
        words = re.findall(r'(?:\$[^$]*\$|[^\s$])+', paragraph)
        line = ''
        for word in words:
            if line and measure(line + ' ' + word) > width:
                lines.append(line); line = ''
            # Long plain identifiers can wrap, but mathematical tokens stay intact.
            if '$' not in word and measure(word) > width:
                for character in word:
                    if line and measure(line + character) > width:
                        lines.append(line); line = ''
                    line += character
            else:
                line = (line + ' ' + word).strip()
        lines.append(line)
    return '\n'.join(lines)


def _ticktexts(axis):
    # Locators also produce out-of-view ticks that Matplotlib never renders.
    low, high = sorted(axis.get_view_interval())
    return [text for location, text in zip(axis.get_majorticklocs(), axis.get_majorticklabels())
            if low-1e-10 <= location <= high+1e-10 and _visible(text)]


def _texts(ax):
    return [*_ticktexts(ax.xaxis), *_ticktexts(ax.yaxis), ax.xaxis.label, ax.yaxis.label,
            ax.xaxis.get_offset_text(), ax.yaxis.get_offset_text(),
            ax.title, ax._left_title, ax._right_title, *ax.texts]


def _wrap_labels(fig, axes, panels, original, options):
    renderer = fig.canvas.get_renderer()
    for panel in panels:
        ax = axes[panel['id']]
        width, height = ax.bbox.width, ax.bbox.height
        for coordinate, budget in (('x', width), ('y', height)):
            artist = getattr(ax, coordinate+'axis').label
            full_title = original[(panel['id'], coordinate+'label')]
            artist.set_text(_wrap(full_title, budget, artist, renderer) if options['wrap_axis_titles'] else full_title)
        if not options['wrap_labels']:
            continue
        for coordinate in ('x', 'y'):
            axis = getattr(ax, coordinate+'axis')
            key = (panel['id'], coordinate+'ticks')
            if key not in original:
                continue
            labels = axis.get_majorticklabels()
            full = original[key]
            if coordinate == 'x':
                budget = width / max(1, len(labels)) * .94
                if labels and labels[0].get_rotation() != 0:
                    budget = max(budget, width * .25)
            else:
                budget = max(40 * fig.dpi / 72, width * .45)
                positions = axis.get_majorticklocs()
                if len(positions) > 1:
                    pixels = ax.transData.transform(np.column_stack([np.zeros(len(positions)), positions]))[:, 1]
                    spacing = np.min(np.diff(np.sort(pixels))) * .9
                    # Do not wrap y ticks into more lines than the available row height.
                    for text, label in zip(full, labels):
                        while budget < fig.bbox.width * .7:
                            wrapped = _wrap(text, budget, label, renderer)
                            line_height = label.get_fontsize() * fig.dpi / 72 * 1.2
                            if (wrapped.count('\n')+1) * line_height <= spacing:
                                break
                            budget *= 1.15
            values = [_wrap(t, budget, label, renderer) for t, label in zip(full, labels)]
            axis.set_ticklabels(values)
    if not options['wrap_labels']:
        return
    for legend in fig.legends:
        budget = (fig.bbox.width - 2 * options['padding_points'] * fig.dpi / 72) / max(1, legend._ncols)
        budget -= (legend.handlelength+legend.handletextpad+legend.columnspacing)*legend._fontsize*fig.dpi/72
        if budget <= 0:
            raise ValueError('Shared legend cannot fit; reduce legend ncol or enlarge the figure.')
        for text in legend.texts:
            text.set_text(_wrap(original[('legend', id(text))], budget, text, renderer))


def _colorbars(fig, axes, panels, points):
    for panel in panels:
        ax = axes[panel['id']]
        bar = getattr(ax, '_publication_colorbar', None)
        if bar is None:
            continue
        bar.ax.set_axes_locator(None)
        bar.ax.set_box_aspect(None)
        bar.ax.set_aspect('auto')
        rect = ax.get_position()
        bar.ax.set_position([rect.x1 + 5 * points[0], rect.y0, 8 * points[0], rect.height])



def _equal_units(axes, panels, original, settings):
    for panel in panels:
        if panel['type'] != 'trajectories':
            continue
        ax = axes[panel['id']]
        x0, x1, y0, y1 = original[(panel['id'], 'limits')]
        ratio = ax.bbox.width / ax.bbox.height
        xspan, yspan = x1-x0, y1-y0
        options = settings(panel)['axes']
        if options['xlim'] is not None and options['ylim'] is not None:
            if not np.isclose(xspan/yspan, ratio, rtol=1e-10):
                raise ValueError('Both trajectory limits conflict with equal units in the shared grid.')
        elif options['xlim'] is not None or (options['ylim'] is None and xspan/yspan > ratio):
            required = xspan / ratio
            if required < yspan-1e-10:
                raise ValueError('Fixed trajectory x limits would crop y data in the aligned grid.')
            center=(y0+y1)/2; y0,y1=center-required/2,center+required/2
        else:
            required = yspan * ratio
            if required < xspan-1e-10:
                raise ValueError('Fixed trajectory y limits would crop x data in the aligned grid.')
            center=(x0+x1)/2; x0,x1=center-required/2,center+required/2
        ax.set_xlim(x0,x1); ax.set_ylim(y0,y1)


def _horizontal_groups(panels):
    """Separate disjoint spanning row bands from the common regular-panel grid.

    Panels occupying the same rows must share horizontal partitioning. All bands
    containing a one-column panel share the regular grid; isolated span bands
    have their own measured margins. Membership depends only on occupied cells.
    """
    bands = []
    for panel in sorted(panels, key=lambda p: (p['row'], p['col'])):
        start, stop = panel['row'], panel['row'] + panel['rowspan']
        if bands and start < bands[-1]['stop']:
            bands[-1]['stop'] = max(bands[-1]['stop'], stop)
            bands[-1]['panels'].append(panel)
        else:
            bands.append({'start': start, 'stop': stop, 'panels': [panel]})
    groups = {}
    for band in bands:
        name = 'grid' if any(p['colspan'] == 1 for p in band['panels']) else f"span_rows:{band['start']}:{band['stop']}"
        for panel in band['panels']:
            groups[panel['id']] = name
    return groups


def _letter_column(ax, panel):
    # A composite cell's labels must never shift regular column headers.
    return (ax._publication_horizontal_group, panel['col'], panel['colspan'], panel['rowspan'])


def _grid_positions(fig, axes, panels, layout, left, right, bottom, top, gap_x, gap_y, span_insets=None, horizontal_group='grid'):
    width, height = fig.bbox.width, fig.bbox.height
    cols, rows = layout['ncols'], layout['nrows']
    ratios_x = np.asarray(layout['width_ratios'] or [1]*cols, float)
    ratios_y = np.asarray(layout['height_ratios'] or [1]*rows, float)
    available_x = right-left-sum(gap_x)
    available_y = top-bottom-sum(gap_y)
    if available_x <= 0 or available_y <= 0:
        raise ValueError('Publication layout cannot fit labels; enlarge the figure, reduce text size or shorten labels.')
    widths = available_x * ratios_x / ratios_x.sum()
    heights = available_y * ratios_y / ratios_y.sum()
    if min(widths) < 24*fig.dpi/72 or min(heights) < 18*fig.dpi/72:
        raise ValueError('Publication layout leaves too little plotting space; enlarge the figure or shorten labels.')
    xs = [left]
    for j in range(1, cols): xs.append(xs[-1]+widths[j-1]+gap_x[j-1])
    ys = [top]
    for j in range(1, rows): ys.append(ys[-1]-heights[j-1]-gap_y[j-1])
    fig._publication_column_bounds[horizontal_group]=[(xs[j],xs[j]+widths[j]) for j in range(cols)]
    fig._publication_row_bounds=[(ys[j]-heights[j],ys[j]) for j in range(rows)]
    for panel in panels:
        c, r, cs, rs = (panel[k] for k in ('col','row','colspan','rowspan'))
        rect = [xs[c]/width, (ys[r+rs-1]-heights[r+rs-1])/height,
                (xs[c+cs-1]+widths[c+cs-1]-xs[c])/width,
                (ys[r]-ys[r+rs-1]+heights[r+rs-1])/height]
        ax = axes[panel['id']]
        ax._publication_grid_cell = Bbox.from_bounds(*np.round(rect, 12))
        inset = (span_insets or {}).get(panel['id'], (0,0,0,0))
        l,r,b,t = inset
        adjusted = [rect[0]+l/width, rect[1]+b/height, rect[2]-(l+r)/width, rect[3]-(b+t)/height]
        if adjusted[2]*width < 24*fig.dpi/72 or adjusted[3]*height < 18*fig.dpi/72:
            raise ValueError('Spanning panel cannot fit its own labels; enlarge the figure or shorten labels.')
        ax.set_position(np.round(adjusted, 12))
    return xs, ys, widths, heights


def align_publication_layout(fig, axes, cfg, records, settings, fit_annotations, default_letter_offset):
    """Reserve shared decoration gutters, then freeze grid and figure-space anchors.

    Plot cells and letters share a structural grid. Title placement is local by
    default; compatible and strict modes are optional. Compact gaps use projected
    decoration collisions, and spans reserve their own label insets.
    """
    panels, layout = cfg['panels'], cfg['layout']
    options = layout['alignment']
    if not options['enabled']:
        return _unaligned_letters(fig, axes, panels, records, settings)
    fig.set_layout_engine('none')
    width, height = fig.bbox.width, fig.bbox.height
    points = (fig.dpi/72, fig.dpi/72)
    pad = options['padding_points'] * points[0]
    tickpad = options['tick_padding_points']
    ncols, nrows = layout['ncols'], layout['nrows']
    fig._publication_ncols=ncols; fig._publication_nrows=nrows
    root_grid=next(iter(axes.values())).get_subplotspec().get_topmost_subplotspec().get_gridspec()
    grid_bottom,grid_top,grid_left,grid_right=root_grid.get_grid_positions(fig)
    group_for = _horizontal_groups(panels)
    groups = sorted(set(group_for.values()))
    fig._publication_column_bounds={group:list(zip(grid_left*width,grid_right*width)) for group in groups}
    fig._publication_row_bounds=list(zip(grid_bottom*height,grid_top*height))
    original, letters = {}, {}
    x_offsets, y_offsets = defaultdict(set), defaultdict(set)
    for panel, record in zip(panels, records):
        key = panel['id']; ax = axes[key]; opts = settings(panel)
        ax._publication_horizontal_group = group_for[key]
        ax.tick_params(axis='both', which='major', pad=tickpad, direction='out', length=options['tick_length_points'])
        ax.tick_params(axis='both', which='minor', pad=tickpad, direction='out', length=.6*options['tick_length_points'])
        bar = getattr(ax, '_publication_colorbar', None)
        if bar is not None:
            bar.ax.tick_params(axis='both', which='both', pad=tickpad, direction='out', length=options['tick_length_points'],
                               labelsize=opts['style']['font_sizes']['tick'])
            bar.ax.yaxis.label.set_fontsize(opts['style']['font_sizes']['axis'])
        if panel['type'] == 'trajectories':
            # Keep the rectangle fixed; exact equal-unit limits are computed from it.
            original[(key, 'limits')] = (*ax.get_xlim(), *ax.get_ylim())
            ax.set_aspect('auto')
        for coordinate in ('x','y'):
            axis = getattr(ax, coordinate+'axis')
            original[(key, coordinate+'label')] = axis.label.get_text()
            if isinstance(axis.get_major_locator(), FixedLocator):
                original[(key, coordinate+'ticks')] = [t.get_text() for t in axis.get_majorticklabels()]
        ax._publication_grid_cell = ax.get_subplotspec().get_position(fig).frozen()
        ax.set_position(ax._publication_grid_cell)
        ann = opts['annotations']
        record['panel_letter_offset_points'] = list(ann['letter_offset_points'])
        if ann['panel_letters']:
            dx, dy = ann['letter_offset_points']
            x_offsets[_letter_column(ax,panel)].add(float(dx)); y_offsets[panel['row']].add(float(dy))
            letters[key] = fig.text(0, 0, key, transform=fig.transFigure, ha='left', va='top',
                                    fontsize=opts['style']['font_sizes']['letter'], fontweight='bold',
                                    fontfamily=record['font_used'], gid='panel-letter-'+key)
    if any(len(v)>1 for v in [*x_offsets.values(), *y_offsets.values()]):
        raise ValueError('Aligned panel-letter offsets must agree within each column/row; use global offsets.')
    for legend in fig.legends:
        for text in legend.texts: original[('legend',id(text))] = text.get_text()
    margins = layout['margins']
    fig.canvas.draw()
    previous = None
    previous_insets = None
    span_insets = {}
    history = []
    stability_floor = None
    converged = False
    for iteration in range(24):
        _equal_units(axes, panels, original, settings)
        _colorbars(fig, axes, panels, (1/fig.get_figwidth()/72, 1/fig.get_figheight()/72))
        if options['wrap_labels'] or options['wrap_axis_titles']:
            _wrap_labels(fig, axes, panels, original, options)
        fig.canvas.draw()
        for panel in panels:
            fit_annotations(axes[panel['id']], settings(panel)['axes'])
        renderer = fig.canvas.get_renderer()
        _position_axis_titles(fig, axes, panels, options, settings, records)
        fig.canvas.draw(); renderer = fig.canvas.get_renderer()
        _position_cell_letters(fig, axes, panels, letters, settings, pad)
        fig.canvas.draw(); renderer = fig.canvas.get_renderer()
        objects = _panel_objects(axes, panels, letters, renderer)
        lefts = {group:np.zeros(ncols) for group in groups}
        rights = {group:np.zeros(ncols) for group in groups}
        bottoms, tops = np.zeros(nrows), np.zeros(nrows)
        for panel in panels:
            if panel['colspan'] != 1 or panel['rowspan'] != 1:
                continue
            ax=axes[panel['id']]; c,r=panel['col'],panel['row']
            group=group_for[panel['id']]
            union=Bbox.union(objects[panel['id']])
            lefts[group][c]=max(lefts[group][c],ax.bbox.x0-union.x0)
            rights[group][c]=max(rights[group][c],union.x1-ax.bbox.x1)
            vertical_boxes=[ax.bbox.frozen(),*[_box(t,renderer) for t in _texts(ax) if t is not ax.yaxis.label and _visible(t)]]
            if panel['id'] in letters: vertical_boxes.append(_box(letters[panel['id']],renderer))
            vertical=Bbox.union(vertical_boxes)
            bottoms[r]=max(bottoms[r],ax.bbox.y0-vertical.y0)
            tops[r]=max(tops[r],vertical.y1-ax.bbox.y1)
        # Letters remain attached to shared cells even when every panel spans.
        for panel in panels:
            if panel['id'] not in letters: continue
            cell=axes[panel['id']]._publication_grid_cell.transformed(fig.transFigure)
            box=_box(letters[panel['id']],renderer)
            c,r=panel['col'],panel['row']
            group=group_for[panel['id']]
            if (panel['colspan']==1 and panel['rowspan']==1) or group!='grid':
                lefts[group][c]=max(lefts[group][c],cell.x0-box.x0)
            tops[r]=max(tops[r],box.y1-cell.y1)
        # Figure-wide legends receive a dedicated shared outer band.
        legend_bottom=legend_top=legend_left=legend_right=0.
        for legend in fig.legends:
            bbox=legend.get_window_extent(renderer)
            location=str(cfg['legend']['location']).lower()
            if 'upper' in location:
                legend_top=max(legend_top,height-bbox.y0+pad)
            elif 'lower' in location:
                legend_bottom=max(legend_bottom,bbox.y1+pad)
            elif 'left' in location:
                legend_left=max(legend_left,bbox.x1+pad)
            elif 'right' in location:
                legend_right=max(legend_right,width-bbox.x0+pad)
        bottom=max(margins['bottom']*height,bottoms[-1]+legend_bottom+pad)
        top=min(margins['top']*height,height-tops[0]-legend_top-pad)
        required_x, required_y = _spacing_needs(fig, axes, panels, objects, pad, options['row_clearance_points']*points[1])
        floor_x=(options['column_gap_points'] or 0)*points[0]
        floor_y=(options['row_gap_points'] or 0)*points[1]
        configured = options['spacing'] == 'configured'
        horizontal = {}
        for group in groups:
            bounds=options['horizontal_margins']['grid' if group=='grid' else 'spanning']
            min_left=margins['left'] if bounds['left'] is None else bounds['left']
            max_right=margins['right'] if bounds['right'] is None else bounds['right']
            left=max(min_left*width,lefts[group][0]+legend_left+pad)
            right=min(max_right*width,width-rights[group][-1]-legend_right-pad)
            mean_w=(right-left)/(ncols+layout['wspace']*max(0,ncols-1))
            gaps=[max(value,floor_x,layout['wspace']*mean_w if configured else 0) for value in required_x[group]]
            horizontal[group]=(left,right,gaps)
        mean_h=(top-bottom)/(nrows+layout['hspace']*max(0,nrows-1))
        gap_y=[max(value,floor_y,layout['hspace']*mean_h if configured else 0) for value in required_y]
        span_insets = _span_requirements(fig, axes, panels, objects, lefts, rights, bottoms, tops, pad)
        state=np.array([bottom,top,*gap_y,*[value for group in groups for value in
                        (horizontal[group][0],horizontal[group][1],*horizontal[group][2])]])
        upper_indices=[1,*[nrows+1+i*(ncols+1)+1 for i in range(len(groups))]]
        # Only retain a conservative bound when an actual fitting cycle occurs.
        if stability_floor is not None:
            upper_values=state[upper_indices].copy()
            state=np.maximum(state,stability_floor)
            state[upper_indices]=np.minimum(upper_values,stability_floor[upper_indices])
        inset_state=np.array([v for key in sorted(span_insets) for v in span_insets[key]])
        insets_stable=previous_insets is not None and np.max(np.abs(inset_state-previous_insets),initial=0)<.03*fig.dpi/72
        if previous is not None and np.max(np.abs(previous-state)) < .03*fig.dpi/72 and insets_stable:
            converged=True
            break
        if len(history)>2 and any(np.max(np.abs(old-state))<.03*fig.dpi/72 for old in history[:-1]):
            cycle=np.vstack([state,*history[-3:]])
            stability_floor=cycle.max(axis=0)
            stability_floor[upper_indices]=cycle[:,upper_indices].min(axis=0)
        history.append(state.copy())
        bottom,top=state[:2]
        gap_y=state[2:nrows+1].tolist()
        for index,group in enumerate(groups):
            start=nrows+1+index*(ncols+1)
            left,right=state[start:start+2]
            gap_x=state[start+2:start+ncols+1].tolist()
            members=[p for p in panels if group_for[p['id']]==group]
            _grid_positions(fig,axes,members,layout,left,right,bottom,top,gap_x,gap_y,span_insets,group)
        previous=state
        previous_insets=inset_state
    if not converged:
        raise ValueError('Publication label layout did not converge; enlarge the figure or shorten labels.')
    # Freeze automatic tick counts for equal geometry in PNG/PDF/SVG renderers.
    for ax in axes.values():
        for coordinate in ('x','y'):
            axis=getattr(ax,coordinate+'axis')
            axis.set_major_locator(FixedLocator(axis.get_majorticklocs()))
    fig.canvas.draw()
    clearance = validate_publication_clearance(fig, axes, letters)
    measurements=measure_publication_layout(fig,axes,cfg,letters)
    measurements['clearance'] = clearance
    measurements['y_title_alignment'] = options['y_title_alignment']
    measurements['spacing'] = options['spacing']
    measurements['composition_metrics'] = measure_composition(fig, axes, cfg)
    measurements.update(iterations=iteration+1,converged=True,
                        tick_padding_points=tickpad,label_padding_points=options['label_padding_points'])
    for panel,record in zip(panels,records):
        record['layout_geometry']=measurements['panels'][panel['id']]
    return measurements


def _unaligned_letters(fig,axes,panels,records,settings):
    for panel,record in zip(panels,records):
        opts=settings(panel); ann=opts['annotations']
        if ann['panel_letters']:
            axes[panel['id']].annotate(panel['id'],(0,1),xycoords='axes fraction',
                xytext=ann['letter_offset_points'],textcoords='offset points',
                fontsize=opts['style']['font_sizes']['letter'],fontweight='bold',va='bottom',fontfamily=record['font_used'])
        record['panel_letter_offset_points']=list(ann['letter_offset_points'])
    return {'enabled':False}


def measure_publication_layout(fig,axes,cfg,letters=None):
    """Rendered anchors and bounding boxes in figure fractions for geometric audits."""
    renderer=fig.canvas.get_renderer(); inverse=fig.transFigure.inverted()
    letters=letters or {t.get_text():t for t in fig.texts if (t.get_gid() or '').startswith('panel-letter-')}
    panels={}
    for panel in cfg['panels']:
        ax=axes[panel['id']]; item={'plot_bbox':list(ax.get_position().bounds),
            'grid_cell_bbox':list(ax._publication_grid_cell.bounds),
            'y_title_alignment_group':getattr(ax,'_publication_title_group',None),
            'horizontal_alignment_group':ax._publication_horizontal_group}
        for name,axis in (('x',ax.xaxis),('y',ax.yaxis)):
            if _visible(axis.label):
                item[name+'label_anchor']=list(inverse.transform(axis.label.get_transform().transform(axis.label.get_position())))
                item[name+'label_bbox']=list(_box(axis.label,renderer).transformed(inverse).bounds)
            item[name+'tick_bboxes']=[list(_box(t,renderer).transformed(inverse).bounds) for t in _ticktexts(axis)]
            item[name+'tick_labels']=[t.get_text() for t in _ticktexts(axis)]
            item[name+'label_text']=axis.label.get_text()
        if panel['id'] in letters:
            letter=letters[panel['id']]
            item['letter_anchor']=list(letter.get_position())
            item['letter_bbox']=list(_box(letter,renderer).transformed(inverse).bounds)
        item['statistical_annotation_bboxes']=[list(_box(t,renderer).transformed(inverse).bounds) for t in ax.texts if t.get_gid()=='directional-rescue-statistic']
        panels[panel['id']]=item
    return {'enabled':True,'panels':panels}



def validate_publication_clearance(fig, axes, letters):
    """Reject clipped/overlapping structural text instead of exporting a broken grid."""
    renderer=fig.canvas.get_renderer(); entries=[]
    for key,ax in axes.items():
        for name,axis in (('x',ax.xaxis),('y',ax.yaxis)):
            entries.extend((key,name+'tick',t,_box(t,renderer)) for t in _ticktexts(axis))
            if _visible(axis.label): entries.append((key,name+'label',axis.label,_box(axis.label,renderer)))
        entries.extend((key,'annotation',t,_box(t,renderer)) for t in ax.texts if _visible(t))
        bar=getattr(ax,'_publication_colorbar',None)
        if bar is not None:
            entries.extend((key,'colorbar',t,_box(t,renderer)) for t in _texts(bar.ax) if _visible(t))
    entries.extend(('figure','letter',t,_box(t,renderer)) for t in letters.values())
    for legend in fig.legends:
        entries.extend(('figure','legend',t,_box(t,renderer)) for t in legend.texts if _visible(t))
    tolerance=.5*fig.dpi/100
    clearance=float('inf')
    for key,kind,text,bbox in entries:
        distance=min(bbox.x0,bbox.y0,fig.bbox.width-bbox.x1,fig.bbox.height-bbox.y1)
        clearance=min(clearance,distance)
        if distance < -tolerance:
            raise ValueError(f'Publication text would be clipped ({key}: {text.get_text()!r}); enlarge the figure or shorten labels.')
    for i,(key,kind,text,a) in enumerate(entries):
        for key2,kind2,text2,b in entries[i+1:]:
            structural=(key!=key2 or 'letter' in (kind,kind2) or
                        (kind==kind2 and kind in ('xtick','ytick','annotation')) or
                        ({kind,kind2} in ({'xlabel','xtick'},{'ylabel','ytick'})))
            intersection=Bbox.intersection(a,b) if structural else None
            if intersection is not None and intersection.width>tolerance and intersection.height>tolerance:
                raise ValueError(f'Publication text overlaps ({key}: {text.get_text()!r}; {key2}: {text2.get_text()!r}); enlarge the figure, shorten labels or adjust typography.')
    return {'text_boxes_checked':len(entries),'structural_overlaps':0,
            'minimum_figure_clearance_points':float(clearance*72/fig.dpi) if entries else None}



def _position_axis_titles(fig, axes, panels, options, settings, records):
    """Place titles from each titled axis's own ticks; alignment is an explicit policy."""
    renderer=fig.canvas.get_renderer(); scale=fig.dpi/72
    values={}; groups=defaultdict(list); x_groups=defaultdict(list)
    for panel in panels:
        key=panel['id']; ax=axes[key]; opts=settings(panel)['axes']
        y_ticks=[_box(t,renderer) for t in _ticktexts(ax.yaxis)]
        x_ticks=[_box(t,renderer) for t in _ticktexts(ax.xaxis)]
        tick_left=max(0., ax.bbox.x0-min((b.x0 for b in y_ticks),default=ax.bbox.x0))
        tick_bottom=max(0., ax.bbox.y0-min((b.y0 for b in x_ticks),default=ax.bbox.y0))
        ypad=opts['ylabel_padding_points'] if opts['ylabel_padding_points'] is not None else options['label_padding_points']
        xpad=opts['xlabel_padding_points'] if opts['xlabel_padding_points'] is not None else options['label_padding_points']
        title_width=_box(ax.yaxis.label,renderer).width if _visible(ax.yaxis.label) else 0.
        desired=ax.bbox.x0-tick_left-ypad*scale-title_width/2
        values[key]={'x':desired,'tick_edge':ax.bbox.x0-tick_left,'half_width':title_width/2,'pad':ypad*scale,'titled':_visible(ax.yaxis.label)}
        groups[(ax._publication_horizontal_group,panel['col'],panel['colspan'],panel['rowspan'])].append(key)
        if _visible(ax.xaxis.label):
            x_groups[(panel['row']+panel['rowspan']-1,panel['rowspan'],panel['colspan'])].append((key,ax.bbox.y0-tick_bottom-xpad*scale))
    group_ids={key:None for key in values}
    for group,keys in groups.items():
        titled=[key for key in keys if values[key]['titled']]
        if not titled: continue
        if options['y_title_alignment']=='strict':
            target=min(values[k]['tick_edge'] for k in titled)-max(values[k]['half_width'] for k in titled)-max(values[k]['pad'] for k in titled)
            for key in titled:
                values[key]['x']=target; group_ids[key]='strict:'+':'.join(map(str,group))
        elif options['y_title_alignment']=='compatible':
            clusters=[]
            for key in sorted(titled,key=lambda k:(values[k]['x'],k)):
                if not clusters or values[key]['x']-values[clusters[-1][0]]['x']>options['title_compatibility_points']*scale:
                    clusters.append([key])
                else: clusters[-1].append(key)
            for number,cluster in enumerate(clusters):
                target=min(values[k]['x'] for k in cluster)
                for key in cluster:
                    values[key]['x']=target; group_ids[key]='compatible:'+':'.join(map(str,group))+':'+str(number)
    x_positions={key:min(value for _,value in items) for items in x_groups.values() for key,_ in items}
    for panel in panels:
        key=panel['id']; ax=axes[key]
        ax.yaxis.label.set(ha='center',va='center',rotation_mode='anchor')
        ax.xaxis.label.set(ha='center',va='top',rotation_mode='anchor')
        y_center=(ax.bbox.y0+ax.bbox.y1)/2
        if _visible(ax.yaxis.label):
            half_height=_box(ax.yaxis.label,renderer).height/2
            border=options['padding_points']*scale
            if 2*(half_height+border)>fig.bbox.height:
                raise ValueError('Axis title cannot fit in the figure; enlarge it or enable axis-title wrapping.')
            y_center=float(np.clip(y_center,half_height+border,fig.bbox.height-half_height-border))
        ax.yaxis.set_label_coords(values[key]['x']/fig.bbox.width,y_center/fig.bbox.height,transform=fig.transFigure)
        if key in x_positions:
            half_width=_box(ax.xaxis.label,renderer).width/2
            border=options['padding_points']*scale
            if 2*(half_width+border)>fig.bbox.width:
                raise ValueError('Axis title cannot fit in the figure; enlarge it or enable axis-title wrapping.')
            x_center=float(np.clip((ax.bbox.x0+ax.bbox.x1)/2,half_width+border,fig.bbox.width-half_width-border))
            ax.xaxis.set_label_coords(x_center/fig.bbox.width,x_positions[key]/fig.bbox.height,transform=fig.transFigure)
        ax._publication_title_group=group_ids[key]
    return group_ids


def _position_cell_letters(fig,axes,panels,letters,settings,pad):
    """Keep shared cell/row anchors, clearing long titles with column-wide moves."""
    scale=fig.dpi/72; renderer=fig.canvas.get_renderer(); row_tops={}; column_x={}
    for panel in panels:
        key=panel['id']
        if key not in letters: continue
        cell=axes[key]._publication_grid_cell.transformed(fig.transFigure)
        dx,dy=settings(panel)['annotations']['letter_offset_points']
        row_tops[panel['row']]=max(row_tops.get(panel['row'],-np.inf),cell.y1+dy*scale+_box(letters[key],renderer).height)
        column_x[_letter_column(axes[key],panel)]=cell.x0+dx*scale
    for _ in range(8):
        for panel in panels:
            key=panel['id']
            if key in letters:
                letters[key].set_position((column_x[_letter_column(axes[key],panel)]/fig.bbox.width,row_tops[panel['row']]/fig.bbox.height))
        fig.canvas.draw(); renderer=fig.canvas.get_renderer(); moved=False
        # A tall title may reach the header. Clear its width with a shared column
        # adjustment rather than stacking the header above the entire title.
        for column in column_x:
            items=[p for p in panels if _letter_column(axes[p['id']],p)==column and p['id'] in letters]
            candidates=[]; conflict=False
            for panel in items:
                box=_box(letters[panel['id']],renderer)
                for other in panels:
                    if _letter_column(axes[other['id']],other)!=column or other['row']!=panel['row']: continue
                    label=axes[other['id']].yaxis.label
                    if not _visible(label): continue
                    title=_box(label,renderer)
                    if min(box.y1,title.y1+pad)-max(box.y0,title.y0-pad)>0:
                        candidates.append(title)
                        if min(box.x1,title.x1)-max(box.x0,title.x0)>0: conflict=True
            if conflict:
                letter_width=max(_box(letters[p['id']],renderer).width for p in items)
                left=min(t.x0 for t in candidates)-pad-letter_width
                right=max(t.x1 for t in candidates)+pad
                target=left if left>=pad else right
                if abs(target-column_x[column])>.1:
                    column_x[column]=target; moved=True
        if moved: continue
        texts_by_row={row:[_box(t,renderer) for other in panels if other['row']==row
                           for t in _texts(axes[other['id']]) if _visible(t)] for row in row_tops}
        for panel in panels:
            key=panel['id']
            if key not in letters: continue
            box=_box(letters[key],renderer)
            for other in texts_by_row[panel['row']]:
                if min(box.x1,other.x1)-max(box.x0,other.x0)>0 and min(box.y1,other.y1+pad)-max(box.y0,other.y0-pad)>0:
                    target=other.y1+pad+box.height
                    if target>row_tops[panel['row']]+.1:
                        row_tops[panel['row']]=target; moved=True
        if not moved: return


def _panel_objects(axes,panels,letters,renderer):
    objects={}
    for panel in panels:
        key=panel['id']; ax=axes[key]
        boxes=[ax.bbox.frozen(),*[_box(t,renderer) for t in _texts(ax) if _visible(t)]]
        bar=getattr(ax,'_publication_colorbar',None)
        if bar is not None: boxes.append(bar.ax.get_tightbbox(renderer))
        if key in letters: boxes.append(_box(letters[key],renderer))
        objects[key]=boxes
    return objects


def _spacing_needs(fig,axes,panels,objects,pad,row_clearance=0):
    """Measure opposing decorations only when they occupy the same projected band."""
    # Include empty configured grid cells.
    cols=fig._publication_ncols; rows=fig._publication_nrows
    gap_x={group:[pad]*max(0,cols-1) for group in fig._publication_column_bounds}
    row_pad=pad+row_clearance
    gap_y=[row_pad]*max(0,rows-1)
    for first in panels:
        a=axes[first['id']]._publication_grid_cell.transformed(fig.transFigure)
        for second in panels:
            if first['id']==second['id']: continue
            b=axes[second['id']]._publication_grid_cell.transformed(fig.transFigure)
            # Spans fit horizontal decorations inside their composite cells; their
            # label/colorbar widths must not enlarge unrelated column gutters.
            regular=(first['colspan']==first['rowspan']==second['colspan']==second['rowspan']==1)
            horizontal=regular and first['col']+first['colspan']==second['col'] and max(first['row'],second['row'])<min(first['row']+first['rowspan'],second['row']+second['rowspan'])
            vertical=first['row']+first['rowspan']==second['row']
            if not horizontal and not vertical: continue
            for one in objects[first['id']]:
                for two in objects[second['id']]:
                    if horizontal and min(one.y1,two.y1)-max(one.y0,two.y0)>0:
                        index=second['col']-1
                        group=axes[first['id']]._publication_horizontal_group
                        gap_x[group][index]=max(gap_x[group][index], b.x0-a.x1+one.x1-two.x0+pad)
                    if vertical and min(one.x1,two.x1)-max(one.x0,two.x0)>0:
                        index=second['row']-1
                        gap_y[index]=max(gap_y[index], a.y0-b.y1+two.y1-one.y0+row_pad)
    return gap_x,gap_y


def _span_requirements(fig,axes,panels,objects,lefts,rights,bottoms,tops,pad):
    """Keep a span's long labels/colorbar inside its own composite cell's outer space."""
    insets={}
    for panel in panels:
        if panel['colspan']==1 and panel['rowspan']==1: continue
        key=panel['id']; ax=axes[key]; cell=ax._publication_grid_cell.transformed(fig.transFigure)
        # Letters use shared cell headers and never consume a span's data inset.
        span_boxes=[ax.bbox.frozen(),*[_box(t,fig.canvas.get_renderer()) for t in _texts(ax) if _visible(t)]]
        bar=getattr(ax,'_publication_colorbar',None)
        if bar is not None: span_boxes.append(bar.ax.get_tightbbox(fig.canvas.get_renderer()))
        box=Bbox.union(span_boxes)
        c,r,cs,rs=(panel[k] for k in ('col','row','colspan','rowspan'))
        group=ax._publication_horizontal_group
        columns=fig._publication_column_bounds[group]; rows=fig._publication_row_bounds
        allowed_left=cell.x0-pad if c==0 else columns[c][0]-columns[c-1][1]-max(rights[group][c-1],0)-pad
        allowed_right=fig.bbox.width-cell.x1-pad if c+cs==fig._publication_ncols else columns[c+cs][0]-columns[c+cs-1][1]-max(lefts[group][c+cs],0)-pad
        allowed_bottom=cell.y0-pad if r+rs==fig._publication_nrows else rows[r+rs-1][0]-rows[r+rs][1]-max(tops[r+rs],0)-pad
        allowed_top=fig.bbox.height-cell.y1-pad if r==0 else rows[r-1][0]-rows[r][1]-max(bottoms[r-1],0)-pad
        for legend in fig.legends:
            band=legend.get_window_extent(fig.canvas.get_renderer())
            if min(box.x1,band.x1)-max(box.x0,band.x0)<=0: continue
            if r+rs==fig._publication_nrows and band.y1<fig.bbox.height/2:
                allowed_bottom=min(allowed_bottom,cell.y0-band.y1-pad)
            if r==0 and band.y0>fig.bbox.height/2:
                allowed_top=min(allowed_top,band.y0-cell.y1-pad)
        insets[key]=(max(0,ax.bbox.x0-box.x0-allowed_left),max(0,box.x1-ax.bbox.x1-allowed_right),
                     max(0,ax.bbox.y0-box.y0-allowed_bottom) if rs>1 else 0,
                     max(0,box.y1-ax.bbox.y1-allowed_top) if rs>1 else 0)
    return insets


def measure_composition(fig,axes,cfg):
    """Rendered title gaps and actual plotting utilization, independent of text policy."""
    renderer=fig.canvas.get_renderer(); scale=72/fig.dpi; gaps={}; xgaps={}
    for panel in cfg['panels']:
        key=panel['id']; ax=axes[key]
        ticks=[_box(t,renderer) for t in _ticktexts(ax.yaxis)]
        if _visible(ax.yaxis.label):
            edge=min((b.x0 for b in ticks),default=ax.bbox.x0)
            gaps[key]=(edge-_box(ax.yaxis.label,renderer).x1)*scale
        ticks=[_box(t,renderer) for t in _ticktexts(ax.xaxis)]
        if _visible(ax.xaxis.label):
            edge=min((b.y0 for b in ticks),default=ax.bbox.y0)
            xgaps[key]=(edge-_box(ax.xaxis.label,renderer).y1)*scale
    widths=[]
    for row in range(cfg['layout']['nrows']):
        widths.append(sum(axes[p['id']].bbox.width for p in cfg['panels'] if p['row']<=row<p['row']+p['rowspan']))
    area=sum(ax.bbox.width*ax.bbox.height for ax in axes.values())/(fig.bbox.width*fig.bbox.height)
    return {'y_title_tick_gap_points':{k:float(v) for k,v in gaps.items()},
            'x_title_tick_gap_points':{k:float(v) for k,v in xgaps.items()},
            'mean_y_title_tick_gap_points':float(np.mean(list(gaps.values()))) if gaps else None,
            'plotting_area_utilization':float(area),
            'horizontal_plot_utilization':float(np.mean(widths)/fig.bbox.width),
            'mean_unused_horizontal_points':float((fig.bbox.width-np.mean(widths))*scale),
            'mean_plot_width_points':float(np.mean([ax.bbox.width for ax in axes.values()])*scale),
            'alignment_groups':measure_alignment_groups(fig,axes,cfg,gaps,xgaps)}


def measure_alignment_groups(fig,axes,cfg,y_gaps=None,x_gaps=None):
    """Audit utilization and exact structural constraints within horizontal groups.

    Group area utilization uses the full figure width times the occupied row
    heights (excluding interrow gutters). The figure-area share is also recorded.
    Structural errors are figure fractions; title gaps and widths are points.
    """
    scale=72/fig.dpi; groups=defaultdict(list)
    for panel in cfg['panels']:
        groups[axes[panel['id']]._publication_horizontal_group].append(panel)
    letters={t.get_text():t for t in fig.texts if (t.get_gid() or '').startswith('panel-letter-')}
    results={}
    for group,panels in groups.items():
        rows=sorted({r for p in panels for r in range(p['row'],p['row']+p['rowspan'])})
        row_widths=[sum(axes[p['id']].bbox.width for p in panels if p['row']<=r<p['row']+p['rowspan']) for r in rows]
        area=sum(axes[p['id']].bbox.width*axes[p['id']].bbox.height for p in panels)
        row_height=sum(fig._publication_row_bounds[r][1]-fig._publication_row_bounds[r][0] for r in rows)
        constraints=defaultdict(list)
        for panel in panels:
            key=panel['id']; ax=axes[key]; cell=ax._publication_grid_cell; rect=ax.get_position()
            c,r,cs,rs=(panel[k] for k in ('col','row','colspan','rowspan'))
            for kind,index,value in [('cell-left',c,cell.x0),('cell-right',c+cs-1,cell.x1),
                                     ('cell-top',r,cell.y1),('cell-bottom',r+rs-1,cell.y0),
                                     ('plot-left',(c,cs,rs),rect.x0),('plot-right',(c+cs-1,cs,rs),rect.x1),
                                     ('plot-top',(r,rs,cs),rect.y1),('plot-bottom',(r+rs-1,rs,cs),rect.y0)]:
                constraints[(kind,index)].append(value)
            if key in letters:
                x,y=letters[key].get_position()
                constraints[('letter-column',(c,cs,rs))].append(x)
                constraints[('letter-row',r)].append(y)
            title_group=getattr(ax,'_publication_title_group',None)
            if title_group is not None:
                constraints[('y-title',title_group)].append(ax.yaxis.label.get_position()[0])
            if _visible(ax.xaxis.label):
                constraints[('x-title',(r+rs-1,rs,cs))].append(ax.xaxis.label.get_position()[1])
        errors={str(k):float(np.ptp(v)) for k,v in constraints.items() if len(v)>1}
        results[group]={'panels':[p['id'] for p in panels],'rows':rows,
            'plotting_area_utilization':float(area/(fig.bbox.width*row_height)),
            'plotting_area_fraction_of_figure':float(area/(fig.bbox.width*fig.bbox.height)),
            'horizontal_plot_utilization':float(np.mean(row_widths)/fig.bbox.width),
            'mean_unused_horizontal_points':float((fig.bbox.width-np.mean(row_widths))*scale),
            'mean_plot_width_points':float(np.mean([axes[p['id']].bbox.width for p in panels])*scale),
            'y_title_tick_gap_points':{p['id']:float(y_gaps[p['id']]) for p in panels if p['id'] in (y_gaps or {})},
            'x_title_tick_gap_points':{p['id']:float(x_gaps[p['id']]) for p in panels if p['id'] in (x_gaps or {})},
            'maximum_structural_alignment_error':max(errors.values(),default=0.),
            'structural_alignment_errors':errors}
    return results
