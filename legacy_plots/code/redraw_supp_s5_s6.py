"""Render supplementary figures S5-S6 from frozen aggregate source tables.

No estimation, selection, or hypothesis testing is performed by this script.
Run with Python + numpy + matplotlib; all paths default to this package.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np

BASE = Path(__file__).resolve().parents[1]
EVENTS = ('NAUSEA', 'CONSTIPATION')
COLORS = {'NAUSEA':'#006D77', 'CONSTIPATION':'#514D80'}
BRANCHES = ('US_ALL_SEMA', 'US_ALL_TIRZ', 'US_WM_SEMA', 'US_WM_TIRZ',
            'ROUTE_ALL_ORAL', 'ROUTE_ALL_INJECTABLE', 'ROUTE_WM_ORAL', 'ROUTE_WM_INJECTABLE')
SOURCE_S5 = 'FIG_S5_01_TARGETED_SENSITIVITY_data.tsv'
SOURCE_S6 = 'FIG_S5_02_CUMULATIVE_CORE_data.tsv'
WIDTH = 174 / 25.4
FONT = 'Liberation Sans'


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def interval(r, reference=False):
    prefix = 'reference_' if reference else ''
    v = tuple(float(r[prefix+k]) for k in ('ror_mh','ci_low','ci_high'))
    assert 0 < v[1] <= v[0] <= v[2]
    return v


def ratio_axis(ax, dim, limits, ticks):
    if dim == 'x':
        ax.set_xscale('log', base=2)
        ax.set_xlim(limits)
        ax.axvline(1, color='#555555', lw=.75, zorder=0)
        axis = ax.xaxis
    else:
        ax.set_yscale('log', base=2)
        ax.set_ylim(limits)
        ax.axhline(1, color='#555555', lw=.75, zorder=0)
        axis = ax.yaxis
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(lambda v, p:f'{v:g}'))
    axis.set_minor_locator(NullLocator())
    ax.tick_params(which='major', labelsize=8, length=2.5, width=.65, pad=3)
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)


def blank(ax, ylim):
    ax.set_ylim(ylim)
    ax.set_axis_off()


def ci_point(ax, y, values, color, reference=False):
    est, lo, hi = values
    line, = ax.plot([lo, hi], [y, y], color=color, lw=.8 if reference else 1.1,
                    solid_capstyle='butt', zorder=2)
    marker, = ax.plot([est], [y], marker='D' if reference else 'o',
                      mfc='white' if reference else color, mec=color,
                      mew=.75, ms=3.5 if reference else 4.2, ls='', zorder=3)
    np.testing.assert_array_equal(line.get_xdata(), [lo, hi])
    np.testing.assert_array_equal(marker.get_xdata(), [est])


def sensitivity(data):
    idx = {(r['analysis_id'], r['event']):r for r in data}
    assert len(data) == 16 and set(idx) == {(b,e) for b in BRANCHES for e in EVENTS}
    fig = plt.figure(figsize=(WIDTH, 4.95))
    bottom, height = .15, .77
    ylim = (12.0, -.45)
    left = fig.add_axes([.020,bottom,.278,height])
    blank(left, ylim)
    for y, txt in [(0,'US occurrence'),(6.25,'Semaglutide formulation')]:
        left.text(0,y,txt,fontsize=8.7,weight='bold',va='center')
    for y,txt in [(.7,'All indications'),(3.4,'Weight management'),(6.95,'All indications'),(9.65,'Weight management')]:
        left.text(.025,y,txt,fontsize=8.2,weight='bold',va='center')
    ypos = (1.50,2.35,4.20,5.05,7.75,8.60,10.45,11.30)
    labels = ('Semaglutide','Tirzepatide','Semaglutide','Tirzepatide',
              'Oral evidence','Injectable evidence','Oral evidence','Injectable evidence')
    for y,label in zip(ypos,labels):
        left.text(.055,y,label,fontsize=8.2,va='center')
    for event,start,value_x,panel in [('NAUSEA',.305,.463,'a'),('CONSTIPATION',.653,.811,'b')]:
        ax = fig.add_axes([start,bottom,.145,height])
        vals = fig.add_axes([value_x,bottom,.184,height])
        blank(vals,ylim)
        ax.set_ylim(ylim)
        ax.set_yticks([])
        ax.spines['left'].set_visible(False)
        ratio_axis(ax,'x',(.8,4.2),(1,2,4))
        ax.set_xlabel('ROR', fontsize=8.5,labelpad=3)
        fig.text(start,.957,panel,fontsize=10,weight='bold',va='center')
        fig.text(start+.033,.957,event.title(),fontsize=9,va='center')
        fig.text(value_x,.926,'ROR (95% CI)',fontsize=8,va='bottom')
        for b,y in zip(BRANCHES,ypos):
            r=idx[b,event]
            ci_point(ax,y+.14,interval(r,True),'#7D888E',True)
            v=interval(r)
            ci_point(ax,y-.14,v,COLORS[event])
            vals.text(0,y,f'{v[0]:.2f} ({v[1]:.2f}-{v[2]:.2f})',fontsize=8,va='center')
    legend=[Line2D([0],[0],marker='o',color='#333333',lw=1,ms=4,label='Restricted'),
            Line2D([0],[0],marker='D',mfc='white',mec='#7D888E',color='#7D888E',lw=.8,ms=3.5,label='Unrestricted')]
    fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.005),ncol=2,
               frameon=False,fontsize=8.2,handlelength=1.5,columnspacing=2.0)
    return fig, {'restricted_estimates':16,'reference_estimates':16,'data_values_reestimated':False,
                 'omitted_from_image':'Overall title, explanatory subtitle, paragraph footnote; retained in caption'}


def cumulative(data):
    idx={(r['comparator'],r['event'],r['cutoff_date']):r for r in data}
    cutoffs=sorted({r['cutoff_date'] for r in data})
    assert len(data)==24 and len(cutoffs)==6
    fig,axes=plt.subplots(2,2,figsize=(WIDTH,4.8),sharex=True,sharey=True)
    fig.subplots_adjust(left=.095,right=.985,bottom=.125,top=.91,wspace=.24,hspace=.40)
    x=np.arange(6)
    for row,event in enumerate(EVENTS):
        for col,comp in enumerate(('semaglutide','tirzepatide')):
            ax=axes[row,col]
            selected=[idx[comp,event,c] for c in cutoffs]
            vals=[interval(r) for r in selected]
            yy=[v[0] for v in vals]
            line,=ax.plot(x,yy,color=COLORS[event],lw=1.0,zorder=2)
            np.testing.assert_array_equal(line.get_ydata(),yy)
            for k,(r,v) in enumerate(zip(selected,vals)):
                sparse=min(int(r['both_arm_target_events']),int(r['both_arm_comparator_events'])) < 5
                low,high=v[1],v[2]
                ax.vlines(k,low,high,color=COLORS[event],lw=1.0,zorder=2)
                ax.plot([k-.065,k+.065],[low,low],color=COLORS[event],lw=.9)
                ax.plot([k-.065,k+.065],[high,high],color=COLORS[event],lw=.9)
                ax.plot(k,v[0],marker='o',ms=4.3,mfc='white' if sparse else COLORS[event],
                        mec=COLORS[event],mew=1,zorder=3)
            ratio_axis(ax,'y',(.25,8),(.25,.5,1,2,4,8))
            ax.set_xlim(-.35,5.35)
            ax.set_xticks(x,['Apr','May','Jun','Jul','Aug','Sep'])
            ax.tick_params(axis='x',labelbottom=True)
            ax.text(-.16,1.075,chr(ord('a')+row*2+col),transform=ax.transAxes,weight='bold',fontsize=10)
            ax.text(0,1.075,f'{event.title()} / {comp}',transform=ax.transAxes,fontsize=8.7)
            if col==0:
                ax.set_ylabel('ROR',fontsize=8.5,labelpad=3)
    fig.supxlabel('First FDA receipt cutoff (2026)',y=.025,fontsize=8.5)
    return fig, {'estimates':24,'data_values_reestimated':False,
                 'omitted_from_image':'Overall title, subtitle, 48 n/N strings and paragraph footnote',
                 'counts_retained_in_source_table':True,'sparse_marker_threshold':'fewer than 5 events in either both-arm support cohort'}


def export(fig,path):
    # Fixed canvas: no tight bounding-box rescaling of physical font sizes.
    for suffix in ('pdf','eps','svg','png'):
        fig.savefig(path.with_suffix('.'+suffix),dpi=600,facecolor='white')
    fig.canvas.draw()
    sizes=[t.get_fontsize() for t in fig.findobj(matplotlib.text.Text) if t.get_text() and t.get_visible()]
    dims=(np.array(fig.get_size_inches())*25.4).tolist()
    plt.close(fig)
    assert min(sizes)>=8
    return {'width_mm':dims[0],'height_mm':dims[1],'minimum_text_pt':min(sizes)}


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source-dir',type=Path,default=BASE/'source_data')
    p.add_argument('--output-dir',type=Path,default=BASE/'figures'/'supplementary')
    a=p.parse_args()
    a.output_dir.mkdir(parents=True,exist_ok=True)
    for font_path in (Path(__file__).resolve().parent/'fonts').glob('*.ttf'):
        font_manager.fontManager.addfont(str(font_path))
    font_manager.findfont(FONT,fallback_to_default=False)
    plt.rcParams.update({'font.family':FONT,'font.size':8.5,'text.color':'#222222',
                         'axes.labelcolor':'#222222','axes.edgecolor':'#555555',
                         'axes.linewidth':.65,'axes.facecolor':'white','figure.facecolor':'white',
                         'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True,
                         'xtick.labelsize':8,'ytick.labelsize':8,'savefig.facecolor':'white'})
    qa={'scope':'Visual restyling only; frozen inputs are not edited or reestimated','font':FONT,'figures':[]}
    for num,name,func in [(5,SOURCE_S5,sensitivity),(6,SOURCE_S6,cumulative)]:
        source=a.source_dir/name
        fig,details=func(rows(source))
        details.update(export(fig,a.output_dir/f'Fig_S{num}'))
        details.update({'figure':f'S{num}','source':name,'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest()})
        qa['figures'].append(details)
    (a.output_dir/'qa').mkdir(exist_ok=True)
    (a.output_dir/'qa'/'supp_s5_s6_qa.json').write_text(json.dumps(qa,indent=2)+'\n')
    print(json.dumps(qa,indent=2))


if __name__=='__main__':
    main()
