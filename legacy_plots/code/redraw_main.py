#!/usr/bin/env python3
"""Redraw the four main figures from frozen R3 CSVs; no statistical refitting.

The default input is the source_data directory bundled beside the code folder.
Example with an alternate original source:
  python redraw_main.py --input-dir /path/to/CDI_Submission_Package \
      --output-dir /path/to/revised

The input can also be a directory containing Figure_1_source_data.csv, etc.
Output figure widths are exactly 174 mm, without a tight-bounding-box export.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from matplotlib.text import Text
from matplotlib import font_manager

for bundled_font in (Path(__file__).resolve().parent/"fonts").glob("*.ttf"):
    font_manager.fontManager.addfont(str(bundled_font))

MM = 1 / 25.4
WIDTH = 174
FONT = "Liberation Sans"
INK = "#202020"
GRID = "#E2E2E2"
NAUSEA = "#006D77"
CONSTIPATION = "#514D80"
GRAY = "#7D888E"
REFERENCE = "#666666"
DRUGS = ["orforglipron", "semaglutide", "tirzepatide"]
DRUG_LABELS = ["Orforglipron", "Semaglutide", "Tirzepatide"]
DRUG_COLORS = ["#006D77", "#BA5E22", "#376C99"]
EVENTS = ["NAUSEA", "CONSTIPATION", "VOMITING", "DIARRHOEA", "DEHYDRATION", "ACUTE KIDNEY INJURY"]
EVENT_LABELS = ["Nausea", "Constipation", "Vomiting", "Diarrhoea", "Dehydration", "Acute kidney injury"]

plt.rcParams.update({
    "font.family": FONT, "font.size": 8.5,
    "axes.labelsize": 8.5, "axes.titlesize": 8.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8.5,
    "legend.fontsize": 8, "axes.linewidth": .6,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK,
    "axes.edgecolor": "#444444", "savefig.facecolor": "white",
    "figure.facecolor": "white", "pdf.fonttype": 42, "ps.fonttype": 42,
    "svg.fonttype": "none", "axes.unicode_minus": True,
})


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def log_axis(ax, lower, upper, ticks, label):
    ax.set_xscale("log")
    ax.set_xlim(lower, upper)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FixedFormatter([f"{t:g}" for t in ticks]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.axvline(1, color=REFERENCE, linestyle=(0, (3, 3)), linewidth=.7, zorder=0)
    ax.set_xlabel(label, labelpad=4)
    ax.set_yticks([])
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.tick_params(axis="x", width=.6, length=3)


def point(ax, y, estimate, low, high, color, marker="o"):
    vals = np.asarray([estimate, low, high], dtype=float)
    assert np.isfinite(vals).all() and 0 < low <= estimate <= high
    ax.errorbar(estimate, y, xerr=[[estimate-low], [high-estimate]],
                fmt=marker, markersize=4, color=color, ecolor=color,
                elinewidth=.9, capsize=2, capthick=.9, zorder=3)


def label(fig, x, y, letter, short_label=None):
    fig.text(x, y, letter, weight="bold", fontsize=10, va="center")
    if short_label:
        fig.text(x + .035, y, short_label, fontsize=8.5, va="center")


def make_figure1(frame):
    fig = plt.figure(figsize=(WIDTH*MM, 146*MM))
    counts = frame[frame.panel.eq("selection")].set_index("variable").n.astype(int).to_dict()
    # Selection flow: unfilled rectangles and short labels, with all original counts.
    a = fig.add_axes([.025, .065, .325, .87]); a.axis("off")
    label(fig, .025, .97, "a")
    steps = [
        ("Quarterly report versions", "demo_rows"),
        ("Latest version per case", "latest_caseids"),
        ("Deletion-list cleaning", "after_deletion"),
        ("First FDA receipt\nApr–Sep 2026", "eligible_initial_window"),
        ("Spontaneous reports", "spontaneous_reports"),
    ]
    ys = [.85, .68, .51, .34, .17]
    height = .135
    def box(x, y, w, h, text):
        a.add_patch(Rectangle((x,y),w,h,facecolor="white",edgecolor="#777777",linewidth=.6,
                              transform=a.transAxes))
        a.text(x+w/2,y+h/2,text,fontsize=8,ha="center",va="center",transform=a.transAxes)
    def arrow(x,y1,y2):
        a.annotate("",xy=(x,y2),xytext=(x,y1),xycoords="axes fraction",
                   arrowprops={"arrowstyle":"-|>","color":"#555555","lw":.6,"mutation_scale":7})
    for i, ((txt,key),y) in enumerate(zip(steps,ys)):
        box(.02,y,.96,height,f"{txt}\nn = {counts[key]:,}")
        if i < len(steps)-1:
            arrow(.5,y,ys[i+1]+height)
    a.plot([.5,.5],[.17,.135],color="#555555",lw=.6,transform=a.transAxes)
    a.plot([.24,.76],[.135,.135],color="#555555",lw=.6,transform=a.transAxes)
    arrow(.24,.135,.115); arrow(.76,.135,.115)
    box(.005,.005,.47,.11,f"Orforglipron PS\nn = {counts['target_ps_spont']:,}")
    box(.525,.005,.47,.11,f"Target-free\nn = {counts['background_spont']:,}")
    # Reporter composition.
    b = fig.add_axes([.565,.63,.415,.29])
    label(fig,.405,.97,"b")
    cats = ["consumer","known_hcp","other_or_missing"]
    cat_labels = ["Consumer","HCP","Other/missing"]
    cat_colors = ["#376C99","#3F7250","#707070"]
    hp = frame[frame.panel.eq("reporter_composition")]
    for yi,(drug,druglabel) in enumerate(zip(DRUGS,DRUG_LABELS)):
        rows=hp[hp.group.eq(drug)]
        assert len(rows)==3
        left=0
        for cat,catlabel,col in zip(cats,cat_labels,cat_colors):
            val=float(rows[rows.category.eq(cat)].iloc[0].percent)
            b.barh(yi,val,left=left,height=.58,color=col,label=catlabel if yi==0 else None)
            b.text(left+val/2,yi,f"{val:.1f}",ha="center",va="center",fontsize=8,color="white")
            left+=val
        assert abs(left-100)<1e-6
    b.set_yticks(range(3),[f"{lab}\nn = {int(hp[hp.group.eq(d)].iloc[0].denominator):,}"
                          for d,lab in zip(DRUGS,DRUG_LABELS)],fontsize=8)
    b.set_ylim(2.6,-.6); b.set_xlim(0,100); b.set_xticks([0,25,50,75,100])
    b.set_xlabel("Reports (%)",fontsize=8.5)
    b.spines[["top","left","right"]].set_visible(False); b.tick_params(axis="y",length=0)
    b.legend(loc="upper center",bbox_to_anchor=(.36,-.30),ncol=3,frameon=False,
             fontsize=8,handlelength=.85,columnspacing=.8,handletextpad=.35)
    # First receipt month, expressed as cohort percentages as in the source.
    c=fig.add_axes([.565,.105,.415,.31])
    label(fig,.405,.475,"c")
    monthly=frame[frame.panel.eq("monthly_receipt")]
    for drug,lab,col,marker in zip(DRUGS,DRUG_LABELS,DRUG_COLORS,["o","s","^"]):
        rows=monthly[monthly.group.eq(drug)].sort_values("category")
        assert len(rows)==6 and int(rows.n.sum())==int(rows.iloc[0].denominator)
        c.plot(range(6),rows.percent,marker=marker,ms=3.8,lw=1.0,color=col,label=lab)
    c.set_xticks(range(6),["Apr","May","Jun","Jul","Aug","Sep"])
    c.set_ylim(0,50); c.set_yticks([0,10,20,30,40,50]); c.set_xlabel("First FDA receipt (2026)")
    c.set_ylabel("Reports (%)",labelpad=4)
    c.grid(axis="y",color=GRID,lw=.5); c.set_axisbelow(True)
    c.legend(frameon=False,fontsize=8,loc="upper right",handlelength=1.4,labelspacing=.35)
    return fig,{"source_rows":len(frame),"selection_counts":counts,
                "reporter_rows":len(hp),"monthly_rows":len(monthly),
                "panels":["selection","reporter_composition","monthly_receipt"]}


def make_figure2(frame):
    fig=plt.figure(figsize=(WIDTH*MM,185*MM))
    forest=frame[frame.panel.eq("main_forest")].set_index("pt").loc[EVENTS].reset_index()
    profile=frame[frame.panel.eq("profile")].copy(); profile["pt_upper"]=profile.pt.str.upper()
    assert len(forest)==6 and len(profile)==18
    label(fig,.03,.965,"a","Orforglipron vs target-free background")
    a=fig.add_axes([.36,.595,.34,.315]); a.set_ylim(5.6,-.6)
    log_axis(a,.01,20,[.01,.1,1,10],"ROR")
    text=fig.add_axes([0,.595,1,.315],frameon=False);text.set_xlim(0,1);text.set_ylim(5.6,-.6);text.axis("off")
    fig.text(.03,.93,"Event",fontsize=8.5)
    fig.text(.29,.93,"n",fontsize=8.5,ha="right")
    fig.text(.745,.93,"ROR (95% CI)",fontsize=8.5)
    for y,(_,r) in enumerate(forest.iterrows()):
        text.text(.03,y,EVENT_LABELS[y],va="center",fontsize=8.5)
        text.text(.29,y,f"{int(r.a):,}",va="center",ha="right",fontsize=8.5)
        col=NAUSEA if r.pt=="NAUSEA" else CONSTIPATION if r.pt=="CONSTIPATION" else GRAY
        point(a,y,r.ror,r.ci_low,r.ci_high,col,"D" if r.pt=="ACUTE KIDNEY INJURY" else "o")
        text.text(.745,y,f"{r.ror:.2f} ({r.ci_low:.2f}–{r.ci_high:.2f})",va="center",fontsize=8.5)
    label(fig,.03,.49,"b","Shared background")
    b=fig.add_axes([.31,.105,.51,.325])
    matrix=np.array([[profile[(profile.pt_upper==pt)&(profile.drug==d)].iloc[0].log2_ror
                      for d in DRUGS] for pt in EVENTS],dtype=float)
    image=b.imshow(matrix,cmap="RdBu_r",norm=TwoSlopeNorm(vmin=-4,vcenter=0,vmax=4),aspect="auto")
    for y,pt in enumerate(EVENTS):
        for x,d in enumerate(DRUGS):
            r=profile[(profile.pt_upper==pt)&(profile.drug==d)].iloc[0]
            rgb=np.array(image.cmap(image.norm(matrix[y,x]))[:3])
            linear=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
            luminance=float(linear@np.array([.2126,.7152,.0722]))
            b.text(x,y,f"{int(r.a):,}",ha="center",va="center",fontsize=9,
                   color="black" if luminance>.179 else "white")
    b.set_yticks(range(6),EVENT_LABELS,fontsize=8.5)
    b.set_xticks(range(3),[f"{lab}\nn = {int(profile[profile.drug.eq(d)].iloc[0].n_drug):,}"
                           for d,lab in zip(DRUGS,DRUG_LABELS)],fontsize=8)
    b.tick_params(length=0,pad=5);b.spines[:].set_visible(False)
    cax=fig.add_axes([.87,.105,.018,.325])
    cb=fig.colorbar(image,cax=cax,ticks=[-4,-2,0,2,4]);cb.ax.tick_params(labelsize=8,width=.6,length=3)
    cb.set_label("log₂ ROR",fontsize=8.5,labelpad=6)
    return fig,{"source_rows":len(frame),"forest_rows":len(forest),"heatmap_cells":matrix.size,
                "heatmap_scale":{"metric":"log2_ror","vmin":-4,"vcenter":0,"vmax":4},
                "main_target_n":int(forest.iloc[0].n_target),
                "main_background_n":int(forest.iloc[0].n_background),
                "shared_background_n":int(profile.iloc[0].n_background),
                "sparse_aki_events":int(forest[forest.pt.eq('ACUTE KIDNEY INJURY')].iloc[0].a)}


def make_figure3(frame):
    fig=plt.figure(figsize=(WIDTH*MM,135*MM))
    assert len(frame)==16
    settings=["All indications","Weight management","Weight management + sex","Expanded indications"]
    shown=["All indications","Weight management","Weight management\n+ sex","Expanded indications"]
    label(fig,.245,.955,"a","Semaglutide")
    label(fig,.665,.955,"b","Tirzepatide")
    left=fig.add_axes([.025,.12,.20,.77]);left.set_ylim(-.4,9.9);left.axis("off")
    axes={}
    for x,comparison in [(.245,"semaglutide"),(.665,"tirzepatide")]:
        ax=fig.add_axes([x,.12,.155,.77]);ax.set_ylim(-.4,9.9)
        log_axis(ax,.8,3.6,[1,1.5,2,3],"MH ROR")
        ax.text(1.10,9.85,"ROR (95% CI)",transform=ax.get_yaxis_transform(),fontsize=8,va="center")
        axes[comparison]=ax
    plotted=[]
    for pt,head,ys,col in [("NAUSEA",9.4,[8.65,7.65,6.65,5.65],NAUSEA),
                            ("CONSTIPATION",4.45,[3.7,2.7,1.7,.7],CONSTIPATION)]:
        left.text(0,head,pt.capitalize(),fontsize=9,weight="bold",color=col,va="center")
        for setting,display,y in zip(settings,shown,ys):
            left.text(0,y,display,fontsize=8,va="center")
            for comparison,ax in axes.items():
                rows=frame[(frame.pt==pt)&(frame.comparison==comparison)&(frame.display_setting==setting)]
                assert len(rows)==1
                r=rows.iloc[0]
                point(ax,y,r.ror_mh,r.ci_low,r.ci_high,col,"s" if setting.endswith("+ sex") else "o")
                ax.text(1.10,y,f"{r.ror_mh:.2f} ({r.ci_low:.2f}–{r.ci_high:.2f})",
                        transform=ax.get_yaxis_transform(),fontsize=8,va="center")
                plotted.append({"pt":pt,"comparison":comparison,"setting":setting,
                                "ror_mh":float(r.ror_mh),"ci_low":float(r.ci_low),"ci_high":float(r.ci_high)})
    return fig,{"source_rows":len(frame),"plotted_estimates":plotted,
                "settings":settings,"added_stage5_estimates":0}


def make_figure4(frame):
    fig=plt.figure(figsize=(WIDTH*MM,174*MM))
    clinical=frame[frame.plot_panel.eq("registry_nonserious_symptoms")]
    stops=frame[frame.plot_panel.eq("treatment_discontinuation")]
    assert len(clinical)==8 and len(stops)==4
    x_label=.03; x_pair=.265; x_ofg=.395; x_sema=.51; x_plot=.61; w_plot=.16; x_rr=.80
    display_log=[]
    def panel(bottom,height,letter,short_label,rows,is_stop=False):
        nr=len(rows); top=bottom+height
        label(fig,.03,top+.075,letter,short_label)
        ax=fig.add_axes([x_plot,bottom,w_plot,height]);ax.set_ylim(nr-.5,-.7)
        log_axis(ax,.7,5.5,[1,2,3,5],"Risk ratio")
        txt=fig.add_axes([0,bottom,1,height],frameon=False);txt.set_ylim(nr-.5,-.7);txt.set_xlim(0,1);txt.axis("off")
        for xpos,text,ha in [(x_label,"Outcome","left"),(x_pair,"Pair (mg)","center"),
                             (x_ofg,"OFG, n/N","center"),(x_sema,"SEMA, n/N","center"),
                             (x_rr,"RR (95% CI)","left")]:
            fig.text(xpos,top+.025,text,ha=ha,fontsize=8)
        last=None
        for y,r in enumerate(rows):
            outcome=r.display_endpoint if is_stop else r.pt
            treatment=r.treatment if is_stop else r.treatment_group
            comparator=r.comparator if is_stop else r.comparator_group
            dose=int(str(treatment).split()[0]);dose2=int(str(comparator).split()[0])
            color="#376C99" if dose==12 else "#BA5E22"
            ac=int(r.affected_treatment if is_stop else r.a_treatment)
            nt=int(r.at_risk_treatment if is_stop else r.n_treatment)
            bc=int(r.affected_comparator if is_stop else r.a_comparator)
            nc=int(r.at_risk_comparator if is_stop else r.n_comparator)
            if outcome!=last:
                txt.text(x_label,y,outcome,va="center",fontsize=8.5)
                if y:
                    txt.hlines(y-.5,.03,.99,color=GRID,lw=.5)
            txt.text(x_pair,y,f"{dose} vs {dose2}",ha="center",va="center",fontsize=8.2)
            txt.text(x_ofg,y,f"{ac}/{nt}",ha="center",va="center",fontsize=8.2)
            txt.text(x_sema,y,f"{bc}/{nc}",ha="center",va="center",fontsize=8.2)
            point(ax,y,r.rr,r.rr_ci_low,r.rr_ci_high,color,"o" if dose==12 else "s")
            txt.text(x_rr,y,f"{r.rr:.2f} ({r.rr_ci_low:.2f}–{r.rr_ci_high:.2f})",va="center",fontsize=8)
            display_log.append({"outcome":outcome,"dose_pair_mg":[dose,dose2],
                                "target":[ac,nt],"comparator":[bc,nc],"rr":float(r.rr),
                                "ci_low":float(r.rr_ci_low),"ci_high":float(r.rr_ci_high)})
            last=outcome
    symptom_rows=[]
    for pt in ["Nausea","Constipation","Vomiting","Diarrhoea"]:
        for dose in [12,36]:
            rows=clinical[(clinical.pt==pt)&clinical.treatment_group.eq(f"{dose} mg Orforglipron")]
            assert len(rows)==1;symptom_rows.append(rows.iloc[0])
    stop_rows=[]
    for outcome in ["Any AE","GI AE"]:
        for dose in [12,36]:
            rows=stops[(stops.display_endpoint==outcome)&stops.treatment.eq(f"{dose} mg Orforglipron")]
            assert len(rows)==1;stop_rows.append(rows.iloc[0])
    panel(.51,.365,"a","Registry nonserious events",symptom_rows)
    panel(.10,.225,"b","Treatment discontinuation",stop_rows,True)
    return fig,{"source_rows":len(frame),"plotted_estimates":display_log,
                "event_class_symptom":"otherEvents","time_window_in_plot":False,
                "source_metadata_note":"Frozen source CSV is copied byte-for-byte. Its historical unified treatment-period window text is not used in the artwork; corrected source-specific definitions belong in the revised caption."}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir","--source-dir",dest="source_dir",type=Path,
                        help="CSV directory or original CDI package; defaults to bundled source_data")
    parser.add_argument("--output-dir",type=Path,default=Path(__file__).resolve().parents[1])
    args=parser.parse_args()
    output=args.output_dir.expanduser().resolve()
    source=(args.source_dir.expanduser().resolve() if args.source_dir else output/"source_data")
    if (source/"tables/Figure_source_data").is_dir():
        source=source/"tables/Figure_source_data"
    art=output/"figures/main"; src=output/"source_data"; qa_dir=output/"qa"
    for folder in [art,src,qa_dir]:folder.mkdir(parents=True,exist_ok=True)
    report={"style":"journal statistical figures","font":FONT,"width_mm":WIDTH,
            "source_mode":"frozen CSV only; no reanalysis","figures":[],
            "changes":["Removed global titles, explanatory subtitles and paragraph footnotes",
                       "Moved explanatory content to separately maintained captions",
                       "Uniform final-size typography, white background and restrained colours",
                       "Rearranged Figure 2 vertically for readable labels and numeric columns",
                       "Retained all original analytical panels, outcomes and frozen estimates",
                       "Kept Figure 3 to its four original analysis settings",
                       "Did not display the unsupported unified clinical observation-window label"],
            "visual_review":"pending"}
    for n,builder in enumerate([make_figure1,make_figure2,make_figure3,make_figure4],start=1):
        path=source/f"Figure_{n}_source_data.csv"
        assert path.is_file(),str(path)
        dest=src/path.name
        if path!=dest:shutil.copy2(path,dest)
        assert digest(path)==digest(dest)
        frame=pd.read_csv(path)
        fig,numeric=builder(frame)
        fig.canvas.draw();renderer=fig.canvas.get_renderer()
        text_objects=[t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
        sizes=sorted({float(t.get_fontsize()) for t in text_objects})
        assert min(sizes)>=8
        bounds=fig.bbox
        outside=[]
        for t in text_objects:
            box=t.get_window_extent(renderer)
            if box.x0<bounds.x0-.5 or box.y0<bounds.y0-.5 or box.x1>bounds.x1+.5 or box.y1>bounds.y1+.5:
                outside.append(t.get_text())
        assert not outside,f"Figure {n} text outside canvas: {outside}"
        width,height=(fig.get_size_inches()*25.4).tolist()
        assert abs(width-WIDTH)<1e-8 and height<=234
        artifacts=[]
        for ext in ["pdf","eps","svg","png"]:
            target=art/f"Fig_{n}.{ext}"
            fig.savefig(target,dpi=600,facecolor="white")
            artifacts.append({"path":str(target.relative_to(output)),"bytes":target.stat().st_size,
                              "sha256":digest(target)})
        fonts=(subprocess.run(["pdffonts",str(art/f"Fig_{n}.pdf")],capture_output=True,text=True,check=True).stdout
               if shutil.which("pdffonts") else
               "pdffonts unavailable: PDF exported with fonttype 42; independent font-embedding inspection was not run")
        report["figures"].append({"number":n,"dimensions_mm":[width,height],
                                  "font_sizes_pt":sizes,"source_file":path.name,
                                  "source_sha256":digest(path),"source_copy_sha256":digest(dest),
                                  "text_outside_canvas":outside,"pdf_fonts":fonts,
                                  "numeric_checks":numeric,"artifacts":artifacts})
        plt.close(fig)
    (qa_dir/"main_figures_qa.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(json.dumps({"figures":4,"formats":["PDF","EPS","SVG","PNG"],"output":str(art),
                      "font_min_pt":8,"width_mm":WIDTH,"visual_review":"pending"}))


if __name__=="__main__":
    main()
