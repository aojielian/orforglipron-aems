#!/usr/bin/env python3
"""Publication-size redraw of supplementary figures S1--S4.

Read frozen R3 figure-source CSVs without refitting any statistical model.
Run from the portable bundle using its four source CSVs:
  python redraw_supp_s1_s4.py
Optional external R3 input:
  python redraw_supp_s1_s4.py --input-dir /path/CDI_Submission_Package \
      --output-dir /path/revised
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "orfo_supp_publication_mpl"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import TwoSlopeNorm
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import numpy as np

WIDTH_MM = 174.0
FONT = "Liberation Sans"
DRUGS = ("orforglipron", "semaglutide", "tirzepatide")
CORE_PTS = ("Nausea", "Vomiting", "Diarrhoea", "Constipation", "Dehydration", "Acute kidney injury")
BLUE = "#0072B2"
COLORS = {"Nausea": "#006D77", "Vomiting": BLUE, "Diarrhoea": BLUE, "Constipation": "#514D80"}

# Load the supplied open fonts before resolving any text face.  This makes the
# bundle independent of whether Liberation Sans is installed on the host OS.
BUNDLED_FONTS = tuple(sorted((Path(__file__).resolve().parent / "fonts").glob("*.ttf")))
for font_path in BUNDLED_FONTS:
    font_manager.fontManager.addfont(str(font_path))

plt.rcParams.update({
    "font.family": FONT,
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.6,
    "axes.edgecolor": "#333333",
    "text.color": "#111111",
    "axes.labelcolor": "#111111",
    "xtick.color": "#111111",
    "ytick.color": "#111111",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "path",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.bbox": None,
})


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def new_fig(height_mm: float):
    assert 0 < height_mm <= 234
    return plt.figure(figsize=(WIDTH_MM / 25.4, height_mm / 25.4))


def clean_heatmap(ax):
    ax.tick_params(axis="both", which="both", length=0, pad=6)
    for spine in ax.spines.values():
        spine.set_visible(False)


def text_color(cmap, norm, value):
    rgba = cmap(norm(value))
    luminance = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
    return "white" if luminance < 0.48 else "#111111"


def s1(rows):
    assert len(rows) == 51
    pts = list(dict.fromkeys(r["pt"] for r in sorted(rows, key=lambda r: int(r["sort_order"]))))
    idx = {(r["pt"], r["drug"]): r for r in rows}
    assert len(idx) == 51 and len(pts) == 17
    matrix = np.array([[float(idx[pt, drug]["log2_ror"]) for drug in DRUGS] for pt in pts])
    assert np.isfinite(matrix).all()
    limit = max(1.0, float(np.max(np.abs(matrix))))
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    cmap = plt.get_cmap("RdBu_r")
    fig = new_fig(146)
    ax = fig.add_axes([0.326, 0.115, 0.545, 0.86])
    im = ax.imshow(matrix, aspect="auto", interpolation="nearest", cmap=cmap, norm=norm)
    for y, pt in enumerate(pts):
        for x, drug in enumerate(DRUGS):
            row = idx[pt, drug]
            ax.text(x, y, f"{int(row['a']):,}", ha="center", va="center", fontsize=8.5,
                    color=text_color(cmap, norm, matrix[y, x]))
    labels = []
    for drug in DRUGS:
        totals = {int(r["n_drug"]) for r in rows if r["drug"] == drug}
        assert len(totals) == 1
        labels.append(f"{drug.capitalize()}\nN = {totals.pop():,}")
    ax.set_xticks(range(3), labels, fontsize=9)
    ax.set_yticks(range(17), pts, fontsize=9)
    ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 17, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.65)
    clean_heatmap(ax)
    cax = fig.add_axes([0.904, 0.165, 0.019, 0.76])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("log₂(ROR)", fontsize=9, labelpad=7)
    tick_step = max(1, math.ceil(limit / 3))
    cb.set_ticks([v for v in range(-math.floor(limit), math.floor(limit) + 1) if v % tick_step == 0])
    cb.ax.tick_params(labelsize=8.5, width=0.6, length=2.5)
    np.testing.assert_array_equal(im.get_array(), matrix)
    return fig, {"data_points": 51, "height_mm": 146,
                 "changes": ["Removed global title and paragraph footnote", "Retained all 17 terms and all 51 cells", "Direct 174 mm layout; count annotations retained"],
                 "plotted_fields": ["log2_ror", "a", "n_drug"], "color_metric": "log2_ror",
                 "color_limits": [-limit, limit]}


def s2(rows):
    assert len(rows) == 28
    keys = ("primary", "all_types", "ps_ss", "sole_suspect", "us", "q2", "q3")
    labels = ("Spontaneous, PS", "All report types, PS", "Spontaneous, PS + SS", "Sole suspect molecule",
              "US occurrence", "First received, Q2", "First received, Q3")
    idx = {(r["pt"], r["plot_key"]): r for r in rows}
    assert len(idx) == 28
    fig = new_fig(136)
    plotted = []
    for i, pt in enumerate(CORE_PTS[:4]):
        left = 0.233 + 0.49 * (i % 2)
        bottom = 0.565 if i < 2 else 0.11
        ax = fig.add_axes([left, bottom, 0.242, 0.34])
        ax.set_xscale("log", base=2)
        ax.set_xlim(0.72, 16)
        ax.set_ylim(6.65, -0.65)
        ax.xaxis.set_major_locator(FixedLocator([1, 2, 4, 8, 16]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_yticks(range(7), labels, fontsize=8.5)
        ax.tick_params(axis="y", length=0, pad=5)
        ax.tick_params(axis="x", width=0.6, length=3, labelsize=8.5)
        ax.spines["left"].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#e5e5e5", linewidth=0.5)
        ax.axvline(1, color="#555555", linewidth=0.7, linestyle="--", zorder=1)
        for y, key in enumerate(keys):
            r = idx[pt, key]
            estimate, lo, hi = (float(r[k]) for k in ("ror", "ci_low", "ci_high"))
            assert 0 < lo <= estimate <= hi
            line, = ax.plot([lo, hi], [y, y], color=COLORS[pt], linewidth=1.05, zorder=2)
            point, = ax.plot(estimate, y, "o", color=COLORS[pt], markersize=3.6, zorder=3)
            np.testing.assert_array_equal(line.get_xdata(), [lo, hi])
            np.testing.assert_array_equal(point.get_xdata(), [estimate])
            plotted.append((pt, key))
        if i >= 2:
            ax.set_xlabel("ROR (log scale)", fontsize=9, labelpad=5)
        label_y = 0.95 if i < 2 else 0.495
        fig.text(0.018 + 0.49 * (i % 2), label_y, chr(97 + i), fontsize=11, weight="bold", va="center")
        fig.text(left, label_y, pt, fontsize=10, va="center")
    assert len(plotted) == 28
    return fig, {"data_points": 28, "height_mm": 136,
                 "changes": ["Removed global title, explanatory subtitle and paragraph footnote", "Removed repeated cohort n/N labels; original counts retained in source CSV and Supplementary Table S3", "Retained all seven analysis sets and four PT panels", "Shared ROR axis limits; lower-case panels a-d"],
                 "plotted_fields": ["ror", "ci_low", "ci_high"], "x_limits": [0.72, 16]}


def s3(rows):
    assert len(rows) == 18 and {r["metric"] for r in rows} == {"EBGM05"}
    idx = {(r["drug"], r["pt"].upper()): r for r in rows}
    values = np.array([[float(idx[drug, pt.upper()]["value"]) for drug in DRUGS] for pt in CORE_PTS])
    assert np.isfinite(values).all() and (values > 0).all()
    transformed = np.log2(values)  # original display transform, not a statistical refit
    limit = max(1, math.ceil(float(np.max(np.abs(transformed)))))
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    cmap = plt.get_cmap("RdBu_r")
    fig = new_fig(101)
    ax = fig.add_axes([0.275, 0.19, 0.595, 0.78])
    im = ax.imshow(transformed, aspect="auto", interpolation="nearest", cmap=cmap, norm=norm)
    sparse_cells = []
    for y, pt in enumerate(CORE_PTS):
        for x, drug in enumerate(DRUGS):
            r = idx[drug, pt.upper()]
            sparse = int(r["observed"]) < 3
            if sparse:
                sparse_cells.append({"drug": drug, "pt": pt, "observed": int(r["observed"])})
            color = text_color(cmap, norm, transformed[y, x])
            ax.text(x, y - 0.14, f"{values[y, x]:.2f}{'*' if sparse else ''}", ha="center", va="center", fontsize=9, color=color)
            ax.text(x, y + 0.18, f"n = {int(r['observed']):,}", ha="center", va="center", fontsize=8, color=color)
    labels = []
    for drug in DRUGS:
        totals = {int(r["group_n"]) for r in rows if r["drug"] == drug}
        assert len(totals) == 1
        labels.append(f"{drug.capitalize()}\nN = {totals.pop():,}")
    ax.set_xticks(range(3), labels, fontsize=9)
    ax.set_yticks(range(6), CORE_PTS, fontsize=9)
    ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 6, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    clean_heatmap(ax)
    cax = fig.add_axes([0.906, 0.24, 0.018, 0.68])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("log₂(EBGM05)", fontsize=9, labelpad=7)
    cb.set_ticks(np.linspace(-limit, limit, 5))
    cb.ax.tick_params(labelsize=8.5, length=2.5, width=0.6)
    np.testing.assert_array_equal(im.get_array(), transformed)
    return fig, {"data_points": 18, "height_mm": 101,
                 "changes": ["Removed global title, explanatory subtitle and paragraph footnote", "Retained EBGM05 metric, count annotations, pooled-matrix meaning in external caption and original sparse asterisk", "Kept original two-decimal display; unrounded orforglipron diarrhoea value remains below 2"],
                 "plotted_fields": ["value", "observed", "group_n"], "color_metric": "log2_EBGM05", "color_limits": [-limit, limit],
                 "sparse_rule": "observed < 3", "sparse_cells": sparse_cells}


def s4(rows):
    assert len(rows) == 9
    idx = {r["outcome_code"]: r for r in rows}
    codes = ("HO", "DE", "LT", "DS", "CA", "RI", "OT")
    labels = ("Hospitalization (HO)", "Death (DE)", "Life-threatening (LT)", "Disability (DS)",
              "Congenital anomaly (CA)", "Required intervention (RI)", "Other serious outcome (OT)")
    assert {int(r["denominator"]) for r in rows} == {3047}
    assert int(idx["ANY_SERIOUS"]["n"]) + int(idx["NO_OUTCOME_CODE"]["n"]) == 3047
    fig = new_fig(131)
    ax = fig.add_axes([0.335, 0.395, 0.59, 0.565])
    percentages = [float(idx[code]["percent"]) for code in codes]
    bars = ax.barh(range(7), percentages, color=BLUE, height=0.52)
    for y, code, bar in zip(range(7), codes, bars):
        r = idx[code]
        assert bar.get_width() == float(r["percent"])
        ax.text(float(r["percent"]) + 0.075, y, f"{int(r['n']):,} ({float(r['percent']):.2f}%)", fontsize=9, va="center")
    ax.set_yticks(range(7), labels, fontsize=9)
    ax.set_ylim(6.65, -0.65)
    ax.set_xlim(0, 3.05)
    ax.xaxis.set_major_locator(FixedLocator([0, 1, 2, 3]))
    ax.set_xlabel("Reports (%)", fontsize=9, labelpad=5)
    ax.tick_params(axis="y", length=0, pad=6)
    ax.tick_params(axis="x", labelsize=8.5, width=0.6, length=3)
    ax.spines["left"].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#e5e5e5", linewidth=0.5)
    fig.text(0.018, 0.97, "a", fontsize=11, weight="bold", va="center")
    bx = fig.add_axes([0.335, 0.105, 0.59, 0.17])
    summary_codes = ("ANY_SERIOUS", "NO_OUTCOME_CODE")
    summary_values = [float(idx[code]["percent"]) for code in summary_codes]
    bars2 = bx.barh(range(2), summary_values, color=[BLUE, "#666666"], height=0.48)
    for y, code, bar in zip(range(2), summary_codes, bars2):
        r = idx[code]
        assert bar.get_width() == float(r["percent"])
        if y == 0:
            bx.text(float(r["percent"]) + 2, y, f"{int(r['n']):,} ({float(r['percent']):.2f}%)", fontsize=9, va="center")
        else:
            bx.text(float(r["percent"]) - 2, y, f"{int(r['n']):,} ({float(r['percent']):.2f}%)", fontsize=9, va="center", ha="right", color="white")
    bx.set_yticks(range(2), ["Any serious code", "No serious code"], fontsize=9)
    bx.set_ylim(1.65, -0.65)
    bx.set_xlim(0, 100)
    bx.xaxis.set_major_locator(FixedLocator([0, 25, 50, 75, 100]))
    bx.set_xlabel("Reports (%)", fontsize=9, labelpad=5)
    bx.tick_params(axis="y", length=0, pad=6)
    bx.tick_params(axis="x", labelsize=8.5, width=0.6, length=3)
    bx.spines["left"].set_visible(False)
    bx.set_axisbelow(True)
    bx.grid(axis="x", color="#e5e5e5", linewidth=0.5)
    fig.text(0.018, 0.30, "b", fontsize=11, weight="bold", va="center")
    return fig, {"data_points": 9, "height_mm": 131,
                 "changes": ["Removed global title, explanatory subtitle and paragraph footnote", "Replaced summary banner by panel b showing the same any-serious and no-serious-code counts", "All seven individual code bars and two original summary values retained", "Percentages read directly from source CSV"],
                 "plotted_fields": ["n", "percent"], "denominator": 3047, "panels": {"a": "Seven non-exclusive serious outcome codes", "b": "Any serious code and no serious code summaries"}}


SOURCES = {
    "S1": "Supplementary_Figure_S1_source_data.csv",
    "S2": "Supplementary_Figure_S2_source_data.csv",
    "S3": "Supplementary_Figure_S3_Bayesian_Heatmap_source_data.csv",
    "S4": "Supplementary_Figure_S4_Reported_Outcomes_source_data.csv",
}


def export(fig, destination, info):
    from PIL import Image
    import fitz
    fig.canvas.draw()
    text_objects = [o for o in fig.findobj(Text) if o.get_visible() and o.get_text()]
    minimum = min(o.get_fontsize() for o in text_objects)
    assert minimum >= 8, minimum
    renderer = fig.canvas.get_renderer()
    canvas = fig.bbox
    clipped = []
    for obj in text_objects:
        bbox = obj.get_window_extent(renderer=renderer)
        if bbox.x0 < -1 or bbox.y0 < -1 or bbox.x1 > canvas.x1 + 1 or bbox.y1 > canvas.y1 + 1:
            clipped.append(obj.get_text())
    assert not clipped, clipped
    files = []
    for extension in ("pdf", "eps", "svg", "png"):
        path = destination.with_suffix("." + extension)
        kwargs = {"dpi": 600, "bbox_inches": None, "pad_inches": 0}
        if extension == "pdf":
            kwargs["metadata"] = {"Creator": "Matplotlib", "CreationDate": None, "ModDate": None}
        elif extension == "svg":
            kwargs["metadata"] = {"Creator": "Matplotlib", "Date": None}
        fig.savefig(path, **kwargs)
        files.append({"file": path.name, "sha256": sha(path)})
    with fitz.open(destination.with_suffix(".pdf")) as document:
        assert len(document) == 1
        page = document[0]
        width = page.rect.width * 25.4 / 72
        height = page.rect.height * 25.4 / 72
        assert abs(width - WIDTH_MM) < 0.01
        assert abs(height - info["height_mm"]) < 0.01
        fonts = page.get_fonts()
        assert fonts and all(document.extract_font(f[0])[3] for f in fonts)
        font_names = sorted({f[3] for f in fonts})
    with Image.open(destination.with_suffix(".png")) as image:
        pixels = list(image.size)
        dpi = list(image.info["dpi"])
        assert all(abs(d - 600) < 0.1 for d in dpi)
    info.update({"width_mm": WIDTH_MM, "minimum_font_pt": minimum, "font_family": FONT,
                 "pdf_fonts_embedded": True, "pdf_font_names": font_names,
                 "text_clipping_check": "PASS", "png_dpi": dpi, "png_pixels": pixels,
                 "statistics_recomputed": False, "files": files})
    plt.close(fig)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    bundled_root = Path(__file__).resolve().parents[1]
    source_options = parser.add_mutually_exclusive_group()
    source_options.add_argument("--input-dir", type=Path, help="Optional original R3 CDI_Submission_Package directory")
    source_options.add_argument("--source-dir", type=Path, help="Figure-source CSV directory; defaults to this bundle's source_data")
    parser.add_argument("--output-dir", "--output-root", type=Path, default=bundled_root, help="Revised output root; defaults to this bundle")
    args = parser.parse_args()
    source_dir = (args.input_dir.resolve() / "tables" / "Figure_source_data" if args.input_dir
                  else (args.source_dir.resolve() if args.source_dir else bundled_root / "source_data"))
    output_dir = args.output_dir.resolve()
    figure_dir = output_dir / "figures" / "supplementary"
    copied_dir = output_dir / "source_data"
    figure_dir.mkdir(parents=True, exist_ok=True)
    copied_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "code").mkdir(parents=True, exist_ok=True)
    audits = []
    for key, renderer in (("S1", s1), ("S2", s2), ("S3", s3), ("S4", s4)):
        source_path = source_dir / SOURCES[key]
        before = sha(source_path)
        rows = read_csv(source_path)
        fig, info = renderer(rows)
        copied_path = copied_dir / source_path.name
        if source_path.resolve() != copied_path.resolve():
            shutil.copy2(source_path, copied_path)
        assert sha(copied_path) == before == sha(source_path)
        info.update({"figure": key, "source_csv": source_path.name, "source_sha256": before,
                     "source_rows": len(rows), "copied_source_bytes_identical": True})
        audits.append(export(fig, figure_dir / f"Fig_{key}", info))
    qa = {"purpose": "Formatting-only scientific figure redraw", "statistics_recomputed": False,
          "source_files_modified": False, "matplotlib_version": matplotlib.__version__,
          "bundled_fonts": [{"file": path.name, "sha256": sha(path)} for path in BUNDLED_FONTS],
          "visual_review": "PENDING", "figures": audits}
    (output_dir / "code" / "supp_s1_s4_qa.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"figures": len(audits), "output_directory": str(figure_dir), "numeric_changes": False,
                      "minimum_font_pt": min(a["minimum_font_pt"] for a in audits)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
