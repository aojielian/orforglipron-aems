# Reproduction map

## Report selection and comparison definitions

The statistical unit is a retained report version. Different case identifiers can refer to the same person. Select the latest version per case, apply both quarterly deletion lists and check first receipt. Link spontaneous reports by source type. The [frozen configuration](upstream/project_template/STAGE1_ANALYSIS/config/) defines molecule names, suspect roles, salt exclusions and exact indications. Active comparisons exclude reports mentioning both drugs of a pair in any role. The indication, where required, must be attached to the qualifying suspect drug sequence. See [formulation criteria](upstream/formulation_dictionary.tsv) for route, product, dose-form, application and XML evidence.

A product name containing `RYBELSUS` provided oral evidence by itself. The names `OZEMPIC` and `WEGOVY` alone were insufficient to assign formulation. Reports with conflicting evidence were classified separately.

Table S11 required one distinct nonblank start date linked to the qualifying primary-suspect drug per report. Table S36 and the cross-drug `Timing` analysis required one distinct pair of qualifying primary-suspect drug sequence and start date per report after deduplication. An eligible interval required complete dates and an event on or after treatment initiation and no later than the first FDA receipt.

[Reporter methods](plan/reporter_method.md), [medication methods](plan/therapy_methods.md), [medication definitions](plan/therapy_dictionary.tsv) and [competing terms](plan/competition.tsv) specify additional diagnostics. Blank fields do not establish absence of medication use. First receipt does not date drug initiation.

## Study-level aggregate replay

Each compressed stratum table in `study_tables` has the grouping columns shown below, a within-comparison stratum index and four counts. In order, a and b are target reports with and without the selected outcome, c and d the corresponding comparator counts. The index replaces labels for individual cells. It is local to one comparison. Aggregated cells across overlapping analyses must not be added. Use the FDA workflow for patient-field derivation and for original stratum labels.

| Prefix | Grouping columns | Stratum rows | Program producing labeled counts after a rebuild |
| --- | --- | ---: | --- |
| Joint | analysis_id, event | 384 | code/from_rebuild.py |
| Core | cohort, window, spec, model, event | 38,016 | code/r6.py |
| XML | population, estimation_plan, comparison, pt | 384 | code/reporter.py |
| Therapy | analysis, population, estimation_plan, comparison, pt | 6,480 | code/therapy.py |

`code/replay_strata.py` computes from cells before reading reference values. It uses Mantel–Haenszel common reporting odds ratios, nominal Robins–Breslow–Greenland 95% intervals and two-sided Cochran–Mantel–Haenszel tests without continuity correction. A contributing stratum requires both arms and outcome variation. A zero pooled cross-product or unavailable variance yields NA. BH12 is calculated only for six terms by two formulations in US weight-management reports. The optional `code/strata_from_workbook.py` reads equivalent worksheets in the separate study supplement with openpyxl 3.1.5. Run it in an empty directory with the path to ESM_2.xlsx as its sole argument. The workbook is unnecessary for the bundled analysis.

`aggregate/recompute.py` fits earlier stratified models and derives non-overlapping month cells from cumulative counts. `code/verify_kit.py` performs a second implementation check with statsmodels. `code/multiplicity.py --aggregate` replays the historical statistical families from 14 compressed inputs in `aggregate_inputs/`. A few historical variables use the word “prespecified” for terms fixed after a pilot. The six terms were pilot-informed. Adjusting within families cannot account for that selection.

The S8 scan covers 12,887 terms across three comparisons. It keeps the six study terms named, replaces 12,881 other names with consistent arbitrary codes and rearranges row order. Counts, statistics and cross-comparison grouping are preserved. The public file supports numeric verification. It cannot be used to identify all terms. A local rebuild from the original archives restores the labeled source analysis.

## Figures

### Current figures

Run `python3 -B plots/rebuild.py NEW_OUTPUT` from the repository root. The Python standard library is sufficient. This creates Figures 1–4 and S1–S8 under `NEW_OUTPUT/figures/` and checks each editable SVG against its bundled reference. The full `reproduce.sh` wrapper places these figures in `plots/figures/` under the chosen output directory. Fonts are referenced by name and rendered by the viewer.

The tab-separated inputs in [plots/data/](plots/data/SOURCES.md) contain aggregate counts and estimates. Numeric records are available under [plots/qa/](plots/qa/). Figure 1 covers report selection, reporter groups and first receipt months. Figure 2 uses different report populations and background definitions in panels a and b. Figure 3a–b uses 16 stratified estimates from `Fig3_data`. Figure 3c uses six rows of `Joint_estimates` for US weight-management reports, covering two symptoms and three semaglutide definitions. Selected totals can exceed the shared-stratum totals. Use the stratum replay to check the displayed Mantel–Haenszel estimates.

Figure 4a and Table 3a present the published treatment-emergent symptom counts. Figure 4b and Table 3b report treatment discontinuations attributed to any adverse event and to gastrointestinal adverse events separately. The statistical analysis plan specified different observation windows for these endpoints. The published counts do not establish how many participants met both definitions. Both panels draw on Table 2 of the ACHIEVE-3 article. `code/verify_achieve3.py` recomputes 12 risk ratios and risk differences with nominal 95% intervals, using log-Wald and Newcombe–Wilson methods, respectively. It checks participant counts and all 72 estimates and interval bounds in `plots/data/Fig4_data.tsv`. `code/clinical_sensitivity.py` recalculates eight symptom comparisons under both definitions from `study_tables/achieve3_counts.tsv`. The registry definition is retained as a sensitivity analysis. See [clinical source notes](CLINICAL_SOURCES.md).

The supplementary panels cover the reporting profile (S1), reporting restrictions (S2), Bayesian estimates (S3), serious outcome codes (S4), separate geographic and formulation restrictions (S5), cumulative cutoffs (S6), monthly and restricted windows (S7), and reporter classification (S8). S5 examines the restrictions separately. Figure 3c combines the US, weight-management and semaglutide formulation restrictions.

### Historical renderers

The historical source data for Figures 1–4 and S1–S6 are in `legacy_plots/source_data`. The archived Figure 4a uses registry nonserious symptom counts. To reproduce those historical calculations, run `python3 -B code/verify_achieve3.py legacy_plots/source_data/Figure_4_source_data.csv`. For the historical renderers, install Liberation Sans and the dependencies below in a separate Python 3.12 environment. Poppler provides optional font inspection. Review [dependency terms](THIRD_PARTY.md) before redistributing output.

```bash
WORK="$(mktemp -d)"
python3.12 -m venv "$WORK/plots"
PYTHON="$WORK/plots/bin/python"
"$PYTHON" -m pip install -r legacy_plots/requirements.txt
export MPLBACKEND=Agg MPLCONFIGDIR="$WORK/mpl"
for name in redraw_main redraw_supp_s1_s4 redraw_supp_s5_s6
do
  "$PYTHON" -B "legacy_plots/code/$name.py" --source-dir legacy_plots/source_data --output-dir "$WORK/$name"
done
```

The R6 formulation analysis uses the rebuilt project via `from_rebuild.py`. Its imported module `local_joint.py` includes a separate historical entry point bound to the authors’ database digest. Do not use that entry point for a new rebuild. The wrapper invokes `code/plot_r6.py` and `code/verify_svg.py` for historical versions of Figures S7–S8. Optional cross-language checks use R 4.5.1 and the reporter output from the archive workflow.

```bash
Rscript --vanilla code/reporter_numeric.R "$WORK/results/reporter" "$WORK/reporter_check.tsv"
```
