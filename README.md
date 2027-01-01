# Orforglipron and gastrointestinal adverse-event reporting

[![Zenodo DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25862655-176B87)](https://doi.org/10.5281/zenodo.25862655)

**Analysis software and aggregate checks · Version 1.0.4 · 2027-01-01**

This repository accompanies the study *Early gastrointestinal adverse-event reporting with orforglipron versus semaglutide and tirzepatide: an AEMS/FAERS disproportionality analysis* by Aojie Lian and Xiang Xu. It examines worldwide spontaneous reports first received from 1 April to 30 September 2026. The six outcomes were chosen after a pilot using the same data. All contrasts are exploratory. Reporting odds describe submitted reports and cannot establish incidence, comparative risk or clinical tolerability.

This version reproduces all 12 figures as editable SVGs. Figure 3c shows six US weight-management contrasts by semaglutide formulation. Figure 4a displays treatment-emergent adverse events (TEAEs) from Table 2 of the ACHIEVE-3 article. The [source sensitivity analysis](CLINICAL_SOURCES.md) retains the original registry nonserious event counts. Version 1.0.4 clarifies the planned observation windows for the two ACHIEVE-3 discontinuation endpoints and how terms were selected for Figure S1. All analysis scripts, study data, estimates and 12 SVGs are unchanged from version 1.0.3.

## Cite this software

Lian, A., & Xu, X. (2027). *Orforglipron versus semaglutide and tirzepatide: code for an exploratory AEMS/FAERS analysis of gastrointestinal adverse-event reporting* (Version 1.0.4) [Computer software]. Zenodo. [10.5281/zenodo.25862655](https://doi.org/10.5281/zenodo.25862655)

This DOI identifies the analysis software and aggregate inputs. The accompanying manuscript is a separate research output.

## Start here

From the repository root, run the following commands with Python 3.11 or later. The commands below use the Python standard library. Use a new directory to keep outputs separate. The examples use a POSIX shell.

```bash
python3 -B check_files.py
WORK="$(mktemp -d)"
python3 -B code/replay_strata.py "$WORK/estimates"
python3 -B code/clinical_sensitivity.py > "$WORK/source_sensitivity.tsv"
python3 -B code/verify_achieve3.py > "$WORK/figure4_replay.tsv"
python3 -B plots/rebuild.py "$WORK/plots"
echo "$WORK"
```

For example, open `estimates/Joint_estimates.tsv` in that directory. In the US weight-management oral semaglutide comparison (`US_WM_ORAL`), the reporting odds ratios for nausea and constipation round to 1.39 and 1.40. US occurrence and an explicit weight-management indication are required in both groups. Oral evidence is required only for semaglutide.

| Output | Rows | Interpretation |
| --- | ---: | --- |
| Joint_estimates.tsv | 48 | Indication, geography and semaglutide formulation |
| Core_estimates.tsv | 4,458 | Calendar windows, demographic strata, reporting and competing outcomes |
| XML_estimates.tsv | 48 | Reporter definitions and XML source sensitivity |
| Therapy_estimates.tsv | 720 | Recorded medication and treatment-history subsets |
| source_sensitivity.tsv | 16 | Eight ACHIEVE-3 symptom contrasts under two endpoint definitions |
| figure4_replay.tsv | 12 | Eight published TEAE and four treatment discontinuation contrasts |
| plots/figures/ | 12 SVGs | Figures 1–4 and S1–S8 checked against bundled references |

The four study tables contain 5,274 rows, of which 302 core and 117 therapy estimates are unavailable. Their counts remain in the input. Non-estimability is distinct from a null association. Comparisons within a dose pair share trial arms. See [clinical source notes](CLINICAL_SOURCES.md) for the source-dependent nausea interval and original trial doses.

The table of [plot checks](plots/qa/numeric_summary.tsv) links figure numbers to input record counts, interval counts and reference SVG digests. Each script reads the underlying values at source precision.

## Run the full aggregate checks

Use a separate virtual environment. The requirements file gives the tested direct dependencies for the aggregate route. These commands also run the standard-library checks above. The printed figure labels use rounded estimates. Use the underlying numerical results to determine whether confidence intervals include 1.

```bash
WORK="$(mktemp -d)"
python3.12 -m venv "$WORK/venv"
export PYTHON="$WORK/venv/bin/python"
"$PYTHON" -m pip install -r requirements.txt
bash reproduce.sh "$WORK/results"
```

The wrapper verifies distributed file hashes, redraws the figures, reruns the stratified and trial calculations, reproduces 96 original reference estimates, compares six aggregate tables and runs 49 multiplicity adjustments. The check summary is in `$WORK/results/multiplicity/run.json`. Expect 632,174 numerical and consistency checks with zero failures. Use a fresh output path for each run and leave Python assertions enabled.

## Reconstruct reports from the FDA archives

This separate workflow needs four local FDA ASCII and XML archives matching the frozen sizes and digests in [fda_archives.tsv](upstream/fda_archives.tsv). Place the two ASCII files in `ascii/` and the two XML files in `xml/` under a common input folder. Set **FDA_RAW** to the absolute path of that folder before starting. Do not supply an extract containing only one quarter. See [archive instructions](upstream/README.md) and the [historical environment test](upstream/CLEAN_TEST.md). The archive route enforces its own dependency versions. It was tested with CPython 3.13.2 on macOS x86_64.

```bash
: "${FDA_RAW:?Set FDA_RAW to the directory containing ascii and xml}"
WORK="$(mktemp -d)"
python3.13 -m venv "$WORK/venv"
export PYTHON="$WORK/venv/bin/python"
"$PYTHON" -m pip install -r upstream/requirements.lock
"$PYTHON" -m pip check
"$PYTHON" -I -B upstream/check_dictionary.py
"$PYTHON" -I -B upstream/rebuild.py --raw-root "$FDA_RAW" --out "$WORK/rebuilt"
bash reproduce.sh "$WORK/results" "$WORK/rebuilt"
"$PYTHON" -B code/prior_models.py --rebuilt "$WORK/rebuilt" --out "$WORK/earlier"
```

The archive workflow handles version selection, deletion lists, ASCII/XML linkage, qualifying drug rows, indication and formulation definitions. It recomputes the report-level comparisons, expands eligibility checks, examines coding and treatment fields, and renders historical versions of Figures S7–S8 in the separate `figures/` folder. Use `plots/figures/` in the results directory for the current panels. The last command runs earlier descriptive, disproportionality and Bayesian models. The original authors’ private database and historical submission are unnecessary. Checks that explicitly compare against private historical outputs are outside this route. Keep the reconstructed project, caches and all case-level outputs private.

## What the files contain

- [Analysis definitions and interpretation](METHODS.md) links scripts, study tables and figure sources.
- [Validation](VALIDATION.md) distinguishes the archived full rebuild from tests performed on this distribution.
- [Source attribution](THIRD_PARTY.md) covers FDA archives, trial results, terminology and external software. No raw patient reports, private database, manuscript, correspondence, third-party PDFs or complete terminology dictionary are supplied.
- [CITATION.cff](CITATION.cff) and `.zenodo.json` provide matching software metadata. Cite the version that you use.
- The [MIT license](LICENSE) applies to the authors’ original code.
