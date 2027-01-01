# FDA archive reconstruction for the orforglipron reporting study

The archive workflow starts with four local FDA quarterly ZIP files. A separate aggregate replay uses distributed counts and is independent of this workflow. Both reproduce exploratory reporting analyses. All operations are local. The private working directory contains report records and should stay out of any release.

## Inputs and environment

Keep the four files under a directory containing the subdirectories `ascii/` and `xml/`. The expected filenames, sizes, SHA-256 digests and original FDA URLs are in `fda_archives.tsv`. Verify them against the frozen 2026 Q2 and Q3 snapshots. The program copies each ZIP into a newly created output directory, checks its SHA-256 and tests ZIP integrity. It opens no network connection.

The verified environment was CPython 3.13.2 on macOS x86_64 with SQLite 3.45.3 and pip 24.3.1. `requirements.lock` pins package versions. `requirements-macos-x86_64.lock` also pins hashes for the wheel files used locally. Use a matching interpreter and an existing wheel directory. The package includes a dependency inventory with filenames and checksums.

```sh
python3.13 -m venv r6-venv
r6-venv/bin/python -I -m pip install --no-index --find-links "$WHEELS" \
  --require-hashes -r requirements-macos-x86_64.lock
r6-venv/bin/python -I -m pip check
r6-venv/bin/python -I -B check_dictionary.py
r6-venv/bin/python -I -B rebuild.py --raw-root "$FDA_RAW" --out "$PRIVATE_PROJECT"
```

On an Apple Silicon host with a universal interpreter and Rosetta, prefix each Python command above with `arch -x86_64`. Use a private output path that does not yet exist. Its parent must exist. The four archived inputs, SQLite files, temporary tables and linkage caches require at least 1.2 GB of disk space, plus the environment and additional analyses. Use Python with assertions enabled. The script uses one numerical thread and a fixed Python hash seed for child processes. A partially completed run remains available for diagnosis. Use a new output name to rerun.

## Record construction

1. `STAGE1_ANALYSIS/scripts/01_parse_and_clean.py` checks headers and record widths, ranks DEMO rows by descending CASEVERSION, FDA_DT, numeric PRIMARYID and archive quarter within CASEID, and uses the union of both deletion lists. It retains valid first FDA receipt dates from 1 April through 30 September 2026. It links child rows by selected archive, PRIMARYID and CASEID. Matching uses NFKC normalization, uppercase alphanumeric tokens and whole-token aliases in DRUGNAME and PROD_AI. The frozen dictionary and salt exclusions are in `STAGE1_ANALYSIS/config`. The reaction table retains one record per report and exact normalized PT.
2. `02_link_reporttype.py` streams XML with network and external entity resolution disabled. Its join uses archive, case and version plus concordant first and latest receipt dates. Unresolved source types are kept separate. The active cohorts require spontaneous report type 1.
3. `STAGE4_TARGETED_REVISION/code/fields_xml.py` checks unique primary-source qualifications and drug-node linkage. `fields_ascii.py` reads the matching PS drug records again and checks raw identities, semaglutide salt terms and formulation evidence. The rule table in `formulation_dictionary.tsv` lists approved code and text matches. Only a unique suspected XML drug node with no same-molecule ASCII SS can supply XML evidence. Specific Rybelsus wording is a labeled oral-product rule. Ozempic and Wegovy alone are insufficient for route classification. Combined evidence produces oral, injection, uncertain or conflicting categories.
4. `analysis_code/formulation_composition.py` reconciles the full raw PS drug-row multisets and classification signatures. Formulation membership applies to the semaglutide comparator. The target remains eligible independently of its route. `stage5_core.py` defines pairwise exclusions for any-role co-mentions, own-PS-sequence weight-management links and first-receipt quarter. Corrected reporter strata combine HP with known healthcare professionals. The use of the five exact weight-management terms excludes weight-decreased-only reports.
5. `verify_cohorts.py` reconstructs all original, targeted and cumulative cells from the new database and formulation classifications. It compares 96 MH reporting odds ratios with Robins–Breslow–Greenland intervals, 768 stratified rows, 15 support fields per estimate and 72 BH-adjusted probabilities. Results and a per-estimate audit are in `rebuild_qa/`. The command also checks the 3,047 target reports, counts for nausea and constipation and their intersection, all four full and weight-management pairs and the complete formulation distribution.

## Working tree and provenance

Use the private output root as the value of `--project-root` for downstream revision analyses. The three preserved model interfaces are `load_cohorts`, `read_route` and `fit` in `stage5_targeted_supplement/run_20261120_132031/analysis_code/stage5_core.py`. The historical Stage 2 estimator, Stage 3 case-feature helpers and Stage 4 core functions are available under their original relative paths. The historical standalone programs may have additional dependencies on prior outputs. The documented entry point uses only the four archives, declared software and included aggregate verification tables.

`source_modules.tsv` records original and candidate file fingerprints. The archive validator now requires four FDA archives. The label PDF and the openFDA field-definition YAML served as historical reference documents and supply no rows to this reconstruction. The formulation script reads the small S27 and S47 aggregate extracts from JEI R5. S3 and S30 aggregate extracts support legacy comparisons. No manuscript or historical submission archive is needed. The raw parsers, drug matcher, XML linkage, formulation evidence, cohort membership and fitted models retain the original code.

`compare_databases.py` optionally compares a separate, locally held frozen project against the rebuilt project. It streams all columns of 13 study tables in deterministic row order and compares both private caches. It writes aggregate counts and mismatch totals only. The separately held frozen archive is unnecessary for ordinary reconstruction.

```sh
r6-venv/bin/python -I -B compare_databases.py --frozen-root "$FROZEN_PROJECT" \
  --rebuilt-root "$PRIVATE_PROJECT" --out "$PRIVATE_PROJECT/rebuild_qa/database_comparison.tsv"
```

The original SQLite file contains query-planner statistics. Physical byte identity can differ even when all study records agree. The tested database difference, cohort reconciliation and clean-environment checks are documented in `CLEAN_TEST.md`. Keep both versions distinct. An entry point locked to the original database SHA-256 requires the original archive.
