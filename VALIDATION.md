# Validation record

## Distribution tests

We extracted the two distribution archives separately and ran the aggregate workflow on each. Both reproduced the aggregate estimates, trial comparisons and twelve reference SVGs.

The aggregate replay was tested on Linux with Python 3.12.16, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, statsmodels 0.14.6 and patsy 1.0.2. Run the commands in the [README](README.md) to repeat the checks.

| Test | Expected result |
| --- | --- |
| Source module inventory | 44 matched digests |
| Synthetic formulation rules | 66 passed |
| Aggregate study tables | 5,274 rows, 4,855 estimable, 419 unavailable |
| Original stratified comparisons | 96 reproduced including intervals |
| Alternative fits | 432 subset and 44 time fits, 192 cumulative cell rows, 38 crude contrasts |
| Full scan | 38,661 term-by-comparison rows, all grouped numeric records unchanged after recoding |
| Multiplicity | 632,174 checks across archived families, 49 adjustments, zero discrepancies |
| Trial analysis | 12 Figure 4 comparisons with 72 matched statistics and 16 source-specific symptom comparisons |
| Current figures | All 12 SVGs matched the supplied reference files. Figure 3 has 22 contrasts and Figure 4 has 12 |
| Plot checks | 320 plotted records, 168 intervals, 13 intervals including 1 and 16 additional source checks |

Trial contrasts were recomputed from affected participant counts. Under the same log-Wald method, only the nausea comparison at 36 mg versus 14 mg changed interval status between the two definitions. The published TEAE interval includes 1. The registry nonserious interval excludes 1. These tests establish numerical consistency and cannot establish clinical validity.

## Earlier reconstruction tests

The [source reconstruction report](upstream/CLEAN_TEST.md) and [step records](upstream/clean_test/) describe the separate, earlier full test of the four FDA archives on macOS. A logical comparison matched all 13 analytical tables. SQLite file digests differed. The [historical raw model checks](historical_raw_replay.tsv) and [historical environment checks](clean_release.tsv) record the authors’ earlier runs. Their output digests pertain to those runs, before terminology recoding, metadata updates and packaging. They are not current package checksums. Use SHA256SUMS for the files in this version. The Linux distribution test did not repeat the raw-archive reconstruction.

Historical plots depend on local fonts, operating system and external programs. Bitwise identity of regenerated figures is not assumed. The aggregate inputs cannot verify report-level eligibility or remove reporting bias. Repeating the same analysis on overlapping reports does not constitute external replication.
