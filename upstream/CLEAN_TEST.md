# Clean-environment archive reconstruction

Tested on 30 December 2026 in a new macOS x86_64 virtual environment with CPython 3.13.2, SQLite 3.45.3 and pip 24.3.1. User site packages were disabled. The 21 dependencies were installed offline from local wheels with the listed version and SHA-256 constraints. The installer reported no broken requirements. The test tree started empty. Four FDA archives were the only report-level inputs. The original SQLite database and the two original caches were accessed only after reconstruction for the equality audit.

The executable steps were `check_dictionary.py`, `rebuild.py --raw-root <archive-directory> --out <new-private-directory>` and `compare_databases.py --frozen-root <original-project> --rebuilt-root <new-private-directory> --out <new-audit-file>`. The first test passed 66 synthetic rule checks. The second command invoked the original parsers, source linkage and route classifier before refitting all 96 reference estimates. The final command compared report values and the two privately held caches. The results in `clean_test/` include the actual step times, aggregated comparisons and per-estimate errors. Local absolute paths in the final verification command were replaced by placeholders.

| Check | Observed |
|---|---|
| Archive reconstruction | 843,863 raw DEMO records, 810,346 latest CASEIDs, 713,466 in-window reports and 582,797 XML type-1 reports |
| Record comparison | 13 study tables with matching column metadata, row counts, individual field values and duplicate multiplicities |
| XML drug fields | 26,304 records matched exactly |
| Semaglutide formulation cache | 23,257 records matched exactly |
| HP and route checks | 112 HP coverage rows, 602 evidence-signature rows and 24 route feasibility rows matched byte for byte |
| Original and targeted results | 96 estimates and both interval bounds, 768 stratum rows, 15 support fields per estimate, 72 BH adjustments. Maximum absolute effect or interval difference was 0. |
| Additional aggregates | Nine original processing and formulation tables were byte identical. Details in `clean_test/aggregate_tables.tsv`. |

The compressed archives were checked against the four original SHA-256 digests. The frozen SQLite database had 165,827 pages of 4,096 bytes and 13 rows of planner statistics in `sqlite_stat1`. The reconstruction had 165,826 pages of the same size and no `sqlite_stat1` table. The reconstructed database has a distinct file hash. The difference in physical layout and query-planner statistics was recorded without changing the historical data or the generated file. Both versions yielded the same contents of all 13 report and linkage tables.

| Object | Frozen SHA-256 | Reconstructed SHA-256 |
|---|---|---|
| SQLite database | cfaeffa988e8f9c3c0c2d3fc92075f756b94ae5990561f6b56adbeb9585d3237 | 78712ea5cfa62d930c63d61901ddb31f93853aa2955bb5fd17915d51ef40d915 |
| XML field cache | 086a7396cc6b698de9860473178eef02f1fef80e48a70ffb4e863c3740bcf857 | 086a7396cc6b698de9860473178eef02f1fef80e48a70ffb4e863c3740bcf857 |
| Formulation cache | a2e4e8b6e52493122867c0ca5f13ba8c65e3ebc0b9d5434ce6db27493ff0ced8 | a2e4e8b6e52493122867c0ca5f13ba8c65e3ebc0b9d5434ce6db27493ff0ced8 |

This test covers reconstruction and the listed reference analyses. The separate aggregate example and additional revision analyses have their own execution records. No installation on other operating systems was tested.
