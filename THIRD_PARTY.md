# Sources and rights

The [MIT license](LICENSE) applies to the authors’ original software. All third-party content retains its applicable rights and terms. The software license does not grant rights in third-party materials, external archives, medical terminology, fonts, publications, trial results or aggregate data. Cite original sources when reporting analyses. We distribute no external software binaries or wheels.

## Data and terminology

- **US FDA**. AEMS/FAERS quarterly ASCII and XML files, 2026 Q2 and Q3. The source URLs and frozen digests are in [the input inventory](upstream/fda_archives.tsv). Users obtain these files separately. The archive contains only study-level tabulations and aggregate inputs for the public replay. Do not distribute reconstructed case trees or linkage caches.
- **MedDRA®**. The terminology was developed under the auspices of the International Council for Harmonisation of Technical Requirements for Pharmaceuticals for Human Use (ICH). ICH holds the registered MedDRA trademark. The code uses selected reported terms to document analysis definitions. No terminology database, hierarchy or license to redistribute terminology is included. In the full-scan input only six study outcomes remain named. Other term labels are nonsemantic codes. See [MSSO data sharing guidance](https://files.meddra.org/www/Website%20Files/Welcome%20Pages/001418%20Statement%20on%20MedDRA%20Data%20Sharing.pdf).
- **ACHIEVE-3**. Trial results remain attributable to the investigators and reporting entities. See [trial provenance](CLINICAL_SOURCES.md). No journal article files, slide images or registry record dumps are included.
- Drug and product names identify the comparisons. The product dictionaries provide source references. There is no endorsement by FDA, the trial sponsor or the named organizations.

## External programs

The aggregate workflow uses Python, NumPy, pandas, SciPy, patsy and statsmodels. The reconstruction also uses SQLite, lxml, PyYAML and the packages in [the pinned dependency list](upstream/requirements.lock). The [historical dependency inventory](upstream/dependency_inventory.tsv) records versions and build metadata, with abbreviated license fields. Refer to the complete terms for the exact versions installed.

The current four main figures and eight supplementary figures use the Python standard library. SVGs reference system fonts. The historical plotting workflow uses Matplotlib, Pillow, fontTools, Liberation Sans and, for certain historical figures, [PyMuPDF](https://pymupdf.readthedocs.io/en/latest/about.html#license-and-copyright). PyMuPDF has separate AGPL/commercial licensing terms. It is not bundled. Optional tools include Poppler and R. Obtain third-party dependencies independently and review their terms before distribution.
