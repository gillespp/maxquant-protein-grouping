# Changelog

All notable changes to this program are recorded here. Version numbers follow semantic versioning (major.minor.patch).

## [1.0.1] – 2026-12-14

Metadata only; the program is unchanged from 1.0.0.

- Added the Zenodo DOI to `CITATION.cff` and replaced the placeholder DOI badge in `README.md` with the one issued for the first release.
- The concept DOI (10.5281/zenodo.25205861) is used in the citation metadata and the badge, so that it always resolves to the newest version. The release archived for the tectorial membrane study is 1.0.0, whose version DOI is 10.5281/zenodo.25205862.

## [1.0.0] – 2026-12-14

First public release, archived on Zenodo. The computation is unchanged from the laboratory version used for the combined MaxQuant 1.6.17.0 search of 17 November 2026 (epiphycan / tectorial membrane study); its output was checked to be identical (18 November 2026: the four output files were byte-for-byte identical to those of the laboratory version).

Changes from the laboratory version:

- Renamed the notebook from "MaxQuant 1.5.1.2 peptide counts" to "MaxQuant protein-group consolidation (Mathematica)". The old name referred to an earlier MaxQuant version, not to the program's version.
- Replaced absolute file paths with paths relative to the notebook's folder (`basedirectory` for input and output, `referencedirectory` for reference tables).
- Collected the user settings (input file name, shared-evidence threshold, input and reference folders) in the "User entries" section.
- Split the main input cell into nine steps plus the optional symbol-update step, each with a section heading and explanatory text, and added comments on the decision rules. Apart from the file paths, the code is unchanged (checked by comparing the code with comments and white space removed).
- Removed saved outputs and editing history from the notebook.
- Step 10 (optional symbol update) for mouse now reads an Ensembl 104 BioMart export ("Ensembl mouse v104.csv") instead of the Ensembl 77 table, removing the [Source:…] tag from descriptions and putting gene names in uppercase.
- Reference tables for mouse updated to Ensembl 104 (GRCm39).
- Added a run-time report: the notebook records the start time in step 1 and prints the time taken at the end of step 9.
- Added a plain-text (.wl) copy of the notebook, mouse reference tables (tables for other species are no longer distributed; users add their own), an example dataset (2014 pilot tectorial membrane search, with its MaxQuant parameter files and the expected output), a README, citation metadata, an MIT license, and this changelog.

## Laboratory versions (before public release)

The program was developed in the Barr-Gillespie laboratory and used, in successive versions, for hair-bundle and inner-ear proteomics; the method was described in Krey et al. (2017).
