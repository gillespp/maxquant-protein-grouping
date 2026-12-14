# MaxQuant protein-group consolidation (Mathematica)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25205861.svg)](https://doi.org/10.5281/zenodo.25205861)

A Wolfram Language (Mathematica) notebook that takes the `proteinGroups.txt` output of [MaxQuant](https://www.maxquant.org) and produces a cleaned, annotated protein table for relative iBAQ (riBAQ) analysis. It

1. assigns each MaxQuant protein group a best protein, description, and gene symbol;
2. removes contaminants;
3. finds protein groups that share peptide evidence; and
4. consolidates groups that share more than a set fraction of their evidence into a single "family" entry, summing their peptide counts and iBAQ values.

The approach was first described in Krey et al. (2017) and has been used in the Barr-Gillespie laboratory's hair-cell and inner-ear proteomics papers. This release is the version used for a study of the mouse tectorial membrane and epiphycan (manuscript in preparation), in which it processed a combined MaxQuant 1.6.17.0 search of mouse tectorial membrane and spiral limbus samples.

## Requirements

- Mathematica / Wolfram Language, version 9 or later. The laboratory version of the program has been used with versions 9 through 15; this release was tested with version 15.0 on macOS.
- No additional packages.
- Wolfram Player can display the notebook but cannot run it.

## Repository contents

| Path | Contents |
|---|---|
| `notebook/MaxQuant protein-group consolidation (Mathematica).nb` | The program |
| `notebook/MaxQuant protein-group consolidation (Mathematica).wl` | The same program as a plain-text Wolfram Language package, readable on GitHub |
| `reference/` | Mouse annotation and contaminant tables and the Ensembl table used by step 10 (see "Reference tables" below) |
| `example/input/` | Example MaxQuant output (2014 pilot tectorial membrane experiment) |
| `example/expected_output/` | Output produced from the example input |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `CHANGELOG.md` | Version history |
| `LICENSE` | MIT License |

## Inputs

1. **MaxQuant `proteinGroups.txt`** (tab-separated). The program reads these columns by name (case-insensitive): `id`, `Protein IDs`, `Majority protein IDs`, `Evidence IDs`, `Mol. weight [kDa]`, every column whose name begins with `Unique peptides ` (one per experiment), and every column whose name begins with `iBAQ` (`iBAQ peptides`, `iBAQ`, and one per experiment). MaxQuant must therefore be run with iBAQ enabled. Protein identifiers are expected to be Ensembl protein IDs without version suffixes (e.g., ENSMUSP00000028410, not ENSMUSP00000028410.4); remove the suffixes from the FASTA headers or with MaxQuant's identifier parse rule.
2. **Reference tables** in the `reference/` folder, chosen by species (see "Reference tables" below):
   - `_1_<species>_abbreviations.csv`: three columns, no header: protein identifier, protein description, gene symbol.
   - `_2_<species>_contaminants.csv`: one protein identifier per line; groups whose best protein is listed here are removed.
   - For the optional symbol-update step (step 10), mouse only: `Ensembl mouse v104.csv`, an Ensembl BioMart export with the columns Gene stable ID, Transcript stable ID, Protein stable ID, Gene description, and Gene name.

## Reference tables

Only mouse tables are included. They are the tables used in the Barr-Gillespie laboratory's analyses and are provided so that the example runs and so that the format is clear. **Users should build their own tables** from the same Ensembl release as the FASTA file used for their MaxQuant search, and should curate their own contaminant lists; identifiers that are not in the abbreviation table receive "None" as description and symbol.

| File | Contents |
|---|---|
| `_1_mouse_abbreviations.csv` | Built from an Ensembl release 104 (GRCm39) BioMart export: every Ensembl protein ID, its gene description (without the "[Source:…]" tag), and its gene symbol in uppercase (the gene ID where there is no symbol). Hand-made entries are added for protein families (e.g., `ACT`, `GNA`), for sequences added to the FASTA file (actin variants, espin, and XIRP2 isoforms), and for MaxQuant contaminant (`CON__…`) and reversed (`REV__…`) identifiers. Some hand-made entries keep older gene symbols. |
| `_2_mouse_contaminants.csv` | Ensembl 104 protein IDs treated as contaminants: keratins, trypsins, hemoglobins, albumin, and a few other proteins. |
| `_2_mouse_contaminants annotated.csv` | The same IDs with symbols and descriptions, for reference; not read by the program. |
| `Ensembl mouse v104.csv` | The Ensembl 104 BioMart export from which the abbreviation table was built; read by step 10. |
| `Added sequences (for Ensembl 104 mouse FASTA).fa` | The 17 sequences added to the Ensembl FASTA for the example search (actin variants, espin, and XIRP2 isoforms); not read by the program. |

Format of the tables: comma-separated, UTF-8, no header row (except the BioMart export).

**Other species.** The notebook detects the species from the best-protein identifiers (step 2): if more than half begin with `ENSMUSP`, `ENSGALP`, or `ENSP000`, the species is set to mouse, chicken, or human, and the tables `_1_<species>_abbreviations.csv` and `_2_<species>_contaminants.csv` are loaded. To use another species, add its two tables to `reference/` and, if its prefix is not one of these, a line for it in the species test in step 2; to use step 10, add a branch for the species' Ensembl table in step 10.

## User settings

Set these in the "User entries" section at the top of the notebook:

| Variable | Default | Meaning |
|---|---|---|
| `inputname` | `"proteinGroups 2014 TM pilot 2026-11-18a.txt"` (the example) | Name of the MaxQuant file (`.txt` or `.xls`) |
| `sharedpeptidepercentage` | `20` | Threshold (%) of shared evidence above which two protein groups are merged |
| `basedirectory` | `example/input/` (relative to the notebook) | Folder containing the input file; outputs are written here |
| `referencedirectory` | `reference/` (relative to the notebook) | Folder containing the abbreviation, contaminant, and Ensembl tables |

Species is detected automatically from the identifiers (see "Other species" above).

## Method

The steps below match the numbered sections of the notebook.

1. **Read the MaxQuant file.** For each protein group the program keeps the MaxQuant `id`, `Protein IDs`, `Majority protein IDs`, `Evidence IDs`, and molecular mass (converted from kDa to Da).
2. **Best protein, species, description, and symbol.** The best protein identifier is the first entry in `Majority protein IDs`. The species is detected from the identifiers, and the species tables are loaded. The best protein's description and gene symbol are taken from the abbreviation table; identifiers not in the table receive "None". Reversed (decoy) entries, whose identifiers begin with `REV`, are labeled "REVERSED".
3. **Peptide and iBAQ columns.** The per-experiment unique-peptide counts and all iBAQ columns are added.
4. **Sort and remove contaminants.** Rows are sorted by total iBAQ, highest first. Groups whose best protein is in the contaminant table, or begins with `CON`, are removed. Reversed entries are kept (they are removed downstream, before riBAQ is calculated) so that decoy statistics can be inspected.
5. **Symbols for all proteins in a group.** Each identifier in `Protein IDs` is looked up in the abbreviation table, and the unique symbols are listed in a new `Protein symbols` column. Identifiers without an entry are written to `_0_SYMBOLS_TO_ADD.csv`.
6. **Groups that share evidence.** For every pair of protein groups, the program compares their `Evidence IDs`. These are MaxQuant evidence records: each identified peptide feature in each raw file, so that different charge states, modified forms, and runs of the same peptide count separately (and, if match between runs is on, features transferred between runs are included). Two lists are recorded for each group: all groups sharing any evidence, and groups whose shared evidence exceeds the threshold. The shared fraction is the number of evidence IDs the two groups have in common divided by the number in either group (intersection over union). The output columns keep the names used by earlier versions, `Redundant groups sharing any peptides` and `Redundant groups sharing >20% peptides`, although the comparison is of evidence records rather than of distinct peptide sequences.
7. **Consolidate families.** Only groups linked to at least one other group by the threshold criterion are considered. They are taken in order of decreasing iBAQ, and each one absorbs every lower-ranked group whose list of linked groups overlaps its own list, which grows as groups are absorbed. Because each pair is compared only once, in this order, a group that is connected to a family only through a group absorbed later in the pass can remain in a separate family. Families therefore depend on the iBAQ order and are not guaranteed to include every chain of overlapping groups.
8. **Write family rows.** The highest-iBAQ member of each family becomes the family's row. Its `MaxQuant ID`, `Protein IDs`, and `Protein symbols` list all members (best symbol first); its best protein identifier gets the suffix `_family`, and its description becomes `Family {…}`. Unique-peptide counts and all iBAQ values (including the per-experiment iBAQ columns) of the members are summed into this row, and the other members' rows are removed.
9. **Save the output files** (see "Outputs"), and print the run time of steps 1–9.
10. **Optional: look up new descriptions and symbols** for the identifiers in `_0_SYMBOLS_TO_ADD.csv`, in the Ensembl BioMart export (mouse), and write them to `_0_SYMBOLS_TO_ADD_NEW_ABBRV.csv` in the abbreviation-table format.

## Outputs

Files are written to the base directory, named after the input file:

| File | Contents |
|---|---|
| `<input>_3_FINAL.csv` | Final protein table (one row per protein group or family): MaxQuant ID, Protein IDs, Protein symbols, Majority protein IDs, Redundant groups sharing any peptides, Redundant groups sharing >20% peptides, Molecular mass, Best protein identifier, Best protein description, Best protein symbol, unique peptides per experiment, iBAQ peptides, iBAQ, and iBAQ per experiment |
| `<input>_1_GROUPS.csv` | Families: best protein MaxQuant ID, symbol, and Ensembl ID; all MaxQuant IDs, Ensembl IDs, and symbols in the family |
| `<input>_2_EVIDENCE.csv` | MaxQuant ID and Evidence IDs for each final row |
| `<input>_0_SYMBOLS_TO_ADD.csv` | Protein identifiers with no entry in the abbreviation table |
| `<input>_0_SYMBOLS_TO_ADD_NEW_ABBRV.csv` | (step 10, optional) The same identifiers with descriptions and symbols looked up in the Ensembl table, for adding to the abbreviation table |

riBAQ is not calculated by the program. In our analyses, riBAQ for each experiment is the iBAQ of a protein divided by the summed iBAQ of all non-reversed, non-contaminant rows in `_3_FINAL.csv`.

## How to run

1. Put the MaxQuant `proteinGroups.txt` file in the input folder and the reference tables in `reference/`, or change `basedirectory` and `referencedirectory` in the user entries.
2. Open the notebook and set the user entries.
3. Evaluate steps 1–9 (Evaluation › Evaluate Notebook, or select the cells and press Shift+Enter; in the `.wl` file, use Run All Code). Progress messages report each step, and the run time is printed at the end of step 9. Run time grows with the square of the number of protein groups (about 40 seconds for the example's 573 protein groups on a Mac).
4. Optional: if `_0_SYMBOLS_TO_ADD.csv` is not empty, run step 10 to produce `_0_SYMBOLS_TO_ADD_NEW_ABBRV.csv`, add the new entries to the abbreviation table, and rerun steps 1–9.

## Example

`example/input/proteinGroups 2014 TM pilot 2026-11-18a.txt` is the `proteinGroups.txt` file from a MaxQuant 1.6.17.0 search of the 2014 pilot experiment: mouse tectorial membrane cut into apical, mid, and basal regions, one sample each (experiments `Pilot_apicalTM`, `Pilot_mid_TM`, and `Pilot_basal_TM`). The search used the Ensembl 104 mouse protein FASTA (GRCm39; `Mus_musculus.GRCm39.pep.all.fa.gz` from https://ftp.ensembl.org/pub/release-104/fasta/mus_musculus/pep/), with the version suffixes removed from the identifiers (e.g., `>ENSMUSP00000028410.4` became `>ENSMUSP00000028410`) and the sequences in `reference/Added sequences (for Ensembl 104 mouse FASTA).fa` appended, plus MaxQuant's contaminants; iBAQ was enabled. The MaxQuant settings are recorded in `example/input/mqpar.xml` (the parameter file, which can be loaded into MaxQuant; its file paths refer to the original search computer) and `example/input/parameters.txt`. Key settings: MaxQuant 1.6.17.0; Trypsin/P with up to 2 missed cleavages; fixed Carbamidomethyl (C); variable Oxidation (M), Acetyl (Protein N-term), and Hydroxyproline (up to 5 per peptide); first-search and main-search precursor tolerances 20 and 4.5 ppm, MS/MS tolerance 20 ppm; PSM and protein FDR 1% (decoy mode "revert"); minimum peptide length 7; the default identifier rule `>([^\s]*)`; each region a separate experiment (`Pilot_apicalTM`, `Pilot_mid_TM`, and `Pilot_basal_TM` for raw files TM-APEX, TM-MID, and TM-BASE); all three variable modifications used in protein quantification, with "Discard unmodified counterpart peptides" off; razor peptides used for quantification; iBAQ with log fit; match between runs on (matching window 0.7 min, alignment window 20 min).

The notebook's `inputname` is set to this file, so evaluating steps 1–9 of the notebook as distributed reproduces the files in `example/expected_output/` exactly: 511 final rows (including 8 reversed entries and 11 families), with every best protein annotated, so `_0_SYMBOLS_TO_ADD.csv` is empty.

## Citation

If you use this program, please cite:

- J. F. Krey, P. A. Wilmarth, L. L. David, P. G. Barr-Gillespie, Analysis of the proteome of hair-cell stereocilia by mass spectrometry. *Methods Enzymol.* 585, 329–354 (2017). https://doi.org/10.1016/bs.mie.2016.09.023
- This software: P. G. Barr-Gillespie, MaxQuant protein-group consolidation (Mathematica). Zenodo. https://doi.org/10.5281/zenodo.25205861 (all versions). The version used for the tectorial membrane study is 1.0.0, https://doi.org/10.5281/zenodo.25205862.

## License

Released under the MIT License; see `LICENSE`. The license covers the code, the reference tables, and the example data in this repository.

## Contact

Peter G. Barr-Gillespie, Oregon Hearing Research Center and Vollum Institute, Oregon Health & Science University, Portland, OR, USA. gillespp@ohsu.edu. Questions and bug reports can also be posted as GitHub issues.
