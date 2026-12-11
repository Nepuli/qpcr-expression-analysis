# RT-qPCR expression analysis

Research software for reproducing thesis Figures 11 and 12 from HMC3 and retinal mixed-culture RT-qPCR measurements. The workflow compares unfiltered, pooled-control normalisation with experiment-specific quality control and run-matched normalisation.

## Installation

```bash
python -m pip install -r requirements.txt
```

## Usage

Run `python qpcr_analysis.py` to select input files and an output directory interactively (requires Tkinter), or use the command line:

```bash
python qpcr_analysis.py --hmc3 HMC3_R1.csv HMC3_R2.csv HMC3_R3.csv --retina Retina_R1.csv Retina_R2.csv Retina_R3.csv --out results
```

Alternatively, supply one Excel workbook per model using the same arguments.

## Input format

CSV: semicolon-separated UTF-8 exports with `Well` and `Cq` columns; filenames must contain R1, R2 or R3 followed by a word boundary. Rows A–E correspond to IL6, IL1B, TNF, GAPDH and ACTB. Adjacent column pairs represent Control, iC3b, H2O2, LPS, H2O2 + iC3b and LPS + iC3b, in that order.

Excel: `.xlsx` workbooks with sheets named Run 1, Run 2 and Run 3 (also accepts Run1 or Run_1), and columns Primer, Condition, Ct well 1 and Ct well 2. Exactly 90 unique run/gene/condition combinations per model are required.

## Analysis

The original analysis averages available technical replicates and reference-gene Cq values and uses a pooled control calibrator. The cleaned analysis requires both technical replicates to have Cq > 0 and <= 35, with an absolute difference <= 1 cycle. Both reference genes are required for cleaned normalisation. Delta Cq is target Cq minus mean reference Cq; log2 fold change is control delta Cq minus sample delta Cq. Interpretation assumes comparable amplification efficiencies.

Experiment-specific exclusions (not general-purpose QC recommendations):

- HMC3 run 1: excluded because control reference measurements are invalid.
- HMC3 run 2: GAPDH under LPS + iC3b excluded because D12 has multiple melting peaks.
- HMC3 run 2: IL6 and IL1B excluded unless primer identity is confirmed. If confirmed, the existing flag swaps the two labels and excludes the affected B12 measurement under LPS + iC3b. The flag defaults to False and must only be changed after checking plate records.
- Retinal target-gene measurements are excluded from cleaned analysis because cytokine specificity was not established. Original retinal plots show apparent fold changes, not validated quantitative expression.

## Outputs

- `QC_audit.csv`: original and cleaned Cq values, gene assignments and QC decisions.
- `Figure_data.csv`: normalised expression values and QC annotations.
- `Figure_11_HMC3` and `Figure_12_Retina`: PNG, PDF and SVG figures.

## Validation and release status

The executable syntax tree matches the supplied thesis script apart from the module docstring. Synthetic input tests are not a substitute for validation against original experimental data. The QC rules are provisional and specific to the original experiment.

## Authorship and contributions

- **Nathalie Zgoda** (University of Tübingen, Germany): original software development. [ORCID](https://orcid.org/0009-0009-5785-8159).
- **Irene Fernández Miguélez**: software adaptation for the master's thesis (contributor).

## Citation

Zgoda, N. (2026). *RT-qPCR expression analysis and visualisation* (Version 1.0.0) [Computer software].

See `CITATION.cff`. Once the release is archived on Zenodo, use its version-specific DOI. No DOI has yet been assigned.

## Licence

MIT (see `LICENSE`). Public release is subject to confirmation of the necessary institutional and contributor rights.
