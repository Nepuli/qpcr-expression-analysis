# RT-qPCR Expression Analysis

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25085802.svg)](https://doi.org/10.5281/zenodo.25085802)

A Python-based workflow for RT-qPCR data processing, quality control, relative gene expression analysis and scientific visualisation in human microglial (HMC3) and retinal mixed-cell culture models.

The workflow compares pooled-control normalisation with quality-controlled, run-matched normalisation. It was developed for the analysis of cytokine expression following oxidative stress, inflammatory stimulation and complement-associated treatment.

## Features

- Automated processing of Cq exports and Excel workbooks
- Technical replicate quality control
- Reference gene normalisation
- Relative gene expression analysis using the ΔΔCq method
- Comparison of unfiltered and quality-controlled measurements
- Visualisation of individual biological runs
- Export of publication-quality figures and quality-control audit tables

## Installation

Install the required Python dependencies:

```bash
python -m pip install -r requirements.txt
```

## Usage

The analysis can be executed interactively using a graphical file selection dialogue:

```bash
python qpcr_analysis.py
```

Interactive execution requires Tkinter.

Alternatively, input files and the output directory can be specified directly via the command line:

```bash
python qpcr_analysis.py \
    --hmc3 HMC3_R1.csv HMC3_R2.csv HMC3_R3.csv \
    --retina Retina_R1.csv Retina_R2.csv Retina_R3.csv \
    --out results
```

One Excel workbook per cell culture model may also be supplied.

## Input data

### CSV files

Input CSV files must be semicolon-separated, UTF-8 encoded and contain the columns `Well` and `Cq`.

Filenames must include the corresponding biological run identifier (`R1`, `R2` or `R3`), followed by a word boundary.

The expected plate layout is:

| Plate row | Gene |
|---|---|
| A | IL6 |
| B | IL1B |
| C | TNF |
| D | GAPDH |
| E | ACTB |

Adjacent column pairs represent technical duplicates for the following experimental conditions:

| Columns | Condition |
|---|---|
| 1–2 | Control |
| 3–4 | iC3b |
| 5–6 | H2O2 |
| 7–8 | LPS |
| 9–10 | H2O2 + iC3b |
| 11–12 | LPS + iC3b |

### Excel workbooks

Excel workbooks (`.xlsx`) must contain separate worksheets for each biological run, named `Run 1`, `Run 2` and `Run 3`. Alternative naming conventions such as `Run1` and `Run_1` are also supported.

Required columns:

- Primer
- Condition
- Ct well 1
- Ct well 2

Each cell culture model must contain exactly 90 unique run–gene–condition combinations.

## Analysis methodology

Relative gene expression is calculated using GAPDH and ACTB as reference genes.

The normalised Cq value is calculated as:

$$
\Delta C_q = C_{q,\mathrm{target}} -
\overline{C}_{q,\mathrm{reference}}
$$

Relative expression is determined using the ΔΔCq method:

$$
\Delta\Delta C_q =
\Delta C_{q,\mathrm{sample}} -
\Delta C_{q,\mathrm{control}}
$$

Results are expressed as log2 fold changes:

$$
\log_2(\mathrm{FC}) = -\Delta\Delta C_q
$$

Interpretation assumes comparable amplification efficiencies.

Two analysis approaches are implemented:

| Parameter | Original analysis | Quality-controlled analysis |
|---|---|---|
| Technical replicates | Available measurements | Both replicates required |
| Reference genes | Available reference genes | Both reference genes required |
| Control calibrator | Pooled control | Run-matched control |
| Quality-control filtering | No | Yes |

## Quality control

Technical duplicates are retained in the quality-controlled analysis when:

- Both Cq values are greater than zero and do not exceed 35.
- The absolute difference between technical duplicates does not exceed one amplification cycle.

Additional experiment-specific exclusion criteria are implemented:

| Model | Run | Exclusion criterion |
|---|---|---|
| HMC3 | 1 | Invalid control reference gene measurements |
| HMC3 | 2 | GAPDH under LPS + iC3b: multiple melting peaks in well D12 |
| HMC3 | 2 | Unresolved IL6 and IL1B primer identity |
| Retinal mixed culture | All | Cytokine amplification specificity not established |

The `RUN2_PRIMER_SWAP_CONFIRMED` parameter controls the reassignment of IL6 and IL1B in HMC3 run 2. If enabled, the corresponding measurement associated with multiple melting peaks in well B12 is additionally excluded.

This parameter defaults to `False` and should only be modified following verification of the original experimental records.

All quality-control decisions are recorded in the exported audit table.

## Output files

| Output | Description |
|---|---|
| `QC_audit.csv` | Original and quality-controlled Cq values, gene assignments and exclusion records |
| `Figure_data.csv` | Normalised expression values and quality-control annotations |
| `Figure_11_HMC3` | Comparison of original and quality-controlled HMC3 expression data |
| `Figure_12_Retina` | Visualisation of apparent retinal cytokine expression changes |

Figures are exported in PNG, PDF and SVG formats. Raster figures are generated at 600 dpi.

## Scope and limitations

The workflow was developed for a defined experimental design and incorporates experiment-specific quality-control criteria. These criteria should not be interpreted as universal RT-qPCR quality-control recommendations.

Retinal cytokine measurements are excluded from the quality-controlled expression analysis because amplification specificity was not established. Unfiltered retinal results represent apparent fold changes and should not be interpreted as validated quantitative gene expression.

The workflow has been tested using synthetic input data. Validation against the original experimental dataset remains pending.

The software supports the reproduction of Figures 11 and 12 of the associated master's thesis.

## Authors and contributors

**Nathalie Zgoda**  
Original software development  
University of Tübingen, Germany  
ORCID: [0009-0009-5785-8159](https://orcid.org/0009-0009-5785-8159)

**Irene Fernández Miguélez**  
Software adaptation for the master's thesis (contributor)

## Citation

When using this software, please cite:

Zgoda, N. (2026). RT-qPCR expression analysis and visualisation (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25085803

Machine-readable citation metadata are provided in [CITATION.cff](CITATION.cff).

## Licence

This software is licensed under the MIT Licence. See [LICENSE](LICENSE) for details.
