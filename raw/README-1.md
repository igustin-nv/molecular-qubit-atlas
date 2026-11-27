# Vanadyl molecular qubits: figure source and data

This repository reproduces the six article figures and eight supplementary figures from the reported simulation results. It includes the processed data and structures used in the paper.

## Build the figures

Tested with Python 3.12.14. From the repository root, run:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python figures/source/make_figures.py
```

The script writes PDF, PNG and editable SVG files into `figures/`. To rebuild one figure, pass its target name from the table below. For example, `python figures/source/make_figures.py candidates` rebuilds Fig. 5. Font availability can affect layout slightly across systems.

| Figure | Build target | Figure | Build target |
|---|---|---|---|
| 1 | system | S1 | seed |
| 2 | rounds | S2 | series |
| 3 | contacts | S3 | network |
| 4 | iodine | S4 | decisions |
| 5 | candidates | S5 | screen |
| 6 | pairs | S6 | models |
| | | S7 | sampling |
| | | S8 | communication |

## Data and records

- `data/t1_vs_sigma.csv` gives calculated lifetimes in microseconds and ratios to the parent at 300 K and 0.345 T. The pair broadening is in cm⁻¹. Use `dense` for the matched-grid comparisons and `gamma` for zone-centre results.
- The other tables in `data/` cover structural and electronic descriptors, packing screens, convergence checks, and phonon-pair and electronic-pathway contributions. `data/agent_communication/` contains activity summaries and selected exchanges.
- `structures/` contains relaxed crystals (CIF and extended XYZ), molecular and embedded-cluster geometries, and fold-scan coordinates.
- `methods/` contains campaign accounting, validation summaries, the powder-average definition and a geometry-check script. The corresponding campaign history is supplied as HTML and PDF.
- `preregistration/` contains the original iodine forecast, campaign ledger extract and validator receipt. Paths in these historical records refer to the original campaign filesystem.

The build starts from processed results. Computing lifetimes anew requires the campaign rate code, force constants and electronic-coupling inputs, which are outside this figure release.

## Reading the campaign records

In [the validation table](methods/validation_controls.csv), the measurement temperature refers to the experiment. The calculated log ratio uses the two lifetimes shown in the row. For the parent this gives log₁₀(1.76/3.37) = −0.282. The separate campaign-reported error field preserves the earlier summary, whose parent entry of −0.259 cannot be reconstructed from the displayed pair. Table S1 gives the benchmark conditions. For CuOEP the archive contains a series summary without the individual calculated lifetimes.
