# Figure 8 · Knot distributions

Open `reco_dynamics.nb` in Mathematica. Keep both data files beside the notebook. In a new input cell, evaluate `SetDirectory[NotebookDirectory[]]` before running the notebook cells in order. The notebook uses the `ErrorBarPlots` package and exports four individual plots and the combined figure `knotall.png` in the working directory.

The notebook evaluates the model using saved parameters. It does not rerun the global fit. The notebook variables `k0` and `tau` correspond to κ = 0.6 min⁻¹ and τκ = 2.5 in the manuscript. The physical relaxation time is 2.5 / 0.6 ≈ 4.2 min.

## Experimental data

Both tab-separated files have six columns in this order — time (min), 3.1, 5.1, 7.1, 9.1 and 11.1. Values are fractions, not percentages.

- `knot_data.dat` contains mean knot fractions.
- `knot_data_error.dat` contains standard deviations calculated with Excel’s `STDEV.P`.

The files correspond to [Figure8_raw_data.xlsx](../../Experimental_data/Figure_8/Figure8_raw_data.xlsx), Sheet1, ranges A68:F73 and A80:F85, respectively, rounded to six decimal places. At 1 min, two of the four entries for each knot type were recorded as zero across all five types, so the mean fractions sum to 0.5. The 1-min point is shown in the figure. The reported fit used 3–30 min.
