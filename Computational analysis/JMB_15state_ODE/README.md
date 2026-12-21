# Cre-mediated inversion ODE model

This module contains the 15-state MATLAB model, the historical baseline fitting workflow, and the simulation scripts for Figure 4B–C and Supplementary Figure 7. Figure 4A and Supplementary Figures 5–6 describe the reaction scheme and equations implemented in `f.m`.

## MATLAB files

| File | Purpose |
|---|---|
| `f.m` | Defines the 15-state reaction system. |
| `inversion_fitfun.m` | Solves the ODE and returns the aggregate inversion product fraction. |
| `run_k3_direction_sensitivity.m` | Runs the historical three-family multistart fit with 20 starts per family. |
| `plot_methodA_release_only.m` | Reproduces the product-release simulations in Figure 4B. |
| `methodA_k3_k5_directionality_panelC.m` | Reproduces the directionality simulations in Figure 4C. |
| `methodA_k4_ratio_perturbation.m` | Produces the trajectory and table data for Supplementary Figure 7A–B. |
| `methodA_ksub_perturbation.m` | Produces the trajectory and table data for Supplementary Figure 7C–D. |

Supplementary Figure 7E summarizes the saved baseline parameter set. Method A is fixed-parameter perturbation without refitting. The reported RSS is the unweighted sum of squared differences between predicted and experimental mean fractions at the experimental time points. Relative RSS divides by the unperturbed baseline RSS in the same analysis.

## Parameters and units

Concentrations are in nM and time is in minutes. The simulations start with 3.16 nM free substrate and 102.71 nM free Cre. All complexes and product states start at zero.

The upstream binding and dissociation parameters follow the numerical convention of the previous Cre kinetic model of [Shoura et al. (2012)](https://doi.org/10.1093/nar/gks430). The upstream vector is `[k1, k_1, k2, k_2] = [13, 4, 14, 0.29]`. Here `k1` and `k2` are in nM⁻¹ min⁻¹, and first-order rate constants are in min⁻¹. No additional scaling factor is applied to the upstream parameters.

The downstream vector is `[k3, k_3, k4, k_4, k5, k_5]`. Underscores denote negative subscripts. The directions and state order are documented in `f.m`.

| Parameter | Reaction direction | Description |
|---|---|---|
| `k3` | SE4 → SSC | Substrate synapsis |
| `k_3` | SSC → SE4 | Substrate unsynapsis |
| `k4` | PSC → SSC | Reverse inversion |
| `k_4` | SSC → PSC | Forward inversion |
| `k5` | PE4 → PSC | Product synapsis |
| `k_5` | PSC → PE4 | Product unsynapsis |

The model-predicted inversion fraction is the sum of the concentrations of states 9–15 divided by the initial total substrate concentration. For the upstream ratio perturbations, the sum of the numerical values of the selected association and dissociation parameters is held fixed.

## Running the module

Use MATLAB with `ode15s`, `deval`, and the figure export functions `print` and `exportgraphics`. The historical fit additionally requires Optimization Toolbox for `lsqcurvefit`. The figure-generation scripts were tested with MATLAB R2026a (26.1).

From an empty working directory, add the module's `matlab/` directory to the MATLAB path. Run either Figure 4 entry or either Supplementary Figure 7 entry by name. Each entry uses its saved baseline and writes outputs beneath the current working directory. To write fitting outputs separately, use another empty working directory, run `run_k3_direction_sensitivity`, and enter `3.16` and `102.71` at the concentration prompts.

### Generated outputs

Output paths are relative to the working directory. Figure exports are written as both PDF and PNG.

| Script | Output directory | Figure and numerical outputs | Additional outputs |
|---|---|---|---|
| `plot_methodA_release_only.m` | `PanelB_release_fixedCanvas_outputs/` | Figure 4B trajectory `PanelB_release_trajectory_fixedCanvas` and `PanelB_MethodA_release_summary.csv` | |
| `methodA_k3_k5_directionality_panelC.m` | `PanelC_directionality_fixedCanvas_outputs/` | Figure 4C trajectory `PanelC_directionality_trajectory_fixedCanvas` and `PanelC_MethodA_directionality_summary.csv` | |
| `methodA_k4_ratio_perturbation.m` | `MethodA_k4_ratio_perturbation_outputs/` | Supplementary Figure 7A trajectory `MethodA_ratio_sensitivity_sum200_trajectories`, 7B table data `MethodA_k4_kminus4_perturbation_summary.csv`, and `MethodA_k4_kminus4_predictions.csv` | `MethodA_equal_rate_magnitude_trajectories` and `MethodA_k4_kminus4_RSS_summary` |
| `methodA_ksub_perturbation.m` | `Panel_ksub_extremes_combined_outputs/` | Supplementary Figure 7C trajectory `Combined_extreme_perturbation_trajectory`, 7D table data `Combined_extreme_perturbation_summary.csv`, and `Combined_extreme_perturbation_predictions.csv` | `Combined_extreme_perturbation_RSS` |
| `run_k3_direction_sensitivity.m` | `historical_fit_outputs/` | New fitting results in `k3_direction_sensitivity_results.csv` and `k3_direction_sensitivity_best.csv` | |

`f.m` and `inversion_fitfun.m` are called by the entry scripts and do not write output files.

## Data and archived results

### Experimental data source

The experimental inversion data used for ODE modeling are identical to those provided in `Experimental_data/Supplementary_Figure_3/Supplementary_Figure3_raw_data.xlsx` (Sheet1), apart from the ordering of replicates.

The experimental inversion fraction was calculated as the combined intensity of the 3367-bp and 524-bp fragments divided by the total quantified band intensity, including the additional upper band shown in Supplementary Figure 3B.

The replicate mapping between the source-data workbook and `data/inversion_experimental_data.csv` is as follows:

| Source-data workbook | ODE dataset |
|---|---|
| Replicate 1 (column F) | Rep1_percent |
| Replicate 2 (column M) | Rep3_percent |
| Replicate 3 (column T) | Rep2_percent |

The original replicate order used in the ODE analysis is retained. The mean inversion fractions and standard errors are identical within numerical precision.

`data/inversion_experimental_data.csv` contains the three replicate inversion percentages and the corresponding mean, sample SD, and SE at each time point. It is the saved experimental summary from the perturbation workflow. `data/historical_optimizer_input.csv` records the original mean fractions embedded in the historical fitting script. The scripts retain the inputs at their original precision.

`archived_results/` contains the saved optimization results, scenario summaries, and available predictions. The historical baseline is the `unsynapsis_dominant` row for start 6. Across the archived near-optimal fits, the individual values of `k3` and `k_3` varied more than their ratio. The saved baseline parameter set is used consistently throughout the perturbation analyses. Figure scripts retain their saved parameter precision and solver settings. `reference_figures/` contains the saved trajectory PDFs for visual comparison. New runs write their own output directories and should be compared with these archived files.
