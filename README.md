# degree_project_ilb_2026

Repository for my thesis in mathematical statistics.

---

## Abstract

This thesis explores and compares the Cox regression model, a classical epidemiological aaproach, and the modeling of potential outcomes using causal survival analysis (counterfactual approach). Both frameworks are used to estimate treatment effects in survival time analysis.

We present a common theoretical foundation for survival analysis and detail the methods and assumptions of the classical Cox model and the counterfactual framework. We compare and analyze the strengths and weaknesses of each procedure through a simulated observational study.

A core difference between the two is the assumption of proportional hazards: the Cox regression model requires it, whereas counterfactual models do not.

We apply the comparison to the Cox regression model, a discrete-time inverse probability-weighted pooled logistic regression model for a marginal treatment effect, and a standardized conditional pooled logistic regression outcome model. We draw results based on the estimated treatment effects, given a conditional or marginal estimate target, and compare to a hybrid between the two approaches an inverse probability-weighted Cox model.

Finally, a visual comparison is drawn based on an estimated treatment effect derived from the chosen model parameters, regardless of the approach. Results show that each approach outperforms the other in its own setup for estimating a conditional or a marginal treatment effect.

---

## Scope and code notes

The thesis is the main deliverable. This repository is a supporting companion to make the workflow transparent (simulation, models, figures).

Because the focus has been on completing the thesis, the code is shared as a research workflow rather than as a polished software package. Some scripts are exploratory and parts could be refactored for long-term maintenance.

---

## Structure of the repository

Only the final thesis Rmd and PDF files are included here (not the full history or all intermediate plots/tables).

### Scripts (rough organization)

- **Simulation**
  - `just_simulate.r` and `loop_without_plots_04_06_25.r` simulate the study and are identical in the simulation process.
  - `loop_without_plots_04_06_25.r` runs iterations for multiple covariate combinations (used for Simulation 2).
  - Both return simulated datasets with \(M\) iterations.

- **DAGs**
  - `DAG_creation/` creates the DAG figures used in the thesis.

- **Parameters and shared helpers**
  - `get_params/` and `source_for_plots/` are sourced by the simulation scripts.
  - These read parameters from `simulation_parameters_complete.xlsx` and define commonly used helper functions.

- **Analysis / visualization**
  - `propensity_plots/` creates comparisons for Simulation 1 in the thesis.
  - `clean_up_surv_hazard_visualize/` is aimed at visualization and is behind the ibuprofen study example.
  - Counting process setups are defined there as well.

---

## Results

All results are saved in a private repository due to the amount of data generated. For each simulation, the results are saved in plots and tables that are called from the thesis Rmd file.
