# degree_project_ilb_2026
Repository for my thesis in mathematical statistics.

# Abstract

This thesis explores and compares the Cox regression model, a classical epidemiological aaproach, and the modeling of potential outcomes using causal survival analysis (counterfactual approach). Both frameworks are used to estimate treatment effects in survival time analysis.

We present a common theoretical foundation for survival analysis and detail the methods and assumptions of the classical Cox model and the counterfactual framework. We compare and analyze the strengths and weaknesses of each procedure through a simulated observational study.

A core difference between the two is the assumption of proportional hazards: the Cox regression model requires it, whereas counterfactual models do not.

We apply the comparison to the Cox regression model, a discrete-time inverse probability-weighted pooled logistic regression model for a marginal treatment effect, and a standardized conditional pooled logistic regression outcome model. We draw results based on the estimated treatment effects, given a conditional or marginal estimate target, and compare to a hybrid between the two approaches an inverse probability-weighted Cox model.

Finally, a visual comparison is drawn based on an estimated treatment effect derived from the chosen model parameters, regardless of the approach. Results show that each approach outperforms the other in its own setup for estimating a conditional or a marginal treatment effect.

# Structure of the repository

Only the final thesis rmd and pdf files are here and not the history or specific plots or tables used in the thesis.

## The scripts are roughly organized as follows:

Just simulate.r and loop_without_plots_04_06_25.r are to simulate a study and are identical in the simulation process. The latter runs the iterations for multiple covariate combinations which is used for simulation 2. Both return simulated datasets with $M$ iterations.

DAG_creation creates the DAG figures used in the thesis.

get_params and source_for_plots are sourced from the simulate datasets scripts and call to get the parameters from the excel file simulation_parameters_complete.xlsx and define multiple used functions.

Propensity plots creates the comparisons for Simulation 1 in the thesis. Clean_up_surv_hazard_visualize is aimed at visualizing and is behind the ibuprofen study example. Counting process set ups are defined there as well.


## Results

All results are saved in a private repository due to the amount of data generated. For each simulation the results are saved in plots and tables that are called to from the thesis rmd file.
