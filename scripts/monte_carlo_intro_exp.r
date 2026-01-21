# ## monte carlo for hazard ratio plot for ibuprofen use for appendix and saved data for 100 iterations.
## The large simulation of monte carlo for different set ups of studies.

month_choice <- 1

marginal_frame_all %>%
    group_split(model) -> truth_per_year_clean_marginal_frame

truth_per_year_clean_marginal_frame[[1]] -> truth_per_year_clean_marginal_frame

marginal_frame_all %>%
    group_by(time, model) %>%
    arrange(time) %>%
    filter(hazard_ratio != 0) %>%
    summarise(
        hazard_ratio_time = (mean(log(hazard_ratio), na.rm = TRUE)),
        var = var(log(hazard_ratio), na.rm = TRUE),
        lower_ci = exp(hazard_ratio_time - 1.96 * sqrt(var / iter)),
        upper_ci = exp(hazard_ratio_time + 1.96 * sqrt(var / iter)),
        hazard_ratio_time = exp(hazard_ratio_time),
        lower_quantile = quantile(hazard_ratio, 0.05, na.rm = TRUE),
        upper_quantile = quantile(hazard_ratio, 0.95, na.rm = TRUE),
        at_risk = sum(n_risk_treated),
        at_risk_untreated = sum(n_risk_untreated),
        events = sum(n_month_treated),
        events_untreated = sum(n_month_untreated)
    ) -> truth_per_year_clean_marginal_summary

## Plots ---------------------------------------------------------------------------

truth_per_year_clean_marginal_summary %>%
    filter(time <= 14) %>%
    ggplot(aes(x = time / month_choice, y = hazard_ratio_time)) +
    geom_point() +
    # geom_line() +
    # geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.2) +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
    #    alpha = 0.5,
    #    fill = "lightgrey"
    # ) +
    # scale_y_continuous(
    # breaks = seq(0, 2, 0.1),
    #    limits = c(0, 2) # ,
    # labels = scales::percent_format(scale = 1)
    # ) +
    # geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "red") +
    labs(
        title = "True marginal hazard ratio over time (Counting process) with 95% MC CI",
        x = "Time (years)",
        subtitle = "No censoring",
        y = "Hazard Ratio"
    ) +
    facet_wrap(~model) #-> plot_truth_marginal_by_simulation

## monte carlo 95% conf intervals plot

marginal_frame_all %>%
    filter(time <= 14) %>%
    arrange(time) %>%
    group_by(time, model) %>%
    summarise(
        lower_ci = quantile(hazard_ratio, 0.025, na.rm = TRUE),
        upper_ci = quantile(hazard_ratio, 0.975, na.rm = TRUE),
        hazard_ratio = mean(hazard_ratio)
    ) %>%
    ggplot(aes(x = time / month_choice, y = hazard_ratio)) +
    geom_point(alpha = 0.9) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.2) +
    scale_y_continuous(
        breaks = seq(0, 2, 0.1),
        limits = c(0, 2) # ,
        # labels = scales::percent_format(scale = 1)
    ) +
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
        alpha = 0.5,
        fill = "lightgrey"
    ) +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "red") +
    labs(
        title = "True marginal hazard ratio over time (Counting process) with 95% MC CI",
        x = "Time (years)",
        subtitle = "No censoring",
        y = "Hazard Ratio"
    ) +
    facet_wrap(~model)

# write_csv(truth_per_year_clean_marginal_frame, "tables/truth_per_year_clean_marginal_frame_for_plots.csv")


marginal_frame_all %>%
    filter(time <= 14) %>%
    group_by(time, model) %>%
    mutate(hazard_ratio_log = log(hazard_ratio)) %>%
    filter(is.finite(hazard_ratio_log)) %>%
    summarise(
        n_per_time = n(),
        mean_log = mean(hazard_ratio_log),
        var_log = var(hazard_ratio_log),
        se_mean = sqrt(var_log / n_per_time),
        # 95% Wald CI
        hr_est = exp(mean_log),
        lower_wald = exp(mean_log - qnorm(0.975) * se_mean),
        upper_wald = exp(mean_log + qnorm(0.975) * se_mean),
        # 95% quantiles
        lower_ci = exp(quantile(hazard_ratio_log, 0.025)),
        upper_ci = exp(quantile(hazard_ratio_log, 0.975))
    ) -> truth_per_year_clean_marginal_summary


truth_per_year_clean_marginal_summary %>%
    ggplot(aes(x = time / month_choice, y = hr_est)) +
    # percentile ribbon (distribution across trials)
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.25) +
    # Wald bars (MC uncertainty of the mean)
    geom_errorbar(aes(ymin = lower_wald, ymax = upper_wald), width = 0.5) +
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
        alpha = 0.5,
        fill = "lightgrey"
    ) +
    geom_line(linewidth = 0.9) +
    # geom_point() +
    ## behind line for study one that is the referance study
    # geom_line(data = whole_study_data %>% filter(study == 1), aes(x = time / month_choice, y = hr_est), color = "blue") +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "red") +
    scale_y_continuous(breaks = seq(0.25, 1.75, 0.1), limits = c(0.25, 1.75)) +
    labs(
        # title = "True marginal hazard ratio over time (Counting process)",
        # subtitle = "95% Monte Carlo CI (bars = Wald for mean; ribbon = percentile across trials)",
        x = "Time (Days)",
        y = "Hazard Ratio"
    ) +
    coord_cartesian(clip = "off") +
    facet_wrap(~model, scales = "free")

## --  test on all frames

read.csv("tables/final/2025-10-10 18:00:14.50018 - marginal hazard ratio over time all scenarios.csv") -> marginal_frame_all

truth_per_year_clean_marginal_frame_total -> marginal_frame_all

## Got it
