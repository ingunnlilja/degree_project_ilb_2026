# Source the parameters for the simulation
# if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
#    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
# }

# Primarily visualization of the covariate combinations that were created in loop_without_plots
# This is the script that summarizes simulation 2 for covariate combinations in the thesis

# start_time <- Sys.time()
# source("scripts/just simulate.r")
# lambda_0/lambda_1 # true hazard ratio
month_choice <- 12 / 3
# time is in years

whole_study_data %>%
    filter(study_num == 1) -> study


## box plot and errors of estimates for each combination both marginal and con
results %>%
    filter(type == "censor") %>%
    left_join(Truth, by = c("term" = "term_pure")) %>%
    rename(truth = `Hazard ratio`) %>%
    # filter(combo_num == max(combo_num), param == "1") %>%
    left_join(weights_list_summary) %>%
    group_by(study_num, term, combo_num, type, param) %>%
    clean_names() %>%
    mutate(
        bias = log(estimate) - log(`truth`),
        coverage = if_else(log(conf_low) <= log(`truth`) & log(`truth`) <= log(conf_high), 1, 0)
    ) %>%
    group_by(term, combo_num, type, param) %>%
    rename(hazard_ratio = estimate) %>%
    summarise(
        # n(),
        est_mean = (mean(log(hazard_ratio), na.rm = TRUE)),
        var = var(log(hazard_ratio), na.rm = TRUE),
        conf_low = exp(est_mean - 1.96 * sqrt(var / n())),
        conf_high = exp(est_mean + 1.96 * sqrt(var / n())),
        bias = mean(bias, na.rm = TRUE),
        bias_exp = exp(bias),
        est_mean_log = est_mean,
        mean = exp(est_mean),
        var = sqrt(var),
        cov = mean(coverage, na.rm = TRUE),
        lower_quantile = quantile(hazard_ratio, 0.25, na.rm = TRUE),
        upper_quantile = quantile(hazard_ratio, 0.75, na.rm = TRUE),
        conf_low_05 = quantile(hazard_ratio, 0.025, na.rm = TRUE),
        conf_high_05 = quantile(hazard_ratio, 0.975, na.rm = TRUE),
        min = min(est_mean, na.rm = FALSE),
        max = max(est_mean, na.rm = FALSE),
        truth = first(truth),
        est_median = exp(median(log(hazard_ratio), na.rm = TRUE)),
        # Add a count of number of studies and number of estimates inside the confidence interval
        n_studies = n_distinct(study_num)
    ) %>%
    ungroup() -> plot_censor_data_cox

plot_censor_data_cox %>%
    group_by(term, combo_num, type, param) %>%
    # filter(between((mean), quantile((mean), 0.01), quantile((mean), 0.99))) %>%
    ## make term have factual_Drug1 first not age
    mutate(term = factor(term, levels = c("factual_drug1", "age", "genderMen", "neighborhoodB", "neighborhoodC", "income", "health_beforeSick", "instrument"))) %>%
    ggplot(aes(
        x = as.factor(combo_num),
        middle = est_median,
        upper = upper_quantile,
        lower = lower_quantile,
        ymin = est_median,
        ymax = est_median, col = term
    )) +
    geom_boxplot(stat = "identity") +
    geom_hline(aes(yintercept = (truth)), linetype = "dashed", color = "red") +
    ## bias error bars from low_conf and up_conf plus mean
    geom_errorbar(aes(
        x = as.factor(combo_num),
        ymin = conf_low, ymax = conf_high, col = term
    ), width = 0.5, alpha = 1, col = "black") +
    geom_point(aes(
        x = as.factor(combo_num),
        y = mean, col = term
    ), alpha = 1, col = "black") +
    facet_grid2(
        rows = vars(term), shrink = TRUE, , axes = "all",
        render_empty = FALSE, scales = "free" # , ncol = 5
    ) +
    # theme(strip.text = element_text(size = 10, face = "bold")) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    theme(legend.position = "bottom") +
    # theme(
    #     panel.background = element_rect(fill = "#f7f7f7", color = NA), # plot panel
    #     # plot.background = element_rect(fill = "#f0f0f0", color = NA), # outer margin
    #     panel.grid.major = element_line(color = "#d9d9d9", size = 0.4), # light grid
    #     panel.grid.minor = element_blank(),
    #     axis.text = element_text(size = 7),
    # ) +
    # scale_y_continuous(limits = c(0, 3)) +
    scale_color_lancet() +
    labs(
        # title = "Cox proportional hazards model - Estimates and theoretical truth",
        # subtitle = paste("Iter = ", iter, " n = ", n, ", time study = ", time_study, ", percent doing drug = ", percent(mean(as.numeric(whole_study_data$factual_drug) - 1))),
        x = "Combination number",
        y = "Estimate of HR given combination of covariates in model",
        # caption = "Red line is theoretical truth for each term"
    ) -> cox_base_estimates

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/sim1_final_plots/cox_estimates_simulation2.png",
    plot = cox_base_estimates,
    width = 12, height = 16, dpi = 400
)

# and IP

results %>%
    filter(type == "ipw") %>%
    left_join(weights_list_summary) %>%
    left_join(Truth, by = c("term" = "term_pure")) %>%
    # filter(interv > 0.1 | param == "1") %>%
    group_by(study_num, term, combo_num, type, param) %>%
    mutate(estimate = log(estimate)) %>%
    mutate(
        mean = mean(estimate, na.rm = TRUE),
        truth = log(`Hazard ratio`),
        bias = mean - truth
    ) %>%
    group_by(combo_num, type, param, term) %>%
    summarise(
        mean_est = mean(estimate, na.rm = TRUE),
        mean_bias = mean(bias, na.rm = TRUE),
        var = var(estimate),
        conf_low = exp(mean_est - 1.96 * sqrt(var / n())),
        conf_high = exp(mean_est + 1.96 * sqrt(var / n())),
        bias_exp = exp(mean_bias),
        est_mean_log = mean_est,
        mean = exp(mean_est),
        var = sqrt(var),
        lower_quantile = exp(quantile(estimate, 0.25, na.rm = TRUE)),
        upper_quantile = exp(quantile(estimate, 0.75, na.rm = TRUE)),
        conf_low_05 = (exp(quantile(estimate, 0.025, na.rm = TRUE))),
        conf_high_05 = exp(quantile(estimate, 0.975, na.rm = TRUE)),
        min = min(mean_est, na.rm = FALSE),
        max = max(mean_est, na.rm = FALSE),
        truth = first(truth),
        est_median = exp(median((estimate), na.rm = TRUE)),
        # Add a count of number of studies and number of estimates inside the confidence interval
        n_studies = n_distinct(study_num)
    ) %>%
    ungroup() %>%
    group_by(term, combo_num, type, param) %>%
    # left_join(var_types, by = "term") %>% dplyr::select(term, variable)
    # mutate(term = str_c(variable, " - ", term)) %>%
    mutate(type = recode(type, `censor` = "Classical", `ipw` = "IPTW")) %>%
    mutate(param = recode(param,
        `1` = "Marginal",
        `health_before` = "Conditional on health before",
        `instrument` = "Conditional on instrument",
        `neighborhood` = "Conditional on neighborhood"
    )) %>%
    mutate(extra_term = if_else(
        str_detect(term, "factual_drug1"), "Treatment",
        "Covariate"
    )) -> plot_ip_data


plot_ip_data %>%
    mutate(term = factor(term, levels = c(
        "factual_drug1", "age", "genderMen",
        "neighborhoodB", "neighborhoodC", "income",
        "health_beforeSick", "instrument"
    ))) %>%
    ggplot(aes(y = factor(combo_num), x = exp(mean_bias), col = term)) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    geom_point() +
    # facet_grid2(
    #    rows = vars(term), scales = "free_y", shrink = TRUE,
    #    render_empty = FALSE, axes = "all"
    # ) +
    scale_color_lancet() +
    labs(y = "Combination number", x = "Bias on exp scale") +
    theme(
        axis.text.x = element_text(angle = 90, hjust = 1),
        legend.position = "bottom"
    ) -> test_bias

# Only plot marginal!
plot_ip_data %>%
    filter(param == "Marginal") %>%
    ## make term have factual_Drug1 first not age
    mutate(term = factor(term, levels = c("factual_drug1", "age", "genderMen", "neighborhoodB", "neighborhoodC", "income", "health_beforeSick", "instrument"))) %>%
    # mutate(mean = exp(mean)) %>%
    # filter to only mean values in the 90th quantile
    # ungroup() %>%
    ggplot(aes(
        x = as.factor(combo_num),
        middle = est_median,
        upper = upper_quantile,
        lower = lower_quantile,
        ymin = est_median,
        ymax = est_median, col = term
    )) +
    geom_boxplot(stat = "identity") +
    # ggplot() +
    # geom_boxplot(aes(x = as.factor(combo_num), y = (mean), col = term), alpha = 0.9, outliers = FALSE) +
    ## bias error bars from low_conf and up_conf plus mean
    geom_errorbar(aes(x = as.factor(combo_num), ymin = (conf_low), ymax = (conf_high), col = term), width = 0.5, alpha = 1, col = "black") +
    # geom_point(aes(y = exp(mean_est), col = term), alpha = 1, col = "black") +
    geom_hline(aes(yintercept = exp(truth)), linetype = "dashed", color = "red") +
    # theme(strip.text = element_text(size = 10, face = "bold")) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    theme(legend.position = "bottom") +
    # theme(
    #     panel.background = element_rect(fill = "#f7f7f7", color = NA), # plot panel
    #     # plot.background = element_rect(fill = "#f0f0f0", color = NA), # outer margin
    #     panel.grid.major = element_line(color = "#d9d9d9", size = 0.4), # light grid
    #     panel.grid.minor = element_blank(),
    #     axis.text = element_text(size = 7)
    # ) +
    # fip y and x scales
    # scale_y_continuous(limits = c(0, 3)) +
    scale_color_lancet() +
    ## add more breaks on y axis
    scale_y_continuous(
        breaks = scales::pretty_breaks(n = 10)
    ) +
    labs(
        # title = "IP weighted Cox proportional hazards model - Estimates and theoretical truth",
        # subtitle = paste("Iter = ", iter, " n = ", n, ", time study = ", time_study, ", percent doing drug = ", percent(mean(as.numeric(whole_study_data$factual_drug) - 1))),
        x = "Combination number",
        y = "IP-Cox-MSM marginal HR",
        # caption = "Red line is theoretical truth for each term"
    ) -> cox_base_estimates_ip

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/sim1_final_plots/cox_ip_estimates_simulation2.png",
    plot = cox_base_estimates_ip,
    width = 11, height = 6, dpi = 400
)


results %>%
    filter(type == "censor") %>%
    left_join(var_types, by = "term") %>%
    group_by(combo_num) %>%
    count(variable) %>%
    filter(variable == "Collider") %>%
    dplyr::select(combo_num) %>%
    unique() -> coll

results %>%
    filter(type == "censor") %>%
    left_join(var_types, by = "term") %>%
    group_by(combo_num) %>%
    count(variable) %>%
    filter(variable == "Instrument") %>%
    dplyr::select(combo_num) %>%
    unique() -> inst

results %>%
    filter(type == "censor") %>%
    left_join(var_types, by = "term") %>%
    group_by(combo_num) %>%
    group_by(variable, combo_num) %>%
    summarise(m = n()) %>%
    arrange(-m) %>%
    filter(variable == "Confounder") %>%
    # filter(m == max(m)) %>%
    dplyr::select(combo_num) %>%
    unique() -> conf

results %>%
    # filter(combo_num == max(combo_num)) %>%
    filter(type == "censor") %>%
    left_join(Truth, by = c("term" = "term_pure")) %>%
    rename(`Hazard ratio` = `Hazard ratio`) %>%
    # filter(param == "1") %>%
    group_by(study_num, term, combo_num, param, `Hazard ratio`) %>%
    summarise(
        mean = mean(estimate),
        # lower = quantile(estimate, 0.025),
        # upper = quantile(estimate, 0.975)
    ) %>%
    # semi_join(coll, by = "combo_num") %>%
    semi_join(coll, by = "combo_num") %>%
    semi_join(inst, by = "combo_num") %>%
    left_join(var_types, by = "term") %>%
    anti_join(conf, by = "combo_num") %>%
    group_by(combo_num) %>%
    add_tally() %>%
    ungroup() %>%
    slice_max(n, with_ties = TRUE) %>%
    filter(combo_num == max(combo_num)) %>%
    # filter(combo_num == 27) %>%
    # mutate(term = str_c(variable, " - ", term)) %>%
    # mutate(coll = if_else(str_detect(term, "Collider"), 1, NA)) %>%
    group_by(combo_num) %>%
    # fill(coll, .direction = "updown") %>%
    ggplot(aes(y = as.factor(term), x = mean, col = as.factor(combo_num))) +
    geom_boxplot(alpha = 1, outliers = FALSE) +
    scale_color_grey() +
    # geom_jitter(alpha = 0.3, height = 0.05, col = "black") +
    geom_point(
        aes(x = `Hazard ratio`, y = term),
        color = "red", size = 2
    ) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey") +
    # geom_vline(data = filter(Truth, term != "neighborhoodA"),aes(xintercept = `Hazard ratio`), linetype = "dashed", color = "grey") +
    # geom_hline(data = no_censor_frame, aes(yintercept = mean), linetype = "dashed", color = "blue") +
    # facet_wrap(~coll, scales = "fixed") +
    # scale_x_continuous(limits = c(0, 2)) +
    theme(axis.text.x = element_text(size = 10, face = "bold")) +
    theme(legend.position = "bottom") +
    scale_x_continuous(limits = c(0, 4)) +
    theme(plot.title = element_text(hjust = 0)) +
    labs(
        title = "Misspecified model for Cox proportional hazards",
        subtitle = "Collider included and confounder not included",
        x = "Hazard ratio",
        y = "Covariates included in model",
        caption = "Red dot is theoretical truth for each term",
        color = "Combination number"
    ) -> cox_base_estimates_single_poor

results %>%
    # filter(combo_num == max(combo_num)) %>%
    filter(type == "censor") %>%
    left_join(Truth, by = c("term" = "term_pure")) %>%
    rename(`Hazard ratio` = `Hazard ratio`) %>%
    group_by(study_num, term, combo_num, `Hazard ratio`) %>%
    summarise(
        mean = mean(estimate),
        # lower = quantile(estimate, 0.025),
        # upper = quantile(estimate, 0.975)
    ) %>%
    # semi_join(coll, by = "combo_num") %>%
    anti_join(coll, by = "combo_num") %>%
    anti_join(inst, by = "combo_num") %>%
    left_join(var_types, by = "term") %>%
    semi_join(conf, by = "combo_num") %>%
    group_by(combo_num) %>%
    add_tally() %>%
    ungroup() %>%
    slice_max(n, with_ties = TRUE) %>%
    filter(combo_num == max(combo_num)) %>%
    # filter(combo_num == 27) %>%
    # mutate(term = str_c(variable, " - ", term)) %>%
    # mutate(coll = if_else(str_detect(term, "Collider"), 1, NA)) %>%
    group_by(combo_num) %>%
    # fill(coll, .direction = "updown") %>%
    ggplot(aes(y = as.factor(term), x = mean, col = as.factor(combo_num))) +
    geom_boxplot(alpha = 1, outliers = FALSE) +
    scale_color_grey() +
    # geom_jitter(alpha = 0.3, height = 0.05, col = "black") +
    geom_point(
        aes(x = `Hazard ratio`, y = term),
        color = "red", size = 2
    ) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey") +
    theme(axis.text.x = element_text(size = 10, face = "bold")) +
    theme(legend.position = "bottom") +
    theme(plot.title = element_text(hjust = 0)) +
    scale_x_continuous(limits = c(0, 4)) +
    labs(
        title = "Proper variable selection for Cox model",
        subtitle = "Confounders included and collider not included",
        x = "Hazard ratio",
        y = "Included covariates",
        caption = "Red dot is theoretical truth for each term",
        color = "Combination number"
    ) -> cox_base_estimates_single_good

grid.arrange(cox_base_estimates_single_poor, cox_base_estimates_single_good, ncol = 1) -> combined_good_poor_within_cox

ggsave(
    filename = "plots/sim1_final_plots/cox_base_estimates_single_good.png",
    plot = combined_good_poor_within_cox,
    width = 6, height = 8, dpi = 400
)

## formula list
formulas_list_data %>%
    mutate(formulas = str_replace_all(formulas, "S ~  ", "")) %>%
    dplyr::select(formulas, combo_num) %>%
    unique() %>%
    write_xlsx("plots/sim1_final_plots/Used formulas cox.xlsx")

## formula list
formulas_list_ipw %>%
    mutate(formulas = str_replace_all(formulas, "S ~  ", "")) %>%
    dplyr::select("IPW formula" = formulas, "Combination number" = combo_num) %>%
    unique() %>%
    group_by(`Combination number`) %>%
    write_xlsx("plots/sim1_final_plots/Used formulas ipw.xlsx")


## save stuff

# ggsave("1 - Cox proportional hazards model multiple combinations.png", width = 10, height = 12, dpi = 700, plot = cox_base_estimates)
# ggsave("2 - Cox proportional hazards model - Focus on comparison bad.png", width = 4, height = 8, dpi = 700, plot = cox_base_estimates_single_poor)
# ggsave("2 - Cox proportional hazards model - Focus on comparison good.png", width = 4, height = 8, dpi = 700, plot = cox_base_estimates_single_good)
