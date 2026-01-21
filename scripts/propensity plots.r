library(dplyr)
library(vctrs)
library(tidyfast) # Source the parameters for the simulation
library(geepack)
library(furrr)
library(lubridate)

# Primary script that runs the main simulation for the thesis.

if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
}

whole_study_data %>%
    filter(study_num == max(study_num)) %>%
    dplyr::select(study_num) %>%
    unique() %>%
    dplyr::pull() -> old_iter # Check if the iterations are the same - Can not be higher than old

whole_study_data$gender <- relevel(factor(whole_study_data$gender), ref = "Women") # Fix base

whole_study_data %>%
    mutate(over_70 = ifelse(age > 70, "1", "0")) -> whole_study_data # binary age variable

# Set variables

iter <- 500

if (old_iter < iter) {
    stop("Old iter is less than new iter, please rerun the simulation with higher iter value")
}

month_choice_from_truth <- 4 # what was the truth based on in the simulation creation
month_choice <- 12 / 4 # based on 12 for 12 months in a year and 4 for quarters

start_time <- Sys.time()

whole_study_data %>%
    filter(study_num == 1) -> study # have one singular study to check on

whole_study_data -> save

# save -> whole_study_data Runs faster if we only keep the needed variables
dplyr::select(whole_study_data, ssn, time, T_left, over_70, T2, T02, T_fact, T_censor, neighborhood, factual_drug, age, gender, censor, health_before, censor_with_cause, instrument, study_num, censor_none) -> whole_study_data

plan(multisession)

studies <- group_split(filter(whole_study_data, study_num <= iter), study_num)

keys <- whole_study_data %>%
    filter(study_num <= iter) %>%
    group_by(study_num) %>%
    summarise() %>%
    dplyr::pull()

# map once, return both data frames from your function - Make things fast

# Bad set up version - Instrument is not supposed to be in there
ipw_formula_per_study <- "factual_drug ~ health_before + age + instrument"

formula <- (paste("Surv(T_left, time + T_left, censor) ~ ", "factual_drug+gender  + health_before + neighborhood + age + instrument"))
# plot_results_all

# map once, return both data frames from your function - fit_cox_for_metrics is a function defined in source_for_plots.r
future_map2(
    studies, keys,
    ~ {
        out <- fit_cox_for_metrics(.x, formula, ipw_formula_per_study)
        out$all_test %>% dplyr::mutate(study_num = .y) -> all_test
        out$weights_list %>% dplyr::mutate(study_num = .y) -> weight_df
        list(all_test = all_test, weight_df = weight_df)
    },
    .options = furrr::furrr_options(packages = c("dplyr", "broom", "survival")),
    .progress = TRUE
) -> res_list

purrr::transpose(res_list) -> res_t
res_t$all_test %>% dplyr::bind_rows() -> results_health # unweighted cox model
res_t$weight_df %>% dplyr::bind_rows() -> weights_health # weights

results_frame <- list()
hr_frame <- list()
hazard_intervals_frame <- list()

# time frames to predict on
months_0 <- tibble(
    time = seq(1, time_study * month_choice),
    timesq = time * time,
    factual_drug = "0"
)

months_1 <- tibble(
    time = seq(1, time_study * month_choice),
    timesq = time * time,
    factual_drug = "1"
)
rbind(months_0, months_1) -> time_data


# Monte Carlo interations for comparison of msm, msm cox and q-model
for (i in 1:iter) {
    # i <- 1

    study <- studies[[i]]

    # create the person - time data set with the weights from the ipw model before for the treatment weights
    study %>%
        dplyr::select(ssn, time, factual_drug, neighborhood, age, gender, health_before, time, censor_with_cause, over_70, instrument, study_num, censor) %>%
        mutate(survtime = ceiling(time * month_choice)) %>%
        # left_join(weights_instrument, by = join_by("ssn", "study_num")) %>%
        # rename(weights_est_inst = weights) %>%
        left_join(weights_health, by = join_by("ssn", "study_num")) %>%
        rename(weights_est_health = weights) %>%
        {
            # fast expand rows: like tidyr::uncount(survtime), but vectorized
            idx <- vec_rep_each(seq_len(nrow(.)), .$survtime)
            out <- .[idx, , drop = FALSE]
            out
        } %>%
        mutate(time = row_number(), .by = ssn) %>%
        mutate(
            event_months = if_else(time == survtime & censor_with_cause == "Not censored", 1, 0),
            censor_months = if_else(time == survtime & censor_with_cause != "Not censored", 1, 0),
            # time squared term
            timesq = time * time
        ) -> months

    months %>%
        group_by(time = (time), factual_drug, health_before, .drop = FALSE) %>%
        summarise(
            n_month = sum(event_months), .groups = "drop",
            n_risk = n(),
            hazard = sum(event_months) / n() ## keep empty rows
        ) -> month_choices_summary

    ## CENSORING

    #  censor weights model
    censor_model <- glm(censor_months == 1 ~ factual_drug + time + factual_drug:time + age + timesq + neighborhood, data = months, family = binomial(link = "logit"))

    #  censor weights model
    censor_model_num <- glm(censor_months == 1 ~ factual_drug + time + factual_drug:time + timesq + factual_drug:timesq, data = months, family = binomial(link = "logit"))

    predict(censor_model, type = "response") -> predicted_censor

    predict(censor_model_num, type = "response") -> predicted_censor_num

    months %>%
        mutate(
            predicted_censor = predicted_censor,
            predicted_censor_num = predicted_censor_num
        ) %>%
        group_by(ssn) %>%
        mutate(
            predicted_non_censor = 1 - predicted_censor,
            predicted_non_censor_num = 1 - predicted_censor_num,
            cumprod_cens = cumprod(predicted_non_censor),
            cumprod_cens_num = cumprod(predicted_non_censor_num),
            weights_censor = if_else(censor_months == 0, cumprod_cens_num / cumprod_cens, 1)
        ) -> months

    ## check distribution

    q <- quantile(months$weights_censor, c(.01, .99))
    months$weights_censor <- pmin(pmax(months$weights_censor, q[1]), q[2])

    months %>%
        mutate(
            # weights_est_inst = weights_censor * weights_est_inst,
            weights_est_health = weights_censor * weights_est_health
        ) -> months

    months %>%
        group_by(ssn) %>%
        # arrange(time) %>%
        slice_tail(n = 1) -> weights_censor_final

    # Cox msm modelwith ipctw
    ipw_cox <- coxph(Surv(time, censor) ~ factual_drug, weights = weights_est_health, data = weights_censor_final, method = "efron", robust = TRUE, cluster = ssn)

    tidy(ipw_cox, conf.int = TRUE, exponentiate = TRUE) %>%
        mutate(origin = "IPW Cox Model") -> ipw_model_tidy_msm_cox

    #  Q-model instrument and IPW model
    # q_model <- glm(event_months == 1 ~ factual_drug + instrument + time + factual_drug:time + health_before + age + gender + neighborhood, data = months, family = binomial(link = "logit"))
    # ipw_model_glm <- geeglm(event_months == 1 ~ factual_drug * time, data = months, family = binomial(link = "logit"), id = months$ssn, weights = months$weights_est_inst, corstr = "independence")

    #  Q-model health and IPW model
    q_model_correct <- glm(event_months == 1 ~ factual_drug + gender + health_before + time + factual_drug:time + age + neighborhood + timesq + timesq:factual_drug + instrument, data = months, family = binomial(link = "logit"))
    ipw_model_glm_correct <- geeglm(event_months == 1 ~ factual_drug * time + timesq + timesq:factual_drug, data = months, family = binomial(link = "logit"), id = months$ssn, weights = months$weights_est_health, corstr = "independence")

    tidy(q_model_correct, conf.int = T, exponentiate = T) %>%
        mutate(origin = "Correct Q-model") -> q_model_correct_tidy

    ipw_model_glm_correct %>%
        broom::tidy(., exponentiate = T, conf.int = T) %>%
        mutate(origin = "Correct ipw msm-model") -> ipw_model_correct_tidy_msm

    bind_rows(
        ipw_model_correct_tidy_msm,
        ipw_model_tidy_msm_cox,
        q_model_correct_tidy
        # q_model_tidy
    ) -> ipw_model_tidy_msm_combined

    # recreate person time - now extended for everyone ast all time points
    study %>%
        dplyr::select(ssn, time, factual_drug, gender, age, neighborhood, health_before, over_70, time, censor_with_cause, instrument, study_num) %>%
        mutate(survtime = ceiling(time * month_choice)) %>%
        {
            # fast expand rows: like tidyr::uncount(survtime), but vectorized
            idx <- vec_rep_each(seq_len(nrow(.)), time_study * month_choice)
            out <- .[idx, , drop = FALSE]
            out
        } %>%
        mutate(time = row_number(), .by = ssn) %>%
        mutate(
            event_months = if_else(time == survtime & censor_with_cause == "Not censored", 1, 0),
            # time squared term
            timesq = time * time
        ) %>%
        mutate(factual_drug = as.factor(1)) -> months_treated

    months_treated %>%
        mutate(factual_drug = as.factor(0)) -> months_untreated

    ## predict on the new dataframe for both treated and untreated for all individuals
    months_treated$hazard_correct <- (predict(q_model_correct, months_treated, type = "response"))
    months_untreated$hazard_correct <- (predict(q_model_correct, months_untreated, type = "response"))

    # survival
    rbind(months_treated, months_untreated) %>%
        arrange(factual_drug, ssn, time) %>%
        group_by(ssn, factual_drug) %>%
        mutate(
            # survival = cumprod(1 - hazard),
            survival_correct = cumprod(1 - hazard_correct),
            # lag_surv = lag(survival, default = 1),
            lag_surv_correct = lag(survival_correct, default = 1)
        ) %>%
        ungroup() -> months_combined

    # based on survival find risk, events and hazard
    months_combined %>%
        group_by(factual_drug, time) %>%
        summarise(
            risk_correct = sum(lag_surv_correct),
            events_correct = sum(lag_surv_correct * hazard_correct),
            hazard_correct = ifelse(risk_correct > 0, events_correct / risk_correct, NA),
            s_mean_correct = mean(survival_correct, na.rm = TRUE)
        ) %>%
        mutate(factual_drug = factor(as.integer(as.character(factual_drug)), levels = c(0, 1))) %>%
        mutate(study_num = i) -> estimates_hazard

    # hazard ratio by time
    estimates_hazard %>%
        dplyr::select(factual_drug, time, hazard_correct, s_mean_correct) %>%
        mutate(study_num = i) %>%
        tidyr::pivot_wider(names_from = factual_drug, values_from = hazard_correct:s_mean_correct, names_prefix = "A") %>%
        mutate(hazard_ratio = hazard_correct_A1 / hazard_correct_A0) %>%
        mutate(origin = "health before by q") -> hr_by_time_correct

    ipw_model_tidy_msm_combined %>%
        mutate(study_num = i) -> results

    # msm hazard ratio by time
    time_data %>%
        mutate(
            p_event_msm_correct = predict(ipw_model_glm_correct, type = "response", newdata = time_data)
        ) %>%
        group_by(factual_drug) %>%
        mutate(
            surv_correct = cumprod(1 - p_event_msm_correct)
        ) %>%
        arrange(time, (factual_drug)) %>%
        ungroup() %>%
        mutate(
            hazard_ratio_correct = p_event_msm_correct / lag(p_event_msm_correct)
        ) %>%
        mutate(origin = "hazard_ratio_correct") %>%
        rename(hazard_ratio = hazard_ratio_correct) %>%
        ungroup() %>%
        mutate(hazard_ratio = if_else(factual_drug == 0, NA_real_, hazard_ratio)) %>%
        pivot_wider(values_from = c(hazard_ratio, surv_correct), names_from = factual_drug, id_cols = c(time, origin)) %>%
        dplyr::select(-hazard_ratio_0, hazard_ratio = hazard_ratio_1) -> hr_by_time_msm

    hr_by_time_msm %>%
        dplyr::select(time, hazard_ratio, origin, surv_correct_0, surv_correct_1) -> msm_time_frame

    hr_by_time_correct %>%
        dplyr::select(time, hazard_ratio, origin, surv_correct_1 = s_mean_correct_A1, surv_correct_0 = s_mean_correct_A0) %>%
        rbind(msm_time_frame) %>%
        mutate(study_num = i) -> hr_by_time

    ipw_model_tidy_msm_cox %>%
        mutate(time = 1) %>%
        dplyr::select(origin, time, hazard_ratio = estimate) %>%
        mutate(study_num = i) %>%
        bind_rows(hr_by_time) -> hr_by_time

    results -> results_frame[[i]]
    hr_by_time -> hr_frame[[i]]
    month_choices_summary %>%
        mutate(study_num = i) -> hazard_intervals_frame[[i]]
    #   -> truth_per_year_clean_marginal_frame

    print(paste0("Study ", i, " done in ", end_time - start_time, " seconds"))
}

hr_frame_total <- hr_frame
results_frame <- bind_rows(results_frame)
hr_frame <- bind_rows(hr_frame)
hazard_intervals_frame <- bind_rows(hazard_intervals_frame)

## INTERPRET RESULTS ---------------------------------------------------------------------------

hazard_intervals_frame %>%
    group_by(time, factual_drug, health_before) %>%
    summarise(
        hazard_time = mean(hazard, na.rm = TRUE),
        var = var(hazard, na.rm = TRUE),
        lower_ci = quantile(hazard, 0.025, na.rm = TRUE),
        upper_ci = quantile(hazard, 0.975, na.rm = TRUE),
        conf_low = (hazard_time - 1.96 * sqrt(var / n())),
        conf_high = (hazard_time + 1.96 * sqrt(var / n())),
        hazard = hazard_time,
        var = sqrt(var)
    ) -> hazard_intervals_summary

# plot_hazard_intervals
hazard_intervals_summary %>%
    mutate(health_before = ifelse(health_before == "Sick", "Sick before", "Healthy before")) %>%
    filter(time <= time_study * month_choice) %>%
    mutate(factual_drug = ifelse(factual_drug == "1", "Treated", "Untreated")) %>%
    ggplot(aes(
        x = time / month_choice,
        y = hazard, col = as.factor(factual_drug), linetype = health_before
    )) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    geom_errorbar(aes(
        ymin = conf_low,
        ymax = conf_high,
        fill = factual_drug,
        linetype = health_before
    ), alpha = 0.8) +
    labs(
        y = "Hazard (Counting Process)", x = "Time (Years)",
        linewidth = "",
        color = "Treatment status",
        linetype = "Confounder",
        # label = "Marginal in the background"
    ) +
    ## add as a faint grey line the marginal hazard
    scale_y_continuous(limits = c(0, 0.2), breaks = seq(0, 0.2, by = 0.01)) +
    scale_x_continuous(breaks = seq(0, time_study * month_choice, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> plot_hazard_intervals

# Resulting confidence interval for truth

hr_frame %>%
    group_by(origin, study_num) %>%
    complete(
        time = full_seq(1:(time_study * month_choice), 1)
    ) %>%
    arrange(origin, study_num, time) %>%
    ungroup() %>%
    fill(hazard_ratio, .direction = "down") %>%
    filter(hazard_ratio != 0) %>%
    group_by(origin, time) %>%
    summarise(
        hazard_ratio_time = (mean(log(hazard_ratio), na.rm = TRUE)),
        var = var(log(hazard_ratio), na.rm = TRUE),
        lower_ci = exp(hazard_ratio_time - 1.96 * sqrt(var / n())),
        upper_ci = exp(hazard_ratio_time + 1.96 * sqrt(var / n())),
        var = sqrt(var),
        hazard_ratio_time = exp(hazard_ratio_time),
        lower_quantile = quantile(hazard_ratio, 0.025, na.rm = TRUE),
        upper_quantile = quantile(hazard_ratio, 0.975, na.rm = TRUE)
    ) -> hr_marginal_summary

hr_frame %>%
    pivot_longer(cols = c(surv_correct_0, surv_correct_1), names_to = "treatment", values_to = "surv_correct") %>%
    mutate(treatment = ifelse(treatment == "surv_correct_1", "Treated", "Untreated")) %>%
    group_by(origin, time, treatment) %>%
    summarise(
        surv = mean(surv_correct, na.rm = TRUE),
        var = var(surv_correct, na.rm = TRUE),
        lower_ci_mc = (surv - 1.96 * sqrt(var / n())),
        upper_ci_mc = (surv + 1.96 * sqrt(var / n())),
        var = sqrt(var),
        lower_ci = quantile(surv_correct, 0.025, na.rm = TRUE),
        upper_ci = quantile(surv_correct, 0.975, na.rm = TRUE)
    ) %>%
    filter(!str_detect(origin, "Cox")) -> survival_summary

## Plots ---------------------------------------------------------------------------

truth_per_year_clean_marginal_frame %>%
    group_by(time) %>%
    arrange(time) %>%
    filter(hazard_ratio != 0) %>%
    summarise(
        hazard_ratio_time = (mean(log(hazard_ratio), na.rm = TRUE)),
        var = var(log(hazard_ratio), na.rm = TRUE),
        lower_ci = exp(hazard_ratio_time - 1.96 * sqrt(var / n())),
        upper_ci = exp(hazard_ratio_time + 1.96 * sqrt(var / n())),
        hazard_ratio_time = exp(hazard_ratio_time),
        lower_quantile = quantile(hazard_ratio, 0.025, na.rm = TRUE),
        upper_quantile = quantile(hazard_ratio, 0.975, na.rm = TRUE),
        var = sqrt(var),
        at_risk = sum(n_risk_treated),
        at_risk_untreated = sum(n_risk_untreated),
        events = sum(n_month_treated),
        events_untreated = sum(n_month_untreated)
    ) -> truth_per_year_clean_marginal_summary

truth_per_year_clean_marginal_frame %>%
    group_by(time) %>%
    arrange(time) %>%
    filter(hazard_ratio != 0) %>%
    summarise(
        at_risk = mean(n_risk_treated),
        at_risk_untreated = mean(n_risk_untreated),
        events = mean(n_month_treated),
        events_untreated = mean(n_month_untreated),
        hazard_treated_time = (mean(log(hazard_treated), na.rm = TRUE)),
        hazard_untreated_time = (mean(log(hazard_untreated), na.rm = TRUE)),
        var_treated = var(log(hazard_treated), na.rm = TRUE),
        var_untreated = var(log(hazard_untreated), na.rm = TRUE),
        lower_ci_treated = exp((hazard_treated_time - 1.96 * sqrt(var_treated / n()))),
        upper_ci_treated = exp(hazard_treated_time + 1.96 * sqrt(var_treated / n())),
        lower_ci_untreated = exp((hazard_untreated_time - 1.96 * sqrt(var_untreated / n()))),
        upper_ci_untreated = exp(hazard_untreated_time + 1.96 * sqrt(var_untreated / n())),
        hazard_treated_time = exp(hazard_treated_time),
        hazard_untreated_time = exp(hazard_untreated_time)
    ) -> truth_per_year_clean_marginal_hazard_summary


# plot_truth_marginal_by_simulation
truth_per_year_clean_marginal_summary %>%
    filter(time <= time_study * month_choice_from_truth) %>%
    ## set start date to 1. jan 2005
    mutate(time = (time / month_choice_from_truth) * 12) %>%
    ggplot(aes(x = time, y = hazard_ratio_time)) +
    geom_point() +
    # geom_line() +
    geom_smooth(method = "loess", se = FALSE, col = pal_lancet("lanonc")(9)[1]) +
    geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.4) +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
    scale_y_continuous(
        breaks = seq(1.0, 1.8, 0.05),
        limits = c(1.0, 1.8) # ,
    ) +
    scale_x_continuous(
        limits = c(0, 240),
        breaks = seq(0, 240, by = 12),
        minor_breaks = seq(0, 240, by = 3), # optional: lighter monthly grid
        labels = function(x) {
            yrs <- x / 12
            sprintf("%d\n(%dy)", x, yrs) # e.g. "12\n(1y)"
        },
        name = "Time (Months and Years)"
    ) +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", linewidth = 1, color = pal_lancet("lanonc")(9)[1]) +
    labs(
        x = "Time (Months)",
        y = "Hazard Ratio (Counting Process)"
    ) -> plot_truth_marginal_by_simulation


# plot truth hazard plot plot_truth_marginal_by_simulation_hazard
truth_per_year_clean_marginal_hazard_summary %>%
    filter(time <= time_study * month_choice_from_truth) %>%
    pivot_longer(cols = c(hazard_treated_time, hazard_untreated_time), names_to = "treatment", values_to = "hazard") %>%
    ggplot(aes(x = time / month_choice_from_truth, y = hazard, col = treatment)) +
    geom_point() +
    geom_line() +
    # geom_smooth(method = "loess", se = FALSE, col = pal_lancet("lanonc")(9)[1]) +
    geom_errorbar(
        aes(
            ymin = lower_ci_treated,
            ymax = upper_ci_treated
        ),
        col = pal_lancet("lanonc")(9)[1],
        width = 0.4, alpha = 0.5
    ) +
    geom_errorbar(
        aes(
            ymin = lower_ci_untreated,
            ymax = upper_ci_untreated
        ),
        col = pal_lancet("lanonc")(9)[2],
        width = 0.4, alpha = 0.5
    ) +
    scale_y_continuous(
        breaks = seq(0, 0.05, 0.01),
        limits = c(0, 0.05) # ,
    ) +
    scale_color_lancet(labels = c("Treated", "Untreated")) +
    scale_x_continuous(
        breaks = seq(0, 20, 1)
    ) +
    # geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", linewidth = 1, color = pal_lancet("lanonc")(9)[1]) +
    labs(
        # title = "True marginal hazard ratio over time (Counting process) with 95% MC CI",
        x = "Time (Years)",
        col = "Treatment status",
        # subtitle = "No censoring",
        y = "Hazard (Counting Process)"
    ) +
    theme(legend.position = "bottom") -> plot_truth_marginal_by_simulation_hazard

# HERE

# Plot number of events plot_truth_marginal_by_simulation_events
truth_per_year_clean_marginal_hazard_summary %>%
    filter(time <= time_study * month_choice_from_truth) %>%
    pivot_longer(cols = c(events_untreated, events), names_to = "treatment", values_to = "num_events") %>%
    ggplot(aes(x = time / month_choice_from_truth, y = num_events, col = treatment)) +
    geom_point() +
    geom_line() +
    scale_color_lancet() +
    scale_y_continuous(
        breaks = seq(0, 100, 10),
        limits = c(0, 100) # ,
    ) +
    scale_color_lancet(labels = c("Treated", "Untreated")) +
    scale_x_continuous(
        breaks = seq(0, 20, 1)
    ) +
    # geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", linewidth = 1, color = pal_lancet("lanonc")(9)[1]) +
    labs(
        # title = "True marginal hazard ratio over time (Counting process) with 95% MC CI",
        x = "Time (Years)",
        col = "Treatment",
        # subtitle = "No censoring",
        y = "Number of events (Counting Process)"
    ) +
    theme(legend.position = "bottom") -> plot_truth_marginal_by_simulation_events


# three or 4 really good intervals.

## plot_hr_marginal_by_simulation_facet
hr_marginal_summary %>%
    mutate(origin = case_when(
        origin == "health before by q" ~ "Parametric g-formula",
        origin == "hazard_ratio_correct" ~ "IP-weighted MSM-model",
        TRUE ~ origin
    )) %>%
    # filter(time <= time_study * month_choice) %>%
    ggplot(aes(x = time / month_choice, y = hazard_ratio_time, col = origin)) +
    geom_point(size = 2) +
    geom_line() +
    geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.5) +
    scale_y_continuous(
        breaks = seq(1.15, 1.6, 0.05),
        limits = c(1.15, 1.6) # ,
        # labels = scales::percent_format(scale = 1)
    ) +
    scale_color_lancet() +
    geom_point(
        data = (truth_per_year_clean_marginal_summary %>%
            filter(time <= time_study * month_choice_from_truth)),
        aes(x = time / month_choice_from_truth, y = hazard_ratio_time),
        color = pal_lancet("lanonc")(9)[5],
        size = 1,
    ) +
    facet_wrap(vars(origin), ncol = 3) +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "black") +
    labs(
        x = "Time",
        col = "Method"
    ) +
    theme(legend.position = "bottom") -> plot_hr_marginal_by_simulation_facet

# utan facets - plot_hr_marginal_by_simulation_no_ribbon

hr_marginal_summary %>%
    mutate(origin = case_when(
        origin == "health before by q" ~ "Parametric g-formula",
        origin == "hazard_ratio_correct" ~ "IP-weighted MSM-model",
        TRUE ~ origin
    )) %>%
    filter(time <= time_study * month_choice) %>%
    ggplot(aes(x = time / month_choice, y = hazard_ratio_time, col = origin)) +
    geom_point(size = 2) +
    geom_line(size = 1) +
    # geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.5) +
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
        alpha = 0.2,
        fill = "lightgrey"
    ) +
    # ) +
    scale_y_continuous(
        breaks = seq(1.2, 1.6, 0.05),
        limits = c(1.2, 1.6) # ,
        # labels = scales::percent_format(scale = 1)
    ) +
    scale_x_continuous(
        breaks = seq(0, 20, 1)
    ) +
    scale_color_lancet() +
    geom_smooth(
        data = (truth_per_year_clean_marginal_summary %>%
            filter(time <= time_study * month_choice)),
        aes(x = time / month_choice, y = hazard_ratio_time, alpha = 0.2),
        color = "black", se = FALSE,
        size = 1,
        alpha = 0.2,
        linetype = "solid",
    ) +
    # facet_wrap(vars(origin), ncol = 3) +
    geom_hline(
        yintercept = lambda_0 / lambda_1,
        linetype = "solid",
        color = "black", size = 1, alpha = 1
    ) +
    labs(
        # title = "True marginal hazard ratio over time (Counting process) with 95% MC CI",
        x = "Time",
        col = "Method"
        # subtitle = "No censoring",
        # y = "Hazard Ratio"
    ) +
    theme(legend.position = "bottom") -> plot_hr_marginal_by_simulation_no_ribbon

# plot_survival_marginal_by_simulation_no_ribbon
survival_summary %>%
    mutate(origin = case_when(
        origin == "health before by q" ~ "Parametric g-formula",
        origin == "hazard_ratio_correct" ~ "IP-weighted MSM-model",
        TRUE ~ origin
    )) %>%
    filter(time <= time_study * month_choice) %>%
    mutate(time = (time / month_choice) * 12) %>%
    ggplot(aes(x = time, y = surv, col = origin, linetype = treatment)) +
    geom_point(size = 1) +
    geom_line(size = 1) +
    geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci, col = origin), alpha = 0.7) +
    scale_y_continuous(
        breaks = seq(0, 1, 0.05),
        limits = c(0, 1) # ,
        # labels = scales::percent_format(scale = 1)
    ) +
    scale_x_continuous(
        limits = c(0, 240),
        breaks = seq(0, 240, by = 12),
        minor_breaks = seq(0, 240, by = 3),
        labels = function(x) {
            yrs <- x / 12
            sprintf("%d\n(%dy)", x, yrs)
        },
        name = "Time (Months and Years)"
    ) +
    labs(
        x = "Time",
        col = "Method",
        linetype = "Treatment status",
        y = "Survival Probability"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") -> plot_survival_marginal_by_simulation_no_ribbon


# plot_survival_marginal_by_simulation_no_ribbon
survival_summary %>%
    mutate(origin = case_when(
        origin == "health before by q" ~ "Parametric g-formula",
        origin == "hazard_ratio_correct" ~ "IP-weighted MSM-model",
        TRUE ~ origin
    )) %>%
    filter(time <= time_study * month_choice) %>%
    mutate(time = (time / month_choice)) %>%
    ggplot(aes(x = time, y = surv, col = treatment)) +
    geom_point(size = 1) +
    geom_line(size = 1) +
    geom_errorbar(aes(ymin = lower_ci_mc, ymax = upper_ci_mc, col = treatment), alpha = 0.7) +
    scale_y_continuous(
        breaks = seq(0, 1, 0.05),
        limits = c(0, 1) # ,
        # labels = scales::percent_format(scale = 1)
    ) +
    labs(
        x = "Time (Years)",
        col = "Method",
        linetype = "Treatment status",
        y = "Survival Probability"
    ) +
    facet_wrap(vars(origin), ncol = 3) +
    scale_color_lancet() +
    theme(legend.position = "bottom") -> plot_survival_marginal_by_simulation_no_ribbon_facet

# plot_health
## get confidence and variance of the estimates

## recreate above table with the estimates and confidence intervals from the new results frame

results_frame %>%
    clean_names() %>%
    group_by(origin, term, study_num) %>%
    mutate(time_1_create = str_detect(term, "time")) %>%
    mutate(time_1_create = if_else(str_detect(term, "factual_drug1"), TRUE, time_1_create)) %>%
    mutate(significant = if_else(log(conf_low) <= log(1) & log(conf_high) >= log(1), 0, 1), ) %>%
    group_by(origin, term) %>%
    mutate(
        est_mean = (mean(log(estimate), na.rm = TRUE))
    ) %>%
    left_join(Truth, by = c("term" = "term_pure")) %>%
    mutate(
        bias_elim_coverage = if_else(log(conf_low) <= est_mean & est_mean <= log(conf_high), 1, 0),
        bias = log(estimate) - log(`hazard ratio`),
        coverage = if_else(log(conf_low) <= log(`hazard ratio`) & log(`hazard ratio`) <= log(conf_high), 1, 0)
    ) %>%
    group_by(origin, term) %>%
    rename(hazard_ratio = estimate) %>%
    summarise(
        mean_bias_coverage = mean(bias_elim_coverage, na.rm = TRUE),
        cov = mean(coverage, na.rm = TRUE),
        est_mean = (mean(log(hazard_ratio), na.rm = TRUE)),
        var = var(log(hazard_ratio), na.rm = TRUE),
        conf_low = exp(est_mean - 1.96 * sqrt(var / n())),
        conf_high = exp(est_mean + 1.96 * sqrt(var / n())),
        significance_p = mean(significant, na.rm = TRUE),
        bias = mean(bias, na.rm = TRUE),
        bias_exp = exp(bias),
        est_mean_log = est_mean,
        est_mean = exp(est_mean),
        var = sqrt(var),
        lower_quantile = quantile(hazard_ratio, 0.25, na.rm = TRUE),
        upper_quantile = quantile(hazard_ratio, 0.75, na.rm = TRUE),
        conf_low_05 = quantile(hazard_ratio, 0.025, na.rm = TRUE),
        conf_high_05 = quantile(hazard_ratio, 0.975, na.rm = TRUE),
        min = min(est_mean, na.rm = FALSE),
        max = max(est_mean, na.rm = FALSE),
        est_median = exp(median(log(hazard_ratio), na.rm = TRUE)),
        # Add a count of number of studies and number of estimates inside the confidence interval
        n_studies = n_distinct(study_num)
    ) %>%
    mutate(
        "CI width" = conf_high - conf_low,
        # coverage = n_estimates_in_ci / n_studies
    ) -> summed_results_all


summed_results_all -> summed_results

summed_results_all %>%
    dplyr::select(origin, term, est_mean, est_mean_log, var, conf_low, conf_high, `CI width`, conf_low_05, conf_high_05, significance_p, mean_bias_coverage) %>%
    arrange(term, origin) -> summed_results_all_for_table

write.csv(summed_results_all_for_table, "tables/simulation1_summed_results_all_for_table.csv", row.names = FALSE)

# repeat for health
results_health %>%
    group_by(term) %>%
    clean_names() %>%
    # filter(term == "factual_drug1") %>%
    filter(term != "factual_drug") %>%
    filter(term != "GLOBAL") %>%
    dplyr::select(
        models_est_cox_correct = (cox_models_tidy_estimate),
        ipw_cox_models_est_correct = (ipw_models_tidy_estimate),
        high = ipw_models_conf_high,
        low = ipw_models_tidy_conf_low,
        cox_high = cox_models_conf_high,
        cox_low = cox_models_tidy_conf_low,
        study_num
    ) %>%
    pivot_longer(cols = models_est_cox_correct:ipw_cox_models_est_correct, names_to = "origin", values_to = "estimate") %>%
    group_by(origin, term, study_num) %>%
    mutate(significant = if_else(log(cox_low) <= log(1) & log(cox_high) >= log(1), 0, 1)) %>%
    left_join(Truth, by = c("term" = "term_pure")) %>%
    filter(!is.na(cox_high)) %>%
    group_by(origin, term) %>%
    mutate(
        est_mean = (mean(log(estimate), na.rm = TRUE))
    ) %>%
    mutate(
        bias_elim_coverage = if_else(log(cox_low) <= est_mean & est_mean <= log(cox_high), 1, 0),
        bias = log(estimate) - log(`hazard ratio`),
        coverage = if_else(log(cox_low) <= log(`hazard ratio`) & log(`hazard ratio`) <= log(cox_high), 1, 0)
    ) %>%
    group_by(origin, term) %>%
    rename(hazard_ratio = estimate) %>%
    summarise(
        est_mean = (mean(log(hazard_ratio), na.rm = TRUE)),
        var = var(log(hazard_ratio), na.rm = TRUE),
        conf_low = exp(est_mean - 1.96 * sqrt(var / n())),
        conf_high = exp(est_mean + 1.96 * sqrt(var / n())),
        bias = mean(bias, na.rm = TRUE),
        bias_exp = exp(bias),
        est_mean_log = est_mean,
        est_mean = exp(est_mean),
        var = sqrt(var),
        significance_p = mean(significant, na.rm = TRUE),
        mean_bias_coverage = mean(bias_elim_coverage, na.rm = TRUE),
        cov = mean(coverage, na.rm = TRUE),
        lower_quantile = quantile(hazard_ratio, 0.25, na.rm = TRUE),
        upper_quantile = quantile(hazard_ratio, 0.75, na.rm = TRUE),
        conf_low_05 = quantile(hazard_ratio, 0.025, na.rm = TRUE),
        conf_high_05 = quantile(hazard_ratio, 0.975, na.rm = TRUE),
        min = min(est_mean, na.rm = FALSE),
        max = max(est_mean, na.rm = FALSE),
        est_median = exp(median(log(hazard_ratio), na.rm = TRUE)),
        # Add a count of number of studies and number of estimates inside the confidence interval
        n_studies = n_distinct(study_num)
    ) %>%
    mutate(
        "CI width" = conf_high - conf_low,
        # coverage = n_estimates_in_ci / n_studies
    ) -> summed_results_health


rbind(summed_results, summed_results_health) -> results_for_plotting

# a little clean up
results_for_plotting %>%
    group_by(origin, term) %>%
    clean_names() %>%
    # filter(term == "factual_drug1") %>%
    arrange(-bias) %>%
    ## category correct or not
    mutate(biased = if_else(str_detect(origin, "orrect"), "Correct", "Misspecified")) %>%
    ## fix the origin names
    mutate(origin = case_when(
        origin == "models_est_cox_inst" ~ "Cox Model",
        origin == "ipw_models_cox_est_inst" ~ "IP weighted Cox",
        origin == "models_est_cox_correct" ~ "Cox Model",
        origin == "ipw_cox_models_est_correct" ~ "IP weighted Cox",
        origin == "Correct ipw msm-model" ~ "IP MSM",
        origin == "Wrong ipw msm-model" ~ "IP MSM",
        origin == "Correct Q-model" ~ "G-formula",
        origin == "Wrong Q-model" ~ "G-formula",
        TRUE ~ origin
    )) %>%
    filter(origin != "IP MSM") %>%
    filter(origin != "IP weighted Cox") -> results_for_plotting

# plot results all
results_for_plotting %>%
    filter(biased == "Correct") %>%
    filter(term == "factual_drug1") %>%
    ggplot(aes(
        x = origin,
        middle = est_median,
        upper = upper_quantile,
        lower = lower_quantile,
        ymin = est_median,
        ymax = est_median
    )) +
    geom_boxplot(stat = "identity") +
    # geom_errorbar(aes(ymin = conf_low, ymax = conf_high), width = 0.2) +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "black") +
    geom_point(aes(y = est_mean),
        color = pal_lancet("lanonc")(9)[2], size = 3, shape = 18
    ) +
    geom_errorbar(aes(ymin = conf_low, ymax = conf_high), width = 0.3, col = pal_lancet("lanonc")(9)[2], alpha = 0.8) +
    scale_y_continuous(
        breaks = seq(1.2, 1.8, 0.05),
        limits = c(1.2, 1.8) # ,
        # labels = scales::percent_format(scale = 1)
    ) +
    labs(
        x = "Models (Conditional estimates)",
        y = "Monte Carlo Model Estimate of Conditional Hazard Ratios"
    ) -> plot_results_all

## Table for the main summary statistics

results_for_plotting %>%
    filter(biased == "Correct") %>%
    group_by(origin, term) %>%
    clean_names() %>%
    # filter(term == "factual_drug1") %>%
    # dplyr::select(-term) %>%
    mutate(
        # cov_prob = n_estimates_in_ci / n_studies,
        across(where(is.numeric), ~ round(.x, 3))
    ) %>%
    arrange(abs(bias)) -> results_for_table

write.csv(results_for_table, "tables/simulation1_results_for_table_conditional.csv", row.names = TRUE)

end_time <- Sys.time()
execution_time <- end_time - start_time

print(paste("Execution time:", execution_time))

## Get the marginal and save all ------------------------------------------
plot_hazard_intervals

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_hazard_intervals.png",
    plot = plot_hazard_intervals,
    width = 8, height = 7, dpi = 1100
)

plot_truth_marginal_by_simulation

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_truth_marginal.png",
    plot = plot_truth_marginal_by_simulation,
    width = 10, height = 8, dpi = 1100
)

plot_truth_marginal_by_simulation_hazard

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_truth_marginal_hazard.png",
    plot = plot_truth_marginal_by_simulation_hazard,
    width = 8, height = 7, dpi = 1100
)

plot_hr_marginal_by_simulation_facet

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_hr_marginal_facet.png",
    plot = plot_hr_marginal_by_simulation_facet,
    width = 15, height = 6, dpi = 1100
)

plot_hr_marginal_by_simulation_no_ribbon

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_hr_marginal_no_ribbon.png",
    plot = plot_hr_marginal_by_simulation_no_ribbon,
    width = 7, height = 7, dpi = 1100
)

plot_results_all

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_results_all_conditional.png",
    plot = plot_results_all,
    width = 7, height = 7, dpi = 1100
)

plot_survival_marginal_by_simulation_no_ribbon

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation1_plot_survival_marginal_no_ribbon.png",
    plot = plot_survival_marginal_by_simulation_no_ribbon,
    width = 8, height = 7, dpi = 1100
)

plot_survival_marginal_by_simulation_no_ribbon_facet

ggsave("plots/survival_marginal_by_simulation_no_ribbon_facet.png",
    plot = plot_survival_marginal_by_simulation_no_ribbon_facet,
    width = 8, height = 4
)

whole_study_data %>%
    filter(study_num == 1) %>%
    ungroup() %>%
    dplyr::select(time, T_fact, T_censor, health_before, factual_drug, neighborhood, instrument, gender, age, income, censor_with_cause) %>%
    mutate(instrument = recode(instrument, `0` = "I = 0", `1` = "I = 1 ")) %>%
    # summarise(
    # n_month = sum(event_months),
    #    n_risk = n(),
    # hazard = sum(event_months) / n() ## keep empty rows
    # ) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "A=0", `1` = "A=1")) %>%
    mutate(censor_with_cause = recode(censor_with_cause, "Admin censor" = "Study end", "T_censor" = "Censored", "Not censored" = "Event")) %>%
    ungroup() %>%
    ggpairs( # Select relevant numeric variables
        mapping = aes(fill = as.factor(factual_drug)), # Color by health_before
        # lower = list(continuous = wrap("smooth", col = "darkgrey", method = "loess", se = FALSE, alpha = 0.8, size = 0.5)), # Add regression lines
        # lower = list(combo = "count"),
        diag = list(continuous = wrap("densityDiag", alpha = 0.5, position = "identity")), # Density plots on diagonal
        # upper = list(continuous = ggally_density, combo = "box_no_facet"),
        columnLabels = c(
            "Y\nEvent time\n observed",
            "Survival time",
            "Survival time\nCensor",
            "Health before",
            "Treatment",
            "Neighborhood",
            "Instrument",
            "Gender",
            "Age",
            "Income",
            "Censor type"
        ),
        labeller = "label_value",
        axisLabels = "show",
        legend = 2, , proportions = "auto"
    ) +
    theme(
        legend.position = "bottom",
        legend.box = "horizontal",
        axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8),
        strip.text = element_text(size = 8), # top labels if you show them
        axis.title = element_text(size = 8),
        legend.title = element_text(size = 8),
        column.labels = element_text(size = 8),
        legend.text = element_text(size = 8),
        text = element_text(size = 8)
    ) +
    theme(base_size = 8) +
    labs(
        # title = "All covariates and how they affect time to event.",
        # subtitle = "Colored by treated vs untreated as indicated by factual_drug column",
        fill = "Treatment group"
    ) +
    scale_fill_lancet() -> sim_2

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation2_plot_all_descriptive.png",
    plot = sim_2,
    width = 12, height = 15, dpi = 1100
)


## save stuff

# dir.create("tables/sim1")

# whole_study_data %>%
#     # age intervals
#     mutate(age_group = case_when(
#         age < 30 ~ "<30",
#         age >= 30 & age < 40 ~ "30-39",
#         age >= 40 & age < 50 ~ "40-49",
#         age >= 50 & age < 60 ~ "50-59",
#         age >= 60 & age < 75 ~ "60-74",
#         age >= 75 ~ "75+"
#     )) %>%
#     group_by(age_group, factual_drug) %>%
#     summarise(
#         n = n(),
#     ) %>%
#     pivot_wider(names_from = factual_drug, values_from = n, names_prefix = "A") %>%
#     mutate(total = A0 + A1) %>%
#     mutate(percent_A1 = A1 / total * 100)

# ggsave(paste("plots/", formula, ".png"), plot_results_all, width = 10, height = 6)



## EXTRA
