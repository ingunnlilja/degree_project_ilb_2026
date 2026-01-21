# Source the parameters for the simulation
# if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
#    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
# }

# This script created the ibuprofen example and the counting process visualization

library(broom)
library(gtsummary)

month_choice <- 12 / 12
# time is in years

whole_study_data %>%
    filter(study_num == 1) -> study

## plot weight distribution
# months clean and treated

whole_study_data %>%
    filter(study_num == 1) %>%
    ungroup() %>%
    dplyr::select(ssn, T_fact, T2, factual_drug, age, health_before, neighborhood, gender, time, censor_with_cause, instrument, study_num) %>%
    mutate(survtime = ceiling(T2 * month_choice)) %>%
    mutate(survtime = if_else(survtime > 40 * month_choice, 40 * month_choice, survtime)) %>%
    group_by(ssn) %>%
    uncount(survtime, .remove = F) %>%
    mutate(time = seq_along(ssn)) %>%
    # filter(time <= time_study*1.5) %>%
    ungroup() %>%
    mutate(
        Treatment = "Treated",
        event_months = if_else(time == survtime, 1, 0),
        # time squared term
        timesq = time * time
    ) %>%
    group_by(time = (time), Treatment, .drop = FALSE) %>%
    summarise(
        n_month = sum(event_months),
        n_risk = n(),
        hazard = sum(event_months) / n() ## keep empty rows
    ) -> months_clean_treated

## months clean treated with health before

# save -> whole_study_data
whole_study_data %>%
    filter(study_num == 1) %>%
    ungroup() %>%
    dplyr::select(ssn, T_fact, T2, factual_drug, age, health_before, neighborhood, gender, time, censor_with_cause, instrument, study_num) %>%
    mutate(survtime = ceiling(T2 * month_choice)) %>%
    mutate(survtime = if_else(survtime > 40 * month_choice, 40 * month_choice, survtime)) %>%
    group_by(ssn) %>%
    uncount(survtime, .remove = F) %>%
    mutate(time = seq_along(ssn)) %>%
    # filter(time <= time_study*1.5) %>%
    ungroup() %>%
    mutate(
        Treatment = "Treated",
        event_months = if_else(time == survtime, 1, 0),
        # time squared term
        timesq = time * time
    ) %>%
    group_by(time = (time), Treatment, health_before, .drop = FALSE) %>%
    summarise(
        n_month = sum(event_months),
        n_risk = n(),
        hazard = sum(event_months) / n() ## keep empty rows
    ) -> months_clean_treated_health_before

# months clean and untreated

whole_study_data %>%
    filter(study_num == 1) %>%
    ungroup() %>%
    dplyr::select(ssn, T_fact, T2, factual_drug, age, health_before, neighborhood, gender, time, censor_with_cause, instrument, study_num) %>%
    mutate(survtime = ceiling(T02 * month_choice)) %>%
    mutate(survtime = if_else(survtime > 40 * month_choice, 40 * month_choice, survtime)) %>%
    group_by(ssn) %>%
    uncount(survtime, .remove = F) %>%
    mutate(time = seq_along(ssn)) %>%
    # filter(time <= time_study * 1.5) %>%
    ungroup() %>%
    mutate(
        Treatment = "Untreated",
        event_months = if_else(time == survtime, 1, 0),
        # time squared term
        timesq = time * time
    ) %>%
    group_by(time = (time), Treatment, .drop = FALSE) %>%
    summarise(
        n_month = sum(event_months),
        n_risk = n(),
        hazard = sum(event_months) / n() ## keep empty rows
    ) -> months_clean_untreated

## health before

whole_study_data %>%
    filter(study_num == 1) %>%
    ungroup() %>%
    dplyr::select(ssn, T_fact, T2, factual_drug, age, health_before, neighborhood, gender, time, censor_with_cause, instrument, study_num) %>%
    mutate(survtime = ceiling(T02 * month_choice)) %>%
    mutate(survtime = if_else(survtime > 40 * month_choice, 40 * month_choice, survtime)) %>%
    group_by(ssn) %>%
    uncount(survtime, .remove = F) %>%
    mutate(time = seq_along(ssn)) %>%
    # filter(time <= time_study * 1.5) %>%
    ungroup() %>%
    mutate(
        Treatment = "Untreated",
        event_months = if_else(time == survtime, 1, 0),
        # time squared term
        timesq = time * time
    ) %>%
    group_by(time = (time), Treatment, health_before, .drop = FALSE) %>%
    summarise(
        n_month = sum(event_months),
        n_risk = n(),
        hazard = sum(event_months) / n() ## keep empty rows
    ) -> months_clean_untreated_health_before

## bind the columns together
months_clean_treated %>%
    bind_rows(months_clean_untreated) %>%
    pivot_wider(
        names_from = Treatment,
        values_from = c(hazard, n_risk, n_month)
    ) %>%
    clean_names() %>%
    mutate(hazard_ratio = hazard_treated / hazard_untreated) %>%
    mutate(time = as.integer(time)) %>%
    arrange(time) %>%
    group_by(time) %>%
    mutate(
        hazard_ratio = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)
    ) %>%
    ## find the standard error of the hazard ratio
    mutate(
        se = sqrt(1 / (hazard_treated * n_risk_treated) + 1 / (hazard_untreated * n_risk_untreated)),
        lower_ci = hazard_ratio * exp(-1.96 * se),
        upper_ci = hazard_ratio * exp(1.96 * se)
    ) %>%
    filter(!is.na(hazard_ratio)) %>%
    ungroup() -> truth_per_year_clean_marginal

## and health before

## bind the columns together
months_clean_treated_health_before %>%
    bind_rows(months_clean_untreated_health_before) %>%
    pivot_wider(
        names_from = Treatment,
        values_from = c(hazard, n_risk, n_month)
    ) %>%
    clean_names() %>%
    mutate(hazard_ratio = hazard_treated / hazard_untreated) %>%
    mutate(time = as.integer(time)) %>%
    arrange(time) %>%
    group_by(time) %>%
    mutate(
        hazard_ratio = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)
    ) %>%
    ## find the standard error of the hazard ratio
    mutate(
        se = sqrt(1 / (hazard_treated * n_risk_treated) + 1 / (hazard_untreated * n_risk_untreated)),
        lower_ci = hazard_ratio * exp(-1.96 * se),
        upper_ci = hazard_ratio * exp(1.96 * se)
    ) %>%
    filter(!is.na(hazard_ratio)) %>%
    ungroup() -> truth_per_year_clean_marginal_health_before


truth_per_year_clean_marginal_health_before %>%
    # filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    # filter(time / month_choice <= time_study * 2) %>%
    pivot_longer(
        cols = c(n_risk_treated, n_risk_untreated),
        names_to = "type",
        values_to = "n"
    ) %>%
    mutate(Group = recode(type,
        `n_risk_treated` = "Not taking to taking other measures ratio in treated group",
        `n_risk_untreated` = "Not taking to taking other measures ratio in untreated group"
    )) %>%
    dplyr::select(time, health_before, Group, n) %>%
    spread(health_before, n) %>%
    mutate(group_ratio = Healthy / Sick) %>%
    filter(time <= 14) %>%
    ggplot(aes(time, group_ratio, col = Group)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    geom_line() +
    geom_point(aes(color = Group)) +
    # facet_wrap(~type) +
    # geom_hline(yintercept = 1 - difference_between_previous_health_groups_study, linetype = "dashed", color = "black") +
    # geom_text(aes(x = 10, y = 0.8, label = "True ratio of healthy to sick at start of study"), color = "black", size = 1) +
    # use annotation instead of geom_text
    # annotate("text", x = 10, y = 0.9, label = "True ratio of healthy to sick in treated and untreated at start of study", color = "black", size = 2) +
    labs(
        y = "Ratio of taking other measures (No / Yes)",
        title = NULL,
        x = "Time (Days)",
        subtitle = NULL,
        label = "Counting process view of changes in risk set over time"
    ) +
    scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, by = 1)) +
    scale_x_continuous(breaks = seq(0, 40, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> p0

truth_per_year_clean_marginal %>%
    # filter(time / month_choice <= time_study*3) %>%
    # filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    # filter(n_month_treated > 0.001 * n & n_month_untreated > 0.001 * n) %>%
    filter(time / month_choice <= 20) %>%
    # nrow()
    ggplot(aes(time / month_choice, hazard_ratio)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    geom_line() +
    # geom_line(aes(y = n_risk_untreated), col = "red") +
    geom_point() +
    geom_smooth(method = "loess", se = FALSE, color = "lightgrey", fill = "lightblue") +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.2) +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "black") +
    labs(
        y = "Hazard ratio", x = "Time (Years)",
        title = "Estimated marginal true hazard ratio over time. Clean data.",
        subtitle = "No censoring (clean) estimated truth and true (simulated as conditional) hazard ratio shown as a dashed black line",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    # scale_y_continuous(limits = c(0.4, 2), breaks = seq(0.4, 2, by = 0.05)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> p01

truth_per_year_clean_marginal_health_before %>%
    # filter(time / month_choice <= time_study*3) %>%
    filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    # filter(n_month_treated > 0.001 * n & n_month_untreated > 0.001 * n) %>%
    filter(time <= time_study * 1.5) %>%
    # nrow()
    ggplot(aes(time, hazard_ratio, col = health_before)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    geom_line() +
    # geom_line(aes(y = n_risk_untreated), col = "red") +
    geom_point() +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.2) +
    geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "black") +
    labs(
        y = "Hazard ratio", x = "Time (Years)",
        title = "Estimated marginal true hazard ratio over time. Clean data.",
        subtitle = "No censoring (clean) estimated truth and true (simulated as conditional) hazard ratio shown as a dashed black line",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    # scale_y_continuous(limits = c(0.4, 2), breaks = seq(0.4, 2, by = 0.05)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> p02
## setup cox model

whole_study_data %>%
    filter(study_num == 1) %>%
    mutate(censor_none = if_else(T_fact > 20, 0, censor_none)) %>%
    mutate(censor = if_else(time > 20, 0, censor)) %>%
    mutate(censor_with_cause = if_else(time > 20, "Admin censor", censor_with_cause)) %>%
    mutate(
        T_fact_double = T_fact,
        T_fact = ceiling(if_else(T_fact > 20, 20, T_fact)),
        time_double = time,
        time = ceiling(if_else(time > 20, 20, time))
    ) -> study


## Find survival from person month data

# IPW
ipw_formula_per_study <- formula("factual_drug ~ health_before + gender + age + neighborhood + instrument")

prob_treatment <- predict(glm(ipw_formula_per_study, data = study, family = binomial(link = "logit")), type = "response") %>%
    as_tibble() %>%
    pull()

ipw_num <- glm(factual_drug ~ 1, data = study, family = binomial(link = "logit"))

p_mean_treatment <- predict(ipw_num, type = "response") %>%
    as_tibble() %>%
    pull()

weights <- ifelse(study$factual_drug == 1, p_mean_treatment / prob_treatment, (1 - p_mean_treatment) / (1 - prob_treatment))

study$weights <- weights

coxph(Surv(T_fact, censor_none) ~ strata(factual_drug) + health_before, data = study, method = "breslow") -> cox_model_strata


coxph(Surv(T_fact, censor_none) ~ (factual_drug) + (health_before), data = study, method = "breslow") -> cox_model

tidy(cox_model, exponentiate = TRUE, conf.int = TRUE) %>%
    ## mutate across all to round numeric columns to 3 decimals
    mutate(across(where(is.numeric), ~ round(., 3))) %>%
    clean_names()

coxph(Surv(T_fact, censor_none) ~ (factual_drug), data = study, weights = study$weights, method = "breslow", robust = TRUE) -> cox_model_weighted
tidy(cox_model_weighted, exponentiate = TRUE, conf.int = TRUE) %>%
    ## mutate across all to round numeric columns to 3 decimals
    mutate(across(where(is.numeric), ~ round(., 3))) %>%
    clean_names()
coxph(Surv(T_fact, censor_none) ~ strata(factual_drug), data = study, weights = study$weights, method = "breslow", robust = TRUE) -> cox_model_weighted_strata

coxph(Surv(T_fact, censor_none) ~ factual_drug * health_before, data = study, method = "breslow") -> cox_model_interaction

## and strata for health
coxph(Surv(T_fact, censor_none) ~ factual_drug, data = study, method = "breslow") -> cox_model_marginal

library(vctrs)
library(geepack)

## for ibuprofen case 12 hours needed

month_choice <- 2

study %>%
    ## sample 100 individuals to speed up
    # sample_n(10000) %>%
    mutate(censor_none = if_else(ceiling(T_fact_double * month_choice) > 40, 0, 1)) %>%
    dplyr::select(ssn, T_fact_double, censor_none, factual_drug, age, health_before, time, censor_with_cause, instrument, study_num, weights) %>%
    mutate(survtime = ceiling(T_fact_double * month_choice)) %>%
    mutate(survtime = if_else(survtime > 40, 40, survtime)) %>%
    # ggplot(aes(x = survtime, col = as.factor(censor_none))) + geom_histogram(bins = 40)
    {
        # fast expand rows: like tidyr::uncount(survtime), but vectorized
        idx <- vec_rep_each(seq_len(nrow(.)), .$survtime)
        out <- .[idx, , drop = FALSE]
        out
    } %>%
    # month index within person (no rowwise)
    mutate(time = row_number(), .by = ssn) %>%
    mutate(
        event_months = if_else(time == survtime & censor_none == 1, 1, 0),
        # time squared term
        timesq = time * time
    ) -> months

surv_model <- geeglm(event_months == 1 ~ factual_drug * (time), data = months, family = binomial(link = "logit"), id = months$ssn, weights = months$weights, corstr = "independence")
surv_model_no_wt <- geeglm(event_months == 1 ~ factual_drug * (time) + health_before + health_before:time, data = months, family = binomial(link = "logit"), id = months$ssn, corstr = "independence")

tidy(surv_model_no_wt, exponentiate = TRUE, conf.int = TRUE) %>%
    ## mutate across all to round numeric columns to 3 decimals
    mutate(across(where(is.numeric), ~ round(., 3))) %>%
    clean_names() -> surv_model_tidy_to_save

tidy(surv_model, exponentiate = TRUE, conf.int = TRUE) %>%
    ## mutate across all to round numeric columns to 3 decimals
    mutate(across(where(is.numeric), ~ round(., 3))) %>%
    clean_names() -> surv_model_tidy_to_save

write_csv(surv_model_tidy_to_save, "tables/clean_surv_model_tidy_to_save.csv")

new_data <- crossing(
    health_before = c("Healthy", "Sick"),
    factual_drug = c("0", "1"),
    time = seq(1, 40)
)

months_0 <- tibble(
    time = seq(1, 40),
    # timesq = time * time,
    factual_drug = "0"
)

months_1 <- tibble(
    time = seq(1, 40),
    # timesq = time * time,
    factual_drug = "1"
)

rbind(months_0, months_1) -> time_data

time_data %>%
    mutate(
        p_event = predict(surv_model, type = "response", newdata = time_data)
    ) %>%
    group_by(factual_drug) %>%
    mutate(surv = cumprod(1 - p_event)) %>%
    arrange(time, (factual_drug)) %>%
    ungroup() %>%
    mutate(hazard_ratio = p_event / lag(p_event)) -> surv_data_curve
# opposite of lag

# surv_data_curve %>%
#     arrange(time, factual_drug) %>%
#     #mutate(hazard_ratio = p_event / lag(p_event)) %>%
#     filter(factual_drug == "1") %>%
#     ggplot(aes(x = time, y = hazard_ratio)) +
#     expand_limits(y = c(1.25, 1.75)) +
#     geom_line(size = 1, alpha = 0.8)

library(riskRegression)

times <- 1:20

nd0 <- transform(study, factual_drug = "0") %>%
    ## random 10% sample of the data to speed up survfit
    sample_frac(0.1)
nd1 <- transform(study, factual_drug = "1") %>%
    sample_frac(0.1)

sf0 <- survfit(cox_model_strata, newdata = nd0)
sf1 <- survfit(cox_model_strata, newdata = nd1)

sf0 %>%
    broom::tidy(conf.int = T) %>%
    group_by(time) %>%
    summarise(estimate = mean(estimate), strata = "0") %>%
    mutate(model = "Cox Adjusted") -> sf0_tidy_plot

sf1 %>%
    broom::tidy(conf.int = T) %>%
    group_by(time) %>%
    summarise(estimate = mean(estimate), strata = "1") %>%
    mutate(model = "Cox Adjusted") -> sf1_tidy_plot

survfit(cox_model_strata) %>%
    broom::tidy(conf.int = T) %>%
    filter(time <= 20) %>%
    mutate(model = "Cox Adjusted") -> cox_strata_tidy_plot

survfit(cox_model_weighted_strata) %>%
    broom::tidy(conf.int = T) %>%
    filter(time <= 20) %>%
    mutate(model = "Cox Weighted Marginal") %>%
    # mutate(factual_drug = strata) %>%
    bind_rows(sf0_tidy_plot) %>%
    bind_rows(sf1_tidy_plot) -> cox_weighted_strata_combined_adjusted

cox_weighted_strata_combined_adjusted %>%
    ungroup() %>%
    dplyr::select(time, estimate, strata, model) %>%
    pivot_wider(names_from = model, values_from = estimate) %>%
    mutate(diff = `Cox Adjusted` - `Cox Weighted Marginal`, time = time, strata = strata, .keep = "used") %>%
    filter(time <= 20) %>%
    ggplot(aes(x = time, y = diff, color = strata)) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    labs(
        y = "Survival probability differences",
        x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") +
    ## show all x axis labels from 0 to 1
    scale_y_continuous(breaks = seq(-0.05, 0.05, by = 0.01)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(-0.05, 0.05)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) -> p_diff

ggsave("plots/clean_survival_adjusted_weighted_per_day_diff.png", p_diff, width = 5, height = 5, dpi = 900)

cox_weighted_strata_combined_adjusted %>%
    ggplot(aes(x = time, y = estimate, color = strata, linetype = model)) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    geom_line(aes(x = time, y = 1 - estimate, color = strata, linetype = model), size = 1, alpha = 0.1) +
    geom_point(aes(x = time, y = 1 - estimate, color = strata, linetype = model), size = 1, alpha = 0.1) +
    scale_x_continuous(limits = c(1, 20), breaks = seq(1, 20, 1)) +
    scale_y_continuous(breaks = seq(0, 1, by = 0.1)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(0, 1)) +
    labs(
        y = "Survival probability",
        x = "Time (Days)",
        linetype = "Model",
        color = "Ibuprofen (1 = Yes)"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") -> p1

ggsave("plots/clean_survival_adjusted_weighted_per_day.png", p1, width = 5, height = 5, dpi = 900)

with(
    study,
    data.frame(
        factual_drug = c("0", "1", "0", "1"),
        health_before = c("Sick", "Sick", "Healthy", "Healthy")
    )
) -> test

rownames(test) <- c("A_0_sick", "A_1_sick", "A_0_healthy", "A_1_healthy")

## unite the three versions and plot all
survfit(cox_model, newdata = test, data = study) %>%
    broom::tidy(conf.int = T, exponentiate = T) %>%
    clean_names() %>%
    pivot_longer(cols = estimate_a_0_sick:estimate_a_1_healthy, names_to = "strata", values_to = "estimate") %>%
    mutate(strata = str_replace_all(strata, c(
        "estimate_a_0_sick" = "Untreated but uses other measures",
        "estimate_a_1_sick" = "Ibuprofen and other",
        "estimate_a_0_healthy" = "No treatments",
        "estimate_a_1_healthy" = "Only ibuprofen"
    ))) %>%
    mutate(model = "Cox adjusted") -> cox_strata_tidy

# survfit(cox_model_weighted_strata) %>%
survfit(cox_model_weighted, newdata = head(test, 2), data = study) %>%
    broom::tidy(conf.int = T, exponentiate = T) %>%
    clean_names() %>%
    pivot_longer(cols = estimate_a_0_sick:estimate_a_1_sick, names_to = "strata", values_to = "estimate") %>%
    mutate(strata = str_replace_all(strata, c("estimate_a_0_sick" = "0", "estimate_a_1_sick" = "1"))) %>%
    mutate(model = "Cox Marginal with IP weights") -> cox_weighted_tidy


surv_data_curve %>%
    # filter(factual_drug == "1") %>%
    rename(
        estimate = surv,
        # strata = factual_drug
    ) %>%
    mutate(strata = factual_drug) %>%
    mutate(model = "GLM per day") %>%
    # dplyr::select(time, estimate, strata, model) %>%
    bind_rows(cox_strata_tidy) %>%
    bind_rows(cox_weighted_tidy) %>%
    ungroup() %>%
    #    filter(model != "Cox Strata") %>%
    mutate(cond_marg = if_else(model == "GLM per day", "Marginal",
        if_else(model == "Cox Weighted", "Marginal", "Conditional")
    )) %>%
    mutate(treat = if_else(strata == "1" | str_detect(strata, "Ibu") | str_detect(strata, "ibu"), "1", "0")) %>%
    mutate(ibu = if_else((str_detect(strata, "other")) & model == "Cox adjusted", "Other measures",
        if_else(!str_detect(strata, "other") & model == "Cox adjusted", "No other measures", "Marginal")
    )) %>%
    # group_by(model) %>% count(treat)
    mutate(strata = if_else(cond_marg == "Marginal", "", strata)) -> all_surv_tidy


all_surv_tidy %>%
    ungroup() %>%
    # filter(time <= 20) %>%
    ggplot(aes(
        x = time, y = estimate,
        col = treat,
        linetype = ibu,
        # linetype = strata
    )) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    # geom_step(data = surv_data_curve, aes(time, surv, col = factual_drug), linetype = "dashed") +
    facet_wrap(~model, ncol = 3, scales = "free") +
    # scale_x_continuous(limits = c(0, 120), breaks = seq(0, 120, 12)) +
    # scale_y_continuous(limits = c(0.7, 1)) +
    ## point to y value when x = 10
    # geom_point(data = all_surv_tidy %>%
    # filter(time == 10), aes(x = time, y = estimate), color = "black", size = 3) +
    labs(
        y = "Survival probability",
        x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        linetype = "Treatment"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") +
    ## show all x axis labels from 0 to 1
    scale_y_continuous(breaks = seq(0, 1, by = 0.1)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(0, 1)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1))

## instead of facet wrap save the three plots separately

all_surv_tidy %>%
    filter(model == "GLM per day") %>%
    mutate(time = time / month_choice) -> glm_surv_tidy

glm_surv_tidy %>%
    ggplot(aes(
        x = (time), y = estimate,
        col = treat
    )) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    geom_line(aes(
        x = time, y = 1 - estimate,
        col = treat
    ), size = 1, alpha = 0.1) +
    geom_point(aes(
        x = time, y = 1 - estimate,
        col = treat
    ), size = 1, alpha = 0.1) +
    labs(
        y = "Survival probability",
        x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") +
    ## show all x axis labels from 0 to 1
    scale_y_continuous(breaks = seq(0, 1, by = 0.1)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(0, 1)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) -> p1

ggsave("plots/clean_survival_glm_per_day.png", p1, width = 5, height = 5, dpi = 900)

all_surv_tidy %>%
    filter(model == "Cox Marginal with IP weights") -> cox_surv_tidy

cox_surv_tidy %>%
    filter(time <= 20) %>%
    ggplot(aes(
        x = time, y = estimate,
        col = treat
    )) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    geom_line(aes(
        x = time, y = 1 - estimate,
        col = treat
    ), size = 1, alpha = 0.1) +
    geom_point(aes(
        x = time, y = 1 - estimate,
        col = treat
    ), size = 1, alpha = 0.1) +
    labs(
        y = "Survival probability",
        x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") +
    ## show all x axis labels from 0 to 1
    scale_y_continuous(breaks = seq(0, 1, by = 0.1)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(0, 1)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) -> p1

ggsave("plots/clean_survival_cox_marginal_with_ip_weights.png", p1, width = 5, height = 5, dpi = 900)

## and surv diff

cox_surv_tidy %>%
    mutate(factual_drug = strata) %>%
    left_join(glm_surv_tidy, by = c("time", "factual_drug")) %>%
    filter(time <= 20) %>%
    # pivot_wider(names_from = model, values_from = c(estimate, time)) %>%
    # rename(time = `time_GLM per day`) %>%
    clean_names() %>%
    dplyr::select(time, "IP weighted Cox" = `estimate_x`, "GLM per day" = `estimate_y`, factual_drug) %>%
    # spread(model, c(estimate, time)) %>%
    mutate(surv_diff = `IP weighted Cox` - `GLM per day`) %>%
    ggplot(aes(
        x = time, y = surv_diff,
        col = factual_drug
    )) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    labs(
        y = "Survival probability differences",
        x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") +
    ## show all x axis labels from 0 to 1
    scale_y_continuous(breaks = seq(-0.05, 0.05, by = 0.01)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(-0.05, 0.05)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) -> p1

ggsave("plots/clean_survival_cox_marginal_with_ip_weights_vs_glm.png", p1, width = 5, height = 5, dpi = 900)

all_surv_tidy %>%
    filter(model == "Cox adjusted") -> glm_surv_tidy

glm_surv_tidy %>%
    filter(time <= 20) %>%
    ggplot(aes(
        x = time, y = estimate,
        col = treat,
        linetype = ibu
    )) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    geom_line(aes(
        x = time, y = 1 - estimate,
        col = treat
    ), size = 1, alpha = 0.1) +
    geom_point(aes(
        x = time, y = 1 - estimate,
        col = treat
    ), size = 1, alpha = 0.1) +
    labs(
        y = "Survival probability",
        x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        linetype = "Treatment"
    ) +
    scale_color_lancet() +
    theme(legend.position = "bottom") +
    ## show all x axis labels from 0 to 1
    scale_y_continuous(breaks = seq(0, 1, by = 0.1)) +
    ## show 0 and 1 as well on y axis
    expand_limits(y = c(0, 1)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) -> p1

ggsave("plots/clean_survival_cox_adjusted.png", p1, width = 7, height = 7, dpi = 900)

# tidy and weighted

# cox_model %>%
#     tbl_regression(exponentiate = TRUE) %>%
#     as_gt()


tidy(cox_model, exponentiate = TRUE, conf.int = TRUE) -> cox_model_tidy

tidy(cox_model_weighted, exponentiate = TRUE, conf.int = TRUE) -> cox_model_tidy_weights

tidy(cox_model_interaction, exponentiate = TRUE, conf.int = TRUE) -> cox_model_tidy_interaction

tidy(cox_model_strata, exponentiate = TRUE, conf.int = TRUE) -> cox_model_tidy_strata

tidy(cox_model_marginal, exponentiate = TRUE, conf.int = TRUE) -> cox_model_tidy_marginal
# tidy(cox_by_time, exponentiate = TRUE, conf.int = TRUE) -> cox_model_tidy_by_time

## TTake prop hazards test
cox.zph(cox_model)$table %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
    rename(term = rowname) -> cox_ph_test

cox.zph(cox_model_marginal)$table %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
    rename(term = rowname) -> cox_ph_test_marginal

cox.zph(cox_model_weighted)$table %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
    rename(term = rowname) -> cox_ph_test_weighted

## combine the tidies for all
cox_model_tidy_weights %>%
    mutate(model = "Cox Marginal") %>%
    bind_rows(cox_model_tidy) %>%
    mutate(model = if_else(is.na(model), "Cox Adjusted", model)) %>%
    # bind_rows(cox_model_tidy_strata) %>%
    # mutate(model = if_else(is.na(model), "Cox Strata", model)) %>%
    # bind_rows(cox_model_tidy_interaction) %>%
    # mutate(model = if_else(is.na(model), "Cox Interaction", model)) %>%
    filter(term == "factual_drug1") %>%
    rename(hazard_ratio = estimate) %>%
    rename(source = model) %>%
    dplyr::select(source, term, hazard_ratio, lower_ci = conf.low, upper_ci = conf.high) -> all_cox_models_tidy

## save

list(
    param = parameters_df,
    truth_per_year_clean_marginal = truth_per_year_clean_marginal,
    all_cox_models_tidy
) -> clean_marginal_hazard_results

string_to_save <- paste0("tables/clean_marginal_hazard_results_strong", if_else(lambda_0 / lambda_1 == 1, "equal treat", if_else(lambda_0 / lambda_1 < 1, "negative treat", "positive treat")), " and ", if_else(health_before_changes_on_survival_times_T02 == 1, "equal conf", if_else(health_before_changes_on_survival_times_T02 < 1, "negative conf", "positive conf")), ".xlsx")

write_xlsx(clean_marginal_hazard_results, string_to_save)
# getwd()


# read all the saved files, make their names the same and bind them with the xlsx file name as a column to identify them
files <- list.files("tables/",
    pattern = "clean_marginal_hazard_results_strong",
    full.names = TRUE
)

all_data <- files %>%
    set_names() %>%
    map(read_xlsx, sheet = 2) %>%
    # map(~ .x %>% mutate(source = .y)) %>%
    ## drop se column
    map(~ .x %>% dplyr::select(-se)) %>%
    bind_rows(.id = "source") %>%
    ungroup() %>%
    mutate(source = str_remove(source, "tables//clean_marginal_hazard_results_strong"))

truths <- files %>%
    set_names() %>%
    map(read_xlsx, sheet = 1) %>%
    # map(~ .x %>% mutate(source = .y)) %>%
    ## drop se column
    # map(~ .x %>% dplyr::select(-se)) %>%
    bind_rows(.id = "source") %>%
    ungroup() %>%
    mutate(source = str_remove(source, "tables//clean_marginal_hazard_results_strong")) %>%
    # filter(str_detect(source, "positive treat"))
    filter(str_detect(Parameter, "lambda")) %>%
    dplyr::select(1:4) %>%
    spread(Parameter, Value) %>%
    # filter(!str_detect(source, "strong")) %>%
    filter(!str_detect(source, "health_before")) %>%
    mutate(ATE = if_else(str_detect(source, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(source, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(source, "positive conf"),
        "Negative Covariate Effect", "Positive Covariate Effect"
    )) %>%
    mutate(true_hazard_ratio = as.numeric(lambda_0) / as.numeric(lambda_1))

# cox models tidy

all_cox_models_tidy <- files %>%
    set_names() %>%
    map(read_xlsx, sheet = 3) %>%
    # map(~ .x %>% mutate(source = .y)) %>%
    ## drop se column
    # map(~ .x %>% dplyr::select(-se)) %>%
    bind_rows(.id = "model") %>%
    rename(cox_model = source, source = model) %>%
    ungroup() %>%
    mutate(source = str_remove(source, "tables//clean_marginal_hazard_results_strong")) %>%
    mutate(ATE = if_else(str_detect(source, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(source, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(source, "positive conf"), "Negative Covariate Effect", "Positive Covariate Effect")) %>%
    group_by(source) %>%
    uncount(40) %>%
    mutate(time = seq_along(source) - 1)


all_data %>%
    mutate(ATE = if_else(str_detect(source, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(source, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(source, "positive conf"),
        "Negative Covariate Effect", "Positive Covariate Effect"
    )) %>%
    # filter(time / month_choice <= time_study*3) %>%
    # filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    # filter(!str_detect(source, "strong")) %>%
    filter(!str_detect(source, "health_before")) %>%
    # filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    filter(time <= 40) -> all_data


all_data %>%
    filter(n_risk_treated > 0.05 * n & n_risk_untreated > 0.05 * n) %>%
    group_by(time, ATE) %>%
    add_tally() %>%
    group_by(ATE) %>%
    filter(n == max(n)) %>%
    # filter(time <= time_study * 1.5) %>%
    # left_join(truths, by = "source") %>%
    # mutate(hazard_ratio = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)) %>%
    # nrow()
    ggplot(aes(time, hazard_ratio, col = ACE)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    # geom_line(alpha = 0.5, linewidth = 0.5) +
    geom_smooth(aes(group = interaction(ACE, source), col = ACE), method = "loess", se = FALSE, alpha = 0.9, linewidth = 1) +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = ACE), alpha = 0.1, color = "lightgrey") +
    # geom_line(aes(y = n_risk_untreated), col = "red") +
    geom_point(alpha = 0.5, size = 0.8) +
    # geom_smooth(aes(group = source, col = ACE), method = "loess", se = FALSE, alpha = 0.3, linewidth = 0.3) +
    geom_hline(data = truths, aes(yintercept = true_hazard_ratio), col = "darkgrey", linetype = "dashed") +
    labs(
        y = "Hazard ratio", x = "Time (Years)",
        title = "Estimated marginal true hazard ratio over time with simulated fixed constant hazard ratio.",
        subtitle = "Counting process estimated truth per 50.000 subjects and true (simulated as conditional) hazard ratio shown as a dashed grey line",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    scale_y_continuous(limits = c(0, 2), breaks = seq(0, 2, by = 0.1)) +
    scale_x_continuous(breaks = seq(0, 40, by = 2)) +
    # facet_grid(~ATE, scales = "fixed") +
    facet_grid2(
        cols = vars(ATE), shrink = TRUE, axes = "all",
        render_empty = FALSE, scales = "free_x"
    ) +
    theme(legend.position = "bottom") +
    scale_color_lancet()


ggsave("plots/clean_marginal_hazard_all_scenarios.png", width = 10, height = 6, dpi = 900, plot = last_plot())


ggsave("plots/clean_marginal_hazard_all_scenarios explanation2.png", width = 10, height = 7, dpi = 900, plot = p0)


## plot positive treatment effect and negative confounding only

all_data %>%
    mutate(ATE = if_else(str_detect(source, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(source, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(source, "positive conf"), "Negative Covariate Effect",
        "Positive Covariate Effect"
    )) %>%
    # filter(time / month_choice <= time_study*3) %>%
    # filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    # filter(!str_detect(source, "strong")) %>%
    filter(!str_detect(source, "health_before")) %>%
    # filter(n_month_treated > 0.01 * n & n_month_untreated > 0.01 * n) %>%
    filter(time <= 40) %>%
    filter(ATE == "Positive Treatment Effect" & ACE == "Positive Covariate Effect") %>%
    # group_by(time, ATE) %>%
    # add_tally() %>%
    # group_by(ATE) %>%
    # filter(n == max(n)) %>%
    dplyr::select(time, hazard_ratio, source, lower_ci, upper_ci) -> plot_singular


## plot negative negative combo

all_data %>%
    mutate(ATE = if_else(str_detect(source, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(source, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(source, "positive conf"), "Negative Covariate Effect", "Positive Covariate Effect")) %>%
    # filter(time / month_choice <= time_study*3) %>%
    # filter(n_risk_treated > 0.01 * n & n_risk_untreated > 0.01 * n) %>%
    # filter(!str_detect(source, "strong")) %>%
    filter(!str_detect(source, "health_before")) %>%
    # filter(n_month_treated > 0.01 * n & n_month_untreated > 0.01 * n) %>%
    filter(ATE == "Negative Treatment Effect" & ACE == "Negative Covariate Effect") %>%
    # group_by(time, ATE) %>%
    # add_tally() %>%
    # group_by(ATE) %>%
    # filter(n == max(n)) %>%
    dplyr::select(everything()) -> plot_singular_negative


truths %>%
    filter(ATE == "Positive Treatment Effect" & ACE == "Negative Covariate Effect") -> truths_positive

truths %>%
    filter(ATE == "Negative Treatment Effect" & ACE == "Negative Covariate Effect") -> truths_negative

all_cox_models_tidy %>%
    filter(ATE == "Positive Treatment Effect" & ACE == "Positive Covariate Effect") -> all_cox_models_tidy_positive

all_cox_models_tidy %>%
    filter(ATE == "Negative Treatment Effect" & ACE == "Negative Covariate Effect") -> all_cox_models_tidy_negative

surv_data_curve %>%
    filter(factual_drug == "1") %>%
    mutate(time = time) %>%
    mutate(hazard_ratio = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)) %>%
    mutate(source = "GLM MSM") -> surv_data_curve

all_cox_models_tidy_positive %>%
    mutate(cox_model = recode(cox_model,
        `Cox Marginal` = "Cox MSM by IP weights",
        `Cox Adjusted` = "Cox Adjusted"
    )) -> all_cox_models_tidy_ip

plot_singular %>%
    bind_rows(surv_data_curve) %>%
    filter(time <= 20) %>%
    mutate(source = recode(source,
        `positive treat and negative conf.xlsx` = "Counting Process Marginal"
    )) %>%
    # filter(time <= time_study * 1.5) %>%
    # left_join(truths, by = "source") %>%
    # mutate(hazard_ratio = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)) %>%
    rename(Model = source) %>%
    ggplot(aes(time, hazard_ratio, col = Model)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    geom_line(alpha = 0.8, linewidth = 1) +
    # geom_line(aes(y = n_risk_untreated), col = "red") +
    # geom_point(alpha = 0.8, size = 2) +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = "lightgrey"), fill = "lightgrey", alpha = 0.3, color = "lightgrey") +
    # geom_smooth(aes(group = source, col = ACE), method = "loess", se = FALSE, alpha = 0.3, linewidth = 0.3) +
    geom_hline(data = truths_positive, aes(yintercept = true_hazard_ratio), col = "black", linetype = "dashed", linewidth = 1) +
    annotate("text", x = 12, y = 1.53, label = "True hazard ratio (Conditional)", color = "black", size = 3.5) +
    # geom_line(data = filter(surv_data_curve, factual_drug == "1"),
    # aes(x = time/2, y = hazard_ratio),
    # color = "grey",  linewidth = 1) +
    geom_hline(data = all_cox_models_tidy_positive, aes(yintercept = hazard_ratio, col = cox_model), linetype = "solid", alpha = 0.8, linewidth = 1) +
    labs(
        y = "Hazard ratio", x = "Time (Days)",
        title = NULL,
        subtitle = NULL,
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time - Truth in black dashed line"
    ) +
    scale_y_continuous(limits = c(1, 2), breaks = seq(1, 2, by = 0.05)) +
    scale_x_continuous(limits = c(1, 20), breaks = seq(1, 20, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> plot_singular_positive

ggsave("plots/cox_and_counting_process_plot_singular_and_explanation_hazard.png", width = 8, height = 6, dpi = 900, plot = plot_singular_positive)
# negative negative

plot_singular_negative %>%
    mutate(source = recode(source,
        `negative treatment and negative conf.xlsx` = "Counting Process Marginal"
    )) %>%
    mutate(n_risk = n_risk_treated + n_risk_untreated) %>%
    rename(Model = source) %>%
    filter(time <= 40) %>%
    ggplot(aes(time, hazard_ratio, col = Model)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    geom_line(alpha = 0.8, linewidth = 1) +
    # geom_line(aes(y = n_risk_untreated), col = "red") +
    # geom_point(alpha = 0.8, size = 2) +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = "lightgrey"), fill = "lightgrey", alpha = 0.3, color = "lightgrey") +
    # geom_smooth(aes(group = source, col = ACE), method = "loess", se = FALSE, alpha = 0.3, linewidth = 0.3) +
    geom_hline(data = truths_negative, aes(yintercept = true_hazard_ratio), col = "black", linetype = "dashed", linewidth = 1) +
    geom_hline(data = all_cox_models_tidy_negative, aes(yintercept = hazard_ratio, col = cox_model), linetype = "solid", alpha = 0.8, linewidth = 1) +
    labs(
        y = "Hazard ratio", x = "Time (Years)",
        title = "Cox proportional hazards model estimates and counting process estimated marginal true hazard ratio over time",
        subtitle = "Estimated truth per 50.000 subjects and true (simulated as conditional on health before) hazard ratio given treatment set at HR = 0.5",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    scale_y_continuous(limits = c(0, 2), breaks = seq(0, 2, by = 0.05)) +
    # scale_x_continuous(limits = c(1, max(plot_singular_negative$time) - 1),
    # breaks = seq(1, max(plot_singular_negative$time) - 1, by = 1)) +
    # scale_x_continuous(limits = c(1, ), breaks = seq(0, 40, by = 2)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> plot_singular_negative_plot


# ggsave("plots/proportional_hazards_assumption_plots.png", width = 10, height = 4, dpi = 900, plot = final_ph_plot)


# ggsave("plots/cox_and_counting_process_plot.png", width = 10, height = 7, dpi = 900, plot = p5)

# ggsave("plots/cox_and_counting_process_plot_negative.png", width = 10, height = 7, dpi = 900, plot = p5_negative)


## and facet wrap plots for all

all_cox_models_tidy %>%
    mutate(cox_model = recode(cox_model,
        `Cox Marginal` = "Cox MSM by IP weights",
        `Cox Adjusted` = "Cox Adjusted"
    )) -> all_cox_models_tidy_ip

all_data %>%
    filter(time <= 20) %>%
    # filter(n_risk_treated > 0.05 * n & n_risk_untreated > 0.05 * n) %>%
    ggplot(aes(time, hazard_ratio)) +
    # geom_smooth(method = "lm", se = TRUE, color = "lightgrey", fill = "lightblue") +
    geom_line(alpha = 0.8, linewidth = 0.8) +
    geom_smooth(aes(group = interaction(ACE, source)), method = "loess", se = FALSE, alpha = 0.2, linewidth = 0.4, col = "grey") +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = ACE), alpha = 0.1, color = "lightgrey") +
    # geom_line(aes(y = n_risk_untreated), col = "red") +
    geom_point(alpha = 0.9, size = 0.9) +
    # geom_smooth(aes(group = source, col = ACE), method = "loess", se = FALSE, alpha = 0.3, linewidth = 0.3) +
    geom_hline(data = truths, aes(yintercept = true_hazard_ratio), col = "black", linetype = "dashed") +
    geom_hline(data = all_cox_models_tidy_ip, aes(yintercept = hazard_ratio, col = cox_model), linetype = "solid", alpha = 0.9, linewidth = 0.9) +
    labs(
        y = "Hazard ratio", x = "Time (Days)",
        title = NULL,
        subtitle = NULL,
        col = "Cox model",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    scale_y_continuous(limits = c(0.25, 1.75), breaks = seq(0.25, 1.75, by = 0.1)) +
    scale_x_continuous(breaks = seq(0, 40, by = 2)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() +
    facet_grid2(
        cols = vars(ATE), rows = vars(ACE), shrink = FALSE, axes = "all",
        render_empty = FALSE, scales = "free"
    ) +
    expand_limits(x = 10, y = c(0.25, 1.75)) +
    theme(
        panel.border   = element_rect(colour = "black", linewidth = 0.6, fill = NA),
        panel.spacing  = unit(0.5, "lines"), # space between panels
        # strip.background = element_rect(colour = "black", fill = "grey95")  # #label border
    ) -> final_cox_and_counting_process_plot


# facet_grid(ACE ~ ATE, scales = "fixed")

ggsave("plots/cox_and_counting_process_all_scenarios.png", width = 12, height = 8, dpi = 900, plot = final_cox_and_counting_process_plot)

## PLOTS OF STUDY ------------------------------------------------------------
study %>%
    ungroup() %>%
    dplyr::select(T_fact, factual_drug, health_before) %>%
    # summarise(
    # n_month = sum(event_months),
    #    n_risk = n(),
    # hazard = sum(event_months) / n() ## keep empty rows
    # ) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "A=0", `1` = "A=1")) %>%
    # mutate(censor_with_cause = recode(censor_with_cause, "Admin censor" = "Study end", "T_censor" = "Censored", "Not censored" = "Event")) %>%
    ungroup() %>%
    mutate(T_fact = if_else(T_fact > 40, 40, T_fact)) %>%
    ggpairs( # Select relevant numeric variables
        mapping = aes(fill = as.factor(factual_drug)), # Color by health_before
        # # lower = list(continuous = wrap("smooth", col = "darkgrey", method = "loess", se = FALSE, alpha = 0.8, size = 0.5)), # Add regression lines
        # # lower = list(combo = "count"),
        # diag = list(continuous = wrap("densityDiag", alpha = 0.5, position = "identity")), # Density plots on diagonal
        # # upper = list(continuous = ggally_density, combo = "box_no_facet"),
        # columnLabels = c("Survival time", "Health before", "Treatment"),
        # labeller = "label_value",
        # axisLabels = "show",
        # legend = 2, proportions = c(2, 1, 1)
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
        title = "All covariates and how they affect time to event.",
        subtitle = "Colored by treated vs untreated as indicated by factual_drug column",
        fill = "Treatment group"
    ) +
    scale_fill_lancet() -> sim_2

ggsave(
    # filename = paste0("simulation_plot", now(), ".png"),
    filename = "plots/simulation2_plot_all_cox_vs_count.png",
    plot = sim_2,
    width = 10, height = 10, dpi = 700
)

study %>%
    mutate(event = if_else(T_fact < 7, 1, 0)) %>%
    dplyr::select(factual_drug, health_before, T_fact, event) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "A=0", `1` = "A=1")) %>%
    mutate(health_before = as.character(health_before)) %>%
    mutate(health_before = recode(health_before, `0` = "Healthy", `1` = "Sick")) %>%
    group_by(factual_drug) %>%
    summarise(
        n = n(),
        n_event = sum(event),
        n_no_event = n - n_event,
        prop_event = n_event / n
    ) %>% ## make a contingency table
    pivot_wider(names_from = factual_drug, values_from = c(n, n_event, n_no_event, prop_event)) %>%
    clean_names() %>%
    mutate(risk_ratio = prop_event_a_1 / prop_event_a_0) %>%
    mutate(odds_ratio = (n_event_a_1 / n_no_event_a_1) / (n_event_a_0 / n_no_event_a_0)) %>%
    ungroup() -> contingency_table

study %>%
    mutate(event = if_else(T_fact < 7, 1, 0)) %>%
    dplyr::select(factual_drug, health_before, T_fact, event) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "A=0", `1` = "A=1")) %>%
    mutate(health_before = as.character(health_before)) %>%
    mutate(health_before = recode(health_before, `0` = "Healthy", `1` = "Sick")) %>%
    group_by(factual_drug, health_before) %>%
    summarise(
        n = n(),
        n_event = sum(event),
        n_no_event = n - n_event,
        prop_event = n_event / n
    ) %>% ## make a contingency table
    pivot_wider(names_from = factual_drug, values_from = c(n, n_event, n_no_event, prop_event)) %>%
    clean_names() %>%
    mutate(risk_ratio = prop_event_a_1 / prop_event_a_0) %>%
    mutate(odds_ratio = (n_event_a_1 / n_no_event_a_1) / (n_event_a_0 / n_no_event_a_0)) %>%
    ungroup() %>%
    mutate(total = n_a_0 + n_a_1) %>%
    ungroup() -> contingency_table_health


contingency_table %>%
    write_csv("tables/contingency_table.csv")

contingency_table %>%
    write_xlsx("tables/contingency_table_negative_treatment.xlsx")

contingency_table_health %>%
    write_csv("tables/contingency_table_by_health_negative.csv")

# positive treatment plot
all_cox_models_tidy_positive %>%
    filter(!duplicated(cox_model)) %>%
    tail(1) %>%
    write_csv("tables/cox_model_tidy_negative_treatment.csv")

all_cox_models_tidy_positive %>%
    filter(!duplicated(cox_model)) %>%
    head(1) %>%
    write_csv("tables/cox_model_tidy_negative_treatment_weights.csv")

cox_model_tidy %>%
    as_tibble() %>%
    write_csv("tables/cox_model_tidy_negative_treatment_adjusted_all_metrics.csv")


## density plot of survival times by treatment group
study %>%
    mutate(T_fact = if_else(T_fact > 40, 40, T_fact)) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "No ibuprofen", `1` = "Ibuprofen")) %>%
    mutate(health_before = as.character(health_before)) %>%
    mutate(health_Before = str_c(factual_drug, " and ", health_before)) %>%
    mutate(health_before = recode(health_before, `Healthy` = "None", `Sick` = "Other")) %>%
    group_by(health_Before, health_before, factual_drug) %>%
    summarise(
        n = n(),
        mean_time = round(mean(T_fact), 1),
        median_time = round(median(T_fact), 1),
        sd_time = round(sd(T_fact), 1)
    ) %>%
    ungroup() -> summary_table

library(dplyr)
library(Hmisc)
## density plot of survival times by treatment group
study %>%
    mutate(T_fact = if_else(T_fact > 40, 40, T_fact)) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "No ibuprofen", `1` = "Ibuprofen")) %>%
    mutate(health_before = as.character(health_before)) %>%
    mutate(health_Before = str_c(factual_drug, " and ", health_before)) %>%
    mutate(health_before = recode(health_before, `Healthy` = "None", `Sick` = "Other")) %>%
    group_by(factual_drug, health_before) %>%
    summarise(
        n = sum(weights),
        mean_time = round(weighted.mean(T_fact, weights, na.rm = TRUE), 1)
    ) %>%
    mutate(weights = 1) %>%
    mutate(y_pos = c(2000, 1500)) %>%
    ungroup() -> summary_table_wt

study %>%
    mutate(T_fact = if_else(T_fact >= 40, 40, T_fact)) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "No ibuprofen", `1` = "Ibuprofen")) %>%
    mutate(health_before = as.character(health_before)) %>%
    mutate(health_Before = str_c(factual_drug, " and ", health_before)) %>%
    mutate(T_fact = round(T_fact, 1)) %>%
    mutate(health_before = recode(health_before, `Healthy` = "None", `Sick` = "Other")) %>%
    ggplot(aes(T_fact,
        fill = health_before # , weight = weights
    )) +
    geom_histogram(aes(y = after_stat(count)), alpha = 0.4, binwidth = 1, position = "identity", col = "black") +
    ## annotate with mean
    # geom_vline(data = summary_table, aes(xintercept = mean_time, col = health_before), linetype = "dashed", alpha = 0.9, linewidth = 1.1) +
    # geom_text_repel(data = summary_table, aes(x = mean_time + 5, y = 2000, label = paste0("Mean: ", round(mean_time, 1), " days")), col = "black", size = 4, hjust = 0, position = "identity", stat = "identity") +
    labs(
        title = NULL,
        x = "Survival time (days)",
        y = "Count",
        fill = "Other measures",
        col = "Other measures"
    ) +
    scale_fill_lancet() +
    scale_color_lancet() +
    facet_wrap(~factual_drug, ncol = 4, scales = "fixed") +
    theme(legend.position = "bottom") -> p6

study %>%
    mutate(T_fact = if_else(T_fact >= 40, 40, T_fact)) %>%
    mutate(factual_drug = as.character(factual_drug)) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "No ibuprofen", `1` = "Ibuprofen")) %>%
    mutate(health_before = as.character(health_before)) %>%
    mutate(health_Before = str_c(factual_drug, " and ", health_before)) %>%
    mutate(T_fact = round(T_fact, 1)) %>%
    mutate(health_before = recode(health_before, `Healthy` = "None", `Sick` = "Other")) %>%
    ggplot(aes(T_fact,
        fill = health_before, weight = weights
    )) +
    geom_histogram(aes(y = after_stat(count)), alpha = 0.4, binwidth = 1, position = "identity", col = "black") +
    ## annotate with mean
    # geom_vline(data = summary_table_wt, aes(xintercept = mean_time, col = health_before), linetype = "dashed", alpha = 0.9, linewidth = 1.1) +
    # geom_text_repel(
    #    data = summary_table_wt, max.overlaps = 5,
    #    aes(x = mean_time + 5, y = y_pos, label = paste0("Mean: ", round(mean_time, 1), " days")), col = "black", size = 4, hjust = 0
    # ) +
    labs(
        title = NULL,
        x = "Survival time (days)",
        y = "Count",
        fill = "Other measures",
        col = "Other measures"
    ) +
    scale_fill_lancet() +
    scale_color_lancet() +
    facet_wrap(~factual_drug, ncol = 4, scales = "fixed") +
    theme(legend.position = "bottom") -> p6_wt


study %>%
    mutate(health_before = recode(health_before, `Healthy` = "None", `Sick` = "Other")) %>%
    count(factual_drug, health_before) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "No ibuprofen", `1` = "Ibuprofen")) %>%
    ungroup() %>%
    ggplot() +
    geom_col(aes(health_before, n, fill = factual_drug), alpha = 0.4, col = "black", position = "dodge") +
    scale_fill_lancet() +
    labs(
        title = NULL,
        x = NULL,
        y = "Count at start of study",
        fill = "Treatment"
    ) +
    theme(legend.position = "bottom") -> p7

study %>%
    mutate(health_before = recode(health_before, `Healthy` = "None", `Sick` = "Other")) %>%
    count(factual_drug, health_before, wt = weights) %>%
    mutate(factual_drug = recode(factual_drug, `0` = "No ibuprofen", `1` = "Ibuprofen")) %>%
    ungroup() %>%
    ggplot() +
    geom_col(aes(health_before, n, fill = factual_drug), alpha = 0.4, col = "black", position = "dodge") +
    scale_fill_lancet() +
    labs(
        title = NULL,
        x = NULL,
        y = "Count at start of study",
        fill = "Treatment"
    ) +
    theme(legend.position = "bottom") -> p7_wt


grid.arrange(p6, nullGrob(), p7,
    ncol = 3,
    widths = c(2.5, 0.05, 0.9),
    bottom = textGrob("Left: Survival times, Right: Risk set at the start", gp = gpar(fontsize = 10, font = 3))
) -> final_density_plot


ggsave("plots/density_plot_survival_times_by_treatment_group_negative_treatment_and_negative_covariates_histogram.png", width = 10, height = 5, dpi = 900, plot = p6)

ggsave("plots/density_plot_survival_times_by_treatment_group_negative_treatment_and_negative_covariates_histogram_wt.png", width = 10, height = 5, dpi = 900, plot = p6_wt)

ggsave("plots/density_plot_count_by_treatment_group_negative_treatment_and_negative_covariates_histogram.png", width = 5, height = 5, dpi = 900, plot = p7)

ggsave("plots/density_plot_count_by_treatment_group_negative_treatment_and_negative_covariates_histogram_wt.png", width = 5, height = 5, dpi = 900, plot = p7_wt)

ggsave("plots/density_plot_survival_times_by_treatment_group_negative_treatment_and_positive_covariates.png", width = 15, height = 4, dpi = 900, plot = final_density_plot)


grid.arrange(plot_singular_positive, nullGrob(), p0,
    ncol = 3,
    widths = c(2.5, 0.1, 2.5),
    bottom = textGrob("Left: Hazard ratio over time, Right: Changes in risk set over time", gp = gpar(fontsize = 10, font = 3))
) -> final_exp_plot


ggsave("plots/cox_and_counting_process_plot_singular_and_explanation2.png", width = 15, height = 6, dpi = 900, plot = final_exp_plot)


## save them alone

ggsave("plots/cox_and_counting_process_plot_singular_and_explanation_hazard.png", width = 8, height = 6, dpi = 900, plot = plot_singular_positive)

ggsave("plots/cox_and_counting_process_plot_singular_and_explanation_risk.png", width = 8, height = 6, dpi = 900, plot = p0)
## iced



## plot the hazards

truth_per_year_clean_marginal %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "0", `hazard_treated` = "1")) %>%
    filter(`Treatment group` != "hazard_ratio") -> hazards_marginal_plot

hazards_marginal_plot %>%
    ggplot(aes(time, hazard, col = `Treatment group`)) +
    geom_line(alpha = 0.8, linewidth = 1) +
    geom_point(alpha = 0.8, size = 2) +
    labs(
        y = "Hazard", x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        title = "True hazards over time by treatment group",
        subtitle = "Hazards estimated using counting process method",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    scale_y_continuous(limits = c(0, 0.2), breaks = seq(0, 0.2, by = 0.01)) +
    scale_x_continuous(breaks = seq(0, 40, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet()


## and survival

## calculate survival from hazards

truth_per_year_clean_marginal %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "0", `hazard_treated` = "1")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    group_by(`Treatment group`) %>%
    arrange(time) %>%
    mutate(survival = cumprod(1 - hazard)) %>%
    ungroup() %>%
    dplyr::select(time, `Treatment group`, hazard, survival) -> survival_marginal_plot

survival_marginal_plot %>%
    ggplot(aes(time, survival, col = `Treatment group`)) +
    geom_line(alpha = 0.8, linewidth = 1) +
    geom_point(alpha = 0.8, size = 2) +
    labs(
        y = "Survival", x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        title = "True survival over time by treatment group",
        subtitle = "Survival estimated using counting process method from hazards",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 21, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet()


## and risks

truth_per_year_clean_marginal %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "0", `hazard_treated` = "1")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    group_by(`Treatment group`) %>%
    arrange(time) %>%
    mutate(survival = cumprod(1 - hazard)) %>%
    mutate(risk = 1 - survival) %>%
    ungroup() %>%
    dplyr::select(time, `Treatment group`, hazard, survival, risk) %>%
    ungroup() %>%
    ungroup() -> risk_marginal_plot

risk_marginal_plot %>%
    ggplot(aes(time, risk, col = `Treatment group`)) +
    geom_line(alpha = 0.8, linewidth = 1) +
    geom_point(alpha = 0.8, size = 2) +
    labs(
        y = "Risk", x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        title = "True risk over time by treatment group",
        subtitle = "Risk estimated using counting process method from hazards",
        label = "Counting process with time varying hazards as proportions of groups at risk changes over time"
    ) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 21, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet()


## add health before to all ------------------------------------------

truth_per_year_clean_marginal_health_before %>%
    mutate(health_before = recode(health_before, `Sick` = "Other measures", `Healthy` = "No other measures")) -> truth_per_year_clean_marginal_health_before


truth_per_year_clean_marginal_health_before %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "0", `hazard_treated` = "1")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    ggplot(aes(time, hazard, col = `Treatment group`, linetype = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Hazard", x = "Time (Days)",
        linewidth = "",
        color = "Ibuprofen (1 = Yes)",
        linetype = "Other measures",
        label = "Marginal in the background"
    ) +
    ## add as a faint grey line the marginal hazard
    geom_line(data = hazards_marginal_plot, aes(time, hazard, col = `Treatment group`, linewidth = "Marginal"), alpha = 0.2, linetype = "solid") +
    scale_y_continuous(limits = c(0, 0.25), breaks = seq(0, 0.25, by = 0.01)) +
    scale_x_continuous(breaks = seq(0, 21, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> hazards_health_plot
# facet_wrap(~health_before, ncol = 2, scales = "fixed")

ggsave("plots/hazard_plot_by_health_before_and_marginal.png", width = 7, height = 7, dpi = 900, plot = hazards_health_plot)

## and survival with health

truth_per_year_clean_marginal_health_before %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "0", `hazard_treated` = "1")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    dplyr::select(time, `Treatment group`, health_before, hazard) %>%
    group_by(`Treatment group`, health_before) %>%
    arrange(time) %>%
    mutate(survival = cumprod(1 - hazard)) %>%
    ungroup() %>%
    ungroup() %>%
    ungroup() %>%
    ggplot(aes(time, survival, col = `Treatment group`, linetype = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Survival", x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        linetype = "Other measures"
    ) +
    ## add the marginal survival as a faint grey line
    geom_line(data = survival_marginal_plot, aes(time, survival, col = `Treatment group`), alpha = 0.3, linewidth = 1, linetype = "solid") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> survival_health_plot
# facet_wrap(~health_before, ncol = 2, scales = "fixed")

ggsave("plots/survival_plot_by_health_before_and_marginal.png", width = 7, height = 7, dpi = 900, plot = survival_health_plot)

## and risks

truth_per_year_clean_marginal_health_before %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "0", `hazard_treated` = "1")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    dplyr::select(time, `Treatment group`, health_before, hazard) %>%
    group_by(`Treatment group`, health_before) %>%
    arrange(time) %>%
    mutate(survival = cumprod(1 - hazard)) %>%
    mutate(risk = 1 - survival) %>%
    ungroup() %>%
    ungroup() %>%
    ungroup() %>%
    ggplot(aes(time, risk, col = `Treatment group`, linetype = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Risk", x = "Time (Days)",
        color = "Ibuprofen (1 = Yes)",
        linetype = "Other measures"
    ) +
    ## add the marginal risk as a faint grey line
    geom_line(data = risk_marginal_plot, aes(time, risk, col = `Treatment group`), alpha = 0.3, linewidth = 1, linetype = "solid") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 21, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> risk_health_plot
# facet_wrap(~health_before, ncol = 2, scales = "fixed")

ggsave("plots/risk_plot_by_health_before_and_marginal.png", width = 7, height = 7, dpi = 900, plot = risk_health_plot)

## for each pot make ratio plots

survival_marginal_plot %>%
    ungroup() %>%
    dplyr::select(time, `Treatment group`, survival) %>%
    pivot_wider(names_from = `Treatment group`, values_from = survival) %>%
    mutate(survival_ratio = `1` / `0`) -> survival_marginal_ratio_plot

risk_marginal_plot %>%
    ungroup() %>%
    dplyr::select(time, `Treatment group`, risk) %>%
    pivot_wider(names_from = `Treatment group`, values_from = risk) %>%
    mutate(risk_ratio = `1` / `0`) -> risk_marginal_ratio_plot

## and the strata plots

truth_per_year_clean_marginal_health_before %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "No ibuprofen", `hazard_treated` = "Ibuprofen")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    dplyr::select(time, `Treatment group`, health_before, hazard) %>%
    group_by(`Treatment group`, health_before) %>%
    arrange(time) %>%
    mutate(survival = cumprod(1 - hazard)) %>%
    dplyr::select(time, `Treatment group`, health_before, survival) %>%
    pivot_wider(names_from = `Treatment group`, values_from = survival) %>%
    mutate(survival_ratio = `Ibuprofen` / `No ibuprofen`) %>%
    ggplot(aes(time, survival_ratio, col = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Survival ratio", x = "Time (Days)",
        color = "Other measures",
        linetype = "Other measures"
    ) +
    ## add the marginal survival as a faint grey line
    geom_line(data = survival_marginal_ratio_plot, aes(time, survival_ratio, col = NULL), alpha = 0.3, linewidth = 1, linetype = "solid") +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> survival_health_plot_ratio
# facet_wrap(~health_before, ncol = 2, scales = "fixed")

ggsave("plots/survival_ratio_plot_by_health_before_and_marginal.png", width = 7, height = 7, dpi = 900, plot = survival_health_plot_ratio)

truth_per_year_clean_marginal_health_before %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "No ibuprofen", `hazard_treated` = "Ibuprofen")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    dplyr::select(time, `Treatment group`, health_before, hazard) %>%
    group_by(`Treatment group`, health_before) %>%
    arrange(time) %>%
    mutate(survival = cumprod(1 - hazard)) %>%
    mutate(risk = 1 - survival) %>%
    dplyr::select(time, `Treatment group`, health_before, risk) %>%
    pivot_wider(names_from = `Treatment group`, values_from = risk) %>%
    mutate(risk_ratio = `Ibuprofen` / `No ibuprofen`) %>%
    ggplot(aes(time, risk_ratio, col = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Risk ratio", x = "Time (Days)",
        color = "Other measures",
        linetype = "Other measures"
    ) +
    ## add the marginal survival as a faint grey line
    geom_line(data = risk_marginal_ratio_plot, aes(time, risk_ratio, col = NULL), alpha = 0.3, linewidth = 1, linetype = "solid") +
    # scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> risk_health_plot_ratio
# facet_wrap(~health_before, ncol = 2, scales = "fixed")

ggsave("plots/risk_ratio_plot_by_health_before_and_marginal.png", width = 7, height = 7, dpi = 900, plot = risk_health_plot_ratio)

## and the hazard ratio
## I do not like this drop it
truth_per_year_clean_marginal_health_before %>%
    filter(time < 15) %>%
    pivot_longer(cols = starts_with("hazard"), names_to = "Treatment group", values_to = "hazard") %>%
    mutate(`Treatment group` = recode(`Treatment group`, `hazard_untreated` = "No ibuprofen", `hazard_treated` = "Ibuprofen")) %>%
    filter(`Treatment group` != "hazard_ratio") %>%
    dplyr::select(time, `Treatment group`, health_before, hazard) %>%
    pivot_wider(names_from = `Treatment group`, values_from = hazard) %>%
    mutate(hazard_ratio = `Ibuprofen` / `No ibuprofen`) %>%
    ggplot(aes(time, hazard_ratio, col = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Hazard ratio", x = "Time (Days)",
        color = "Other measures"
    ) +
    ## add the marginal survival as a faint grey line
    geom_line(data = filter(truth_per_year_clean_marginal, time < 15), aes(time, hazard_ratio, col = NULL), alpha = 0.3, linewidth = 1, linetype = "solid") +
    scale_y_continuous(limits = c(1, 2), breaks = seq(1, 2, by = 0.05)) +
    scale_x_continuous(breaks = seq(1, 20, by = 1)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> hazard_health_plot_ratio

ggsave("plots/hazard_ratio_plot_by_health_before_and_marginal.png", width = 7, height = 7, dpi = 900, plot = hazard_health_plot_ratio)

month_choice <- 2

whole_study_data %>%
    ungroup() %>%
    filter(study_num == 1) %>%
    dplyr::select(ssn, time, T_fact, weights, factual_drug, age, health_before, time, censor_with_cause, instrument, study_num) %>%
    mutate(survtime = ceiling(T_fact * month_choice)) %>%
    mutate(survtime = if_else(survtime > 20 * month_choice, 20 * month_choice, survtime)) %>%
    # left_join(weights_instrument, by = join_by("ssn", "study_num")) %>%
    # rename(weights_est_inst = weights) %>%
    # left_join(weights_health, by = join_by("ssn", "study_num")) %>%
    # rename(weights_est_health = weights) %>%
    {
        # fast expand rows: like tidyr::uncount(survtime), but vectorized
        idx <- vec_rep_each(seq_len(nrow(.)), .$survtime)
        out <- .[idx, , drop = FALSE]
        out
    } %>%
    # month index within person (no rowwise)
    mutate(time = row_number(), .by = ssn) %>%
    mutate(
        event_months = if_else(time == survtime, 1, 0),
        # time squared term
        timesq = time * time
    ) -> months

months %>%
    # mutate(T_fact_extra = T_fact*12) %>%
    ungroup() %>%
    mutate(time = (time)) %>%
    # filter(neighborhood == "A") %>%
    # filter(time <= time_study) %>%
    # dplyr::select(ssn, factual_drug, T_fact_extra, time, T_fact, T_fact, event_months, time2, survtime) %>%
    # head(250) %>%
    # view()
    group_by(factual_drug, time = (time), health_before, .drop = FALSE) %>%
    summarise(
        n_month_w = sum(weights * event_months),
        n_risk_w = sum(weights),
        hazard_w = n_month_w / n_risk_w, ## keep empty rows
        n_month = sum(event_months),
        n_risk = n(),
        hazard = n_month / n_risk ## keep empty rows
    ) %>%
    # filter(n_month > n_distinct(months$ssn) * 0.001) %>%
    # filter(n_risk > n_distinct(months$ssn) * 0.01) %>%
    # dplyr::select(-n_month) %>%
    mutate(origin = "Counting") -> results_for_table_months

months %>%
    # mutate(T_fact_extra = T_fact*12) %>%
    ungroup() %>%
    mutate(time = (time)) %>%
    group_by(factual_drug, time = (time), .drop = FALSE) %>%
    summarise(
        n_month_w = sum(weights * event_months),
        n_risk_w = sum(weights),
        hazard_w = n_month_w / n_risk_w, ## keep empty rows
        n_month = sum(event_months),
        n_risk = n(),
        hazard = n_month / n_risk ## keep empty rows
    ) %>%
    mutate(origin = "Counting") -> results_for_table_months_marginal

## ggplot(aes(time, hazard, col = `Treatment group`)) +
results_for_table_months %>%
    mutate(`Treatment group` = recode(as.character(factual_drug), `0` = "0", `1` = "1")) %>%
    filter(time < 20 * month_choice) %>%
    ggplot(aes(time, hazard_w, col = `Treatment group`, linetype = health_before)) +
    geom_line(alpha = 0.9, linewidth = 1) +
    geom_point(alpha = 0.9, size = 3) +
    labs(
        y = "Hazard", x = "Time (12 hours)",
        linewidth = "",
        color = "Ibuprofen (1 = Yes)",
        linetype = "Other measures",
        label = "Marginal in the background"
    ) +
    ## add as a faint grey line the marginal hazard
    geom_line(data = results_for_table_months_marginal, aes(time, hazard_w, col = factual_drug, linewidth = "Marginal"), alpha = 0.2, linetype = "solid") +
    scale_y_continuous(limits = c(0, 0.25), breaks = seq(0, 0.25, by = 0.01)) +
    scale_x_continuous(breaks = seq(0, 40, by = 2)) +
    theme(legend.position = "bottom") +
    scale_color_lancet() -> p1

ggsave("plots/hazard_plot_by_health_before_and_marginal_time_2.png", width = 8, height = 8, dpi = 900, plot = p1)


## monte carlo of all studies
month_choice <- 1
read.csv("tables/final/2025-10-10 18:00:14.50018 - marginal hazard ratio over time all scenarios.csv") -> marginal_frame_all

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
    ) %>%
    ungroup() %>%
    mutate(ATE = if_else(str_detect(model, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(model, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(model, "positive conf"),
        "Negative Covariate Effect", "Positive Covariate Effect"
    )) -> truth_per_year_clean_marginal_summary

truth_per_year_clean_marginal_summary %>%
    ggplot(aes(
        x = time / month_choice, y = hr_est # , col = ACE
    )) +
    # percentile ribbon (distribution across trials)
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.25) +
    # Wald bars (MC uncertainty of the mean)
    geom_errorbar(aes(ymin = lower_wald, ymax = upper_wald), width = 0.5) +
    geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
        alpha = 0.5,
        fill = "lightgrey"
    ) +
    geom_line(linewidth = 0.9) +
    # geom_smooth(aes(group = source, col = ACE), method = "loess", se = FALSE, alpha = 0.3, linewidth = 0.3) +
    geom_hline(data = truths, aes(yintercept = true_hazard_ratio), col = "black", linetype = "dashed") +

    # geom_point() +
    ## behind line for study one that is the referance study
    # geom_line(data = whole_study_data %>% filter(study == 1), aes(x = time / month_choice, y = hr_est), color = "blue") +
    # geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "red") +
    scale_y_continuous(breaks = seq(0.25, 1.75, 0.1), limits = c(0.25, 1.75)) +
    labs(
        # title = "True marginal hazard ratio over time (Counting process)",
        # subtitle = "95% Monte Carlo CI (bars = Wald for mean; ribbon = percentile across trials)",
        x = "Time (Days)",
        y = "Hazard Ratio"
    ) +
    facet_grid2(
        cols = vars(ATE), rows = vars(ACE), shrink = FALSE, axes = "all",
        render_empty = FALSE, scales = "free"
    ) +
    expand_limits(x = c(1, 14), y = c(0.25, 1.75)) +
    scale_x_continuous(breaks = seq(0, 14, by = 1)) +
    scale_color_lancet() +
    scale_fill_lancet() +
    theme(
        legend.position = "none",
        panel.border = element_rect(colour = "black", linewidth = 0.6, fill = NA),
        panel.spacing = unit(0.5, "lines"), # space between panels
        # strip.background = element_rect(colour = "black", fill = "grey95")  # #label border
    ) -> plot_marginal_hazard_ratio_all_mc

ggsave("plots/cox_and_counting_process_all_scenarios_mc.png", width = 8, height = 6, dpi = 900, plot = plot_marginal_hazard_ratio_all_mc)


## ZPH plots

tibble(time = cox.zph(cox_model_weighted)$time, y = (cox.zph(cox_model_weighted)$y[, 1])) -> ph_data

ph_data %>%
    clean_names() %>%
    # random sample for 10000 rows
    sample_n(20000) %>%
    as_tibble() %>%
    rename(factual_drug = 2) %>%
    arrange(time) %>%
    mutate(time_char = as.character(time)) %>%
    group_by(time_char) %>%
    mutate(dots = mean(factual_drug)) %>%
    ggplot(aes(time, factual_drug)) +
    geom_point(aes(time, dots), alpha = 0.5, color = "blue") +
    geom_hline(yintercept = 0, col = "grey", linetype = "dashed") +
    geom_smooth(method = "loess", se = TRUE, color = "grey", fill = "lightgrey") +
    labs(
        # title = "Scaled Schoenfeld Residuals - Adjusted Cox Model",
        ## subtitle with p value
        title = paste0(
            "p-value of null hypothesis: ",
            round(cox_ph_test_weighted$p[2], 5)
        ),
        x = "Time (Days)",
        y = "Scaled Schoenfeld residual"
    ) +
    coord_fixed(ylim = c(-2, 2), ratio = 5) -> p1

## ZPH plots
tibble(
    time = cox.zph(cox_model_marginal, transform = "log")$time, y = (cox.zph(cox_model_marginal, transform = "log")$y[, 1]),
    # z = (cox.zph(cox_model_marginal, transform = "log")$y[, 2])
) -> ph_data

ph_data %>%
    clean_names() %>%
    # random sample for 10000 rows
    sample_n(20000) %>%
    as_tibble() %>%
    rename(factual_drug = y) %>%
    arrange(time) %>%
    mutate(time_char = as.character(time)) %>%
    group_by(time_char) %>%
    mutate(dots = mean(factual_drug)) %>%
    ggplot(aes(time, factual_drug)) +
    geom_point(aes(time, dots), alpha = 0.5, color = "blue") +
    geom_smooth(method = "loess", se = TRUE, color = "grey", fill = "lightgrey") +
    labs(
        # title = "Scaled Schoenfeld Residuals - Adjusted Cox Model",
        ## subtitle with p value
        title = paste0(
            "p-value of null hypothesis: ",
            round(cox_ph_test_marginal$p[2], 5)
        ),
        x = "Time (Days)",
        y = "Scaled Schoenfeld residual"
    ) +
    coord_fixed(ylim = c(-2, 2), ratio = 5) -> p2


## ZPH plots
tibble(
    time = cox.zph(cox_model, transform = "log")$time, y = (cox.zph(cox_model, transform = "log")$y[, 1]),
    z = (cox.zph(cox_model, transform = "log")$y[, 2])
) -> ph_data

ph_data %>%
    clean_names() %>%
    # random sample for 10000 rows
    sample_n(20000) %>%
    as_tibble() %>%
    rename(factual_drug = 2) %>%
    arrange(time) %>%
    mutate(time_char = as.character(time)) %>%
    group_by(time_char) %>%
    mutate(dots = mean(factual_drug)) %>%
    ggplot(aes(time, factual_drug)) +
    geom_point(aes(time, dots), alpha = 0.5, color = "blue") +
    geom_smooth(method = "loess", se = TRUE, color = "grey", fill = "lightgrey") +
    labs(
        # title = "Scaled Schoenfeld Residuals - Adjusted Cox Model",
        ## subtitle with p value
        title = paste0(
            "p-value of null hypothesis: ",
            round(cox_ph_test$p[2], 4)
        ),
        x = "Time (Days)",
        y = "Scaled Schoenfeld residual"
    ) +
    coord_fixed(ylim = c(-2, 2), ratio = 5) -> p3

ggsave("plots/zph_plots_weighted_cox.png", width = 5, height = 5, dpi = 900, plot = p1)
ggsave("plots/zph_plots_marginal_cox.png", width = 5, height = 5, dpi = 900, plot = p2)
ggsave("plots/zph_plots_adjusted_cox.png", width = 5, height = 5, dpi = 900, plot = p3)



### PH example


library(cowplot)

n <- 10000
# Simulate data

sim_data <- tibble(
    status = rbinom(n, 1, 1)
) %>%
    mutate(
        A = rbinom(n, 1, 0.5),
        hazard = 20 * exp(log(1.01) * A),
        time = rexp(n, 1 / hazard),
        a = as.factor(A)
    )

sim_data$time2 <- pmin(sim_data$time, rexp(n, 1 / 100))

sim_data$status <- ifelse(sim_data$time == sim_data$time2, 1, 0)

sim_data$time <- pmin(sim_data$time, sim_data$time2)
sim_data$status[sim_data$time > 20] <- 0
sim_data$time[sim_data$time > 20] <- 20

cox_fit <- coxph(Surv(time, status) ~ A, data = sim_data)

ph_data <- cox.zph(cox_fit)

ph_data_p_val <- cox.zph(cox_fit)$table %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
    rename(term = rowname)

tibble(time = ph_data$time, y = ph_data$y[, 1]) -> ph_data

ph_data %>%
    clean_names() %>%
    as_tibble() %>%
    rename(factual_drug = 2) %>%
    arrange(time) %>%
    mutate(time_char = as.character(time)) %>%
    group_by(time_char) %>%
    mutate(dots = mean(factual_drug)) %>%
    ggplot(aes(time, factual_drug)) +
    geom_point(aes(time, dots), alpha = 0.5, color = "blue") +
    geom_hline(yintercept = 0, col = "grey", linetype = "dashed") +
    geom_smooth(method = "loess", se = TRUE, color = "grey", fill = "lightgrey") +
    labs(
        # title = "Scaled Schoenfeld Residuals - Adjusted Cox Model",
        # ## subtitle with p value
        # title = paste0(
        #     "p-value of null hypothesis: ",
        #     round(ph_data_p_val$p[2], 5)
        # ),
        x = "Time",
        y = "Scaled Schoenfeld residual"
    ) -> p1



t0 <- 5
x2 <- rbinom(1000, 1, 0.5)
t1 <- rexp(1000, rate = 1 / 10)
t2 <- rexp(1000, rate = 1 / 20) + t0

time_end <- ifelse(t1 > t0 & x2 == 1, t2, t1)

status2 <- rep(1, 1000)

tibble(x2, time_end, status2) -> sim_data2

sim_data2 %>%
    mutate(time_before = if_else(t0 > time_end, 1, 0)) %>%
    group_by(x2, time_before) %>%
    summarise(
        n = n(),
        events = sum(status2),
        hazard = events / n
    )

cox_fit <- coxph(Surv(time_end, status2) ~ x2)

tidy(cox_fit)

ph_data <- cox.zph(cox_fit)

ph_data_p_val <- cox.zph(cox_fit)$table %>%
    as.data.frame() %>%
    rownames_to_column() %>%
    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
    rename(term = rowname)

resid(cox_fit, type = "schoenfeld") -> scho
head(scho)

tibble(time = ph_data$time, y = ph_data$y[, 1]) -> ph_data

ph_data %>%
    clean_names() %>%
    as_tibble() %>%
    rename(factual_drug = 2) %>%
    arrange(time) %>%
    mutate(time_char = as.character(time)) %>%
    group_by(time_char) %>%
    mutate(dots = mean(factual_drug)) %>%
    filter(time <= 50) %>%
    ggplot(aes(time, factual_drug)) +
    geom_point(aes(time, dots), alpha = 0.5, color = "blue") +
    geom_hline(yintercept = 0, col = "grey", linetype = "dashed") +
    geom_smooth(method = "loess", se = TRUE, color = "grey", fill = "lightgrey") +
    labs(
        # title = "Scaled Schoenfeld Residuals - Adjusted Cox Model",
        ## subtitle with p value
        # title = paste0(
        #     "p-value of null hypothesis: ",
        #     round(ph_data_p_val$p[2], 5)
        # ),
        x = "Time",
        y = "Scaled Schoenfeld residual"
    ) -> p2

# interactive()
library(patchwork)


ggsave("plots/zph_plots_example_good.png", width = 6, height = 4, dpi = 900, plot = p1)
ggsave("plots/zph_plots_example_bad.png", width = 6, height = 4, dpi = 900, plot = p2)


## simulate th eapproximation

seq(0, 0.99, by = 0.01) -> p

odds <- function(p) {
    p / (1 - p)
}

odds(p) -> odds_full

tibble(
    p = p,
    odds = odds_full,
    log_odds = log(odds_full),
    odds_perf = p
) %>%
    filter(p <= 0.2) %>%
    ggplot(aes(log(p), log(odds))) +
    geom_line() +
    geom_line(aes(x = log(p), y = log(odds_perf)), col = "grey", linetype = "solid") +
    geom_point() +
    geom_vline(xintercept = log(0.1), linetype = "dashed", col = "red") +
    labs(
        x = "Log Probability",
        y = "Log Odds"
    ) +
    coord_obs_pred() +
    ## make 0.1 show on the axis
    scale_x_continuous(breaks = seq(-5, 0, by = 0.5)) +
    scale_y_continuous(breaks = seq(-5, 0, by = 0.5)) -> p1


tibble(
    p = p,
    odds = odds_full,
    log_odds = log(odds_full),
    odds_perf = p
) %>%
    filter(p <= 0.2) %>%
    ggplot(aes((p), (odds))) +
    geom_line() +
    geom_line(aes(x = (p), y = (odds_perf)), col = "grey", linetype = "solid") +
    geom_vline(xintercept = 0.1, linetype = "dashed", col = "red") +
    geom_point() +
    labs(
        x = "Probability",
        y = "Odds"
    ) +
    coord_obs_pred() +
    ## make 0.1 show on the axis
    scale_x_continuous(breaks = seq(0, 0.2, by = 0.02), limits = c(0, 0.2)) +
    scale_y_continuous(breaks = seq(0, 0.2, by = 0.02), limits = c(0, 0.2)) -> p2


ggsave("plots/odds_approx_p.png", width = 8, height = 8, dpi = 900, plot = p1)
ggsave("plots/odds_approx_odds_logs.png", width = 8, height = 8, dpi = 900, plot = p2)
