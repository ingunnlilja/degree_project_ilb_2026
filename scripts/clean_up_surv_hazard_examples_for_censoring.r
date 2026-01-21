# Source the parameters for the simulation
# if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
#    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
# }

# This script is a replicate of clean_up_surv_hazard_visualize.r but uses the censored data not uncensored
# Primary results used in the thesis are from clean_up_surv_hazard_visualize.r

library(broom)
library(gtsummary)
library(vctrs)
library(geepack)

# start_time <- Sys.time()
# source("scripts/just simulate.r")
# lambda_0/lambda_1 # true hazard ratio

month_choice <- 12 / 12
# time is in years

whole_study_data %>%
    filter(study_num == 1) -> study

## plot weight distribution
# months clean and treated
## setup cox model

whole_study_data %>%
    filter(study_num == 1) %>%
    mutate(censor = if_else(time > 20, 0, censor)) %>%
    mutate(censor_none = if_else(T_fact > 20, 0, censor_none)) %>%
    mutate(censor_with_cause = if_else(time > 20, "Admin censor", censor_with_cause)) %>%
    mutate(
        T_fact_double = T_fact,
        T_fact = ceiling(if_else(T_fact > 20, 20, T_fact)),
        time_double = time,
        time = ceiling(if_else(time > 20, 20, time))
    ) -> study

study %>%
    count(censor, time) %>%
    spread(censor, n, fill = 0) %>%
    mutate(total = `0` + `1`) %>%
    mutate(event_rate = `1` / total)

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

coxph(Surv(time, censor) ~ strata(factual_drug) + health_before, data = study, method = "breslow") -> cox_model_strata


coxph(Surv(time, censor) ~ (factual_drug) + health_before, data = study, method = "breslow") -> cox_model

tidy(cox_model, exponentiate = TRUE, conf.int = TRUE) %>%
    ## mutate across all to round numeric columns to 3 decimals
    mutate(across(where(is.numeric), ~ round(., 3))) %>%
    clean_names()

coxph(Surv(time, censor) ~ (factual_drug), data = study, weights = study$weights, method = "breslow") -> cox_model_weighted
tidy(cox_model_weighted, exponentiate = TRUE, conf.int = TRUE) %>%
    ## mutate across all to round numeric columns to 3 decimals
    mutate(across(where(is.numeric), ~ round(., 3))) %>%
    clean_names()
coxph(Surv(time, censor) ~ strata(factual_drug), data = study, weights = study$weights, method = "breslow", robust = TRUE) -> cox_model_weighted_strata

coxph(Surv(time, censor) ~ factual_drug * health_before, data = study, method = "breslow") -> cox_model_interaction
## and strata for health
coxph(Surv(time, censor) ~ factual_drug, data = study, method = "breslow") -> cox_model_marginal

## for ibuprofen case 12 hours needed

month_choice <- 2

study %>%
    mutate(censor = if_else(ceiling(time_double * month_choice) > 40, 0, censor)) %>%
    dplyr::select(ssn, time_double, censor, factual_drug, age, health_before, time, censor_with_cause, instrument, study_num, weights) %>%
    mutate(survtime = ceiling(time_double * month_choice)) %>%
    mutate(survtime = if_else(survtime > 40, 40, survtime)) %>%
    {
        # fast expand rows: like tidyr::uncount(survtime), but vectorized
        idx <- vec_rep_each(seq_len(nrow(.)), .$survtime)
        out <- .[idx, , drop = FALSE]
        out
    } %>%
    # month index within person (no rowwise)
    mutate(time = row_number(), .by = ssn) %>%
    mutate(
        event_months = if_else(time == survtime & censor == 1, 1, 0),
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

# ggs_csv(surv_model_tidy_to_save, "tables//clean_surv_model_tidy_to_save.csv")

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

ggsave("plots/censored/clean_survival_adjusted_weighted_per_day_diff.png", p_diff, width = 5, height = 5, dpi = 900)

cox_weighted_strata_combined_adjusted %>%
    ggplot(aes(x = time, y = estimate, color = strata, linetype = model)) +
    geom_line(size = 1, alpha = 0.8) +
    geom_point(size = 1) +
    geom_line(aes(x = time, y = 1 - estimate, color = strata, linetype = model), size = 1, alpha = 0.1) +
    geom_point(aes(x = time, y = 1 - estimate, color = strata, linetype = model), size = 1, alpha = 0.1) +
    scale_x_continuous(limits = c(1, 15), breaks = seq(1, 15, 1)) +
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

ggsave("plots/censored/clean_survival_adjusted_weighted_per_day.png", p1, width = 5, height = 5, dpi = 900)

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

ggsave("plots/censored/clean_survival_glm_per_day.png", p1, width = 5, height = 5, dpi = 900)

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

ggsave("plots/censored/clean_survival_cox_marginal_with_ip_weights.png", p1, width = 5, height = 5, dpi = 900)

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

ggsave("plots/censored/clean_survival_cox_marginal_with_ip_weights_vs_glm.png", p1, width = 5, height = 5, dpi = 900)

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

ggsave("plots/censored/clean_survival_cox_adjusted.png", p1, width = 7, height = 7, dpi = 900)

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

# write_xlsx(clean_marginal_hazard_results, string_to_save)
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

all_cox_models_tidy_extra <- files %>%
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


all_cox_models_tidy %>%
    rename(cox_model = source) %>%
    mutate(source = string_to_save) %>%
    ungroup() %>%
    mutate(source = str_remove(source, "tables//clean_marginal_hazard_results_strong")) %>%
    mutate(ATE = if_else(str_detect(source, "negative treat"), "Negative Treatment Effect", "Positive Treatment Effect")) %>%
    mutate(ATE = if_else(str_detect(source, "equal treat"), "No Treatment Effect", ATE)) %>%
    mutate(ACE = if_else(str_detect(source, "positive conf"), "Negative Covariate Effect", "Positive Covariate Effect")) %>%
    group_by(source) %>%
    uncount(40) %>%
    mutate(time = seq_along(source) - 1) -> all_cox_models_tidy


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

ggsave("plots/censored/cox_and_counting_process_plot_singular_and_explanation_hazard.png", width = 8, height = 6, dpi = 900, plot = plot_singular_positive)
# negative negative

# ggsave("plots/censored/proportional_hazards_assumption_plots.png", width = 10, height = 4, dpi = 900, plot = final_ph_plot)


# ggsave("plots/censored/cox_and_counting_process_plot.png", width = 10, height = 7, dpi = 900, plot = p5)

# ggsave("plots/censored/cox_and_counting_process_plot_negative.png", width = 10, height = 7, dpi = 900, plot = p5_negative)


## and facet wrap plots for all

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
    filename = "plots/censored/simulation2_plot_all_cox_vs_count.png",
    plot = sim_2,
    width = 10, height = 10, dpi = 700
)

study %>%
    mutate(event = if_else(time < 7 & censor == 1, 1, 0)) %>%
    dplyr::select(factual_drug, health_before, time, event) %>%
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
    mutate(event = if_else(time < 7 & censor == 1, 1, 0)) %>%
    dplyr::select(factual_drug, health_before, time, event) %>%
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


# contingency_table %>%
#     write_csv("tables/contingency_table.csv")

# contingency_table %>%
#     write_xlsx("tables/contingency_table_negative_treatment.xlsx")

# contingency_table_health %>%
#     write_csv("tables/contingency_table_by_health_negative.csv")

# # positive treatment plot
# all_cox_models_tidy_positive %>%
#     filter(!duplicated(cox_model)) %>%
#     tail(1) %>%
#     write_csv("tables/cox_model_tidy_negative_treatment.csv")

# all_cox_models_tidy_positive %>%
#     filter(!duplicated(cox_model)) %>%
#     head(1) %>%
#     write_csv("tables/cox_model_tidy_negative_treatment_weights.csv")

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

ggsave("plots/censored/zph_plots_weighted_cox.png", width = 5, height = 5, dpi = 900, plot = p1)
ggsave("plots/censored/zph_plots_marginal_cox.png", width = 5, height = 5, dpi = 900, plot = p2)
ggsave("plots/censored/zph_plots_adjusted_cox.png", width = 5, height = 5, dpi = 900, plot = p3)



## MIXED BAG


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

surv_data_curve %>%
    filter(factual_drug == "1") %>%
    mutate(time = time) %>%
    filter(time <= 14) %>%
    mutate(hr_est = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)) %>%
    mutate(source = "GLM MSM") -> surv_data_curve

truth_per_year_clean_marginal_summary %>%
    filter(ACE == "Positive Covariate Effect" & ATE == "Positive Treatment Effect") %>%
    mutate(source = "Counting Process Marginal") %>%
    bind_rows(surv_data_curve) %>%
    ggplot(aes(
        x = time / month_choice, y = hr_est, col = source
    )) +
    # percentile ribbon (distribution across trials)
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci), alpha = 0.25) +
    # Wald bars (MC uncertainty of the mean)
    geom_errorbar(aes(ymin = lower_wald, ymax = upper_wald), width = 0.5) +
    # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
    #    alpha = 0.5,
    #    fill = "lightgrey"
    # ) +
    geom_line(linewidth = 0.9) +
    geom_hline(data = all_cox_models_tidy_positive, aes(yintercept = hazard_ratio, col = cox_model), linetype = "solid", alpha = 0.8, linewidth = 1) +
    # geom_smooth(aes(group = source, col = ACE), method = "loess", se = FALSE, alpha = 0.3, linewidth = 0.3) +
    geom_hline(data = truths_positive, aes(yintercept = true_hazard_ratio), col = "black", linetype = "solid") +

    # geom_point() +
    ## behind line for study one that is the referance study
    # geom_line(data = whole_study_data %>% filter(study == 1), aes(x = time / month_choice, y = hr_est), color = "blue") +
    # geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", color = "red") +
    scale_y_continuous(breaks = seq(1, 1.75, 0.1), limits = c(1, 1.75)) +
    labs(
        # title = "True marginal hazard ratio over time (Counting process)",
        # subtitle = "95% Monte Carlo CI (bars = Wald for mean; ribbon = percentile across trials)",
        x = "Time (Days)",
        y = "Hazard Ratio"
    ) +
    expand_limits(x = c(1, 14), y = c(1, 1.75)) +
    scale_x_continuous(breaks = seq(0, 14, by = 1)) +
    scale_color_lancet() +
    scale_fill_lancet() +
    theme(
        legend.position = "none",
        panel.border = element_rect(colour = "black", linewidth = 0.6, fill = NA),
        panel.spacing = unit(0.5, "lines"), # space between panels
        # strip.background = element_rect(colour = "black", fill = "grey95")  # #label border
    )
