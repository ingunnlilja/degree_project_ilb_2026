library(dplyr)
library(vctrs)
library(tidyfast) # Source the parameters for the simulation
library(geepack)
library(furrr)
library(lubridate)

# This script has the gfornula function but it is also included in propensity.r and was used from there



if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
}

whole_study_data %>%
    filter(study_num == max(study_num)) %>%
    dplyr::select(study_num) %>%
    unique() %>%
    dplyr::pull() -> old_iter

whole_study_data$gender <- relevel(factor(whole_study_data$gender), ref = "Women")

whole_study_data %>%
    mutate(over_70 = ifelse(age > 70, "1", "0")) -> whole_study_data

iter <- old_iter

if (old_iter < iter) {
    stop("Old iter is less than new iter, please rerun the simulation with higher iter value")
}

month_choice_from_truth <- 4
month_choice <- 12 / 4

start_time <- Sys.time()

whole_study_data %>%
    filter(study_num == 1) -> study

whole_study_data -> save

# save -> whole_study_data
dplyr::select(whole_study_data, ssn, time, T_left, over_70, T2, T02, T_fact, T_censor, neighborhood, factual_drug, age, gender, censor, health_before, censor_with_cause, instrument, study_num, censor_none) -> whole_study_data

plan(multisession)

studies <- group_split(filter(whole_study_data, study_num <= iter), study_num)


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


for (i in 1:iter) {
    # i <- 1

    study <- studies[[i]]

    study %>%
        dplyr::select(ssn, time, factual_drug, neighborhood, age, gender, health_before, time, censor_with_cause, over_70, instrument, study_num, censor) %>%
        mutate(survtime = ceiling(time * month_choice)) %>%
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
        mutate(time = row_number(), .by = ssn) %>%
        mutate(
            event_months = if_else(time == survtime & censor_with_cause == "Not censored", 1, 0),
            censor_months = if_else(time == survtime & censor_with_cause != "Not censored", 1, 0),
            # time squared term
            timesq = time * time
        ) -> months

    ## CENSORING

    #  Q-model health and IPW model
    q_model_correct <- glm(event_months == 1 ~ factual_drug + gender + health_before + time + factual_drug:time + age + neighborhood + timesq + timesq:factual_drug + instrument, data = months, family = binomial(link = "logit"))

    tidy(q_model_correct, conf.int = T, exponentiate = T) %>%
        mutate(origin = "Correct Q-model") -> q_model_correct_tidy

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

    ## do the same for the correct model
    months_treated$hazard_correct <- (predict(q_model_correct, months_treated, type = "response"))
    months_untreated$hazard_correct <- (predict(q_model_correct, months_untreated, type = "response"))

    rbind(months_treated, months_untreated) %>%
        arrange(factual_drug, ssn, time) %>%
        group_by(ssn, factual_drug) %>%
        mutate(
            # survival = cumprod(1 - hazard),
            survival_correct = cumprod(1 - hazard_correct),
            # lag_surv = lag(survival, default = 1),
            lag_surv_correct = lag(survival_correct, default = 1),
            # event_months = lag_surv_correct * hazard_correct
            # ,.keep = "used"
        ) %>%
        ungroup() -> months_combined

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

    estimates_hazard %>%
        dplyr::select(factual_drug, time, hazard_correct, s_mean_correct) %>%
        mutate(study_num = i) %>%
        tidyr::pivot_wider(names_from = factual_drug, values_from = hazard_correct:s_mean_correct, names_prefix = "A") %>%
        mutate(hazard_ratio = hazard_correct_A1 / hazard_correct_A0) %>%
        mutate(origin = "health before by q") -> hr_by_time_correct

    glm(events_correct ~ factual_drug + time + factual_drug:time + I(time^2) + I(time^2):factual_drug, family = poisson(link = "log"), data = estimates_hazard) %>% tidy(exponentiate = TRUE)

    hr_by_time_correct %>%
        dplyr::select(time, hazard_ratio, origin, surv_correct_1 = s_mean_correct_A1, surv_correct_0 = s_mean_correct_A0) %>%
        mutate(study_num = i) -> hr_by_time

    q_model_correct_tidy -> results_frame[[i]]
    hr_by_time -> hr_frame[[i]]

    #   -> truth_per_year_clean_marginal_frame

    print(paste0("Study ", i, " done in ", end_time - start_time, " seconds"))
}

results_frame <- bind_rows(results_frame)
hr_frame <- bind_rows(hr_frame)
hazard_intervals_frame <- bind_rows(hazard_intervals_frame)
