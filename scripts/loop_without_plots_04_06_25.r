# This script runs the simulation for the survival analysis with censoring and writes the results to an Excel file.
# It uses parallel processing to speed up the simulation and includes various parameters for the simulation setup.
# The script also includes error handling for cases where the probability of treatment exceeds a certain threshold.
# It generates survival times, applies censoring, and calculates hazard ratios for different groups.

# This script runs the functions for iteration overall possible covariate combinations and testing the cox model and msm mode on them

# Source the parameters for the simulation
if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
}

start_time <- Sys.time()
source("scripts/get_params.r")

## SIMULATION ---------------------------------------------------------------------------

# # Set up parallel backend
# num_cores <- parallel::detectCores() - 1 # Use one less than the total number of cores
# cl <- makeCluster(num_cores)
# registerDoParallel(cl)

## CHANGE SET UP OF BASE PARAMETERS

censor_level <- c(0.4)

## CHANGE SET UP OF BASE PARAMETERS
iter <- 1
n <- 1000
lambda_0 <- lambda_0 #
lambda_1 <- lambda_1 #
time_study <- time_study #

shift_map <- setNames(
    neigborhood_effect_survial$neighborhood_shift,
    neigborhood_effect_survial$neighborhood
)

pmin(lambda_0, lambda_1) -> lambda_for_censor

level_of_censoring <- 1

neighborhood_probs %>% pull(Value) -> n_p
# Make old people more likely to be in neighbourhood A
neighborhood_old_probs %>% pull(Value) -> n_p_old

whole_study <- list()
whole_study_ipw <- list()
whole_study_metrics_ipw <- list()
whole_study_zph_ipw <- list()
whole_study_metrics <- list()
whole_study_no_censor <- list()
whole_study_zph <- list()
formulas_list <- list()
whole_study_data <- list()
formulas_list_ipw <- list()
weights_list <- list()
whole_study_data <- list()

# for (level_of_censoring in 1:length(censor_level)) {
lambda_censor <- lambda_for_censor / censor_level[level_of_censoring] - lambda_for_censor
lambda_censor_NAR <- lambda_for_censor / (censor_level[level_of_censoring] + 0.1) - lambda_for_censor

for (i in 1:iter) {
    #     i <- 1

    ## if addition too high throw error and stop the simulation
    treatment_sum <- percent_doing_the_drug_of_interest_base + instrument_shift + difference_between_previous_health_groups + age_effect_on_getting_treatment
    #
    # if (treatment_sum > 0.9) {
    #    stop("Prob of treatment sum too high, adjust!", paste0(" Current sum: ", treatment_sum), paste0(" Current base prob: ", percent_doing_the_drug_of_interest_base), paste0(" Instrument shift: ", instrument_shift), paste0(" Previous health groups: ", difference_between_previous_health_groups), paste0(" Current age: ", age_effect_on_getting_treatment))
    # }

    instrument <- rbinom(size = 1, n = n, prob = 0.5)

    health_before <- rbinom(n, prob = health_before_prob, size = 1) ## 0 is healthy 1 is sick

    age <- rtruncnorm(n, a, b, mean = (a + b) / 2, sd = (b - a) / 2) %>% round(1)

    percent_doing_the_drug_of_interest_base_study <- qlogis(percent_doing_the_drug_of_interest_base)

    instrument_shift_study <- log(instrument_shift)

    difference_between_previous_health_groups_study <- log(difference_between_previous_health_groups)

    age_effect_on_getting_treatment_study <- if (age_effect_on_getting_treatment > 0) (log(age_effect_on_getting_treatment)) else 0

    eta_of_treatment <- instrument * (instrument_shift_study) + (difference_between_previous_health_groups_study) * health_before + (age_effect_on_getting_treatment_study) * (age - a) + percent_doing_the_drug_of_interest_base_study

    # probabilities

    eta_prob <- plogis(eta_of_treatment)

    factual_drug <- rbinom(size = 1, n = n, prob = eta_prob)

    ## ssn
    ssn <- seq(1:n)

    m_age <- mean(age)

    T_censor <- rexp(n = n, 1 / lambda_censor)

    neighborhood <- sample(c("A", "B", "C"), n, replace = TRUE, prob = n_p)

    neighborhood_old <- sample(c("A", "B", "C"), n, replace = TRUE, prob = n_p_old)

    neighborhood[age > 70] <- neighborhood_old[age > 70]

    neighb_num <- (as.numeric(as.factor(neighborhood)) - 1)

    T_left <- runif(n, neighb_num, neighb_num * (time_study) / 4) * left_truncate

    factual_NAR <- rbinom(size = 1, n = n, prob = missing_not_at_random_group)

    gender <- rbinom(size = 1, n = n, prob = as.numeric(pull(gender_prob[1, 2])))

    gender[gender == 0] <- "Women"
    gender[gender == 1] <- "Men"

    n_men <- sum(gender == "Men")
    n_wom <- n - n_men
    height <- numeric(n)
    if (n_men > 0) height[gender == "Men"] <- rtruncnorm(n_men, 100, 210, mean = 180, sd = 20)
    if (n_wom > 0) height[gender != "Men"] <- rtruncnorm(n_wom, 50, 200, mean = 170, sd = 20)
    height <- round(height, 1)

    weight_norm <- ifelse(height > 150, height - 100, height * 0.3)

    weight <- weight_norm * rtruncnorm(n, 0.5, 3, mean = 1, sd = 0.3) %>% round(1)

    income <- rnorm(n, mean = 35 + 10 * factual_drug + 5 * as.numeric(gender != "Women"), sd = 5) * runif(n, 0.95, 1.05)

    income <- round(income, 1)

    ## Construct the data frame for survival times
    tibble(ssn, gender, health_before, neighborhood, age, factual_drug, income, weight, height, weight_norm, instrument) %>%
        mutate(neighborhood_shift = unname(shift_map[neighborhood])) %>%
        mutate(neighborhood_shift_2 = neighborhood_shift * change_by_time_cap_on_neighborhood) %>%
        mutate(health_eta = if_else(health_before == 1,
            -log(health_before_changes_on_survival_times_T02),
            0
        )) %>%
        mutate(eta_gender = if_else(gender == "Men",
            (-log(gender_men_change_in_survival_times_T02)), 0
        )) %>%
        mutate(eta_gender_treated = if_else(gender == "Men" & factual_drug == 1,
            (-log(gender_men_change_in_survival_times_T2)), 0
        )) %>%
        mutate(eta_age = age * -log(beta_age)) %>%
        mutate(neighborhood_eta = -log(neighborhood_shift)) %>%
        mutate(neighborhood_eta_2 = -log(neighborhood_shift_2)) %>%
        ungroup() %>%
        # uncount(10) %>%
        mutate(
            hazard_0 = (1 / lambda_0) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta + eta_age),
            hazard_1 = (1 / lambda_1) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta + eta_age),
            hazard_0_2 = (1 / lambda_0) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta_2 + eta_age),
            hazard_1_2 = (1 / lambda_1) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta_2 + eta_age),
            unif_test_T2 = -log(runif(n(), 0, 1)) / hazard_1,
            unif_test_T02 = -log(runif(n(), 0, 1)) / hazard_0,
            time_cap = time_study / 10,
            T2 = rexp(n(), rate = hazard_1),
            T02 = rexp(n(), rate = hazard_0),
            T2_2 = rexp(n(), rate = hazard_1_2),
            T02_2 = rexp(n(), rate = hazard_0_2),
            T2 = if_else(T2 > time_cap, time_cap + T2_2, T2),
            T02 = if_else(T02 > time_cap, time_cap + T02_2, T02), .keep = "unused"
        ) -> survival_times


    T02 <- survival_times$T02
    T2 <- survival_times$T2

    qt_8 <- quantile(T02, probs = 0.8)
    qt_2 <- quantile(T02, probs = 0.2)

    factual_NAR[qt_8 > T02 & qt_2 < T02] <- 0

    T_censor_NAR <- rexp(n, 1 / lambda_censor_NAR)

    # age over 80
    T_censor[age > 70] <- T_censor[age > 70] * (1 - age_shift_on_censoring)
    T_censor[factual_NAR == 1] <- T_censor_NAR[factual_NAR == 1]
    # mean(T_censor)
    # mean(T_censor_NAR)

    # Same work on censoring times
    survival_times %>%
        # rowwise() %>%
        mutate(
            T02 = T02,
            T2 = T2,
            T_censor = T_censor,
            gender_T = if_else(gender == "Men", 1 - men_dev, 1),
            factual_drug_T = if_else(factual_drug == 1, 1 - censor_from_drug, 1),
            neighborhood_T = if_else(neighborhood == "A", 1 - neighborhood_dev, 1),
            health_before_T = if_else(health_before == 1, 1 - health_before_dev, 1),
            T_censor = T_censor * gender_T * neighborhood_T * factual_drug_T * health_before_T
        ) %>%
        dplyr::select(-c(neighborhood_T, health_before_T, gender_T, factual_drug_T)) -> pers_info

    T_censor <- pers_info$T_censor
    pers_info$T_left <- T_left

    T_censor_by_end_of_study <- time_study - T_left

    T_censor_by_death_from_age <- 100 - age + 0.00009090909090909

    facts <- tibble(Facts = c("Fact", "Counterfact"))

    age_end_of_study <- (age + T_censor_by_end_of_study)

    # Start to create the data frames
    censors <- tibble(T_censor, T_censor_by_death_from_age, ssn, fact = "Fact", counterfact = "Counterfact") %>%
        pivot_longer(cols = fact:counterfact, names_to = "drop", values_to = "Factual") %>%
        dplyr::select(-drop) %>%
        pivot_longer(
            cols = T_censor:T_censor_by_death_from_age,
            names_to = "cause_of_censor_if_censored", values_to = "res"
        )

    ## do censoring in two parts fact and counterfact ---------------------------
    censors %>%
        filter(Factual == "Fact") %>%
        left_join(pers_info, by = c("ssn")) %>%
        mutate(T_fact = T2 * factual_drug) %>%
        mutate(T_fact = if_else(T_fact == 0, T02, T_fact)) %>%
        ungroup() %>%
        mutate(mT_fact = mean(T_fact)) %>%
        mutate(dev_T_Fact = abs(T_fact - mT_fact)) %>%
        # mutate(res = if_else(cause_of_censor == "T_censor", res * pmax(0.5, (1 - 0.01 * dev_T_Fact)), res)) %>% # this censors more heavily extreme values of time to event
        group_by(ssn) %>%
        slice_min(res, n = 1, with_ties = FALSE) -> censors_of_fact

    censors %>%
        arrange(ssn) %>%
        filter(Factual == "Counterfact") %>%
        left_join(pers_info, by = c("ssn")) %>%
        mutate(res = if_else(cause_of_censor_if_censored == "T_censor", res * percent_change_in_censoring_for_counterfactuals, res)) %>%
        mutate(T_fact = T02 * factual_drug) %>%
        mutate(T_fact = if_else(T_fact == 0, T2, T_fact)) %>%
        ungroup() %>%
        group_by(ssn) %>%
        slice_min(res, n = 1, with_ties = FALSE) -> censors_of_counterfact

    time_in_study <- tibble(ssn, T_censor_by_end_of_study)

    rbind(censors_of_fact, censors_of_counterfact) %>%
        rename(resulting_censor = res) %>%
        dplyr::select(ssn, resulting_censor, cause_of_censor_if_censored, Factual, T_fact) %>%
        arrange(ssn) %>%
        left_join(time_in_study, by = c("ssn")) %>%
        mutate(
            resulting_censor = if_else(T_censor_by_end_of_study < resulting_censor,
                T_censor_by_end_of_study,
                resulting_censor
            ),
            cause_of_censor_if_censored = if_else(resulting_censor == T_censor_by_end_of_study, "Admin censor", cause_of_censor_if_censored)
        ) %>%
        ungroup() %>%
        mutate(cause_of_censor_if_censored = if_else(cause_of_censor_if_censored == "Admin censor" & time_study != T_censor_by_end_of_study, "Admin censor by left truncation", cause_of_censor_if_censored)) -> censors


    ## simulated dataframe together
    pers_info %>%
        dplyr::select(ssn, age, T02, T2, factual_drug, T_censor, T_left, income) %>%
        mutate(fact = "Fact", counterfact = "Counterfact") %>%
        pivot_longer(cols = fact:counterfact, names_to = "drop", values_to = "Factual") %>%
        dplyr::select(-drop) %>%
        left_join(censors, by = c("ssn", "Factual")) %>%
        mutate(factual_num = if_else(Factual == "Fact", 1, 0)) %>%
        mutate(time = T_fact) %>%
        # mutate(income = if_else(quantile(time, 0.75) < time, income * (1 + 0.1), income)) %>%
        filter(Factual == "Fact") %>%
        # pivot_longer(cols = T02:T2, names_to = "event", values_to = "time") %>%
        mutate(event = if_else(T2 == T_fact, "T2", "T02")) %>%
        mutate(event_num = if_else(event == "T02", 0, 1)) %>%
        mutate(
            censor = if_else(time >= resulting_censor, 1, 0),
            time = if_else(time > resulting_censor, resulting_censor, time)
        ) %>%
        mutate(
            event = case_when(event == "T2" ~ "Event drug", event == "T02" ~ "Event drugfree")
        ) %>%
        arrange(ssn, desc(censor)) %>%
        group_by(ssn) %>%
        mutate(censor = if_else(censor == 0, NA, censor)) %>%
        mutate(censor_with_cause = if_else(is.na(censor), "Not censored", cause_of_censor_if_censored)) %>%
        ungroup() %>%
        left_join(pers_info, by = c("ssn"), suffix = c("", " - Pers info")) %>%
        mutate(study_num = i) %>%
        mutate(
            censor = if_else(is.na(censor), 0, censor),
            censor = if_else(censor_with_cause == "Not censored", 1, 0),
            censor_none = 1
        ) %>%
        mutate(health_before = recode(health_before, `0` = "Healthy", `1` = "Sick")) %>%
        mutate(factual_drug = as.factor(factual_drug)) %>%
        arrange(ssn) %>%
        mutate(T_fact_extra = if_else(T_fact > 100, 100, T_fact)) %>%
        mutate(ssn = as.character(ssn)) -> study

    weights <- ifelse(study$factual_drug == 1, mean(as.numeric(study$factual_drug) - 1) / eta_prob, (1 - mean(as.numeric(study$factual_drug) - 1)) / (1 - eta_prob))

    study$weights <- weights

    study %>%
        mutate(study_num = i) -> whole_study_data[[i]]

    study_loop <- dplyr::select(study, ssn, factual_drug, age, health_before, T_fact, censor_none, gender, instrument, neighborhood, income, time, censor, T_left, study_num)

    diff_params_cox(study_loop) -> study_cox
    diff_params_ipw_cox(study_loop, cond = "+") -> study_cox_ipw

    #  if (i == 1) {
    study_cox$tidy_list -> whole_study[[i]]
    study_cox$metric_list -> whole_study_metrics[[i]]
    study_cox$tidy_list_no_censor -> whole_study_no_censor[[i]]
    study_cox$zph_list -> whole_study_zph[[i]]
    study_cox$formulas_list -> formulas_list[[i]]


    study_cox_ipw$tidy_list -> whole_study_ipw[[i]]
    study_cox_ipw$metric_list -> whole_study_metrics_ipw[[i]]
    study_cox_ipw$zph_list -> whole_study_zph_ipw[[i]]
    study_cox_ipw$formulas_list -> formulas_list_ipw[[i]]

    study_cox_ipw$weights_list -> weights_list[[i]]

    print(paste0("Completed iteration ", i, " out of ", iter))
}

bind_rows(unname(whole_study)) -> whole_study
bind_rows(whole_study_metrics) -> whole_study_metrics
bind_rows(whole_study_zph) -> whole_study_zph
bind_rows(formulas_list) -> formulas_list_data
bind_rows(whole_study_ipw) -> whole_study_ipw
bind_rows(whole_study_metrics_ipw) -> whole_study_metrics_ipw
bind_rows(whole_study_zph_ipw) -> whole_study_zph_ipw
bind_rows(formulas_list_ipw) -> formulas_list_ipw
bind_rows(weights_list) -> weights_list
bind_rows(whole_study_data) -> whole_study_data

# Calculate and print the runtime
# runtime <- end_time - start_time
# print(paste("Script runtime:", runtime))

whole_study_ipw %>%
    mutate(type = "ipw") -> whole_study_ipw

setdiff(colnames(whole_study_ipw), colnames(whole_study)) -> diff_cols

whole_study %>%
    mutate(type = "censor") %>%
    full_join((whole_study_ipw)) -> results

parameters_df %>%
    mutate(censor_level = level_of_censoring) -> parameters_df

parameters_df %>%
    mutate(Value = as.numeric(Value)) %>%
    dplyr::select(Parameter, Value) %>%
    rbind(separated_parameters_df) %>%
    filter(str_detect(Parameter, "survival") | str_detect(Parameter, "beta")) %>%
    filter(!is.na(Value)) %>%
    mutate(Parameter = str_remove(Parameter, "0")) %>%
    unique() %>%
    mutate(
        Value = as.numeric(Value)
    ) %>%
    mutate("Hazard ratio" = exp(-log(Value))) %>%
    dplyr::select(-Value) %>%
    mutate(correct = c(
        "health_beforeSick",
        "genderMen",
        "instrument1",
        "age", "neighborhoodA",
        "neighborhoodB", "neighborhoodC"
    )) %>%
    full_join(tibble(Parameter = "income", "Hazard ratio" = 1, correct = "income")) %>%
    full_join(tibble(Parameter = "instrument", "Hazard ratio" = 1, correct = "instrument")) %>%
    # full_join(tibble(Parameter = "age", "Hazard ratio" = 1, correct = "age")) %>%
    full_join(tibble(Parameter = "factual_drug", "Hazard ratio" = lambda_0 / lambda_1, correct = "factual_drug1")) %>%
    dplyr::select(term = correct, "Hazard ratio") -> Truth

term <- c("health_beforeSick", "instrument", "genderMen", "neighborhoodA", "neighborhoodB", "neighborhoodC", "income", "age", "factual_drug1")
variable <- c("Confounder", "Instrument", "Precision", "Precision", "Precision", "Precision", "Collider", "Confounder", "Treatment")

var_types <- tibble(term, variable)


Truth %>%
    left_join(var_types, by = "term") %>%
    mutate(term_pure = term) %>%
    mutate(term = str_c(variable, " - ", term)) -> Truth

weights_list %>%
    mutate(ssn = as.character(ssn)) %>%
    left_join(dplyr::select(whole_study_data, ssn, study_num, factual_drug), by = c("ssn", "study_num")) %>%
    ungroup() %>%
    group_by(
        # gender,
        # factual_drug,
        # neighborhood,
        # age = cut(round(age, 0), 5),
        # health_before,
        # income = cut(round(income, 0), 5),
        # instrument,
        combo_num,
        param
    ) %>%
    summarise(
        weights_mean = mean(weights, na.rm = FALSE),
        min_w = min(weights),
        max_w = max(weights),
        interv = max_w - min_w,
    ) %>%
    ungroup() -> weights_list_summary


# formulas_list_data %>%
#     dplyr::select(-study_num) %>%
#     mutate(formula_short = str_remove(formulas, "Surv\\(T_left, time \\+ T_left, censor\\) ~ ")) -> formulas_list_data

# list(
#     results = results,
#     whole_study_metrics = whole_study_metrics,
#     whole_study_metrics_ipw = whole_study_metrics_ipw,
#     whole_study_zph = whole_study_zph,
#     whole_study_zph_ipw = whole_study_zph_ipw,
#     params = parameters_df,
#     whole_study_data = whole_study_data %>%
#         # group_by(study_num) %>%
#         filter(study_num <= 400),
#     Truth = Truth,
#     Weights = weights_list_summary,
#     formulas_list = formulas_list_data,
#     formulas_list_ipw = formulas_list_ipw
# ) -> all_results

# write_xlsx(all_results, paste0("tables/final/", now(), "censor: ", censor_level[level_of_censoring], " - results.xlsx"))
# }

# results
