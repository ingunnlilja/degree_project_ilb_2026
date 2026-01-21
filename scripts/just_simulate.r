# This script runs the simulation for the survival analysis with censoring and writes the results to an Excel file.
# It uses parallel processing to speed up the simulation and includes various parameters for the simulation setup.
# The script also includes error handling for cases where the probability of treatment exceeds a certain threshold.
# It generates survival times, applies censoring, and calculates hazard ratios for different groups.
# just simulate.r creates study data that is then analuyzed in other scripts
# The truth is also calculated here for comparison as a counting process result of the simulation

# Source the parameters for the simulation
if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
}


start_time <- Sys.time()
source("scripts/get_params.r")

# source("get_params.r")
## SIMULATION ---------------------------------------------------------------------------

iter <- 1
n <- 50000
## for sim 1 12/3 good
month_choice <- 12 / 12

for (counter in 1) {
    ## run this 6 times sfor different scenarios
    # baseline 0.4 and 15 - 10

    if (counter == 2) {
        source("scripts/get_params.r")
        ## CHANGE SET UP OF BASE PARAMETERS
        # iter <- 1
        # n <- 50000
        lambda_0 <- lambda_0 #
        lambda_1 <- lambda_1 #
        time_study <- time_study #
        # instrument_shift <- 0.8 #
        health_before_changes_on_survival_times_T02 <- health_before_changes_on_survival_times_T02 + 1.2
        health_before_changes_on_survival_times_T2 <- health_before_changes_on_survival_times_T2 + 1.2
    }

    if (counter == 3) {
        source("scripts/get_params.r")
        ## CHANGE SET UP OF BASE PARAMETERS
        # iter <- 1
        # n <- 50000
        lambda_0 <- lambda_0 - 5 #
        lambda_1 <- lambda_1 #
        time_study <- time_study #
        # instrument_shift <- 0.8 #
        health_before_changes_on_survival_times_T02 <- health_before_changes_on_survival_times_T02
        health_before_changes_on_survival_times_T2 <- health_before_changes_on_survival_times_T2
    }

    if (counter == 4) {
        source("scripts/get_params.r")
        ## CHANGE SET UP OF BASE PARAMETERS
        # iter <- 1
        # n <- 50000
        lambda_0 <- lambda_0 - 5 #
        lambda_1 <- lambda_1 #
        time_study <- time_study #
        # instrument_shift <- 0.8 #
        health_before_changes_on_survival_times_T02 <- health_before_changes_on_survival_times_T02 + 1.2
        health_before_changes_on_survival_times_T2 <- health_before_changes_on_survival_times_T2 + 1.2
    }

    if (counter == 5) {
        source("scripts/get_params.r")
        ## CHANGE SET UP OF BASE PARAMETERS
        # iter <- 1
        # n <- 50000
        lambda_0 <- 10 #
        lambda_1 <- 20 #
        time_study <- time_study #
        # instrument_shift <- 0.8 #
        health_before_changes_on_survival_times_T02 <- health_before_changes_on_survival_times_T02 + 1.2
        health_before_changes_on_survival_times_T2 <- health_before_changes_on_survival_times_T2 + 1.2
    }

    if (counter == 6) {
        source("scripts/get_params.r")
        ## CHANGE SET UP OF BASE PARAMETERS
        # iter <- 1
        # n <- 50000
        lambda_0 <- 10 #
        lambda_1 <- 20 #
        time_study <- time_study #
        # instrument_shift <- 0.8 #
        health_before_changes_on_survival_times_T02 <- health_before_changes_on_survival_times_T02
        health_before_changes_on_survival_times_T2 <- health_before_changes_on_survival_times_T2
    }

    censor_level <- c(0.4)

    pmin(lambda_0, lambda_1) -> lambda_for_censor

    level_of_censoring <- 1

    for (level_of_censoring in 1:length(censor_level)) {
        lambda_censor <- lambda_for_censor / censor_level[level_of_censoring] - lambda_for_censor
        lambda_censor_NAR <- lambda_for_censor / (censor_level[level_of_censoring] + 0.1) - lambda_for_censor


        whole_study_data <- list()
        truth_per_year_clean_marginal_frame <- list()
        truth_per_year_clean_conditional_frame <- list()
        # i = 1
        for (i in 1:iter)

        {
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
            mean(factual_drug)

            ## ssn
            ssn <- seq(1:n)

            m_age <- mean(age)

            T_censor <- rexp(n = n, 1 / lambda_censor)

            neighborhood_probs %>% pull(Value) -> n_p
            neighborhood <- sample(c("A", "B", "C"), n, replace = TRUE, prob = n_p)

            # Make old people more likely to be in neighbourhood A
            neighborhood_old_probs %>% pull(Value) -> n_p_old
            neighborhood_old <- sample(c("A", "B", "C"), n, replace = TRUE, prob = n_p_old)

            neighborhood[age > 70] <- neighborhood_old[age > 70]

            neighb_num <- (as.numeric(as.factor(neighborhood)) - 1)

            T_left <- runif(n, neighb_num, neighb_num * (time_study) / 4) * left_truncate

            factual_NAR <- rbinom(size = 1, n = n, prob = missing_not_at_random_group)

            gender <- rbinom(size = 1, n = n, prob = as.numeric(pull(gender_prob[1, 2])))

            gender[gender == 0] <- "Women"
            gender[gender == 1] <- "Men"

            height_table <- tibble(gender) %>%
                # rowwise() %>%
                mutate(height = if_else(gender == "Men", rtruncnorm(1, 100, 210, mean = 180, sd = 20),
                    rtruncnorm(1, 50, 200, mean = 170, sd = 20)
                ))

            height <- height_table$height %>% round(1)

            weight_norm <- ifelse(height_table$height > 150, height_table$height - 100, height_table$height * 0.3)

            weight <- weight_norm * rtruncnorm(n, 0.5, 3, mean = 1, sd = 0.3) %>% round(1)

            income <- rnorm(n, mean = 35 + 10 * factual_drug + 5 * as.numeric(gender != "Women"), sd = 5) * runif(n, 0.95, 1.05)

            income <- round(income, 1)

            ## Construct the data frame for survival times
            tibble(ssn, gender, health_before, neighborhood, age, factual_drug, income, weight, height, weight_norm, instrument) %>%
                left_join(neigborhood_effect_survial, by = "neighborhood") %>%
                # mutate(neighborhood_shift_2 = neighborhood_shift * change_by_time_cap_on_neighborhood) %>%
                # rowwise() %>%
                mutate(health_eta = if_else(health_before == 1,
                    -log(health_before_changes_on_survival_times_T02),
                    0
                )) %>%
                mutate(eta_gender = if_else(gender == "Men",
                    (-log(gender_men_change_in_survival_times_T02)), 0
                )) %>%
                ## CHANGE HERE FOR T2
                mutate(eta_gender_treated = if_else(gender == "Men" & factual_drug == 1,
                    (-log(gender_men_change_in_survival_times_T2)), 0
                )) %>%
                mutate(eta_age = ((age - a) * -log(beta_age))) %>%
                mutate(neighborhood_eta = -log(neighborhood_shift)) %>%
                # mutate(neighborhood_eta_2 = -log(neighborhood_shift_2)) %>%
                ungroup() %>%
                # uncount(10) %>%
                mutate(
                    hazard_0 = (1 / lambda_0) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta + eta_age),
                    hazard_1 = (1 / lambda_1) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta + eta_age),
                    # hazard_0_2 = (1 / lambda_0) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta_2 + eta_age),
                    # hazard_1_2 = (1 / lambda_1) * exp(eta_gender + health_eta + eta_gender_treated + neighborhood_eta_2 + eta_age),
                    # unif_test_T2 = -log(runif(n(), 0, 1)) / hazard_1,
                    # unif_test_T02 = -log(runif(n(), 0, 1)) / hazard_0,
                    time_cap = time_study / 10,
                    T2 = rexp(n(), rate = hazard_1),
                    T02 = rexp(n(), rate = hazard_0),
                    # T2_2 = rexp(n(), rate = hazard_1_2),
                    # T02_2 = rexp(n(), rate = hazard_0_2),
                    # T2 = if_else(T2 > time_cap, time_cap + T2_2, T2),
                    # T02 = if_else(T02 > time_cap, time_cap + T02_2, T02), .keep = "unused"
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

            # Same work on censoring times
            survival_times %>%
                # rowwise() %>%
                mutate(
                    T02 = T02,
                    T2 = T2,
                    T_censor = T_censor,
                    gender_T = if_else(gender == "Men", 1 - men_dev, 1),
                    factual_drug_T = if_else(factual_drug == 1, 1 - censor_from_drug, 1),
                    neighborhood_T = if_else(neighborhood == "C", 1 - neighborhood_dev, 1),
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

            # if (i == 1) {
            #     study %>%
            #         mutate(study_num = i) -> whole_study_data
            # } else {
            #     study %>%
            #         mutate(study_num = i) %>%
            #         rbind(whole_study_data) -> whole_study_data
            # }

            study %>%
                mutate(study_num = i) -> whole_study_data[[i]]

            # i = 2

            # save -> whole_study_data

            study %>%
                ungroup() %>%
                dplyr::select(ssn, T_fact, T2, factual_drug, age, health_before, neighborhood, gender, time, censor_with_cause, instrument, study_num) %>%
                mutate(survtime = ceiling(T2 * month_choice)) %>%
                mutate(survtime = if_else(survtime >= 21 * month_choice, 21 * month_choice, survtime)) %>%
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
                group_by(
                    time = (time), Treatment, # health_before, neighborhood, gender,
                    .drop = FALSE
                ) %>%
                summarise(
                    n_month = sum(event_months),
                    n_risk = n(),
                    hazard = sum(event_months) / n() ## keep empty rows
                ) -> months_clean_treated

            # months clean and untreated

            study %>%
                ungroup() %>%
                dplyr::select(ssn, T_fact, T2, factual_drug, age, health_before, neighborhood, gender, time, censor_with_cause, instrument, study_num) %>%
                mutate(survtime = ceiling(T02 * month_choice)) %>%
                mutate(survtime = if_else(survtime >= 21 * month_choice, 21 * month_choice, survtime)) %>%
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
                group_by(
                    time = (time), Treatment, # health_before, neighborhood, gender,
                    .drop = FALSE
                ) %>%
                summarise(
                    n_month = sum(event_months),
                    n_risk = n(),
                    hazard = sum(event_months) / n(), ## keep empty rows
                    # hazard = n_month / n_risk
                ) -> months_clean_untreated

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
                # filter(!is.na(hazard_ratio)) %>%
                ungroup() -> truth_per_year_clean_marginal

            ## go back from health before

            # truth_per_year_clean_conditional %>%
            #     group_by(time) %>%
            #     summarise(
            #         n_risk_treated = sum(n_risk_treated),
            #         n_risk_untreated = sum(n_risk_untreated),
            #         n_month_treated = sum(n_month_treated),
            #         n_month_untreated = sum(n_month_untreated)
            #     ) %>%
            #     mutate(
            #         hazard_treated = n_month_treated / n_risk_treated,
            #         hazard_untreated = n_month_untreated / n_risk_untreated
            #     ) %>%
            #     mutate(hazard_ratio = hazard_treated / hazard_untreated) %>%
            #     mutate(time = as.integer(time)) %>%
            #     arrange(time) %>%
            #     group_by(time) %>%
            #     mutate(
            #         hazard_ratio = if_else(is.infinite(hazard_ratio), NA_real_, hazard_ratio)
            #     ) %>%
            #     ## find the standard error of the hazard ratio
            #     mutate(
            #         se = sqrt(1 / (hazard_treated * n_risk_treated) + 1 / (hazard_untreated * n_risk_untreated)),
            #         lower_ci = hazard_ratio * exp(-1.96 * se),
            #         upper_ci = hazard_ratio * exp(1.96 * se)
            #     ) -> truth_per_year_clean_marginal

            truth_per_year_clean_marginal %>%
                mutate(study_num = i) -> truth_per_year_clean_marginal_frame[[i]]

            # truth_per_year_clean_conditional %>%
            #     mutate(study_num = i) -> truth_per_year_clean_conditional_frame[[i]]

            end_time <- Sys.time()
            # print(paste0("Study ", i, " done in ", end_time - start_time, " seconds"))
        }

        # write_xlsx(all_results, paste0("tables/final/", now(), "censor: ", censor_level[level_of_censoring], " - results.xlsx"))
    }

    end_time <- Sys.time()
    running_time <- end_time - start_time
    # print(running_time)

    bind_rows(whole_study_data) -> whole_study_data

    bind_rows(truth_per_year_clean_marginal_frame) -> truth_per_year_clean_marginal_frame

    bind_rows(truth_per_year_clean_conditional_frame) -> truth_per_year_clean_conditional_frame

    truth_per_year_clean_marginal_frame %>%
        mutate(
            model =
                paste0(if_else(lambda_0 / lambda_1 == 1, "equal treat", if_else(lambda_0 / lambda_1 < 1, "negative treat", "positive treat")), " and ", if_else(health_before_changes_on_survival_times_T02 == 1, "equal conf", if_else(health_before_changes_on_survival_times_T02 < 1, "negative conf", "positive conf")))
        ) -> truth_per_year_clean_marginal_frame

    if (counter == 1) {
        truth_per_year_clean_marginal_frame -> truth_per_year_clean_marginal_frame_total
    }


    truth_per_year_clean_marginal_frame_total <- bind_rows(truth_per_year_clean_marginal_frame_total, truth_per_year_clean_marginal_frame)
}


# write_csv(truth_per_year_clean_marginal_frame, paste0("results", now(), " - marginal hazard ratio over time.csv"))


# write.csv()


# truth_per_year_clean_marginal_frame %>%
#     group_by(time) %>%
#     arrange(time) %>%
#     filter(hazard_ratio != 0) %>%
#     summarise(
#         hazard_ratio_time = (mean(log(hazard_ratio), na.rm = TRUE)),
#         var = var(log(hazard_ratio), na.rm = TRUE),
#         lower_ci = exp(hazard_ratio_time - 1.96 * sqrt(var / n())),
#         upper_ci = exp(hazard_ratio_time + 1.96 * sqrt(var / n())),
#         hazard_ratio_time = exp(hazard_ratio_time),
#         lower_quantile = quantile(hazard_ratio, 0.025, na.rm = TRUE),
#         upper_quantile = quantile(hazard_ratio, 0.975, na.rm = TRUE),
#         at_risk = sum(n_risk_treated),
#         at_risk_untreated = sum(n_risk_untreated),
#         events = sum(n_month_treated),
#         events_untreated = sum(n_month_untreated)
#     ) -> truth_per_year_clean_marginal_summary

# truth_per_year_clean_marginal_frame %>%
#     group_by(time) %>%
#     arrange(time) %>%
#     filter(hazard_ratio != 0) %>%
#     summarise(
#         at_risk = mean(n_risk_treated),
#         at_risk_untreated = mean(n_risk_untreated),
#         events = mean(n_month_treated),
#         events_untreated = mean(n_month_untreated),
#         hazard_treated_time = (mean(log(hazard_treated), na.rm = TRUE)),
#         hazard_untreated_time = (mean(log(hazard_untreated), na.rm = TRUE)),
#         var_treated = var(log(hazard_treated), na.rm = TRUE),
#         var_untreated = var(log(hazard_untreated), na.rm = TRUE),
#         lower_ci_treated = exp((hazard_treated_time - 1.96 * sqrt(var_treated / n()))),
#         upper_ci_treated = exp(hazard_treated_time + 1.96 * sqrt(var_treated / n())),
#         lower_ci_untreated = exp((hazard_untreated_time - 1.96 * sqrt(var_untreated / n()))),
#         upper_ci_untreated = exp(hazard_untreated_time + 1.96 * sqrt(var_untreated / n())),
#         hazard_treated_time = exp(hazard_treated_time),
#         hazard_untreated_time = exp(hazard_untreated_time)
#     ) -> truth_per_year_clean_marginal_hazard_summary


# plot_truth_marginal_by_simulation
# truth_per_year_clean_marginal_summary %>%
#     filter(time <= time_study * month_choice) %>%
#     ## set start date to 1. jan 2005
#     mutate(time = (time / month_choice) * 12) %>%
#     ggplot(aes(x = time, y = hazard_ratio_time)) +
#     geom_point() +
#     # geom_line() +
#     geom_smooth(method = "loess", se = FALSE, col = pal_lancet("lanonc")(9)[1]) +
#     geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.4) +
#     # geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci),
#     # scale_y_continuous(
#     #    breaks = seq(1.0, 1.8, 0.05),
#     #    limits = c(1.0, 1.8) # ,
#     # ) +
#     scale_x_continuous(
#         limits = c(0, 240),
#         breaks = seq(0, 240, by = 12),
#         minor_breaks = seq(0, 240, by = 3), # optional: lighter monthly grid
#         labels = function(x) {
#             yrs <- x / 12
#             sprintf("%d\n(%dy)", x, yrs) # e.g. "12\n(1y)"
#         },
#         name = "Time (Months and Years)"
#     ) +
#     geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", linewidth = 1, color = pal_lancet("lanonc")(9)[1]) +
#     labs(
#         x = "Time (Months)",
#         y = "Hazard Ratio (Counting Process)"
#     ) -> plot_truth_marginal_by_simulation


# # plot truth hazard plot plot_truth_marginal_by_simulation_hazard
# truth_per_year_clean_marginal_hazard_summary %>%
#     filter(time <= time_study * month_choice) %>%
#     pivot_longer(cols = c(hazard_treated_time, hazard_untreated_time), names_to = "treatment", values_to = "hazard") %>%
#     ggplot(aes(x = time / month_choice, y = hazard, col = treatment)) +
#     geom_point() +
#     geom_line() +
#     # geom_smooth(method = "loess", se = FALSE, col = pal_lancet("lanonc")(9)[1]) +
#     geom_errorbar(
#         aes(
#             ymin = lower_ci_treated,
#             ymax = upper_ci_treated
#         ),
#         col = pal_lancet("lanonc")(9)[1],
#         width = 0.4, alpha = 0.5
#     ) +
#     geom_errorbar(
#         aes(
#             ymin = lower_ci_untreated,
#             ymax = upper_ci_untreated
#         ),
#         col = pal_lancet("lanonc")(9)[2],
#         width = 0.4, alpha = 0.5
#     ) +
#     scale_y_continuous(
#         breaks = seq(0, 0.05, 0.01),
#         limits = c(0, 0.05) # ,
#     ) +
#     scale_color_lancet(labels = c("Treated", "Untreated")) +
#     scale_x_continuous(
#         breaks = seq(0, 20, 1)
#     ) +
#     # geom_hline(yintercept = lambda_0 / lambda_1, linetype = "dashed", linewidth = 1, color = pal_lancet("lanonc")(9)[1]) +
#     labs(
#         # title = "True marginal hazard ratio over time (Counting process) with 95% MC CI",
#         x = "Time (Years)",
#         col = "Treatment status",
#         # subtitle = "No censoring",
#         y = "Hazard (Counting Process)"
#     ) +
#     theme(legend.position = "bottom") -> plot_truth_marginal_by_simulation_hazard

# HERE
# three or 4 really good intervals.


# ggsave(
#     # filename = paste0("simulation_plot", now(), ".png"),
#     filename = "plots/simulation1_plot_truth_marginal.png",
#     plot = plot_truth_marginal_by_simulation,
#     width = 10, height = 8, dpi = 1100
# )


# ggsave(
#     # filename = paste0("simulation_plot", now(), ".png"),
#     filename = "plots/simulation1_plot_truth_marginal_hazard.png",
#     plot = plot_truth_marginal_by_simulation_hazard,
#     width = 8, height = 7, dpi = 1100
# )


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
    mutate("hazard ratio" = exp(-log(Value))) %>%
    dplyr::select(-Value) %>%
    mutate(correct = c(
        "health_beforeSick",
        "genderMen",
        "instrument1",
        "age", "neighborhoodA", "neighborhoodB", "neighborhoodC"
    )) %>%
    filter(!str_detect(correct, "instrument")) %>%
    full_join(tibble(Parameter = "income", "hazard ratio" = 1, correct = "income")) %>%
    full_join(tibble(Parameter = "instrument", "hazard ratio" = 1, correct = "instrument")) %>%
    # full_join(tibble(Parameter = "age", "Hazard ratio" = 1, correct = "age")) %>%
    full_join(tibble(Parameter = "factual_drug", "hazard ratio" = lambda_0 / lambda_1, correct = "factual_drug1")) %>%
    dplyr::select(term = correct, "hazard ratio") -> Truth

term <- c("health_beforeSick", "instrument", "genderMen", "neighborhoodA", "neighborhoodB", "neighborhoodC", "income", "age", "factual_drug1")
variable <- c("Confounder", "Instrument", "Precision", "Precision", "Precision", "Precision", "Collider", "Confounder", "Treatment")

var_types <- tibble(term, variable)

Truth %>%
    left_join(var_types, by = "term") %>%
    mutate(term_pure = term) %>%
    mutate(term = str_c(variable, " - ", term)) -> Truth
