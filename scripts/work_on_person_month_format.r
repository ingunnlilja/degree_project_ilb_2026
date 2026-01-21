map_dfr(1, ~ diff_params_ipw_cox(whole_study_data %>% filter(study_num == .x))$weights_list) %>%
    clean_names() -> weights

whole_study_data %>%
    filter(study_num == 1) %>%
    mutate(combo_num = 32) -> study

weights_list %>%
    filter(study_num == 1) -> weights

study %>% left_join(weights_list) -> study

study %>%
    dplyr::select(ssn, time, factual_drug, neighborhood, age, gender, income, health_before, time, censor_with_cause, weights) %>%
    uncount(time_study * 12) %>%
    mutate(survtime = round(time * 12, 0)) %>%
    group_by(ssn) %>%
    mutate(time = seq_along(ssn) - 1) %>%
    ungroup() %>%
    rowwise() %>%
    mutate(
        event_months = if_else(time - 1 == survtime & censor_with_cause == "Not censored", 1, 0),
        # time squared term
        timesq = time * time
    ) %>%
    ungroup() -> months

study %>%
    dplyr::select(ssn, time, factual_drug, neighborhood, age, gender, income, health_before, time, censor_with_cause) %>%
    uncount(time_study * 12) %>%
    mutate(survtime = round(time * 12, 0)) %>%
    group_by(ssn) %>%
    mutate(time = seq_along(ssn) - 1) %>%
    ungroup() %>%
    rowwise() %>%
    mutate(
        event_months = if_else(time - 1 == survtime & censor_with_cause == "Not censored", 1, 0),
        # time squared term
        timesq = time * time
    ) %>%
    ungroup() -> months

# GLM for pseudo-hazard of not-event
hazard_event <- glm(family = binomial(link = "logit"), data = months, event_months == 1 ~ factual_drug + gender + age + neighborhood + health_before + income + factual_drug * time + factual_drug * timesq + time + timesq)

# GLM for pseudo-hazard of event
hazard_event_ipw <- glm(event_months == 1 ~ factual_drug + gender + age + neighborhood + health_before + income + factual_drug * time + factual_drug * timesq + time + timesq, family = binomial(link = "logit"), weight = weights, data = months)

# tidy
hazard_event_tidy <- hazard_event %>% broom::tidy(., conf.int = T, exponentiate = T)

hazard_event_ipw_tidy <- hazard_event_ipw %>% broom::tidy(., conf.int = T, exponentiate = T)

formula <- (paste("Surv(T_left, time + T_left, censor) ~ ", "factual_drug + gender + age + neighborhood + health_before + income"))
cox_formula <- as.formula(formula)
cox_model <- coxph(cox_formula, data = study, id = ssn)

tidy(cox_model, conf.int = TRUE, exponentiate = TRUE)

# Untreated
timepoints_not_treated <- months %>%
    mutate(
        # time = seq(0, time_study * 12 - 1),
        factual_drug = as.factor(0), # untreated
        # timesq = seq(0, time_study * 12 - 1)^2
    ) %>%
    mutate(
        p_event = predict(hazard_event, type = "response", newdata = .),
        # p_event_ipw = predict(hazard_event_ipw, type = "response", newdata = .)
    ) %>%
    mutate(
        p_surv = cumprod(1 - p_event),
        # p_surv_ipw = cumprod(1 - p_event_ipw)
    )

# Treated
timepoints_treated <- months %>%
    mutate(
        # time = seq(0, time_study * 12 - 1),
        factual_drug = as.factor(1), # treated
        # timesq = seq(0, time_study * 12 - 1)^2
    ) %>%
    mutate(
        time = time, ssn = ssn,
        p_event = predict(hazard_event, type = "response", newdata = .),
        # p_event_ipw = predict(hazard_event_ipw, type = "response", newdata = .),
        p_surv = cumprod(1 - p_event),
        # p_surv_ipw = cumprod(1 - p_event_ipw), .keep = "used"
    )

# unite the two data frames and calculate the difference
surv_diff <- timepoints_not_treated %>%
    left_join(timepoints_treated, by = c("time", "ssn")) %>%
    mutate(
        surv_diff = p_surv.x - p_surv.y,
        # surv_diff_ipw = p_surv_ipw.x - p_surv_ipw.y
    )

colnames(surv_diff)

surv_diff %>%
    # dplyr::select(time, p_surv.x) %>%
    mutate(time = time / 12) %>%
    # tidyr::pivot_longer(cols = c(surv_diff, surv_diff_ipw), names_to = "type", values_to = "surv_diff") %>%
    # mutate(type = factor(type, levels = c("surv_diff", "surv_diff_ipw"), labels = c("Unweighted", "IPW"))) %>%
    ggplot(aes(x = time, y = p_surv.y)) +
    geom_line() +
    labs(
        x = "Years",
        y = "Survival difference, probability",
        title = "Difference in survival probabilities between treated and untreated"
    ) +
    scale_color_lancet() +
    theme(legend.position = "top")


# Step into the G-formula

augment(hazard_event, newdata = months)

colnames(months)

months %>%
    dplyr::select(
        ssn, factual_drug
    ) %>%
    unique() %>%
    arrange(ssn)


## treain in each person month format with survtime as max and predicr on general max time


## IPW prediction on created data

## G-formula

# Use months setup to create a new dataset for G-formula

plot(months)

months %>%
    count(time, health_before, event_months) %>%
    mutate(summa = cumsum(event_months * n)) %>%
    ggplot(aes(time, summa, col = health_before)) +
    geom_line()
