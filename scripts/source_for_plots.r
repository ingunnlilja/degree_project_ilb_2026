# Plots and functions are defined here for use in other scripts and sourced accordingly

library(broom)
library(demography)
library(doParallel)
library(dplyr)
library(foreach)
library(forecast)
library(ggplot2)
library(ggrepel)
library(ggsci)
library(gnm)
library(grid)
library(gridExtra)
library(ggh4x)
library(janitor)
library(MASS)
library(pagedown)
library(parallel)
library(rmarkdown)
library(survival)
library(GGally)
library(zoo)
library(scales)
library(skimr)
library(StMoMo)
library(survival)
library(survminer)
library(tidymodels)
library(tidyverse)
library(truncnorm)
library(writexl)
library(readxl)


# Set up parallel backend
# num_cores <- parallel::detectCores() - 1 # Use one less than the total number of cores
# cl <- makeCluster(num_cores)
# registerDoParallel(cl)


library(gridExtra)
## Define my base theme

theme_base <- theme_minimal() +
    theme(
        plot.title = element_text(size = 12, face = "bold"),
        plot.subtitle = element_text(size = 9),
        plot.caption = element_text(size = 10),
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 10),
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 10),
        strip.text = element_text(size = 10),
        ## set background of all area white
        plot.background = element_rect(fill = "white"),
        # strip.background = element_rect(fill = "white"),
        # panel.grid.major = element_line(linewidth =  1),
        # panel.grid.minor = element_blank()
        ## also set the size of the plot
        # plot.background = element_rect(fill = "white"),
        # panel.background = element_rect(fill = "white"),
        # plot.margin = margin(1, 1, 1, 1, "cm")
    )

theme_set(theme_base)

## and set it as default


kable_func <- function(x, caption) {
    kbl(x, caption) %>%
        kable_styling(
            bootstrap_options = c("striped", "hover", "condensed", "responsive"), # Add styles
            full_width = FALSE,
            font_size = 14
        ) # Change font size
}


## custom grob theme

# Create a custom theme similar to your kable styling
custom_theme_grob <- ttheme_minimal(
    core = list(
        bg_params = list(
            fill = "white", # uniform white background for all cells
            col = "gray80" # add grid lines with a light gray border
        ),
        fg_params = list(
            fontsize = 8,
            fontface = "plain",
            hjust = 0.5,
            x = 0.5
        )
    ),
    colhead = list(
        bg_params = list(
            fill = "white", # header background is white as well
            col = "gray80" # grid lines for header cells
        ),
        fg_params = list(
            fontsize = 8,
            fontface = "bold",
            hjust = 0.5,
            x = 0.5
        )
    )
)


diff_params_cox_interactions <- function(df) {
    expand.grid(
        # factual_drug = c("factual_drug"),
        gender = c(NA, "gender"),
        health_before = c(NA, "health_before"),
        age = c(NA, "age"),
        # weight = c(NA, "weight"),
        # height = c(NA, "height"),
        neighborhood = c(NA, "neighborhood"),
        income = c(NA, "income")
    ) %>%
        as_tibble() %>%
        clean_names() -> vecs

    # if factual_drug is included in all add NA row
    # rbind(NA, vecs) -> vecs

    for (i in 1:nrow(vecs)) {
        vecs[i, 1:ncol(vecs)] %>%
            dplyr::select_if(~ !is.na(.)) %>%
            unlist() %>%
            as.character() -> parameters

        if (length(parameters) == 0) {
            parameters <- "1"
        }

        formula <- (paste("Surv(T_left, time + T_left, censor) ~ factual_drug *(", paste(parameters, collapse = " + "), ")"))

        cox_formula <- as.formula(formula)

        cox_formula_no_censor <- as.formula(paste("Surv(T_left, T_fact + T_left, censor_none) ~ factual_drug*(", paste(parameters, collapse = " + "), ")"))

        cox_model <- (coxph(cox_formula, data = df))

        cox_model_no_censor <- coxph(cox_formula_no_censor, data = df)

        metrics <- glance(cox_model) %>%
            mutate(combo_num = i)

        if (i == 1) {
            metrics -> all_metrics
            tibble(formulas = formula, combo_num = 1) -> all_formulas
        } else {
            if (i == 2) {
                all_tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                all_tidy_no_censor <- tidy(cox_model_no_censor, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                metrics %>%
                    rbind(all_metrics) -> all_metrics

                all_formulas %>%
                    rbind(tibble(formulas = formula, combo_num = i)) -> all_formulas

                cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i) -> all_zph
            } else {
                tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                tidy_no_censor <- tidy(cox_model_no_censor, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                metrics %>%
                    rbind(all_metrics) -> all_metrics

                tidy %>%
                    rbind(all_tidy) -> all_tidy

                tidy_no_censor %>%
                    rbind(all_tidy_no_censor) -> all_tidy_no_censor

                all_formulas %>%
                    rbind(tibble(formulas = formula, combo_num = i)) -> all_formulas

                cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i) %>%
                    rbind(all_zph) -> all_zph
            }
        }
    }

    all_metrics$study_num <- df$study_num[1]

    all_tidy$study_num <- df$study_num[1]

    all_tidy_no_censor$study_num <- df$study_num[1]

    all_zph$study_num <- df$study_num[1]

    all_formulas$study_num <- df$study_num[1]

    return(list(metric_list = all_metrics, tidy_list = all_tidy, tidy_list_no_censor = all_tidy_no_censor, zph_list = all_zph, formulas_list = all_formulas))
}

## fix the  broken prop hazards set up

diff_params_cox_strata <- function(df, zph_terms, interactions = FALSE) {
    df$gender <- relevel(factor(df$gender), ref = "Women")
    expand.grid(
        factual_drug = c(NA, "factual_drug"),
        gender = c(NA, "gender"),
        health_before = c(NA, "health_before"),
        age = c(NA, "age"),
        # weight = c(NA, "weight"),
        # height = c(NA, "height"),
        neighborhood = c(NA, "neighborhood"),
        income = c(NA, "income")
    ) %>%
        as_tibble() %>%
        dplyr::select(-any_of(zph_terms)) %>%
        mutate(interactions = interactions) %>%
        mutate(factual_drug = if_else(interactions == TRUE, NA, factual_drug)) %>%
        unique() %>%
        ## take out empty columns
        dplyr::select_if(~ !all(is.na(.))) %>%
        dplyr::select(-interactions) %>%
        unique() %>%
        clean_names() -> vecs

    for (i in 1:nrow(vecs)) {
        vecs[i, 1:ncol(vecs)] %>%
            dplyr::select_if(~ !is.na(.)) %>%
            unlist() %>%
            as.character() -> parameters

        if (length(parameters) == 0) {
            parameters <- "1"
        }

        ## if interactions interactions formula otherwise normal

        if (interactions == TRUE) {
            formula <- (paste("Surv(T_left, time + T_left, censor) ~ factual_drug*(", paste(parameters, collapse = " + "), ")", paste("+", "strata(", zph_terms, ")")))
            cox_formula <- as.formula(formula)
            cox_model <- coxph(cox_formula, data = df)

            cox_formula_no_censor <- as.formula(paste("Surv(T_left, T_fact + T_left, censor_none) ~ factual_drug*(", paste(parameters, collapse = " + "), ")", paste("+", "strata(", zph_terms, ")")))
            cox_model_no_censor <- coxph(cox_formula_no_censor, data = df)

            metrics <- glance(cox_model) %>%
                mutate(combo_num = i)
        } else {
            formula <- (paste("Surv(T_left, time + T_left, censor) ~ ", paste(parameters, collapse = " + "), paste("+", "strata(", zph_terms, ")")))
            cox_formula <- as.formula(formula)
            cox_model <- coxph(cox_formula, data = df)

            cox_formula_no_censor <- as.formula(paste("Surv(T_left, T_fact + T_left, censor_none) ~ ", paste(parameters, collapse = " + "), paste("+", "strata(", zph_terms, ")")))
            cox_model_no_censor <- coxph(cox_formula_no_censor, data = df)

            metrics <- glance(cox_model) %>%
                mutate(combo_num = i)
        }

        if (i == 1) {
            metrics -> all_metrics

            tibble(formulas = formula, combo_num = 1) -> all_formulas
        } else {
            if (i == 2) {
                all_tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                all_tidy_no_censor <- tidy(cox_model_no_censor, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                metrics %>%
                    rbind(all_metrics) -> all_metrics

                all_formulas %>%
                    rbind(tibble(formulas = formula, combo_num = i)) -> all_formulas

                cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i) -> all_zph
            } else {
                tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                tidy_no_censor <- tidy(cox_model_no_censor, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i) -> zph

                metrics %>%
                    rbind(all_metrics) -> all_metrics

                zph %>%
                    rbind(all_zph) -> all_zph

                tidy %>%
                    rbind(all_tidy) -> all_tidy

                tidy_no_censor %>%
                    rbind(all_tidy_no_censor) -> all_tidy_no_censor

                all_formulas %>%
                    rbind(tibble(formulas = formula, combo_num = i)) -> all_formulas
            }
        }
    }

    all_metrics$study_num <- df$study_num[1]

    all_tidy$study_num <- df$study_num[1]

    all_tidy_no_censor$study_num <- df$study_num[1]

    all_zph$study_num <- df$study_num[1]

    all_formulas$study_num <- df$study_num[1]

    return(list(metric_list = all_metrics, tidy_list = all_tidy, tidy_list_no_censor = all_tidy_no_censor, zph_list = all_zph, formulas_list = all_formulas))
}

## babysteps for getting weights

diff_params_ipw_cox <- function(df, cond = "+") {
    df$gender <- relevel(factor(df$gender), ref = "Women")
    expand.grid(
        # factual_drug = c(NA, "factual_drug"),
        gender = c(NA, "gender"),
        health_before = c(NA, "health_before"),
        age = c(NA, "age"),
        # weight = c(NA, "weight"),
        # height = c(NA, "height"),
        neighborhood = c(NA, "neighborhood"),
        instrument = c(NA, "instrument"),
        income = c(NA, "income")
    ) %>%
        as_tibble() %>%
        dplyr::select_if(~ !all(is.na(.))) %>%
        unique() %>%
        clean_names() -> vecs

    vecs %>%
        tail(1) %>%
        colnames() -> all_cols
    # if factual_drug is not in it, add it

    if (!"factual_drug" %in% all_cols) {
        all_cols <- c("1", all_cols)
    }

    #  df <- study

    for (param in all_cols) {
        all_cols_form <- (paste("factual_drug ~ ", paste(param, collapse = " + ")))
        pr_a <- glm(data = df, formula = as.formula(all_cols_form), family = binomial("logit"))
        # new column with predicted probabilities for each param
        pred_param <- predict(pr_a, type = "response")

        df[[paste0("pred_", param)]] <- pred_param
        # print(param)

        for (i in 1:nrow(vecs)) {
            vecs[i, 1:ncol(vecs)] %>%
                dplyr::select_if(~ !is.na(.)) %>%
                unlist() %>%
                as.character() -> parameters
            ## if param in parameters remove it

            if (length(parameters) == 0) {
                parameters <- "1"
            }


            if (length(parameters) == 1 & param %in% parameters) {
                formula_1 <- str_replace((paste("factual_drug ~ ", paste0(param))), "\\+1", "")

                # conditional
                formula_2 <- str_replace((paste("Surv(T_left, time + T_left, censor) ~ factual_drug", cond, paste(param, collapse = "+"))), "\\+1", "")

                # marginal
                formula_3 <- paste("Surv(T_left, time + T_left, censor) ~ factual_drug")
            } else {
                # denom
                formula_1 <- str_replace((paste("factual_drug ~ ", paste0(paste(parameters, collapse = " + "), "+", param))), "\\+1", "")

                # conditional
                formula_2 <- str_replace((paste("Surv(T_left, time + T_left, censor) ~ factual_drug", cond, paste(param, collapse = "+"))), "\\+1", "")

                # marginal
                formula_3 <- paste("Surv(T_left, time + T_left, censor) ~ factual_drug")
            }

            ipw_formula <- as.formula(formula_1)
            cox_formula <- as.formula(formula_2)
            cox_formula_base <- as.formula(formula_3)
            # cox_formula_interaction <- as.formula(formula_4)

            recipe(ipw_formula, data = df) -> ipw_recipe

            ipw_model_used <- logistic_reg() %>%
                set_engine("glm")

            ipw_tidy_wf <- workflow() %>%
                add_model(ipw_model_used) %>%
                add_recipe(ipw_recipe)

            ipw_fitted <- parsnip::fit(ipw_tidy_wf, df)

            prob_treatment <- predict(ipw_fitted, df, type = "prob")$.pred_1

            p_mean_treatment <- df[[paste0("pred_", param)]]

            weights <- ifelse(df$factual_drug == "1", p_mean_treatment / prob_treatment, (1 - p_mean_treatment) / (1 - prob_treatment))

            cox_model <- coxph(cox_formula, weights = weights, data = df, robust = TRUE, cluster = ssn)
            # old called base
            cox_model_base <- coxph(cox_formula_base, data = df, robust = TRUE, cluster = ssn, weights = weights)

            # cox_model_interaction <- coxph(cox_formula_interaction, data = df, robust = TRUE, cluster = ssn, weights = weights)

            metrics <- glance(cox_model) %>%
                mutate(combo_num = i)

            weights %>%
                as_tibble() %>%
                rename(weights = value) %>%
                mutate(ssn = df$ssn) %>%
                mutate(combo_num = i) -> weights_each

            if (i == 1) {
                metrics -> all_metrics

                tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = 1, par = param) -> all_formulas

                weights_each -> all_weights
            } else {
                if (i == 2) {
                    # #print(i)
                    # #print(param)
                    all_tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                        mutate(combo_num = i)

                    metrics %>%
                        rbind(all_metrics) -> all_metrics

                    weights_each %>%
                        rbind(all_weights) -> all_weights

                    all_formulas %>%
                        rbind(tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = i, par = param)) -> all_formulas

                    cox.zph(cox_model)$table %>%
                        as.data.frame() %>%
                        rownames_to_column() %>%
                        # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                        rename(term = rowname) %>%
                        mutate(combo_num = i) -> all_zph
                } else {
                    # #print(i)
                    # #print(param)
                    tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                        mutate(combo_num = i)

                    cox.zph(cox_model)$table %>%
                        as.data.frame() %>%
                        rownames_to_column() %>%
                        # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                        rename(term = rowname) %>%
                        mutate(combo_num = i) -> zph

                    metrics %>%
                        rbind(all_metrics) -> all_metrics

                    zph %>%
                        rbind(all_zph) -> all_zph

                    tidy %>%
                        rbind(all_tidy) -> all_tidy

                    weights_each %>%
                        rbind(all_weights) -> all_weights

                    all_formulas %>%
                        rbind(tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = i, par = param)) -> all_formulas
                }
            }
        }
        # #print(param)
        all_metrics$param <- param
        all_tidy$param <- param
        all_zph$param <- param
        all_formulas$param <- param
        # #print(param)
        all_weights$param <- param
        if (param == "1") {
            # #print(j)
            all_metrics_full <- all_metrics
            # #print(dim(all_metrics))
            all_tidy_full <- all_tidy
            # #print(dim(all_tidy))
            all_zph_full <- all_zph

            all_formulas_full <- all_formulas
            # #print(dim(all_formulas))
            all_weights_full <- all_weights
            # j <- j + 1
            # #print(j)
        } else {
            all_metrics_full <- rbind(all_metrics_full, all_metrics)
            # print(dim(all_metrics))
            all_tidy_full <- rbind(all_tidy_full, all_tidy)
            # print(dim(all_tidy))
            all_zph_full <- rbind(all_zph_full, all_zph)
            # print(dim(all_formulas))
            all_formulas_full <- rbind(all_formulas_full, all_formulas)

            all_weights_full <- rbind(all_weights_full, all_weights)
        }
    }

    all_metrics_full$study_num <- df$study_num[1]

    all_tidy_full$study_num <- df$study_num[1]

    all_weights_full$study_num <- df$study_num[1]

    all_zph_full$study_num <- df$study_num[1]

    all_formulas_full$study_num <- df$study_num[1]

    return(list(metric_list = all_metrics_full, tidy_list = all_tidy_full, zph_list = all_zph_full, formulas_list = all_formulas_full, weights_list = all_weights_full))
}



diff_params_ipw_cox <- function(df, cond = "+") {
    # df <- study %>% ungroup()
    # df$factual_drug <- as.numeric(as.character(df$factual_drug))
    df$gender <- relevel(factor(df$gender), ref = "Women")


    expand.grid(
        # factual_drug = c(NA, "factual_drug"),
        gender = c(NA, "gender"),
        health_before = c(NA, "health_before"),
        age = c(NA, "age"),
        # weight = c(NA, "weight"),
        # height = c(NA, "height"),
        neighborhood = c(NA, "neighborhood"),
        instrument = c(NA, "instrument"),
        income = c(NA, "income")
    ) %>%
        as_tibble() %>%
        dplyr::select_if(~ !all(is.na(.))) %>%
        unique() %>%
        clean_names() -> vecs

    vecs %>%
        tail(1) %>%
        colnames() -> all_cols

    # if factual_drug is not in it, add it
    if (!"factual_drug" %in% all_cols) {
        all_cols <- c("1", all_cols)
    }

    #  df <- study
    for (param in all_cols) {
        param <- "gender"
        all_cols_form <- (paste("factual_drug ~ ", paste(param, collapse = " + ")))
        pr_a <- glm(data = df, formula = as.formula(all_cols_form), family = binomial("logit"))
        # new column with predicted probabilities for each param
        pred_param <- predict(pr_a, type = "response")
        df[[paste0("pred_", param)]] <- pred_param


        ## create lists for each of the outputs
        all_metrics <- list()
        all_tidy <- list()
        all_zph <- list()
        all_formulas <- list()
        all_weights <- list()

        for (i in 1:nrow(vecs)) {
            vecs[i, 1:ncol(vecs)] %>%
                dplyr::select_if(~ !is.na(.)) %>%
                unlist() %>%
                as.character() -> parameters

            if (length(parameters) == 0) {
                parameters <- "1"
            }

            if (length(parameters) == 1 & param %in% parameters) {
                formula_1 <- str_replace((paste("factual_drug ~ ", paste0(param))), "\\+1", "")
                # conditional
                formula_2 <- str_replace((paste("Surv(T_left, time + T_left, censor) ~ factual_drug", cond, paste(param, collapse = "+"))), "\\+1", "")
                # marginal
                formula_3 <- paste("Surv(T_left, time + T_left, censor) ~ factual_drug")
            } else {
                # denom
                formula_1 <- str_replace((paste("factual_drug ~ ", paste0(paste(parameters, collapse = " + "), "+", param))), "\\+1", "")
                # conditional
                formula_2 <- str_replace((paste("Surv(T_left, time + T_left, censor) ~ factual_drug", cond, paste(param, collapse = "+"))), "\\+1", "")
                # marginal
                formula_3 <- paste("Surv(T_left, time + T_left, censor) ~ factual_drug")
            }

            ipw_formula <- as.formula(formula_1)
            cox_formula <- as.formula(formula_2)
            cox_formula_base <- as.formula(formula_3)

            ipw_fit <- glm(ipw_formula, data = df, family = binomial("logit"))
            prob_treatment <- as.numeric(predict(ipw_fit, df, type = "response"))
            # =====================================================================

            p_mean_treatment <- df[[paste0("pred_", param)]]
            weights <- ifelse(df$factual_drug == "1", p_mean_treatment / prob_treatment,
                (1 - p_mean_treatment) / (1 - prob_treatment)
            )

            # ==== CHANGE 2: Lighter coxph fits (no x/y/model; ties='breslow') ====
            cox_model <- coxph(
                cox_formula,
                weights = weights, data = df,
                robust = TRUE, cluster = ssn, x = FALSE, y = FALSE, model = FALSE, ties = "breslow"
            )
            # old called base
            # cox_model_base <- coxph(
            #     cox_formula_base,
            #     data = df, robust = TRUE, cluster = ssn, weights = weights,
            #     x = FALSE, y = FALSE, model = FALSE, ties = "breslow"
            # )
            # =====================================================================

            metrics <- glance(cox_model) %>%
                mutate(combo_num = i)


            # NEW:
            weights_each <- tibble(weights = as.numeric(weights), ssn = df$ssn, combo_num = i)
            # ==================================================================

            if (i == 1) {
                # metrics -> all_metrics
                # tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = 1, par = param) -> all_formulas
                # weights_each -> all_weights

                ## place in the lists

                all_metrics[[i]] <- metrics
                all_formulas[[i]] <- tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = i, par = param)
                all_weights[[i]] <- weights_each
            } else {
                all_tidy[[i]] <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)
                all_zph[[i]] <- cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i)
                all_metrics[[i]] <- metrics
                all_formulas[[i]] <- tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = i, par = param)
                all_weights[[i]] <- weights_each
            }
        }

        ## here there could be an overall rbind

        all_metrics <- bind_rows(unname(all_metrics))
        all_tidy <- bind_rows(unname(all_tidy))
        all_zph <- bind_rows(unname(all_zph))
        all_formulas <- bind_rows(unname(all_formulas))
        all_weights <- bind_rows(unname(all_weights))

        all_metrics$param <- param
        all_tidy$param <- param
        all_zph$param <- param
        all_formulas$param <- param
        all_weights$param <- param

        if (param == "1") {
            all_metrics_full <- all_metrics
            all_tidy_full <- all_tidy
            all_zph_full <- all_zph
            all_formulas_full <- all_formulas
            all_weights_full <- all_weights
        } else {
            all_metrics_full <- rbind(all_metrics_full, all_metrics)
            all_tidy_full <- rbind(all_tidy_full, all_tidy)
            all_zph_full <- rbind(all_zph_full, all_zph)
            all_formulas_full <- rbind(all_formulas_full, all_formulas)
            all_weights_full <- rbind(all_weights_full, all_weights)
        }
    }

    all_metrics_full$study_num <- df$study_num[1]
    all_tidy_full$study_num <- df$study_num[1]
    all_weights_full$study_num <- df$study_num[1]
    all_zph_full$study_num <- df$study_num[1]
    all_formulas_full$study_num <- df$study_num[1]

    return(list(
        metric_list   = all_metrics_full,
        tidy_list     = all_tidy_full,
        zph_list      = all_zph_full,
        formulas_list = all_formulas_full,
        weights_list  = all_weights_full
    ))
}


diff_params_cox <- function(df) {
    df$gender <- relevel(factor(df$gender), ref = "Women")

    df$S <- with(df, Surv(T_left, time + T_left, censor))
    df$S_nc <- with(df, Surv(T_left, T_fact + T_left, censor_none))

    expand.grid(
        factual_drug = c("factual_drug"),
        gender = c(NA, "gender"),
        health_before = c(NA, "health_before"),
        age = c(NA, "age"),
        instrument = c(NA, "instrument"),
        # height = c(NA, "height"),
        neighborhood = c(NA, "neighborhood"),
        income = c(NA, "income")
    ) %>%
        as_tibble() %>%
        clean_names() -> vecs

    rbind(NA, vecs) -> vecs

    for (i in 1:nrow(vecs)) {
        parameters <- as.character(na.omit(unlist(vecs[i, 1:ncol(vecs)], use.names = FALSE)))


        if (length(parameters) == 0) {
            parameters <- "1"
        }

        formula <- paste("S ~ ", paste(parameters, collapse = " + "))
        cox_formula <- as.formula(formula)

        cox_formula_no_censor <- as.formula(
            paste("S_nc ~ (", paste(parameters, collapse = " + "), ")")
        )

        cox_model <- coxph(cox_formula, data = df, ties = "breslow")
        cox_model_no_censor <- coxph(cox_formula_no_censor, data = df, ties = "breslow")


        metrics <- glance(cox_model) %>%
            mutate(combo_num = i)

        if (i == 1) {
            metrics -> all_metrics

            tibble(formulas = formula, combo_num = 1) -> all_formulas
        } else {
            if (i == 2) {
                all_tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                all_tidy_no_censor <- tidy(cox_model_no_censor, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                metrics %>%
                    rbind(all_metrics) -> all_metrics

                all_formulas %>%
                    rbind(tibble(formulas = formula, combo_num = i)) -> all_formulas

                cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i) -> all_zph
            } else {
                tidy <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                tidy_no_censor <- tidy(cox_model_no_censor, conf.int = TRUE, exponentiate = TRUE) %>%
                    mutate(combo_num = i)

                cox.zph(cox_model)$table %>%
                    as.data.frame() %>%
                    rownames_to_column() %>%
                    # rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
                    rename(term = rowname) %>%
                    mutate(combo_num = i) -> zph

                metrics %>%
                    rbind(all_metrics) -> all_metrics

                zph %>%
                    rbind(all_zph) -> all_zph

                tidy %>%
                    rbind(all_tidy) -> all_tidy

                tidy_no_censor %>%
                    rbind(all_tidy_no_censor) -> all_tidy_no_censor

                all_formulas %>%
                    rbind(tibble(formulas = formula, combo_num = i)) -> all_formulas
            }
        }
    }

    all_metrics$study_num <- df$study_num[1]
    all_tidy$study_num <- df$study_num[1]
    all_tidy_no_censor$study_num <- df$study_num[1]
    all_zph$study_num <- df$study_num[1]
    all_formulas$study_num <- df$study_num[1]

    ## add col param = "1" to all
    all_metrics$param <- "1"
    all_tidy$param <- "1"
    all_tidy_no_censor$param <- "1"
    all_zph$param <- "1"
    all_formulas$param <- "1"

    return(list(
        metric_list = all_metrics,
        tidy_list = all_tidy,
        tidy_list_no_censor = all_tidy_no_censor,
        zph_list = all_zph,
        formulas_list = all_formulas
    ))
}



diff_params_ipw_cox <- function(df, cond = "+") {
    df$gender <- relevel(factor(df$gender), ref = "Women")

    vecs <- expand.grid(
        gender = c(NA, "gender"),
        health_before = c(NA, "health_before"),
        age = c(NA, "age"),
        neighborhood = c(NA, "neighborhood"),
        instrument = c(NA, "instrument"),
        income = c(NA, "income"),
        stringsAsFactors = FALSE
    )
    # drop all-NA columns
    vecs <- vecs[, colSums(!is.na(vecs)) > 0, drop = FALSE]

    names(vecs) -> all_cols

    if (!"factual_drug" %in% all_cols) {
        all_cols <- c("1", all_cols)
    }

    # makes iterations faster
    trt1 <- as.integer(df$factual_drug == "1")

    preds <- vector("list", length(all_cols))
    names(preds) <- all_cols

    # for (param in all_cols) {
    param <- "1"
    all_cols_form <- paste("factual_drug ~", paste(param, collapse = " + "))
    pr_a <- glm(data = df, formula = as.formula(all_cols_form), family = binomial("logit"))
    pred_param <- predict(pr_a, type = "response")
    preds[[param]] <- pred_param
    p_mean_treatment <- preds[[param]]

    ## output holders
    all_metrics <- vector("list", nrow(vecs))
    all_tidy <- vector("list", nrow(vecs))
    all_zph <- vector("list", nrow(vecs))
    all_formulas <- vector("list", nrow(vecs))
    all_weights <- vector("list", nrow(vecs))

    ### break up to speed up
    params_list <- lapply(seq_len(nrow(vecs)), function(i) {
        row <- vecs[i, , drop = FALSE]
        vals <- as.character(unlist(row, use.names = FALSE))
        vals <- vals[!is.na(vals)]
        if (length(vals) == 0) "1" else vals
    })

    ### Speed up by using rhs
    rhs_vec <- character(nrow(vecs))

    for (i in seq_len(nrow(vecs))) {
        parameters <- params_list[[i]]
        if (length(parameters) == 1 && parameters[1] == "1") {
            rhs_vec[i] <- if (param == "1") "1" else param
        } else if (length(parameters) == 1 && param %in% parameters) {
            rhs_vec[i] <- param
        } else {
            rhs_vec[i] <- paste0(paste(parameters, collapse = " + "), "+", param)
        }
    }

    unique_rhs <- unique(rhs_vec)

    prob_cache <- setNames(vector("list", length(unique_rhs)), unique_rhs)

    for (r in unique_rhs) {
        f <- if (r == "1") as.formula("factual_drug ~ 1") else as.formula(paste("factual_drug ~", r))
        fit_den <- glm(f, data = df, family = binomial("logit"))
        prob_cache[[r]] <- as.numeric(predict(fit_den, df, type = "response"))
    }

    ## main loop
    for (i in seq_len(nrow(vecs))) {
        parameters <- params_list[[i]]
        # cond <- "+"
        if (length(parameters) == 1 && param %in% parameters) {
            formula_1 <- gsub("\\+1", "", paste("factual_drug ~", param))
            formula_2 <- gsub("\\+1", "", paste("Surv(T_left, time + T_left, censor) ~ factual_drug", cond, paste(param, collapse = "+")))
            formula_3 <- "Surv(T_left, time + T_left, censor) ~ factual_drug"
        } else {
            rhs <- if (parameters[1] == "1") param else paste0(paste(parameters, collapse = " + "), "+", param)
            formula_1 <- gsub("\\+1", "", paste("factual_drug ~", rhs))
            formula_2 <- gsub("\\+1", "", paste("Surv(T_left, time + T_left, censor) ~ factual_drug", cond, paste(param, collapse = "+")))
            formula_3 <- "Surv(T_left, time + T_left, censor) ~ factual_drug"
        }

        ipw_formula <- as.formula(formula_1)
        cox_formula <- as.formula(formula_2)
        # cox_formula_base <- as.formula(formula_3)  # unused

        ## use denom predictions
        prob_treatment <- prob_cache[[rhs_vec[i]]]

        weights <- ifelse(trt1 == 1,
            p_mean_treatment / prob_treatment,
            (1 - p_mean_treatment) / (1 - prob_treatment)
        )

        cox_model <- coxph(
            cox_formula,
            weights = weights, data = df,
            robust = TRUE, cluster = ssn, x = FALSE, y = FALSE, model = FALSE, ties = "breslow"
        )

        metrics <- glance(cox_model) %>%
            mutate(combo_num = i)

        weights_each <- data.frame(
            weights = as.numeric(weights),
            ssn = df$ssn,
            combo_num = i,
            stringsAsFactors = FALSE
        )

        all_metrics[[i]] <- metrics
        all_formulas[[i]] <- tibble(formulas = formula_1, formulas_2 = formula_2, combo_num = i, par = param)

        if (i >= 2) {
            all_tidy[[i]] <- tidy(cox_model, conf.int = TRUE, exponentiate = TRUE) %>%
                mutate(combo_num = i)

            all_zph[[i]] <- cox.zph(cox_model)$table %>%
                as.data.frame() %>%
                rownames_to_column() %>%
                rename(term = rowname) %>%
                mutate(combo_num = i)
        }
        all_weights[[i]] <- weights_each
    }

    ## bind once per param
    all_metrics <- bind_rows(unname(all_metrics))
    all_tidy <- bind_rows(unname(all_tidy))
    all_zph <- bind_rows(unname(all_zph))
    all_formulas <- bind_rows(unname(all_formulas))
    all_weights <- bind_rows(unname(all_weights))

    all_metrics$param <- param
    all_tidy$param <- param
    all_zph$param <- param
    all_formulas$param <- param
    all_weights$param <- param

    if (param == "1") {
        all_metrics_full <- all_metrics
        all_tidy_full <- all_tidy
        all_zph_full <- all_zph
        all_formulas_full <- all_formulas
        all_weights_full <- all_weights
    } else {
        all_metrics_full <- rbind(all_metrics_full, all_metrics)
        all_tidy_full <- rbind(all_tidy_full, all_tidy)
        all_zph_full <- rbind(all_zph_full, all_zph)
        all_formulas_full <- rbind(all_formulas_full, all_formulas)
        all_weights_full <- rbind(all_weights_full, all_weights)
    }
    # }

    all_metrics_full$study_num <- df$study_num[1]
    all_tidy_full$study_num <- df$study_num[1]
    all_weights_full$study_num <- df$study_num[1]
    all_zph_full$study_num <- df$study_num[1]
    all_formulas_full$study_num <- df$study_num[1]

    list(
        metric_list   = all_metrics_full,
        tidy_list     = all_tidy_full,
        zph_list      = all_zph_full,
        formulas_list = all_formulas_full,
        weights_list  = all_weights_full
    )
}


fit_cox_for_metrics <- function(data, formula = formula, ipw_formula_per_study) {
    # data <- whole_study_data %>% filter(study_num == 7)
    # data %>%
    # count(censor)

    data$gender <- relevel(factor(data$gender), ref = "Women")

    unique(data$study_num) -> i

    # formula <- (paste("Surv(T_left, T_fact + T_left, censor_none) ~ ", "factual_drug+gender  + health_before + neighborhood + age"))

    # plot_results_all

    as.formula(formula) -> cox_formula

    data$factual_drug <- as_factor(data$factual_drug)

    ## MODELS BELOW
    coxph(cox_formula, data = data, robust = TRUE, cluster = ssn, method = "efron") -> cox_model

    tidy(cox_model, conf.int = TRUE, , exponentiate = TRUE) %>%
        rename_with(~ paste0("Tidy - ", .), .cols = 2:7) %>%
        mutate(study_num = i) -> tidy

    glance(cox_model) %>%
        rename_with(~ paste0("Glance - ", .)) %>%
        mutate(study_num = i) %>%
        dplyr::select(`Glance - AIC`, `Glance - nevent`, `Glance - statistic.wald`, `Glance - concordance`) %>%
        mutate(term = "GLOBAL") -> glance

    cox.zph(cox_model)$table %>%
        as.data.frame() %>%
        rownames_to_column() %>%
        rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
        rename(term = rowname) %>%
        mutate(study_num = i) -> zph

    zph %>%
        full_join(tidy, by = join_by(term)) %>%
        left_join(glance, by = join_by(term)) %>%
        rename_with(~ paste0("cox_models_", .)) %>%
        rename(term = cox_models_term) -> all_test

    ## IPW Model --------
    #  data %>% mutate(censor = factor(censor, levels = c(0, 1))) -> data

    as.formula(ipw_formula_per_study) -> ipw_formula

    ipw_recipe_who_gets_treatment <- recipe(ipw_formula, data = data)

    ipw_model_used <- logistic_reg() %>%
        set_engine("glm")

    ipw_fitted <- workflow() %>%
        add_model(ipw_model_used) %>%
        add_recipe(ipw_recipe_who_gets_treatment) %>%
        fit(data = data)

    prob_treatment <- predict(ipw_fitted, data, type = "prob")$.pred_1

    # numerator weights
    ipw_num <- glm(factual_drug ~ 1, data = data, family = binomial(link = "logit"))

    p_mean_treatment <- predict(ipw_num, type = "response") %>%
        as_tibble() %>%
        pull()

    weights <- ifelse(data$factual_drug == 1, p_mean_treatment / prob_treatment, (1 - p_mean_treatment) / (1 - prob_treatment))

    ipw_cox <- coxph(Surv(time, censor) ~ factual_drug, weights = weights, data = data, method = "breslow", robust = TRUE, cluster = ssn)

    tidy(ipw_cox, conf.int = TRUE, exponentiate = TRUE) %>%
        rename_with(~ paste0("Tidy - ", .), .cols = 2:7) %>%
        mutate(study_num = i) -> tidy

    glance(ipw_cox) %>%
        rename_with(~ paste0("Glance - ", .)) %>%
        mutate(study_num = i) %>%
        dplyr::select(`Glance - AIC`, `Glance - nevent`, `Glance - statistic.wald`, `Glance - concordance`) %>%
        mutate(term = "GLOBAL") -> glance

    cox.zph(ipw_cox)$table %>%
        as.data.frame() %>%
        rownames_to_column() %>%
        rename_with(~ paste0("zph - ", .), .cols = 2:4) %>%
        rename(term = rowname) %>%
        mutate(study_num = i) -> zph

    zph %>%
        full_join(tidy, by = join_by(term)) %>%
        left_join(glance, by = join_by(term)) %>%
        # full_join(weights_list, by = join_by(term)) %>%
        rename_with(~ paste0("ipw_models_", .)) %>%
        rename(term = ipw_models_term) %>%
        full_join(all_test, by = "term") %>%
        mutate(study_num = i) -> all_test

    tibble(weights, prob_treatment, ssn = data$ssn, study_num = i) %>%
        arrange(ssn) -> weights_list

    return(list(all_test = all_test, weights_list = weights_list))
}
