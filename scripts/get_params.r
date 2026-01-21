if (getwd() != "/Users/ingunnliljabergsdottir/Meistari/degree_project") {
    setwd("/Users/ingunnliljabergsdottir/Meistari/degree_project")
}

# set.seed(123)
source("scripts/source_for_plots.r")
theme_set(theme_base)

# Source the chosen parameters from excel -------------
read_xlsx("simulation_parameters_complete.xlsx") -> parameters_df

parameters <- (parameters_df$Parameter)[!is.na(parameters_df$Parameter)]
values <- (as.numeric(str_remove(parameters_df$Value, "`")))

for (j in 1:length(parameters)) {
    assign(parameters[j], values[j])
}

parameters_df %>%
    filter(str_detect(Value, ",")) %>%
    mutate(Value = str_split(Value, ",")) %>%
    unnest(Value) %>%
    mutate(Value = trimws(Value)) %>%
    dplyr::select(Parameter, Value) -> separated_parameters_df

separated_parameters_df %>%
    filter(str_detect(Parameter, "neighborhood_prob")) -> neighborhood_probs

separated_parameters_df %>%
    filter(str_detect(Parameter, "neighborhood_old_prob")) -> neighborhood_old_probs

separated_parameters_df %>%
    filter(Parameter == "gender_probs") -> gender_prob

separated_parameters_df %>%
    filter(Parameter == "neighborhood_changes_on_survival_times") %>%
    mutate(neighborhood = c("A", "B", "C")) %>%
    mutate(neighborhood_shift = (as.numeric(Value))) %>%
    dplyr::select(-1) -> neigborhood_effect_survial
