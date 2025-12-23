prepare_data <- function(data, site_names, site_disease_label, pid_to_remove = NULL, hh_id_to_keep = NULL) {
  
  data <- data |> filter(site %in% site_names) |> mutate(
    site_short = site,
    site = factor(site_short, levels = site_disease) |> recode(!!!site_disease_label)
  )
  
  if(!is.null(pid_to_remove)){ # PP who don't want their data to be used
    data <- data |> filter(!aparticipant_id %in% pid_to_remove)
  }
  
  if(!is.null(hh_id_to_keep)){ # HH with at least one pp analysed
    data <- data |> filter(hh_id %in% hh_id_to_keep)
  }
  
  data
}

# function that takes a data frame as input, check that the variables needed are present and calculate the house_structure_cat as in the code below
calculate_house_vulnerability_score <- function(df_data) {
  
  df_data |> mutate(
    house_material = case_when(
      house_material_cement ~ "Cement",
      house_material_mud | house_material_wattle ~ "Mud/wattle",
      TRUE ~ "Other"
    ),
    house_material_score = case_when(
      house_material_cement | house_material_zinc | house_material_wood ~ 0,
      house_material_mud | house_material_wattle | house_material_temp | house_material_other ~ 1
    ),
    house_ceiling_score = recode(house_type_of_ceiling, "Normal ceiling" = 0, "Ceiling with space/hole" = 1, "No ceiling" = 2),
    house_structure_score = house_material_score + house_ceiling_score + house_adoors_windows_dont_fit_well,
    house_structure_cat = factor(house_structure_score, levels = 0:4, labels = c("Low", "Medium", "Medium", "High", "High"))
  )
  
}


prepare_symptom_plot <- function(data, symptom_names, missing_as_dontknow = TRUE, dontknow_as_na = !missing_as_dontknow, not_applicable_as_na = FALSE, remove_missing_sce = FALSE) {
  
  new_data <- data |>
    filter(site != "Sierra Leone") |> 
    mutate(
      site = fct_drop(site),
      status = factor(status, levels = c("LF_pos", "LF_neg")),
      outcome = if_else(status == "LF_pos", 1, 0),
      hh_id = get_hh_id(aparticipant_id),
      cluster_id = get_cluster_id(aparticipant_id),
    ) |> 
    mutate(.by = aparticipant_id, episode = 1:n()) |> 
    pivot_longer(cols = any_of(symptom_names))
  
  if(remove_missing_sce) {
    
    df_missing_sce <- new_data |> summarize(.by = c(aparticipant_id, episode, status), all_missing = all(value %in% c("Don't know", NA_character_))) |> 
      filter(all_missing)
    
    new_data <- new_data |> anti_join(df_missing_sce, by = join_by(aparticipant_id, status, episode))
    
  }
  
  
  if(missing_as_dontknow){
    new_data <- new_data |> replace_na(list(value = "Don't know"))
  } 
  
  if(dontknow_as_na){
    # keep "Don't know" for contact_lassa_case
    new_data <- new_data |> mutate(
      value = case_when(
        value == "Don't know" & !name %in% c("contact_lassa_case") ~ NA_character_,
        TRUE ~ value
      )
    )
  }
  
  if(not_applicable_as_na){
    new_data <- new_data |> mutate(value = na_if(value, "Not applicable"))
  }
  
  new_data |> mutate(value = factor(value, levels = c("No", "Yes", "Not applicable", "Don't know"))) |> pivot_wider() |> mutate(across(any_of(symptom_names), fct_drop))
  
}

# Analyse and check that results don't differ
plot_symptom_comparison <- function(df_sce_analysis, scd_symptoms_LF_contact, scd_symptoms_LF_contact_logical) {
  
  df_plot <- df_sce_analysis |> 
    prepare_symptom_plot(names(scd_symptoms_LF_contact)) |> 
    YNDK_as_logical() |> 
    select(aparticipant_id, status, any_of(names(scd_symptoms_LF_contact_logical))) |> 
    pivot_longer(cols = any_of(names(scd_symptoms_LF_contact_logical))) |> 
    filter(!is.na(value)) |> 
    summarize(.by = c(status, name), n = sum(value), N = n()) |>
    mutate(
      p = n/N, 
      p_min = binom::binom.confint(n, N, methods = "exact")$lower, 
      p_max = binom::binom.confint(n, N, methods = "exact")$upper,
      name_label = recode(name, !!!scd_symptoms_LF_contact_logical),
      name_label = factor(name_label, levels = label_order)
    ) 
  
  ggplot(df_plot, aes(x = name_label, y = 100*p, ymin = 100*p_min, ymax = 100*p_max, fill = status)) +
    geom_col(position = position_dodge(width = 0.9)) +
    geom_linerange(position = position_dodge(width = 0.9)) +
    # geom_text(aes(label = p_label), color = color_blue, nudge_y = 5, hjust = 0) +
    scale_y_continuous("Proportion of LF suspect cases (%)", limits = c(0, 100)) + scale_x_discrete("", limits = rev) +
    scale_fill_manual(name = "LASV-PCR", values = c(LF_neg = color_blue, LF_pos = color_red), breaks = c("LF_neg", "LF_pos"), labels = c("Negative", "Positive")) +
    theme_light() + theme(legend.position = "inside", legend.position.inside = c(0.8, 0.7)) +
    coord_flip() 
  
}


# number of symptoms
plot_n_symptom_comparison <- function(df_sce_analysis, scd_symptoms_LF_contact, scd_symptoms_logical, complete_data_only = FALSE, remove_empty = TRUE) {
  
  df_sce_n_sympt_analysis <- df_sce_analysis |> 
    prepare_symptom_plot(names(scd_symptoms_LF_contact)) |> 
    YNDK_as_logical() |> 
    mutate(episode = 1:n()) |> 
    select(aparticipant_id, episode, status, any_of(names(scd_symptoms_logical))) |> 
    pivot_longer(cols = any_of(names(scd_symptoms_logical))) |> 
    summarize(.by = c(aparticipant_id, status, episode), n_scd_symptoms = sum(value, na.rm = TRUE), all_na = all(is.na(value)), any_na = any(is.na(value)))
  
  if(complete_data_only){
    df_sce_n_sympt_analysis <- df_sce_n_sympt_analysis |> filter(!any_na)
  }
  
  if(remove_empty){
    df_sce_n_sympt_analysis <- df_sce_n_sympt_analysis |> filter(!all_na)
  }
  
  df_sce_n_sympt_compare <- df_sce_n_sympt_analysis |> 
    count(status, n_scd_symptoms) |> 
    complete(status, n_scd_symptoms, fill = list(n = 0)) |> 
    mutate(.by = status, p = n/sum(n)) |> 
    mutate(status = fct_rev(status))
  
  ggplot(df_sce_n_sympt_compare, aes(x = n_scd_symptoms, y = p*100, fill = status)) +
    geom_col(position = position_dodge(width = 0.9)) +
    scale_y_continuous("Proportion of LF suspect cases (%)") + 
    scale_x_continuous("Number of symptoms", breaks = seq(1,11,2)) +
    scale_fill_manual(name = "", values = c(LF_neg = color_blue, LF_pos = color_red), breaks = c("LF_neg", "LF_pos"), labels = c("LF-", "LF+")) +
    theme_light() + theme(legend.position = "none")
  
  
}



tab_symptom_by_pcr <- function(df_data, variable, add_p_value = FALSE, add_n_symptoms = FALSE, caption = "Frequency of symptoms by PCR status") {
  
  label_list_formulae <- purrr::imap(variable, ~ as.formula(paste(.y, "~", shQuote(.x)))) |> unname()
  
  tab <- df_data |> 
    mutate(
      outcome = if_else(as.logical(outcome), "LF+", "LF-")
    ) |> 
    select(
      outcome,
      names(variable)
    ) |> 
    tbl_summary(
      by = outcome,
      missing = "ifany",
      label = label_list_formulae,
      type =  c(if(add_n_symptoms) list(n_scd_symptoms ~ "continuous")),
      statistic = c(if(add_n_symptoms) list(n_scd_symptoms ~ "{median} ({p25}, {p75})"))
    ) |> 
    add_overall() |> 
    bold_labels() |> 
    modify_caption(caption)
  
  if(add_p_value){
    tab <- tab |> add_p()
  }
  
  return(tab)
}


prepare_symptom_analysis <- function(df_data, symptom_names, covariates, add_n_symptom = FALSE, ...) {
  
  new_data <- df_data |> prepare_symptom_plot(symptom_names = symptom_names, ...) |> select(aparticipant_id, episode, outcome, any_of(covariates))
  
  if(add_n_symptom) {
    
    df_n_scd_symptom <- new_data |> 
      pivot_longer(cols = setdiff(symptom_names, "contact_lassa_case")) |>
      summarize(.by = c(site, aparticipant_id, episode), n_scd_symptoms = sum(value == "Yes", na.rm = TRUE))
    
    new_data <- new_data |> left_join(df_n_scd_symptom, by = join_by(site, aparticipant_id, episode))
    
  }
  
  return(new_data)
  
}

remove_variable_zero_event <- function(df_data, variable_name) {
  # remove symptoms with 0 event in LF+
  df_data |> filter(outcome == 1) |> 
    pivot_longer(cols = all_of(variable_name)) |> 
    filter(value %in% c("Yes", "Positive")) |> distinct(name) |> 
    pull(name) |> setdiff(variable_name, y = _)
  
}


## Helper for regression ----------------------------------------------------------------------

format_tab_glma <- function(tab, label_estimate = "**OR**", digits = 1) {
  tab |> 
    gtsummary::bold_labels() |>
    gtsummary::modify_table_body(
      ~ .x |>
        dplyr::mutate(
          across(c(estimate, conf.low, conf.high), exp),
          # across(c(estimate, conf.low, conf.high, p.value), ~ if_else(label %in% c("Don't know", "Not applicable"), NA_real_, .)),
          across(c(estimate, starts_with("conf")), \(x) round(x, digits = digits)),
          ci = stringr::str_c("(", conf.low, "-", conf.high, ")")
        ) ) |>
    gtsummary::modify_header(
      label = "**Variable**", estimate = label_estimate
    ) 
  
}

tbl_stack_and_format <- function(df_uv, label_estimate = "**OR**", digits = 1) {
  
  df_uv |> 
    pull(table) |>
    gtsummary::tbl_stack() |> 
    format_tab_glma(label_estimate = label_estimate, digits = digits)
  
}

get_covariates_yn <- function(df_data, symptom_names) {
  
  symptom_names[map_lgl(symptom_names, \(x) is_yesno(df_data |> pull(all_of(x))))]
  
}

get_tab_event <- function(df_data, variable_to_include, outcome = NULL, outcome_label = NULL) {
  
  label_list_formulae <- purrr::imap(variable_to_include, ~ as.formula(paste(.y, "~", shQuote(.x)))) |> unname()
  
  tab <- df_data |> 
    rename(all_of(c(outcome = outcome))) |> 
    mutate(
      outcome_label = recode(outcome, !!!outcome_label)
    ) |> 
    select(
      outcome_label,
      names(variable_to_include)
    ) |> 
    tbl_summary(
      by = outcome_label,
      missing = "ifany",
      label = label_list_formulae
    ) |> 
    bold_labels() |> 
    modify_header(label = "**Variable**")
  
  return(tab)
}

get_logistic <- function(df_data,
                         outcome = NULL,
                         outcome_label = NULL,
                         variable_name = NULL,
                         variable_label = NULL,
                         adjustment = NULL,
                         confounder = NULL,
                         random = NULL,
                         show_single_row = FALSE,
                         use_glm = FALSE,
                         plot_diag = TRUE) {
  if (0) {
    df_data <- df_data_mv
    variable_name <- "abdominal_pain"
    variable_label <- "Abdominal pain"
    adjustment <-  NULL
    confounder <- c(site = "Site",
                    age_group_2 = "Age group",
                    sex = "Sex")
    random <- "aparticipant_id"
    show_single_row <- TRUE
    outcome <- "outcome"
    outcome_label <- c('0' = "LASV-RT-PCR negative", '1' = "LASV-RT-PCR positive")
    
    df_data <- df_hh_risk
    variable <- c(house_structure_cat = "Household structure")
    adjustment <-  c(n_participants = "Number of participants in household", fu_time_y = "Total household follow-up time (years)")
    confounder <- c(site = "Site")
    random <- "cluster_id"
    show_single_row <- FALSE
    outcome <- "any_lf_case"
    outcome_label <- c('0' = "No LF case", '1' = "Any LF case")
  }
  
  variable <- variable_label
  names(variable) <- variable_name
  adjustment_name <- names(adjustment)
  confounder_name <- names(confounder)
  
  f_formula <- str_c(outcome, " ~ ", unique(c(
    adjustment_name, variable_name, confounder_name
  )) |> paste(collapse = " + ")) |> as.formula()
  r_formula <- str_c(" ~ 1 | ", random) |> as.formula()
  
  if (!use_glm) {
    m_logistic <- GLMMadaptive::mixed_model(
      fixed =  f_formula,
      random = r_formula,
      data = df_data,
      max_coef_value = 20,
      family = binomial()
    )
    
  } else {
    # use glm to speed up computation
    m_logistic <- glm(f_formula, data = df_data, family = binomial())
  }
  
  if (show_single_row) {
    variable_single_row <- variable_name
  } else {
    variable_single_row <- NULL
  }
  
  # table without confounders nor adjustment variables, for main table
  tbl <- tbl_regression(
    m_logistic,
    include = variable_name,
    tidy_fun = broom.mixed::tidy,
    exponentiate = FALSE,
    show_single_row = variable_single_row,
    label = as.list(variable),
    add_estimate_to_reference_rows = TRUE,
    pvalue_fun = purrr::partial(style_pvalue, digits = 2)
  )
  
  # table with all regression coefficient, for appendix
  all_covariates <- c(variable, adjustment, confounder)
  tab_aOR <- tbl_regression(
    m_logistic,
    tidy_fun = broom.mixed::tidy,
    exponentiate = FALSE,
    show_single_row = variable_single_row,
    label = as.list(all_covariates),
    add_estimate_to_reference_rows = TRUE,
    pvalue_fun = purrr::partial(style_pvalue, digits = 2)
  ) |> format_tab_glma(label_estimate = "**aOR**")
  
  tab_events <- get_tab_event(df_data,
                              all_covariates,
                              outcome = outcome,
                              outcome_label = outcome_label)
  
  tab_event_aOR <- tbl_merge(
    tbls = list(tab_events, tab_aOR),
    tab_spanner = c("**Events, n (%)**", "**Minimally adjusted Odds-ratio**")
  )
  
  # diagnostic with DHARMa
  m_simres <- simulateResiduals(m_logistic)
  
  if (plot_diag) {
    plot(m_simres,
         title = glue::glue("DHARMa residual for {variable_label}"))
  }
  
  diag <- list(
    simres = m_simres,
    residuals = testResiduals(m_simres, plot = FALSE),
    zi = testZeroInflation(m_simres, plot = FALSE)
  )
  
  x <- tibble(
    variable = list(variable),
    adjustment = list(adjustment),
    confounder = list(confounder),
    model = list(m_logistic),
    table = list(tbl),
    table_full = list(tab_event_aOR),
    diag = list(diag)
  )
  
  return(x)
}


get_tab_logistic <- function(df_data,
                             variable = NULL,
                             adjustment = NULL,
                             confounder = NULL,
                             random = NULL,
                             outcome = NULL,
                             outcome_label = NULL,
                             use_glm = FALSE,
                             event_label = "**Suspected cases of Lassa fever**",
                             run_only_mv = FALSE) {
  if (0) {
    df_data <- df_data_symptom_comparison_sce |> prepare_symptom_analysis(
      names(scd_symptoms_LF_contact),
      names(variable_analysis_symptoms_pcr),
      dontknow_as_na = TRUE
    )
    variable <- c(scd_symptoms_LF_contact, res_rdt_combined = "Malaria RDT")
    
    remove_variable <- remove_variable_zero_event(df_data, names(variable))
    variable_no_event <- variable[remove_variable]
    variable <- variable[!names(variable) %in% remove_variable]
    df_data <- df_data |> select(!any_of(remove_variable)) |> na.omit()
    
    confounder <- c(site = "Site",
                    age_group_2 = "Age group",
                    sex = "Sex")
    adjustement <- NULL
    random <- "aparticipant_id"
    outcome <- "outcome"
    outcome_label <- c('0' = "LASV-RT-PCR negative", '1' = "LASV-RT-PCR positive")
    event_label <- "**Suspected cases of Lassa fever**"
    use_glm <- FALSE
    plot_diag <- TRUE
  }
  
  
  # summary table
  tab_events <- get_tab_event(
    df_data,
    variable_to_include = variable,
    outcome = outcome,
    outcome_label = outcome_label
  )
  
  # UV analysis
  df_data_uv <- df_data |> select(all_of(c(random, outcome, names(variable))))
  variables_yn <- get_covariates_yn(df_data_uv, names(variable))
  
  if (!run_only_mv) {
    df_uv <- variable |>
      purrr::imap_dfr(
        \(var_label, var_name) get_logistic(
          df_data = df_data_uv,
          outcome = outcome,
          outcome_label = outcome_label,
          variable_name = var_name,
          variable_label = var_label,
          random = random,
          show_single_row = var_name %in% variables_yn,
          use_glm = use_glm
        ),
        .progress = TRUE
      )
    
    tab_uv <- df_uv |> tbl_stack_and_format() |> add_q()
    
  } else {
    df_uv <- NULL
  }
  
  # MV analysis
  # add confounders
  df_data_mv <- df_data |> select(all_of(c(
    random,
    outcome,
    names(variable),
    names(adjustment),
    names(confounder)
  )))
  
  df_mv <- variable |>
    purrr::imap_dfr(
      \(var_label, var_name) get_logistic(
        df_data = df_data_mv,
        outcome = outcome,
        outcome_label = outcome_label,
        variable_name = var_name,
        variable_label = var_label,
        adjustment = adjustment,
        confounder = confounder,
        random = random,
        show_single_row = var_name %in% variables_yn,
        use_glm = use_glm
      ),
      .progress = TRUE
    )
  
  tab_mv <- df_mv |> tbl_stack_and_format(label_estimate = "**aOR**") |> add_q()
  
  if (!run_only_mv) {
    # event + UV + MV
    tab_event_or_aor <- tbl_merge(
      tbls = list(tab_events, tab_uv, tab_mv),
      tab_spanner = c(
        event_label,
        "**Univariable**",
        "**Minimally adjusted Odds-ratio**"
      )
    )
  } else {
    tab_event_or_aor <- NULL
  }
  
  # event + MV only
  tab_event_aor <- tbl_merge(
    tbls = list(tab_events, tab_mv),
    tab_spanner = c(event_label, "**Minimally adjusted Odds-ratio**")
  )
  
  return(
    list(
      tab_event_or_aor = tab_event_or_aor,
      tab_event_aor = tab_event_aor,
      df_uv = df_uv,
      df_mv = df_mv
    )
  )
  
}



yndk_as_logical <- function(x) {
  
  x |> recode("Yes" = 1L, "No" = 0L, .default = NA_integer_) |> as.logical()
  
}



calculate_rdt_positivity <- function(data, group_vars = NULL, 
                                     result_col = "res_rdt_combined",
                                     valid_values = c("Positive", "Negative"),
                                     positive_value = "Positive") {
  # If no grouping variables provided, use a dummy variable
  if (is.null(group_vars)) {
    group_vars <- character(0)
  }
  
  data |>
    summarize(
      .by = all_of(group_vars),
      n_rdt_tested = sum(.data[[result_col]] %in% valid_values, na.rm = TRUE),
      n_rdt_positive = sum(.data[[result_col]] == positive_value, na.rm = TRUE)
    ) |>
    mutate(p_rdt_positive = n_rdt_positive / n_rdt_tested)
}

# Function to calculate follow-up time including post-last-episode period
calculate_episode_fu_time <- function(data,
                                      id_col = "aparticipant_id",
                                      entry_col = "date_of_initial_visit",
                                      event_col = "date_sce",
                                      exit_col = "date_exit",
                                      year_in_days = 365.25) {
  
  # Ensure dates are in date format
  data <- data |>
    mutate(
      across(all_of(c(entry_col, event_col, exit_col)), as.Date)
    )
  
  # Calculate follow-up time for each episode
  episode_data <- data |>
    arrange(.data[[id_col]], .data[[event_col]]) |>
    group_by(.data[[id_col]]) |>
    mutate(
      # Episode number
      event_number = row_number(),
      
      # Start of at-risk period for this episode
      at_risk_start = if_else(
        event_number == 1,
        .data[[entry_col]],           # First episode: from study entry
        lag(.data[[event_col]])        # Subsequent episodes: from previous episode
      ),
      
      # Follow-up time in days for this episode
      fu_time_day = as.numeric(.data[[event_col]] - at_risk_start),
      
      # Follow-up time in years
      fu_time_y = fu_time_day / year_in_days,
      
      # Event indicator
      event = 1
    ) |>
    ungroup()
  
  # Add post-last-episode follow-up for participants with episodes
  post_episode_fu <- episode_data |>
    group_by(.data[[id_col]]) |>
    slice_max(event_number, n = 1) |>  # Get last episode for each participant
    mutate(
      event_number = event_number + 1,
      at_risk_start = .data[[event_col]],  # Start from last episode
      fu_time_day = as.numeric(.data[[exit_col]] - .data[[event_col]]),
      fu_time_y = fu_time_day / year_in_days,
      date_sce = as.Date(NA),  # No event in this period
      event = 0
    ) |>
    ungroup() |>
    # Only keep if there's actually follow-up time after last episode
    filter(fu_time_day > 0)
  
  # Combine episode data with post-episode follow-up
  complete_data <- bind_rows(episode_data, post_episode_fu) |>
    arrange(.data[[id_col]], event_number)
  
  return(complete_data)
}

# Function to calculate incidence rate with clustered robust SE
calculate_incidence_rate_clustered <- function(data,
                                               id_col = "aparticipant_id",
                                               cluster_col = "aparticipant_id",
                                               event_col = "event",
                                               time_col = "fu_time_y",
                                               multiplier = 1000) {
  
  # Calculate crude statistics
  total_events <- sum(data[[event_col]])
  total_person_time <- sum(data[[time_col]])
  n_participants <- length(unique(data[[id_col]]))
  
  if(total_events > 0) {
    # Fit Poisson regression with offset
    data$log_time <- log(data[[time_col]])
    
    model <- glm(
      as.formula(paste(event_col, "~ 1")),
      family = poisson(link = "log"),
      offset = log_time,
      data = data
    )
    
    # Get clustered robust standard errors (by participant)
    # This accounts for multiple episodes within the same person
    robust_vcov <- vcovCL(model, cluster = data[[cluster_col]], type = "HC0")
    
    
    # Extract rate and confidence intervals
    rate <- exp(coeftest(model, vcov = robust_vcov)[1])
    ci <- exp(as.vector(coefci(model, vcov = robust_vcov)))
    
  } else {
    rate <- total_events
    ci <- poisson.test(total_events, total_person_time)$conf.int |> as.vector()
    model <- NULL
  }
  
  # Apply multiplier
  results <- list(
    total_participants = n_participants,
    total_events = total_events,
    total_person_years = total_person_time,
    incidence_rate = rate * multiplier,
    ci_lower = ci[1] * multiplier,
    ci_upper = ci[2] * multiplier,
    rate_per = multiplier,
    model = model
  )
  
  return(results)
}

calculate_stratified_rates <- function(data,
                                       strata_vars,
                                       id_col = "aparticipant_id",
                                       cluster_col = "aparticipant_id",
                                       event_col = "event",
                                       time_col = "fu_time_y",
                                       multiplier = 1000) {
  
  # Group by strata and calculate rates
  results <- data |>
    group_by(across(all_of(strata_vars))) |>
    group_modify(~ {
      result <- calculate_incidence_rate_clustered(
        data = .x,
        id_col = id_col,
        cluster_col = cluster_col,
        event_col = event_col,
        time_col = time_col,
        multiplier = multiplier
      )
      tibble(
        n_participants = result$total_participants,
        n_events = result$total_events,
        person_years = result$total_person_years,
        incidence_rate = result$incidence_rate,
        ci_lower = result$ci_lower,
        ci_upper = result$ci_upper
      )
    }) |> ungroup()
  
  return(results)
}

# Function to expand data frames with monthly dates and calculateb fu times
calculate_fu_time_by_month <- function(wide_data,
                                       long_data = NULL,
                                       id_col = "participant_id",
                                       entry_col = "date_of_initial_visit",
                                       exit_col = "date_exit",
                                       event_date_col = "date_event",
                                       year_in_days = 365.25) {
  
  # Ensure dates are in Date format
  wide_data <- wide_data |>
    mutate(
      across(all_of(c(entry_col, exit_col)), as.Date)
    )
  
  if (!is.null(long_data)) {
    long_data <- long_data |>
      mutate(across(all_of(event_date_col), as.Date))
  }
  
  # Generate monthly dates for each participant
  monthly_dates <- wide_data |>
    filter(ceiling_date(.data[[entry_col]], "month") <= floor_date(.data[[exit_col]], "month")) |> # remove participants who entered and exited the study on the same month
    rowwise() |>
    mutate(
      # Generate sequence of first days of months
      date = list(seq(
        ceiling_date(.data[[entry_col]], "month"),
        floor_date(.data[[exit_col]], "month"),
        by = "month"
      ) - days(1))
    ) |>
    unnest(date) |>
    ungroup() |>
    select(all_of(id_col), date) |>
    mutate(
      date_type = "last_day_of_month",
      event = 0
    )
  
  # Add entry dates
  entry_dates <- wide_data |>
    select(all_of(c(id_col, entry_col))) |>
    rename(date = all_of(entry_col)) |>
    mutate(
      date_type = "date_enter",
      event = 0
    )
  
  # Add exit dates
  exit_dates <- wide_data |>
    select(all_of(c(id_col, exit_col))) |>
    rename(date = all_of(exit_col)) |>
    mutate(
      date_type = "date_exit",
      event = 0
    )
  
  # Combine all non-event dates
  all_dates <- bind_rows(entry_dates, exit_dates, monthly_dates)
  
  # Add event dates if provided
  if (!is.null(long_data) && nrow(long_data) > 0) {
    event_dates <- long_data |>
      select(all_of(c(id_col, event_date_col))) |>
      rename(date = all_of(event_date_col)) |>
      mutate(
        date_type = "date_event",
        event = 1
      )
    
    all_dates <- bind_rows(all_dates, event_dates)
  }
  
  # Remove duplicates (keep events over non-events for same date)
  # and sort
  expanded_data <- all_dates |>
    arrange(.data[[id_col]], date, desc(event)) |>
    distinct(.data[[id_col]], date, .keep_all = TRUE)
  
  # calculate fu time
  data_fu_time <- expanded_data |>
    mutate(
      .by = aparticipant_id,
      at_risk_start = lag(date),
      # Follow-up time in days for this episode
      fu_time_day = as.numeric(date - at_risk_start),
      
      # Follow-up time in years
      fu_time_y = fu_time_day / year_in_days
    ) |>
    filter(!is.na(at_risk_start)) |>  # remove line for date of study start
    mutate(
      year_month = format(date, "%Y-%m"),
      calendar_month = month(date, label = TRUE, abbr = TRUE),
      calendar_year = year(date)
    )
  
  return(data_fu_time)
}


make_tab_incidence <- function(data, levels){
  
  data_transform <- data |> select(event, variable, level, n_participants, n_events, person_years, incidence_rate, ci_lower, ci_upper, contains("rdt")) |> 
    pivot_longer(cols = c(n_events, person_years, incidence_rate, ci_lower, ci_upper, contains("rdt"))) |> 
    unite(col = "name", event, name, sep = "__") |> 
    pivot_wider() |> 
    mutate(
      variable = recode(variable, 
                        site = "By site",
                        age_group = "By age group ",
                        sex = "By sex",
                        month = "By month"
      ),
      level = fct(as.character(level), levels = levels),
    ) |> arrange(level)
  
  data_transform |> 
    gt::gt(groupname_col = c("variable")) |> 
    gt::cols_merge(
      columns = c(lfcc__ci_lower, lfcc__ci_upper),
      pattern = "[{1}-{2}]"
    ) |>
    gt::cols_merge(
      columns = c(lfsc__ci_lower, lfsc__ci_upper),
      pattern = "[{1}-{2}]"
    ) |>
    gt::cols_merge(
      columns = c(lfsc__n_rdt_positive, lfsc__n_rdt_tested, lfsc__p_rdt_positive),
      pattern = "{3} ({1}/{2})"
    ) |>
    gt::cols_merge(
      columns = c(lfcc__n_rdt_positive, lfcc__n_rdt_tested, lfcc__p_rdt_positive),
      pattern = "{3} ({1}/{2})"
    ) |>
    gt::cols_label(
      level = "Grouping",
      n_participants ~ "N participants",
      ends_with("n_events") ~ "N events",
      ends_with("person_years") ~ "Person-years",
      ends_with("incidence_rate") ~ "Incidence (per 1000 person-years)",
      ends_with("ci_lower") ~ "95% CI",
      ends_with("rdt_positive") ~ "Malaria RDT positivity"
    ) |> 
    gt::tab_spanner(
      label = "LF suspected cases",
      columns = starts_with("lfsc"),
    ) |> 
    gt::tab_spanner(
      label = "LF confirmed cases",
      columns = starts_with("lfcc"),
    ) |> 
    gt::fmt_percent(column = contains("p_rdt_positive"), decimals = 0, drop_trailing_dec_mark = TRUE) |> 
    gt::fmt_number(column = contains("n_rdt"), decimals = 0, drop_trailing_dec_mark = TRUE) |> 
    gt::fmt_number(column = c(lfcc__ci_lower, lfcc__ci_upper, lfcc__incidence_rate), decimals = 2, drop_trailing_dec_mark = FALSE) |> 
    gt::fmt_number(column = c(lfsc__ci_lower, lfsc__ci_upper, lfsc__incidence_rate), decimals = 0, drop_trailing_dec_mark = TRUE) |> 
    gt::fmt_number(column = c(ends_with("n_events"), ends_with("person_years")), decimals = 0, drop_trailing_dec_mark = TRUE)
  
}

is_yesno <- function(x) {
  all(str_to_lower(x) %in% c("yes", "oui", "no", "non", "checked", "unchecked", NA_character_)) & !all(is.na(x))
}
# recode YNU by creating a new variable with suffix _logical and replacing "don't know" by NA
# this is convenient when you want to create a dichotomous variable (ex: calculate proportion of yes/true)
#it excludes variables that are completely empty (all NA)
YNDK_as_logical <- function(df){
  df %>%
    mutate(across(where(~ all(str_to_lower(.) %in% c("yes", "no", "don't know", "not applicable", NA_character_))
                        & !all(is.na(.))),
                  .names = "{.col}_logical",
                  .fns = ~ case_when(
                    . == "Yes" ~ TRUE,
                    . == "No" ~ FALSE,
                    TRUE ~ as.logical(NA)
                  )))

}

# function that take site data and return site + overall
add_site_overall <- function(data){
  
  data %>% mutate(site = fct("Overall")) %>% bind_rows(data %>% mutate(site = fct_expand(site, "Overall")))
  
}

get_symptoms_label_short <- function(type = c("all", "scd"), prefix_form = c("e", "f", "g", "h")) {

  type <- match.arg(type)
  prefix_form <- match.arg(prefix_form)

  scd_symptoms <- c(
    abdominal_pain	= "Abdominal\npain",
    abnormal_bleeding	= "Abnormal\nbleeding",
    acute_deafness	= "Acute\ndeafness",
    # buzzling_in_ears_acute	= "Buzzling in ears",
    buzzing_ears	= "Tinnitus",
    chest_pain	= "Chest pain",
    # contact_with_person	= "Contact with Lassa fever case",
    cough	= "Cough",
    headache	= "Headache",
    hypotension	= "Hypotension",
    jaundice	= "Jaundice",
    muscle_or_joint_pain	= "Muscle or\njoint pain",
    # oedema_of_the_neck	= "Oedema of the neck/face",
    oedema_neck_face = "Oedema of\nthe neck/face",
    sore_throat	= "Sore throat",
    spontaneous_abortion	= "Spontaneous\nabortion",
    # conjunctiv_sub_conju	= "Conjunctivital haemorrhage",
    red_eyes	= "Conjunctivital\nhaemorrhage",
    vomiting	= "Vomiting"
  )

  if(type == "all") {
    x <- c(scd_symptoms, c(
      diarrhoea	= "Diarrhoea",
      general_malaise	= "General malaise",
      retrosternal_pain = "Retrosternal pain",
      other_oedema_inflammation = "Other Oedema",
      convulsions = "Convulsion",
      confusion = "Confusion",
      dizziness = "Dizziness",
      rash = "Rash"
    ))
  } else if(type == "scd") {
    x <- scd_symptoms
  }

  names(x) <- paste0(prefix_form, names(x))

  return(x)
}

get_hh_id <- function(x) {
  str_sub(x, 1L, -4L)
}

get_cluster_id <- function(x) {

  country <- stringr::str_sub(x, 1L, 3L)
  x1 <- stringr::str_sub(x, 1L, 7L)
  x2 <- stringr::str_sub(x, 9L, 11L)

  suppressWarnings({x3 <- if_else(country == "BEN", x2 %>% stringr::str_replace_all("-", "") %>% as.numeric %>% magrittr::add(1000) %>% stringr::str_sub(2L, 4L), x2)})

  paste(x1, x3, sep = "-")

}
