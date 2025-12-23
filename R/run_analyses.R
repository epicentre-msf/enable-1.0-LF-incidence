library(tidyverse)
library(janitor)
library(here)
library(glue)
library(fs)
library(gtsummary)
library(GLMMadaptive)
library(broom.mixed)
library(ggsurvfit)
library(consort)
library(binom)
library(gt)
library(cowplot)
library(patchwork)
library(DHARMa)
library(glmmTMB)
library(sandwich)
library(lmtest)

source("R/utils.R")

# Set path ----------------------------------------------------------------

path_to_data <- here("../enable-final-analysis/data/combined_forms/") |> dir_ls(regexp = "[0-9]{4}-[0-9]{2}-[0-9]{2}") |> max() |> fs::path("ready_for_analysis")
dir_output <- here("local/outputs")
fs::dir_create(dir_output)

# Load data ---------------------------------------------------------------

site_disease <- c("BEN", "LIB", "NGA-EDO", "SLE")
site_disease_label <- c(BEN = "Benin", LIB = "Liberia", "NGA-EDO" = "Nigeria-Edo", SLE = "Sierra Leone")
country_disease_label <- c(BEN = "Benin", LIB = "Liberia", NGA = "Nigeria-Edo", SLE = "Sierra Leone")

color_blue <- "#05225C"
color_red <- "#DB6760"

YEAR_IN_DAYS <- 365.25
USE_GLM <- FALSE # switch to TRUE to speed up computation for testing purpose
SITE_TO_KEEP <- c("NGA-EDO", "LIB", "BEN")
# SITE_TO_KEEP <- c("NGA-EDO", "LIB", "BEN", "SLE")



df_consort_hh <- readRDS(fs::path(path_to_data, "consort_hh.rds")) |> prepare_data(site_disease, site_disease_label)
df_consort_pp <- readRDS(fs::path(path_to_data, "consort_pp.rds")) |> prepare_data(site_disease, site_disease_label)
df_consort_pp_simple <- readRDS(fs::path(path_to_data, "consort_pp_simple.rds")) |> prepare_data(site_disease, site_disease_label)

df_age_sex <- df_consort_pp |> select(site, aparticipant_id, age = aparticipant_age, starts_with("age_group"), sex = ahouseh_member_gender) |> 
  mutate(age_group_2 = fct_rev(age_group_2), age_group_2_label = recode(age_group_2, "2-17y" = "Child", "18+y" = "Adult"))

# get pid of pp who don't want their data to be used
pid_to_remove <- df_consort_pp_simple |> filter(pp_refuse_data_to_be_used) |> pull(aparticipant_id)
df_demo_pp <- readRDS(fs::path(path_to_data, "demo_pp.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)

# keep only HH with at least one pp analysed
hh_id_to_keep <- df_demo_pp |> distinct(hh_id) |> pull(hh_id)
df_demo_hh <- readRDS(fs::path(path_to_data, "demo_hh.rds")) |> prepare_data(site_disease, site_disease_label, hh_id_to_keep = hh_id_to_keep) |> calculate_house_vulnerability_score()

df_study_termination <- readRDS(fs::path(path_to_data, "study_termination_dis.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_fu_dis_active <- readRDS(fs::path(path_to_data, "fu_dis_active.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_fu_dis_passive <- readRDS(fs::path(path_to_data, "fu_dis_passive.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)

df_fev_all <- readRDS(fs::path(path_to_data, "fev_all.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_fev_pp <- readRDS(fs::path(path_to_data, "fev_pp.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_sce_all <- readRDS(fs::path(path_to_data, "sce_all.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_sce_pp <- readRDS(fs::path(path_to_data, "sce_pp.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_fev_epiweek_pp <- readRDS(fs::path(path_to_data, "fev_epiweek_pp.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)


df_confcase_all <- readRDS(fs::path(path_to_data, "confcase_all.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)
df_conf_case_incid <- readRDS(fs::path(path_to_data, "conf_case_incid.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove) |> mutate(event = as.numeric(confcase))
df_confirmed_case_assessment <- readRDS(fs::path(path_to_data, "confirmed_case_assessment.rds")) |> prepare_data(site_disease, site_disease_label, pid_to_remove = pid_to_remove)

# Demographics ------------------------------------------------------------

## Consort PP --------------------------------------------------------------

(
plot_consort_pp <- consort_plot(
  data = df_consort_pp_simple,
  order = c(
    pp_approached = "Individuals approached",
    pp_refused_assessment_reason = "No consent",
    pp_assessed = "Individuals assessed",
    pp_not_eligible_reason = "Not eligible",
    # pp_eligible = "Eligible",
    # pp_no_consent_reason = "No consent",
    # pp_consented = "Consented",
    pp_enrolled_site = "Eligible",
    pp_early_termination_remove_data = "Refused data to be used",
    pp_analysed = "Analysed"
    #pp_disease = "Disease"
    #pp_infection = "Infection"
  ),
  side_box = c("pp_refused_assessment_reason", "pp_not_eligible_reason", "pp_early_termination_remove_data"),
  allocation = "pp_enrolled_site",
  labels = c("1" = "Consent", "2" = "Eligibility", "4" = "Cohort"),
  cex = 1
)
)

saveRDS(plot_consort_pp, path(dir_output, "plot_consort_pp.rds"))

## Consort HH --------------------------------------------------------------

df_consort_hh |> summarise(.by = site, n_hh_apporached = n(), n_hh_refused = sum(hh_refusal)) |> mutate(p = round(n_hh_refused/n_hh_apporached*100, 2)) |> gt::gt()
df_consort_hh |> filter(hh_refusal, site == "Liberia") |> count(hh_refused_reason) |> gt::gt()

(
  plot_consort_hh <- consort_plot(
    data = df_consort_hh,
    order = c(
      hh_approached = "Households approached",
      hh_refused_reason = "Head of household refusal",
      hh_assessed = "Households assessed",
      hh_not_eligible = "Not eligible",
      # hh_eligible = "At least one member eligible",
      # hh_consented = "Consented",
      hh_enrolled = "At least one member eligible",
      # hh_disease = "Disease",
      # hh_infection = "Infection",
      hh_analysed = "Analysed"
    ),
    side_box = c("hh_refused_reason", "hh_not_eligible"),
    allocation = "hh_enrolled",
    labels = c("1" = "Consent", "2" = "Eligibility", "4" = "Cohort"),
    cex = 1
  )
)


saveRDS(plot_consort_hh, path(dir_output, "plot_consort_hh.rds"))

## HH demo -----------------------------------------------------------------

label_demo_hh <- c(
  hh_size = "Household size",
  # hh_size_group_3 = "Household size distribution",
  n_members = "Participants per household",
  n_members_group = "Household distribution",
  risk_apresence_rodent_burrow = "Rodent burrows\naround the house",
  risk_aproblems_rodents = "Rodents\nat home",
  risk_aconsump_rodent_meat = "Eat\nrodent meat",
  risk_anyone_infected_lassa = "Self-reported history\nof Lassa fever",
  risk_atraditional_burial = "Traditional\nburial",
  risk_amembers_health_workers = "Healthcare workers",
  risk_afood_stored_out_open = "Food stored\nin the open air",
  house_material_cement = "Cement/brick",
  house_material_mud = "Mud",
  house_material_zinc = "Zinc",
  house_material_wood = "Wood",
  house_material_wattle = "Wattle/thatch",
  house_material_temp = "Temporary/makeshift shelter",
  house_material_other = "Other",
  house_type_of_ceiling = "Ceiling type",
  house_adoors_windows_dont_fit_well = "Doors/windows\n do not fit well",
  house_structure_cat = "House vulnerability"
)

all_variables <- names(label_demo_hh)
variables_demo <- c(all_variables[str_detect(all_variables, "^hh_")], all_variables[str_detect(all_variables, "^n_")])
variables_risk <- all_variables[str_detect(all_variables, "^risk")]
variables_structure <- all_variables[str_detect(all_variables, "^house")]
variables_material <- all_variables[str_detect(all_variables, "^house_material")]

df_sections <- tibble(
  variable = c("Demographics", "Risk factors", "House structure", "House material"),
  var_type = NA,
  var_label = variable,
  row_type = "label",
  label = c("Demographics", "Risk factors", "House structure", "House material"),
  stat_0 = NA,
  stat_1 = NA,
  stat_2 = NA,
  stat_3 = NA,
  stat_4 = NA,
)

variable_order <- c("Demographics", variables_demo, "Risk factors", variables_risk, "House structure", "House material", variables_structure)

(
  gt_demo_hh <- df_demo_hh |>
    tbl_summary(
      include = c("site", names(label_demo_hh)),
      by = site,
      missing = "no",
      statistic = list(n_members ~ "{median} [{p25} - {p75}]"),
      digits = list(all_categorical() ~ c(0, 0)),
      label = list(
        hh_size ~ label_demo_hh["hh_size"],
        n_members ~ label_demo_hh["n_members"],
        n_members_group ~ label_demo_hh["n_members_group"],
        risk_apresence_rodent_burrow ~ label_demo_hh["risk_apresence_rodent_burrow"],
        risk_aproblems_rodents ~ label_demo_hh["risk_aproblems_rodents"],
        risk_aconsump_rodent_meat ~ label_demo_hh["risk_aconsump_rodent_meat"],
        risk_anyone_infected_lassa ~ label_demo_hh["risk_anyone_infected_lassa"],
        risk_atraditional_burial ~ label_demo_hh["risk_atraditional_burial"],
        risk_amembers_health_workers ~ label_demo_hh["risk_amembers_health_workers"],
        risk_afood_stored_out_open ~ label_demo_hh["risk_afood_stored_out_open"],
        house_material_mud ~ label_demo_hh["house_material_mud"],
        house_material_wattle ~ label_demo_hh["house_material_wattle"],
        house_material_cement ~ label_demo_hh["house_material_cement"],
        house_material_zinc ~ label_demo_hh["house_material_zinc"],
        house_material_wood ~ label_demo_hh["house_material_wood"],
        house_material_temp ~ label_demo_hh["house_material_temp"],
        house_material_other ~ label_demo_hh["house_material_other"],
        house_type_of_ceiling ~ label_demo_hh["house_type_of_ceiling"],
        house_adoors_windows_dont_fit_well ~ label_demo_hh["house_adoors_windows_dont_fit_well"],
        house_structure_cat ~ label_demo_hh["house_structure_cat"]
        
      ),
      sort = list(house_type_of_ceiling ~ "frequency")
    ) |>
    add_overall() |>
    # bold_labels() |>
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site-specific cohorts**"
    ) |>
    gtsummary::modify_table_body(dplyr::mutate_at, vars(starts_with("stat")), ~ ifelse(grepl("NA", .x), "-", .x)) |>
    gtsummary::modify_table_body(~ .x |>
                                   rbind(df_sections) |>
                                   # specify the position you want these in
                                   arrange(factor(variable, levels = variable_order))) |>
    # and you can then indent the actual variables
    modify_column_indent(columns = label, rows = variable %in% c(names(label_demo_hh), "House material")) |>
    # and double indent their levels
    modify_column_indent(
      columns = label,
      rows = (
        variable %in% c("n_members_group", "house_type_of_ceiling", "house_structure_cat") &
          row_type == "level"
      ),
      indent = 8
    ) |>
    modify_column_indent(columns = label, rows = variable %in% variables_material, indent = 8) |> # house material is not a level, we indent manually
    # modify_table_styling(
    #   columns = label,
    #   rows = variable == "risk_anyone_infected_lassa",
    #   footnote = "self-reported"
    # ) |> 
    modify_caption("Characteristics of households enrolled in the ENABLE study, reported by the head of household")
)

gt::gtsave(as_gt(gt_demo_hh), path(dir_output, "gt_demo_hh.html"))
gt::gtsave(as_gt(gt_demo_hh), path(dir_output, "tab_demo_hh.docx"))

### HH size -----------------------------------------------------------------

df_plot_hh_size <- df_demo_hh |> add_site_overall() |> count(site, hh_size) |> group_by(site) |> mutate(p = n/sum(n)) |> ungroup()

(plot_hh_size <- ggplot(df_plot_hh_size, aes(x = hh_size, y = p*100)) + facet_wrap(~site, nrow = 1) +
  geom_col(fill = color_blue) + 
  theme_light() + 
  xlab("Household size") + 
  ylab("Proportion of households (%)") + 
  theme(strip.text = element_text(face = "bold",size= 10))
)
ggsave(path(dir_output, "fig_hh_size.png"), width = 12, height = 5)

### N participants -----------------------------------------------------------------

df_plot_n_members <- df_demo_hh |> add_site_overall() |> count(site, n_members) |> group_by(site) |> mutate(p = n/sum(n)) |> ungroup()

plot_n_members <- ggplot(df_plot_n_members, aes(x = n_members, y = p*100)) + facet_wrap(~site, nrow = 1) +
  geom_col(fill = color_blue) + 
  theme_light() + 
  xlab("Number of participants per household") + 
  ylab("Proportion of households (%)") + 
  theme(strip.text = element_text(face = "bold",size= 10))

ggsave(path(dir_output, "fig_n_pp_per_hh.png"), width = 12, height = 5)


### HH risk -----------------------------------------------------------------

df_plot_hh_risk <- df_demo_hh |> add_site_overall() |> pivot_longer(cols = c(starts_with("risk_"))) |> 
  filter(!is.na(value)) |> 
  summarize(
    .by = c(site, name),
    n = sum(value),
    N = n(),
    p = n/N) |> 
  mutate(
    name_label = recode(
      name,
      risk_apresence_rodent_burrow = label_demo_hh["risk_apresence_rodent_burrow"],
      risk_aproblems_rodents = label_demo_hh["risk_aproblems_rodents"],
      risk_aconsump_rodent_meat = label_demo_hh["risk_aconsump_rodent_meat"],
      risk_anyone_infected_lassa = label_demo_hh["risk_anyone_infected_lassa"],
      risk_atraditional_burial = label_demo_hh["risk_atraditional_burial"],
      risk_amembers_health_workers = label_demo_hh["risk_amembers_health_workers"],
      risk_afood_stored_out_open = label_demo_hh["risk_afood_stored_out_open"]
    )
  ) |> 
  mutate(name_label = fct_infreq(name_label, w = p))

plot_hh_risk <- ggplot(df_plot_hh_risk, aes(x = name_label, y = 100*p)) +
  facet_wrap(~site, nrow = 1) +
  geom_col(fill = color_blue) +
  theme_light() + coord_flip() +
  scale_y_continuous("Households (%)", limits = c(0, 105)) + 
  scale_x_discrete("", limits = rev)

ggsave(path(dir_output, "fig_hh_risk.png"), width = 12, height = 5)

## PP demo -----------------------------------------------------------------

# NOTE: here for simplicity I remove all under 18 as classification differed from one site to the other
# Looking at education level doesn't really help to figure out a better classification
# In Nigeria and SLE, only students were asked about their educational level. 
# In Liberia and Benin, all participants were asked about their highest level of education.
# We don't include educ level in the pooled analysis

df_demo_pp_edit <- df_demo_pp |> 
  mutate(job = if_else(age < 18, "Under 18y old", job))

(gt_demo_pp <- df_demo_pp_edit |>
  tbl_summary(
    include = c("site", "sex", "age", "age_group_5", "job", "bhad_lassa_fever"),
    by = site,
    missing = "no",
    type = list(sex ~ "dichotomous"),
    value = list(sex ~ "Female", bhad_lassa_fever~ "TRUE"),
    digits = list(all_categorical() ~ c(0, 0)),
    statistic = list(
      age ~ "{median} [{p25} - {p75}]"
    ),
    sort = list(job ~ "frequency"),
    label = list(
      sex ~ "Female",
      age ~ "Age in years",
      age_group_5 ~ "Age group",
      job ~ "Occupation",
      bhad_lassa_fever ~ "Self-reported history of Lassa fever"
      # acontact_with_rodents ~ "Contact with rodents"
    )
  ) |> 
  add_overall() |>
  # bold_labels() |>
  modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site-specific cohorts**"
  ) |> 
  gtsummary::modify_table_body(
    dplyr::mutate_at,
    vars(starts_with("stat")),
    ~ ifelse(grepl("NA", .x), "-", .x)
  ) |>
  modify_caption("Characteristics of participants enrolled in the ENABLE study, reported by the participants")
  )

gt::gtsave(as_gt(gt_demo_pp), path(dir_output, "gt_demo_pp.html"))
gt::gtsave(as_gt(gt_demo_pp), path(dir_output, "tab_demo_pp.docx"))

## Age-sex -----------------------------------------------------------------

cut_breaks <- c(seq(0, 80, 5), Inf)
n_breaks <- length(cut_breaks)
lower_bound <- cut_breaks[-c(1, n_breaks-1, n_breaks)]
upper_bound <- cut_breaks[-c(1, 2, n_breaks)]
cut_labels <- c("2-4", sprintf("%s - %s", lower_bound, upper_bound-1), "80+")

df_plot_age_sex <- df_demo_pp |>
  add_site_overall() |>
  mutate(age_group = cut(age, cut_breaks, labels = cut_labels)) |> 
  count(site, sex, age_group) |>
  # filter(site == "Overall") |> 
  mutate(
    .by = site,
    prop_a_s       = round((n / sum(n)) * 100, 1),
    propr_a_s_text = paste0(prop_a_s, "%", sep = ""),
    prop_a_s       = ifelse(sex == "Female", prop_a_s, -prop_a_s),
    nudge = ifelse(sex == "Female", 1, -1),
    age_group_num = as.numeric(age_group)
  )

yo_levels <- levels(df_plot_age_sex$age_group)
names(yo_levels) <- seq_along(yo_levels)

(plot_age_sex <- ggplot(df_plot_age_sex, aes(x = age_group_num, fill = sex)) + facet_wrap(~site, nrow = 1) + 
  geom_bar(aes(y = prop_a_s), stat = "identity")  +
  scale_y_continuous("Participants (%)", breaks = c(seq(-10, 0, 2), seq(0, 10, 2)), labels = function(x) abs(x), minor_breaks = NULL) +
  scale_x_continuous("", breaks = seq_along(yo_levels), labels = yo_levels, sec.axis = dup_axis(), minor_breaks = NULL) +
  coord_flip() +
  scale_fill_manual(name = "", values = c(Female = color_red, Male = color_blue), breaks = c("Male", "Female")) +
  theme_light() + theme(legend.position = "top", strip.text = element_text(face = "bold",size= 10))
)
ggsave(path(dir_output, "fig_age_sex.png"), width = 12, height = 5)

## Job ---------------------------------------------------------------------

df_plot_job_adult <- df_demo_pp |> 
  filter(age >= 18, !is.na(job)) |> 
  add_site_overall() |>
  count(site, job) |> 
  mutate(
    .by = site,
    N = sum(n),
    p = n/N,
    job = fct_reorder(job, p)
  ) |> 
  # filter(site == "Overall") |> 
  mutate(job = fct_infreq(job, w = p))

(plot_job_adult <- ggplot(df_plot_job_adult, aes(x = job, y = 100*p)) + facet_wrap(~site, nrow = 1) +
  geom_col(fill = color_blue) +
  # geom_text(aes(label = paste0(round(p*100), "%")), color = color_blue, nudge_y = 4) +
  theme_light() + coord_flip() +
  scale_y_continuous("Participants aged 18 and over (%)") + scale_x_discrete("Occupation", limits = rev) 
)
ggsave(path(dir_output, "fig_job_adult.png"), width = 12, height = 5)



# Study termination -------------------------------------------------------

## Early termination -------------------------------------------------------

df_pp_stat <- df_consort_pp |> select(
  aparticipant_id, 
  sex = ahouseh_member_gender,
  age = aparticipant_age,
  age_group_5,
  date_of_enrollment = date_of_initial_visit, 
  is_disease = aincluded_dise_cohort, 
  is_infection = aincluded_infection, 
  enrolled
)

df_eos <- df_study_termination |> 
  left_join(df_pp_stat, by = join_by(aparticipant_id)) |> 
  mutate(
    study_termination_reason_large = if_else(study_termination_reason != "Completed all follow-up visits", "Early study termination", study_termination_reason),
    study_termination_reason_large_num = if_else(study_termination_reason != "Completed all follow-up visits", 1, 0),
    time_since_enrollment = as.numeric(date_of_study_termination - date_of_enrollment),
    study_termination_semester = cut(time_since_enrollment, c(0, 1/2, 1, 3/2, 2, Inf)*365.25-7,  include.lowest = TRUE, right = FALSE, label = c("0 - 6 months", "6 - 12 months", "12 - 18 months", "18 - 24 months", "24+ months"))
  ) # we remove 7 days so that any visit within 7 days of study completion is counted as 24 months follow-up (and same for other time-points: 6m, 12m, etc)

(
  gt_eos_all <- df_eos |>
    select(
      site,
      time_since_enrollment,
      study_termination_semester,
      study_termination_reason
    ) |>
    tbl_summary(
      by = site,
      missing = "no",
      sort = list(ends_with("reason") ~ "frequency"),
      digits = list(all_categorical() ~ c(0, 0)),
      label = list(
        time_since_enrollment ~ "Study duration (days)",
        study_termination_semester ~ "Period of termination",
        study_termination_reason ~ "Reason for termination"
      )
    ) |>
    add_overall() |>
    # bold_labels() |>
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site specific cohorts**"
    ) |>
    gtsummary::modify_table_body(dplyr::mutate_at, vars(starts_with("stat")), ~ ifelse(grepl("NA", .x), "-", .x)) |>
    modify_caption("Summary of study termination")
)

saveRDS(gt_eos_all, path(dir_output, "gt_eos_all.rds"))
gt::gtsave(as_gt(gt_eos_all), path(dir_output, "gt_eos_all.html"))
gt::gtsave(as_gt(gt_eos_all), path(dir_output, "tab_eos_all.docx"))


(
  gt_eos_early <- df_eos |>
    select(
      site,
      sex,
      age,
      age_group_5,
      time_since_enrollment,
      study_termination_reason,
      withdrew_consent_reason,
      death_reason
    ) |>
    filter(study_termination_reason != "Completed all follow-up visits") |>
    tbl_summary(
      by = site,
      missing = "no",
      type = list(sex ~ "dichotomous"),
      value = list(sex ~ "Female"),
      digits = list(all_categorical() ~ c(0, 0)),
      statistic = list(
        age ~ "{median} [{p25} - {p75}]",
        time_since_enrollment ~ "{median} [{p25} - {p75}]"
      ),
      sort = list(ends_with("reason") ~ "frequency"),
      label = list(
        sex ~ "Female",
        age ~ "Age in years",
        age_group_5 ~ "Age group",
        time_since_enrollment ~ "Follow-up time (days)",
        study_termination_reason ~ "Reason for termination",
        withdrew_consent_reason ~ "Reason for consent withdrawal",
        death_reason ~ "Cause of death"
      )
    ) |>
    add_overall() |>
    # bold_labels() |>
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site specific cohorts**"
    ) |>
    gtsummary::modify_table_body(dplyr::mutate_at, vars(starts_with("stat")), ~ ifelse(grepl("NA", .x), "-", .x)) |>
    modify_caption("Characteristics of participants with early study termination")
)

saveRDS(gt_eos_early, path(dir_output, "gt_eos_early.rds"))
gt::gtsave(as_gt(gt_eos_early), path(dir_output, "gt_eos_early.html"))
gt::gtsave(as_gt(gt_eos_early), path(dir_output, "tab_eos_early.docx"))

# plot of study termination over time
df_eos_KM <- df_eos |> add_site_overall() 

km_curve_early_eos <- survfit2(
  Surv(time_since_enrollment, study_termination_reason_large_num) ~ site, 
  data = df_eos_KM) 

(
  plot_km_curve_early_eos <- km_curve_early_eos |> 
    tidy_survfit() |> 
    ggplot(aes(x = time, y = 100*estimate, color = strata)) +
    geom_step() +
    scale_colour_brewer("Site", palette = "Dark2") +
    scale_y_continuous("Attrition (%)") +
    scale_x_continuous("Time since enrollment (in months)", breaks = seq(0, 30, 6)*30.5, labels = seq(0, 30, 6)) +
    theme_light() 
)

saveRDS(plot_km_curve_early_eos, path(dir_output, "plot_km_curve_early_eos.rds"))
ggsave(path(dir_output, "fig_km_curve_early_eos.png"), width = 7, height = 4)

# ggsurvfit(km_curve_early_eos) +
#   ggplot2::scale_x_continuous(breaks = c(0,6,12,18,24,30)*30.5, labels = c(0,6,12,18,24,30))+
#   labs(
#     x = "Time since enrollment \n(months)",
#     y = "Site specific estimated \nretention rate"
#   ) +
#   # add_confidence_interval() +
#   add_risktable(times = c(0, 6, 12, 18, 24, 30)*30.5, size=2,
#                 risktable_height= .3,
#                 risktable_stats = c("n.risk")
#                 # stats_label = c("n.risk" = "Participants", "cum.event" = "Early termination")
#                 )+
#   theme(axis.title = element_text(size = 10), axis.text = element_text(size=10),
#         legend.text = element_text(size=10))


# Follow-up ---------------------------------------------------------------

## Active FU ---------------------------------------------------------------

# extract fever information for active visits
df_fev_dis_active <- df_fev_all |> filter(fu_type == "Active") |> select(site, aparticipant_id, visit_number, efever_last_two_weeks_fct, efever_two_nights_fct, econtact_lassa_case_fct, any_scd_symptom, is_LF_suspect_case)

# join with FU information
df_fu_fev_dis_active <- df_fu_dis_active |> left_join(df_fev_dis_active, by = join_by(site, aparticipant_id, visit_number)) |> left_join(df_age_sex, by = join_by(site, aparticipant_id)) |> 
  mutate(fever_reported = case_when(
    efever_last_two_weeks_fct == "Yes" & efever_two_nights_fct == "No" ~ "Yes, for ≤48h",
    efever_last_two_weeks_fct == "Yes" & efever_two_nights_fct == "Yes" ~ "Yes, for >48h",
    TRUE ~ efever_last_two_weeks_fct
  ) |> factor(levels = c("No", "Yes, for ≤48h", "Yes, for >48h", "Missing")))

# get contact rates by age and sex
df_success_by_age_sex <- df_fu_fev_dis_active |> select(aparticipant_id, sex, age = age_group_5, visit_number, visit_success) |> replace_na(list(visit_success = FALSE)) |>
  mutate(age = age |> recode("2-5y" = "2_5", "6-10y" = "6_10", "11-17y" = "11_17", "18-50y" = "18_50", ">50y" = "50plus",)) |> pivot_longer(c(sex, age)) |>
  unite("label", name, value, sep = "__") |> pivot_wider(names_from = label, values_from = visit_success)

# merge
df_fu_fev_dis_active_tab <- df_fu_fev_dis_active |> left_join(df_success_by_age_sex, by = join_by(aparticipant_id, visit_number)) |> 
  mutate(
    n_attempts = if_else(n_attempts >= 3, "3+", as.character(n_attempts)),
    contact_type = na_if(contact_type, "No contact") |> fct_drop(),
    person_responding = na_if(person_responding, "No contact") |> fct_drop()
    )

# customize sections to add gender and age
df_sections <- tibble(
  variable = c("gender", "age_group", "contact_detail"),
  var_type = NA,
  var_label = variable,
  row_type = "label",
  label = c("Contact made by sex", "Contact made by age group", "Contact details"),
  stat_0 = NA,
  stat_1 = NA,
  stat_2 = NA,
  stat_3 = NA,
  stat_4 = NA,
)

variable_order <- c(
  "visit_success",
  "gender",
  "sex__Female",
  "sex__Male",
  "age_group",
  "age__2_5",
  "age__6_10",
  "age__11_17",
  "age__18_50",
  "age__50plus",
  "contact_detail",
  "n_attempts",
  "contact_type",
  "person_responding",
  "fever_reported"
)

indent_labels_4 <- c("n_attempts", "fever_reported", "person_responding", "contact_type", "sex__Female", "age__18_50", "sex__Male", "age__11_17", "age__6_10", "age__2_5", "age__50plus")
# indent_labels_8 <- df_fu_fev_dis_active_tab |> select(n_attempts, fever_reported, contact_type, person_responding) |> distinct() |> pivot_longer(cols = everything(), values_transform = as.character) |> pull(value) |> unique()
indent_labels_8 <- c("1", "No", "House visit", "Participant", "Telephone call", "Household head", "Other", "Parent/Guardian", "Yes, for >48h", "Yes, for ≤48h", "2", "3+", "Secondary household contact", "Missing")

(
  gt_fu_fev_dis_active <- df_fu_fev_dis_active_tab |> select(
    site,
    visit_success,
    n_attempts,
    fever_reported,
    sex__Female,
    sex__Male,
    age__2_5,
    age__6_10,
    age__11_17,
    age__18_50,
    age__50plus,
    contact_type,
    person_responding
  ) |>
  replace_na(list(visit_success = FALSE)) |> 
  # filter(visit_success) |> 
  tbl_summary(
    by = site,
    missing = "no",
    sort = list(contact_type ~ "frequency", person_responding ~ "frequency"),
    statistic = list(
      visit_success ~ "{n} ({p}%)"
    ),
    digits=list(everything() ~ c(0,0), fever_reported ~ c(0, 1)),
    label = list(
      visit_success ~ "Contact made",
      sex__Female ~ "Female",
      sex__Male ~ "Male",
      age__2_5 ~ "2-5y",
      age__6_10 ~ "6-10y",
      age__11_17 ~ "11-17y",
      age__18_50 ~ "18-50y",
      age__50plus ~ ">50y",
      n_attempts ~ "Number of attempts",
      contact_type ~ "Type of contact",
      person_responding ~ "Person contacted",
      fever_reported ~ "Fever reported"
      # econtact_lassa_case_fct ~ "Contact with LF case",
      # any_scd_symptom ~ "Additional symptoms",
      # is_LF_suspect_case ~ "Meet LF suspect case definition"
    )
  ) |> 
  add_overall() |>
  # bold_labels() |>
  gtsummary::modify_header(label ~ "**Scheduled visits**") |> 
    modify_spanning_header(
        c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site specific cohorts**"
    ) |>
  gtsummary::modify_table_body(
    dplyr::mutate_at,
    vars(starts_with("stat")),
    ~ ifelse(grepl("NA", .x), "-", .x)
  ) |>
  gtsummary::modify_table_body(~ .x |>
                                   rbind(df_sections) |>
                                   # specify the position you want these in
                                   arrange(factor(variable, levels = variable_order))) |>
  modify_column_indent(columns = label, rows = variable %in% c("n_attempts", "fever_reported", "person_responding", "contact_type", "sex__Female", "age__18_50", "sex__Male", "age__11_17", "age__6_10", "age__2_5", "age__50plus"), indent = 4) |>
  modify_column_indent(columns = label, rows = label %in% c("1", "No", "House visit", "Participant", "Telephone call", "Household head", "Other", "Parent/Guardian", "Yes, for >48h", "Yes, for ≤48h", "2", "3+", "Secondary household contact", "Missing"), indent = 8) |>
  modify_caption("Summary of active follow-up visits in disease cohorts")
)

saveRDS(gt_fu_fev_dis_active, path(dir_output, "gt_fu_fev_dis_active.rds"))
gt::gtsave(as_gt(gt_fu_fev_dis_active), path(dir_output, "gt_fu_fev_dis_active.html"))
gt::gtsave(as_gt(gt_fu_fev_dis_active), path(dir_output, "tab_fu_fev_dis_active.docx"))


# plot
df_fu_dis_active_success <- df_fu_dis_active |> 
  add_site_overall() |> 
  summarize(
    .by = c(site, visit_number),
    n_visit_plan = n(), 
    n_visit_success = sum(visit_success, na.rm = TRUE), 
    p_visit_success = n_visit_success/n_visit_plan*100
  ) |>  
  mutate(p_visit_success = case_when(
    site %in% c("Nigeria-Edo", "Overall") & (visit_number %in% c(53:56, 67)) ~ NA_real_,
    .default = p_visit_success
  ))
# we remove visit 67 in Nigeria Edo for the sake of visualisation because it has only 70% completness
# the study termination in Nigeria Edo was not clear and visit 67 was probably not scheduled for everyone

max_visit_number <- max(df_fu_dis_active_success$visit_number, na.rm = TRUE)

(
  plot_fu_dis_active <- ggplot(df_fu_dis_active_success, aes(x = visit_number, y = p_visit_success)) +
  facet_wrap( ~ site, ncol = 1, scales = "free_y") +
  geom_step(direction = "hv", colour = color_blue) +
  scale_x_continuous(
    "Follow-up visit",
    breaks = seq(0, max_visit_number, 5),
    minor_breaks = NULL,
    sec.axis = sec_axis(
      transform = ~ . * 2,
      name = "Week since enrollment",
      breaks = seq(0, 2 * max_visit_number, 10)
    )
  ) +
  scale_y_continuous("Proportion of successful visits (%)", limits = c(NA, 100)) +
  theme_light()
  )

saveRDS(plot_fu_dis_active, path(dir_output, "plot_fu_dis_active.rds"))
ggsave(path(dir_output, "fig_fu_dis_active.png"), width = 7, height = 10)

## Passive contact (removed) ---------------------------------------------------------
# Passive FU were poorly recorded in log file
# Better to skip and describe SCE (active/passive)

(
  gt_fu_dis_passive <- df_fu_dis_passive |>
    mutate(
      n_passive_visits_cat = case_when(
        n_passive_visits > 2 ~ "3+ visits",
        n_passive_visits == 1 ~ "1 visit",
        is.na(n_passive_visits) ~ NA_character_,
        TRUE ~ paste(n_passive_visits, "visits")
      ),
      mparticipant_contact = fct(mparticipant_contact) |> fct_infreq() |> fct_relevel("Other", after = Inf),
      mreason_for_contact = fct(mreason_for_contact) |> fct_infreq() |> fct_relevel("Other", after = Inf),
      mfurther_action = fct(mfurther_action) |> fct_infreq() |> fct_relevel("Other", after = Inf)
    ) |>
    select(
      site,
      pp_unique,
      # n_passive_visits,
      n_passive_visits_cat,
      mparticipant_contact,
      mreason_for_contact,
      mfurther_action
    ) |>
    mutate(site = fct_drop(site)) |>
    tbl_summary(
      by = site,
      missing = "no",
      statistic = list(pp_unique ~ "{n}"), #, n_passive_visits ~ "{median} [{min} - {max}]"),
      digits=list(all_categorical() ~ c(0,0)),
      label = list(
        pp_unique ~ "Participants involved",
        n_passive_visits_cat ~ "Number of participants with",
        mparticipant_contact ~ "Contact",
        mreason_for_contact ~ "Reason",
        mfurther_action ~ "Further action"
      )
    ) |>
    add_overall() |>
    # bold_labels() |>
    gtsummary::modify_header(label ~ "**Active visit period reached**") |>
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site specific cohorts**"
    ) |>
    gtsummary::modify_header(label ~ "**Passive visits**") |>
    gtsummary::modify_table_body(dplyr::mutate_at, vars(starts_with("stat")), ~ ifelse(grepl("NA", .x), "-", .x)) |>
    modify_caption(
      "Summary of passive follow-up visits for participants in the disease cohort"
    )
)

saveRDS(gt_fu_dis_passive, path(dir_output, "gt_fu_dis_passive.rds"))
gt::gtsave(as_gt(gt_fu_dis_passive), path(dir_output, "gt_fu_dis_passive.html"))
gt::gtsave(as_gt(gt_fu_dis_passive), path(dir_output, "tab_fu_dis_passive.docx"))

# SCE ---------------------------------------------------------------------

# Question: I suggest to not show fever assessment because 
# 1/ can't be linked to SCE
# 2/ symptoms not reported for SLE
# 3/ number of AFI don't match with number in SCE (even accounting for passive HF visit)
# 4/ (88%-94%) of fever episodes are AFI so almost all of them
# 5/ only interest in this variable is to understand what happened in SLE: 2,977 fever but only 887 SCE and only 169 AFI

## Symptoms  ----------------------------------------------------------------

# suspect case evaluation
scd_symptoms_f <- get_symptoms_label_short("scd", "f")
rename_scd_symptoms_f <- names(scd_symptoms_f)
names(rename_scd_symptoms_f) <- names(scd_symptoms_f) |> str_remove("^f")
scd_symptoms_f_logical <- scd_symptoms_f
names(scd_symptoms_f_logical) <- paste0(names(scd_symptoms_f), "_logical")

# Confirmed case assessment
scd_symptoms_g <- get_symptoms_label_short("scd", "g")
rename_scd_symptoms_g <- names(scd_symptoms_g)
names(rename_scd_symptoms_g) <- names(scd_symptoms_g) |> str_remove("^g")

# no prefix
scd_symptoms <- scd_symptoms_f
names(scd_symptoms) <- names(scd_symptoms) |> str_remove("^f")

# logical suffix
scd_symptoms_logical <- scd_symptoms
names(scd_symptoms_logical) <- paste0(names(scd_symptoms), "_logical")

rename_scd_symptoms_LF_contact_f <- c(rename_scd_symptoms_f, contact_lassa_case = "fcontact_lassa_case")
rename_scd_symptoms_LF_contact_g <- c(rename_scd_symptoms_g, contact_lassa_case = "gcontact_lassa_case")
scd_symptoms_LF_contact_logical <- c(scd_symptoms_logical, contact_lassa_case_logical = "Contact\nLF case")
scd_symptoms_LF_contact <- c(scd_symptoms, contact_lassa_case = "Contact\nLF case")
scd_symptoms_LF_contact_RDT <- c(scd_symptoms_LF_contact, res_rdt_combined = "Malaria RDT")

## SCE table -----------------------------------------------------------------

df_sce_all_edited <- df_sce_all  |> left_join(df_age_sex, by = join_by(site, aparticipant_id)) |>
  mutate(
    is_LF_suspect_case = case_when(
      res_pcr_sce == "Positive" ~ TRUE, # one PCR+ has a SCF but missing SCE, assume it meet case definition otherwise it will create discrepancy in table
      TRUE ~ is_LF_suspect_case),
    res_rdt_combined = case_when(
      is_LF_suspect_case & is.na(res_rdt_combined) ~ "Not conducted", # make NA as explicitly Not conducted
      is_LF_suspect_case ~ res_rdt_combined,
      TRUE ~ NA # remove test results if case definition not met
    ),
    res_pcr_sce = case_when(
      is_LF_suspect_case & is.na(res_pcr_sce) ~ "Not conducted", # make NA as explicitly Not conducted
      is_LF_suspect_case | res_pcr_sce == "Positive" ~ res_pcr_sce,
      TRUE ~ NA # remove test results if case definition not met
    ),
    is_LF_suspect_case_and_malaria = is_LF_suspect_case & res_rdt_combined == "Positive" # update because is_LF_suspect_case was updated
  ) |> 
  mutate(across(all_of(names(scd_symptoms_f_logical)), 
                ~ if_else(is_LF_suspect_case, .x, NA))) |> 
  mutate(n_scd_symptoms = if_else(is_LF_suspect_case, n_scd_symptoms, NA)) |> 
  mutate(.by = aparticipant_id, n_sce = n(), n_sce = c(n_sce[1], rep(NA, n_sce[1]-1)), n_sce_cat = if_else(n_sce >= 3, "3 or more SCE", paste(as.character(n_sce), "SCE")), unique_pp = !duplicated(aparticipant_id))

label_symptoms <- purrr::imap(scd_symptoms_f_logical, ~ as.formula(paste(.y, "~", shQuote(.x)))) |> unname()

(
  gt_sce_all <- df_sce_all_edited |>
    arrange(redcap_repeat_instance) |>
    mutate(.by = aparticipant_id, sce_index = 1:n()) |>
    select(
      site,
      unique_pp,
      n_sce_cat,
      sex,
      age_group_5,
      ffever_two_nights,
      any_scd_symptom,
      fcontact_lassa_case_logical,
      is_LF_suspect_case,
      n_scd_symptoms,
      !!!names(sort(scd_symptoms_f_logical)),
      res_rdt_combined,
      res_pcr_sce
    ) |> 
    mutate(site = fct_drop(site)) %>%
    tbl_summary(
      by = site,
      missing = "no",
      type = list(sex ~ "dichotomous"),
      value = list(sex = "Female"),
      statistic = list(
        unique_pp ~ "{n}",
        n_sce_cat ~ "{n} ({p}%)",
        n_scd_symptoms ~ "{median} ({p25}, {p75})"
      ),
      digits = list(all_categorical() ~ c(0, 0), n_scd_symptoms = 0),
      # sort = list(fparticipant_referred ~ "frequency"),
      label = list(
        unique_pp ~ "Unique participants",
        n_sce_cat ~ "Participants with",
        sex ~ "Female",
        age_group_5 ~ "Age group",
        is_LF_suspect_case ~ "Meet LF suspect case definition",
        ffever_two_nights ~ "Fever for 2+ nights",
        any_scd_symptom ~ "Any additional symptoms to fever fever ≥48h",
        n_scd_symptoms ~ "Number of symptoms",
        fcontact_lassa_case_logical ~ "Contact with LF case",
        res_rdt_combined ~ "Malaria RDT",
        res_pcr_sce ~ "LASV RT-PCR"
      ) |> c(label_symptoms)
    ) %>%
    add_overall() %>%
    # gtsummary::modify_header(label ~ "**Scheduled visits**") |> 
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site specific cohorts**"
    ) |>
    # bold_labels() %>%
    # gtsummary::modify_table_body(dplyr::mutate_at, vars(starts_with("stat")), ~ ifelse(grepl("NA", .x), "-", .x)) %>%
    # modify_column_indent(columns = label, rows = variable %in% names(scd_symptoms_f_logical), double_indent = FALSE) |>
    modify_column_indent(columns = label, rows = variable %in% c("n_scd_symptoms", names(scd_symptoms_f_logical), "res_rdt_combined", "res_pcr_sce"), indent = 4) |>
    modify_column_indent(columns = label, rows = variable %in% c("res_rdt_combined", "res_pcr_sce") & row_type == "level", indent = 8) |>
    modify_caption("Summary of LF suspect case evaluations") |>
    modify_table_styling(
      columns = label,
      # rows = variable %in% c("n_sce_cat", "fcontact_lassa_case_logical", "is_LF_suspect_case", "res_rdt_combined", "res_pcr_sce"),
      footnote = "SCE: suspect case evaluation, LF: Lassa fever, RDT: rapid diagnostic test, LASV: Lassa virus, RT-PCR: reverse transcription polymerase chain reaction"
    ) 
)



saveRDS(gt_sce_all, path(dir_output, "gt_sce_all.rds"))
gt::gtsave(as_gt(gt_sce_all), path(dir_output, "gt_sce_all.html"))
gt::gtsave(as_gt(gt_sce_all), path(dir_output, "tab_sce_all.docx"))


## Missing data among LF SC ------------------------------------------------

label_symptoms <- purrr::imap(scd_symptoms_f, ~ as.formula(paste(.y, "~", shQuote(.x)))) |> unname()

(
  gt_lfsc_missing <- df_sce_all_edited |>
    filter(is_LF_suspect_case) |> 
    mutate(across(all_of(names(scd_symptoms_f)), 
                  ~ factor(.x, levels = c("No", "Yes", "Not applicable", "Don't know")) |> fct_drop())) |> 
    select(
      site,
      !!!names(sort(scd_symptoms_f)),
      res_rdt_combined,
      res_pcr_sce
    ) |> 
    mutate(site = fct_drop(site)) %>%
    tbl_summary(
      by = site,
      missing = "ifany",
      missing_stat = "{N_miss} ({p_miss}%)",
      missing_text = "Missing",
      label = list(
        res_rdt_combined ~ "Malaria RDT",
        res_pcr_sce ~ "LASV RT-PCR"
      ) |> c(label_symptoms)
    ) %>%
    add_overall() %>%
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3", "stat_4") ~ "**Site specific cohorts**"
    ) |>
    modify_caption("Summary of LF suspect case evaluations") |>
    modify_table_styling(
      columns = label,
      footnote = "SCE: suspect case evaluation, LF: Lassa fever, RDT: rapid diagnostic test, LASV: Lassa virus, RT-PCR: reverse transcription polymerase chain reaction"
    ) 
)

saveRDS(gt_lfsc_missing, path(dir_output, "gt_lfsc_missing.rds"))
gt::gtsave(as_gt(gt_lfsc_missing), path(dir_output, "gt_lfsc_missing.html"))
gt::gtsave(as_gt(gt_lfsc_missing), path(dir_output, "tab_lfsc_missing.docx"))


# Symptoms analysis -------------------------------------------------------

## Preprocess data ------------------------------------------------------------

# Lassa fever suspected case (SCE form)
df_lfsc_symptom_char_wide <- df_sce_all_edited |> 
  filter(is_LF_suspect_case) |> 
  rename(!!!rename_scd_symptoms_LF_contact_f) |> 
  select(site, aparticipant_id, date_sce, res_pcr_sce, res_rdt_combined, any_of(names(rename_scd_symptoms_LF_contact_f))) |> 
  left_join(df_age_sex, by = join_by(site, aparticipant_id)) |> 
  mutate(res_rdt_combined = res_rdt_combined |> recode("Invalid" = NA_character_, "Not conducted" = NA_character_))

df_lfsc_symptom_char_long <- df_lfsc_symptom_char_wide |> pivot_longer(cols = any_of(names(rename_scd_symptoms_LF_contact_f)),
                                                                       names_to = "symptom_name",
                                                                       values_to = "value_sce")

df_lfsc_symptom_logical_long <- df_lfsc_symptom_char_wide |> 
  YNDK_as_logical() |> 
  select(site, aparticipant_id, date_sce, res_pcr_sce, res_rdt_combined, any_of(names(scd_symptoms_LF_contact_logical))) |> 
  pivot_longer(-c(site, aparticipant_id, date_sce, res_pcr_sce, res_rdt_combined), names_to = "symptom_name") |> 
  left_join(df_age_sex, by = join_by(site, aparticipant_id))

# Lassa fever confirmed case (CC assessment form)
df_lfcc_symptom_char_wide <- df_confcase_all |>
  rename(!!!rename_scd_symptoms_LF_contact_g) |> 
  select(site, aparticipant_id, date_cca = gdate_of_admission, any_of(names(rename_scd_symptoms_LF_contact_g))) |> 
  left_join(df_age_sex, by = join_by(site, aparticipant_id))

df_lfcc_symptom_char_long <- df_lfcc_symptom_char_wide |> pivot_longer(cols = any_of(names(rename_scd_symptoms_LF_contact_g)),
                                                                       names_to = "symptom_name",
                                                                       values_to = "value_cca")


df_lfcc_symptom_logical_long <- df_lfcc_symptom_char_wide |> 
  YNDK_as_logical() |> 
  select(site, aparticipant_id, date_cca, any_of(names(scd_symptoms_LF_contact_logical))) |> 
  pivot_longer(-c(site, aparticipant_id, date_cca), names_to = "symptom_name") |> 
  left_join(df_age_sex, by = join_by(site, aparticipant_id))


## all LFSC ----------------------------------------------------------------

df_plot <- df_lfsc_symptom_logical_long |>
  summarize(.by = symptom_name, N = n(), n = sum(value, na.rm = TRUE), missing = sum(is.na(value))) |> 
  mutate(
    n_data = N-missing,
    p = n/n_data, 
    p_missing = missing/N,
    symptom_name_label = recode(symptom_name, !!!scd_symptoms_LF_contact_logical),
    # p_label = sprintf("%s%% (%s/%s)",round(100*p), n, n_data)
    p_label = if_else(p<0.01, sprintf("<1%% (n = %s)", n), sprintf("%s%%",round(100*p)))
  ) |>
  select(p, symptom_name_label, p_label)|> 
  mutate(symptom_name_label = fct_infreq(symptom_name_label, p))

label_order <- levels(df_plot$symptom_name_label)

(
plot_lfsc_symptom <- ggplot(df_plot, aes(x = symptom_name_label, y = 100*p)) +
  geom_col(fill = color_blue) +
  geom_text(aes(label = p_label), color = color_blue, nudge_y = 5, hjust = 0) +
  scale_y_continuous("Proportion of Lassa fever suspected cases (%)", limits = c(0, 100), breaks = seq(0,100,20)) + 
  scale_x_discrete("Symptom reported", limits = rev) +
  theme_light() +
  coord_flip() 
)

saveRDS(plot_lfsc_symptom, path(dir_output, "plot_lfsc_symptom.rds"))
ggsave(path(dir_output, "fig_lfsc_symptom.png"), width = 5, height = 6)

# dist number of symptoms

df_lfsc_n_symptom <- df_sce_all_edited |> filter(is_LF_suspect_case) |> count(n_scd_symptoms) |> mutate(p = n/sum(n))

(
plot_lfsc_n_symptom <- ggplot(df_lfsc_n_symptom, aes(x = n_scd_symptoms, y = p*100)) +
  geom_col(fill = color_blue) +
  scale_y_continuous("Proportion of Lassa fever suspected cases (%)") + 
  scale_x_continuous("Number of symptoms", breaks = 0:10) +
  theme_light()
)

saveRDS(plot_lfsc_n_symptom, path(dir_output, "plot_lfsc_n_symptom.rds"))
ggsave(path(dir_output, "fig_lfsc_n_symptom.png"), width = 4, height = 4)


## by PCR status --------------------------------------------------------------

### SCE form ----------------------------------------------------------------

# SCE symptoms in wide format for all PCR- LF SC
df_sce_lfsc_pcr_neg <- df_lfsc_symptom_char_wide |> filter(res_pcr_sce == "Negative") |> 
  mutate(status = "LF_neg")

# SCE symptoms in wide format for all PCR+ LF SC
df_sce_lfsc_pcr_pos <- df_lfsc_symptom_char_wide |> filter(
  res_pcr_sce == "Positive" |
    (aparticipant_id == "NGR-EDO-AFA-197-01" & date_sce == "2023-03-24") # SCE with inconclusive PCR but linked to CCA (1 day before)
  ) |> 
  mutate(status = "LF_pos")

df_data_symptom_comparison_sce <- bind_rows(df_sce_lfsc_pcr_neg, df_sce_lfsc_pcr_pos)

### SCE+CCA forms ----------------------------------------------------------------

# SCE symptoms, completed by CCA symptoms where not available, in wide format for all LF cases
df_sce_cca_lfsc_pcr_pos <- df_lfcc_symptom_char_long |> 
  left_join(df_lfsc_symptom_char_long |> filter(res_pcr_sce == "Positive"), by = join_by(site, aparticipant_id, age, age_group_2, age_group_3, age_group_4, age_group_5, sex, symptom_name)) |> 
  mutate(
    value = coalesce(value_sce, value_cca)
    ) |> 
  select(-value_sce, -value_cca) |> 
  pivot_wider(names_from = "symptom_name", values_from = "value") |>
  mutate(status = "LF_pos")

df_data_symptom_comparison_sce_cca <- bind_rows(df_sce_lfsc_pcr_neg, df_sce_cca_lfsc_pcr_pos)

### CCA form ----------------------------------------------------------------

# CCA symptoms in wide format for all LF cases
df_cca_lfsc_pcr_pos <- df_lfcc_symptom_char_wide |>
  mutate(status = "LF_pos")

df_data_symptom_comparison_cca <- bind_rows(df_sce_lfsc_pcr_neg, df_cca_lfsc_pcr_pos)


### Plot & save --------------------------------------------------------------------



p_sce <- plot_symptom_comparison(df_data_symptom_comparison_sce, scd_symptoms_LF_contact, scd_symptoms_LF_contact_logical)
ggsave(path(dir_output, "fig_sce_symptom_compare_sce.png"), width = 4, height = 6)

p_n_sce <- plot_n_symptom_comparison(df_data_symptom_comparison_sce, scd_symptoms_LF_contact, scd_symptoms_logical)
ggsave(path(dir_output, "fig_sce_n_symptom_compare_sce.png"), width = 3, height = 3)


## Combine symptom plot --------------------------------------------------------

# all SCE
p_lfsc_combined <- ggdraw()+
  draw_plot(plot_lfsc_symptom) +
  draw_plot(plot_lfsc_n_symptom, scale = 0.5, width = 0.7, x = 0.45, y = -0.17)

ggsave(path(dir_output, "fig_lfsc_symptom_combined_sce.png"), width = 6, height = 9)
saveRDS(p_lfsc_combined, path(dir_output, "fig_lfsc_symptom_combined_sce.rds"))

# by PCR status
p_lfsc_pcr_combined <- ggdraw()+
  draw_plot(p_sce) +
  draw_plot(p_n_sce, scale = 0.5, width = 0.7, x = 0.45, y = -0.17)

ggsave(path(dir_output, "fig_lfsc_pcr_symptom_combined_sce.png"), width = 6, height = 9)
saveRDS(p_lfsc_pcr_combined, path(dir_output, "fig_lfsc_pcr_symptom_combined_sce.rds"))


## Analysis dataset -----------------------------------------------------------------

variable_analysis_symptoms_pcr <- c(sort(scd_symptoms_LF_contact), site = "Site", sex = "Sex", age_group_2 = "Age", res_rdt_combined = "Malaria RDT") #, n_scd_symptoms = "Number of symptoms")



### SCE form, explicit missing  -------------------------------------------

df_data_symptom_sce_with_missing <- df_data_symptom_comparison_sce |> prepare_symptom_analysis(names(scd_symptoms_LF_contact), names(variable_analysis_symptoms_pcr))
tab_symptom_by_pcr(df_data_symptom_sce_with_missing, variable_analysis_symptoms_pcr, add_p_value = TRUE)

tab_symptom_missing <- tab_symptom_by_pcr(df_data_symptom_sce_with_missing, variable_analysis_symptoms_pcr, add_p_value = FALSE) |>
  modify_header(label = "**Variable**", stat_1 = "**LASV-RT-PCR negative**, N = {n}", stat_2 = "**LASV-RT-PCR positive**, N = {n}")

saveRDS(tab_symptom_missing, path(dir_output, "gt_symptom_missing.rds"))
gt::gtsave(as_gt(tab_symptom_missing), path(dir_output, "gt_symptom_missing.html"))
gt::gtsave(as_gt(tab_symptom_missing), path(dir_output, "tab_symptom_missing.docx"))


### SCE form, complete data -------------------------------------------

# SCE, complete data only (including not applicable for spontaneous abortion, and don't know for Contact with LF case)
df_data_symptom_sce_complete <- df_data_symptom_comparison_sce |> prepare_symptom_analysis(names(scd_symptoms_LF_contact), names(variable_analysis_symptoms_pcr), dontknow_as_na = TRUE) |> na.omit()
tab_symptom_by_pcr(df_data_symptom_sce_complete, variable_analysis_symptoms_pcr, add_p_value = TRUE)
# In this one we loose 1 LF+ patient who had missing acute deafness but all other symptoms.
# No other LF+ reported acute deafness (ie. it's a zero event variable)


### SCE form, no zero & complete  -------------------------------------------
# 1/ transform don't know as NA
# 2/ remove symptom with zero LF+
# 3/ filter complete data
df_data_symptom_sce_with_na <- df_data_symptom_comparison_sce |> prepare_symptom_analysis(names(scd_symptoms_LF_contact), names(variable_analysis_symptoms_pcr), dontknow_as_na = TRUE)
remove_variable <- remove_variable_zero_event(df_data_symptom_sce_with_na, names(scd_symptoms_LF_contact_RDT))
scd_symptoms_LF_contact_RDT_zero <- scd_symptoms_LF_contact_RDT[remove_variable]
scd_symptoms_LF_contact_RDT_nozero <- scd_symptoms_LF_contact_RDT[!names(scd_symptoms_LF_contact_RDT) %in% remove_variable]  
df_data_symptom_sce_nozero_complete <- df_data_symptom_sce_with_na |> select(!any_of(remove_variable)) |> na.omit()

tab_symptom_by_pcr(df_data_symptom_sce_nozero_complete, scd_symptoms_LF_contact_RDT_nozero, add_p_value = TRUE)






## Logistic regression -----------------------------------------------


tab_logistic_symptoms_pcr <- get_tab_logistic(
  df_data = df_data_symptom_sce_nozero_complete,
  variable = scd_symptoms_LF_contact_RDT_nozero,
  adjustment = NULL,
  confounder = c(site = "Site", age_group_2 = "Age group", sex = "Sex"),
  random = "aparticipant_id",
  outcome = "outcome",
  outcome_label = c('0' = "LASV-RT-PCR negative", '1' = "LASV-RT-PCR positive"),
  use_glm = USE_GLM,
  event_label = "**Suspected cases of Lassa fever**",
  run_only_mv = TRUE
)

# tab_logistic_symptoms_pcr$tab_event_aor

saveRDS(tab_logistic_symptoms_pcr, path(dir_output, "model_logistic_symptoms_pcr.rds"))
gt::gtsave(as_gt(tab_logistic_symptoms_pcr$tab_event_aor), path(dir_output, "gt_logistic_symptoms_pcr.html"))
gt::gtsave(as_gt(tab_logistic_symptoms_pcr$tab_event_aor), path(dir_output, "tab_logistic_symptoms_pcr.docx"))

# for appendix  
# tab_logistic_symptoms_pcr$df_mv

# LF cases ----------------------------------------------------------------

df_sections <- tibble(
  variable = c("comorbidities", "treatment", "SNHL"),
  var_type = NA,
  var_label = variable,
  row_type = "label",
  label = c("Comorbidities", "Treatment", "Sensorineural hearing loss (SNHL)"),
  stat_0 = NA,
  stat_1 = NA,
  stat_2 = NA,
  stat_3 = NA
)

variable_order <- c(
  "sex",
  "age_group_5",
  "fparticipant_referred",
  "unique_hh",
  "n_cases_per_hh",
  "attack_rate_per_hh",
  "bhad_lassa_fever",
  "gcontact_lassa_case",
  "comorbidities",
  "actuce_kidney_disease",
  "gchronic_cardiova",
  "gchronic_kidney_disease",
  "gchronic_liver_disease",
  "gchronic_neurologic_co",
  "gdiabetes",
  "gunder_nutrition",
  "ghiv_immuonosu",
  "gsickle_cell_disease",
  "res_rdt_combined",
  "gparticipant_pregnant",
  "pregnancy_outcome",
  "dur_onset_admission",
  "dur_hosp",
  "treatment",
  "iantibacterial",              
  "iantimalarial",               
  "iblood_transfusion", 
  "iinvasive_mech_venti", 
  "iiv_fluid_therapy",           
  "ioxygen_therapy",    
  "irenal_replace_therapy",      
  "iribavirin",
  "ivasopressorsinotropes",      
  "joutcome_at_discharge",
  "SNHL",
  "snhl_res_conf_yn",
  "snhl_res_4m_yn",
  "snhl_4m_cat"
)


comorbidities_var <- c(
  "gdiabetes",
  "gchronic_cardiova",
  "gchronic_kidney_disease",
  "actuce_kidney_disease", 
  "gchronic_liver_disease",
  "gchronic_neurologic_co",
  "ghiv_immuonosu",
  "gsickle_cell_disease",
  "gunder_nutrition"
)


treatment_var <- c(
 "iribavirin",
 "iantibacterial",              
 "iantimalarial",               
 "iblood_transfusion",          
 "irenal_replace_therapy",      
 "iiv_fluid_therapy",           
 "ioxygen_therapy",             
 "iinvasive_mech_venti",        
 "ivasopressorsinotropes"
)

df_confcase_all_edited <- df_confcase_all |>
  mutate(
    .by = hh_id,
    n_cases_per_hh = n(),
    n_cases_per_hh = c(n_cases_per_hh[1], rep(NA, n_cases_per_hh[1] - 1)),
    attack_rate_per_hh = n_cases_per_hh/n_members,
    # n_cases_per_hh = case_when(
    #   n_cases_per_hh > 1 ~ paste(n_cases_per_hh, "cases"),
    #   n_cases_per_hh == 1 ~ paste(n_cases_per_hh, "case"),
    #   TRUE ~ NA_character_
    # ),
    unique_hh = !duplicated(hh_id),
    site = fct_drop(site, only = "Sierra Leone")
  ) |>
  mutate(
    # bhad_lassa_fever = as.logical(bhad_lassa_fever),
    snhl_res_conf_yn = (gright_ear_snhl == "Present" | gleft_ear_snhl == "Present"),
    snhl_res_4m_yn = (kright_ear_snhl == "Present" | kleft_ear_snhl == "Present"),
    snhl_4m_cat = case_when(
      !snhl_res_conf_yn & !snhl_res_4m_yn ~ "No SNHL",
      snhl_res_conf_yn & snhl_res_4m_yn ~ "Persistent SNHL",
      !snhl_res_conf_yn & snhl_res_4m_yn ~ "Delayed SNHL",
      snhl_res_conf_yn & !snhl_res_4m_yn ~ "Resolved SNHL",
      TRUE ~ NA_character_
    ),
    gparticipant_pregnant = case_when(
      gparticipant_pregnant | gspontaneous_abortion == "Yes" ~ "Yes",
      gspontaneous_abortion == "Not applicable" ~ gspontaneous_abortion,
      !gparticipant_pregnant ~ "No",
      TRUE ~ NA_character_
      ),
    across(c(gparticipant_pregnant, gchronic_kidney_disease, ghiv_immuonosu, gunder_nutrition, gcontact_lassa_case), yndk_as_logical),
    res_rdt_combined = if_else(res_rdt_combined == "Positive", TRUE, FALSE),
    actuce_kidney_disease = if_else(!is.na(gother_comorbi_spec) & gother_comorbi_spec == "Acute Kidney disease", TRUE, FALSE), 
    pregnancy_outcome = case_when(
      gspontaneous_abortion == "Yes" ~ "Spontaneous abortion",
      aparticipant_id == "NGR-EDO-EGU-014-06" ~ "Live birth (Caesarean section)",
      TRUE ~ NA_character_
    ),
    joutcome_at_discharge = recode(joutcome_at_discharge, "Discharged WITH sequelae" = "Recovered with sequelae")
  ) 

if(0){
  ggplot(df_confcase_all_edited, aes(x = dur_onset_admission)) + geom_histogram()
  ggplot(df_confcase_all_edited, aes(x = dur_hosp)) + geom_histogram()
  x <- shapiro.test(as.numeric(df_confcase_all_edited$dur_onset_admission))
  shapiro.test(as.numeric(df_confcase_all_edited$dur_hosp))
  df_demo_pp |> summarize(.by = site, shapiro.test(as.numeric(age)[1:5000])$p.value)
  shapiro.test(as.numeric(df_demo_hh$hh_size))
  
}

indent_labels <- df_confcase_all_edited |> filter(!is.na(snhl_4m_cat)) |> distinct(snhl_4m_cat) |> pull(snhl_4m_cat)

(
  gt_conf_cases <- df_confcase_all_edited |>
    mutate(
      dur_onset_admission = as.numeric(dur_onset_admission),
      dur_hosp = as.numeric(dur_hosp)
    ) |> 
    select(
      site,
      sex,
      age_group_5,
      fparticipant_referred,
      unique_hh,
      n_cases_per_hh,
      attack_rate_per_hh,
      # bhad_lassa_fever, # n = 0/39
      gcontact_lassa_case,
      # actuce_kidney_disease, # AKD is not a comorbidity
      gchronic_cardiova,
      # gchronic_kidney_disease, # n = 0/38
      gchronic_liver_disease,
      # gchronic_neurologic_co, # n = 0/39
      gdiabetes,
      gunder_nutrition,
      # ghiv_immuonosu, # n = 0/38
      # gsickle_cell_disease, # n = 0/39
      res_rdt_combined,
      gparticipant_pregnant,
      pregnancy_outcome,
      dur_onset_admission,
      dur_hosp,
      iantibacterial,
      iantimalarial,
      iblood_transfusion,
      # iinvasive_mech_venti, # n = 0/25
      iiv_fluid_therapy,
      ioxygen_therapy,
      irenal_replace_therapy,
      iribavirin,
      # ivasopressorsinotropes,  # n = 0/25
      joutcome_at_discharge,
      snhl_res_conf_yn,
      # snhl_res_conf,
      # snhl_res_fourmonth,
      snhl_res_4m_yn,
      snhl_4m_cat
    ) |>
    tbl_summary(
      by = site,
      missing = "no",
      type = list(sex ~ "dichotomous"),
      value = list(sex ~ "Female"),
      statistic = list(
        # age ~ "{median} [{p25} - {p75}]",
        # time_since_enrollment ~ "{median} [{p25} - {p75}]"
        unique_hh ~ "{n}",
        gcontact_lassa_case ~ "{n}/{N} ({p}%)",
        gchronic_liver_disease ~ "{n}/{N} ({p}%)",
        # gchronic_kidney_disease ~ "{n}/{N} ({p}%)",
        # ghiv_immuonosu ~ "{n}/{N} ({p}%)",
        gunder_nutrition ~ "{n}/{N} ({p}%)",
        gparticipant_pregnant ~ "{n}/{N} ({p}%)",
        pregnancy_outcome ~ "{n}/{N} ({p}%)",
        # irenal_replace_therapy ~ "{n}/{N} ({p}%)",
        # iinvasive_mech_venti ~ "{n}/{N} ({p}%)",
        res_rdt_combined ~ "{n}/{N} ({p}%)",
        snhl_res_conf_yn ~ "{n}/{N} ({p}%)",
        snhl_res_4m_yn ~ "{n}/{N} ({p}%)",
        snhl_4m_cat ~ "{n}/{N} ({p}%)"
      ),
      digits = list(all_categorical() ~ c(0, 0)),
      sort = list(snhl_4m_cat ~ "frequency", joutcome_at_discharge ~ "frequency"),
      label = list(
        unique_hh ~ "Households",
        n_cases_per_hh ~ "Number of LF cases in household",
        attack_rate_per_hh ~ "Proportion of LF cases in household",
        sex ~ "Female",
        age_group_5 ~ "Age group (years)",
        fparticipant_referred ~ "Case detection",
        # bhad_lassa_fever ~ "Self-reported history of Lassa fever disease before Enable",
        gcontact_lassa_case ~ "Recent contact with LF case",
        gdiabetes ~ "Diabetes",
        gchronic_cardiova ~ "Chronic cardiovascular disorder",
        # gchronic_kidney_disease ~ "Chronic kidney disease",
        # actuce_kidney_disease ~ "Acute kidney disease",
        gchronic_liver_disease ~ "Chronic liver disease",
        # gchronic_neurologic_co ~ "Chronic neurologic condition",
        # ghiv_immuonosu ~ "HIV/Immuonosuppresive disorder",
        # gsickle_cell_disease ~ "Sickle cell disease or haemoglobinopathy",
        res_rdt_combined = "Malaria positive by RDT",
        gunder_nutrition ~ "Malnutrition",
        gparticipant_pregnant ~ "Pregnancy in WCBA",
        pregnancy_outcome ~ "Pregnancy outcome",
        dur_onset_admission ~ "Onset to admission delay (days)",
        dur_hosp ~ "Length of hospitalisation (days)",
        iribavirin ~ "Ribavirin",
        iantibacterial ~ "Antibiotic",
        iantimalarial ~ "Antimalarial",
        iblood_transfusion ~ "Blood transfusion",
        irenal_replace_therapy ~ "Renal replacement therapy",
        iiv_fluid_therapy ~ "Intravenous fluid therapy",
        ioxygen_therapy ~ "Oxygen therapy",
        # iinvasive_mech_venti ~ "Invasive mechanical ventilation",
        # ivasopressorsinotropes ~ "Vasopressors",
        joutcome_at_discharge ~ "Outcome",
        snhl_res_conf_yn ~ "At discharge",
        #snhl_res_conf,
        #snhl_res_fourmonth,
        snhl_res_4m_yn ~ "4 months post-discharge",
        snhl_4m_cat ~ "Change from discharge to 4 months post-discharge"
      )
    ) |>
    add_overall() |>
    modify_spanning_header(
      c("stat_1", "stat_2", "stat_3") ~ "**Site specific cohorts**"
    ) |>
    # bold_labels() %>%
    gtsummary::modify_table_body(dplyr::mutate_at, vars(starts_with("stat")), ~ ifelse(grepl("NA", .x), "NR", .x)) %>%
    gtsummary::modify_table_body( ~ .x |>
                                    rbind(df_sections) |>
                                    # specify the position you want these in
                                    arrange(factor(variable, levels = variable_order))) |>
    modify_column_indent(
      columns = label,
      rows = variable %in% c(
        comorbidities_var,
        treatment_var,
        "snhl_res_conf_yn",
        "snhl_res_4m_yn"
      ),
      indent = 4
    ) |>
    modify_column_indent(
      columns = label,
      rows = (variable %in% "snhl_4m_cat" &
                row_type == "label"),
      indent = 4
    ) |>
    modify_column_indent(
      columns = label,
      rows = (variable %in% "snhl_4m_cat" &
                row_type == "level"),
      indent = 8
    ) |>
    modify_caption(
      "Summary of LF confirmed cases. Variables with missing data are indicated by explicit denominators."
    ) |>
    modify_table_styling(columns = label, # rows = variable %in% c("n_sce_cat", "fcontact_lassa_case_logical", "is_LF_suspect_case", "res_rdt_combined", "res_pcr_sce"),
                         footnote = "LF: Lassa fever, RDT: rapid diagnostic test, WCBA: women of child-bearing age, SNHL: sensorineural hearing loss, NR: not reported")
)

saveRDS(gt_conf_cases, path(dir_output, "gt_conf_cases.rds"))
gt::gtsave(as_gt(gt_conf_cases), path(dir_output, "gt_conf_cases.html"))
gt::gtsave(as_gt(gt_conf_cases), path(dir_output, "tab_conf_cases.docx"))


# Incidence ---------------------------------------------------------------

## Incidence by site -------------------------------------------------------



### Prepare data LFSC -------------------------------------------------------

#### Malaria positivity --------------------------------------------------

df_lfsc_rdt <- df_sce_all_edited |>
  filter(is_LF_suspect_case, site_short %in% SITE_TO_KEEP) |>
  add_site_overall()

# By site only
df_lfsc_rdt_pos_site <- calculate_rdt_positivity(df_lfsc_rdt, group_vars = "site")

# By site & age
df_lfsc_rdt_pos_site_age <- calculate_rdt_positivity(
  df_lfsc_rdt, 
  group_vars = c("site", "age_group_5")
)

# By site & sex
df_lfsc_rdt_pos_site_sex <- calculate_rdt_positivity(
  df_lfsc_rdt, 
  group_vars = c("site", "sex")
)


#### LFSC incidence ----------------------------------------------------------

df_overall_fu_time_pp <- df_study_termination |> 
  filter(site_short %in% SITE_TO_KEEP) |> 
  mutate(
    date_exit = if_else(study_termination_reason == "Death", date_of_study_termination, date_last_seen) # for date of death is used as date of study termination
  ) |> select(aparticipant_id, date_of_initial_visit, date_exit) |> 
  mutate(
    fu_time_day = as.numeric(date_exit - date_of_initial_visit),
    fu_time_y = fu_time_day / YEAR_IN_DAYS,
    event_number = 1,
    event = 0
  ) |> filter(fu_time_day > 0) # 1 pp in Sierra Leone was never seen after enrollment, we remove it to avoid Inf in offset

df_lfsc_episode_dates <- df_sce_all_edited |> 
  filter(is_LF_suspect_case, site_short %in% SITE_TO_KEEP) |> 
  select(aparticipant_id, date_sce) |> 
  left_join(df_overall_fu_time_pp |> select(aparticipant_id, date_of_initial_visit, date_exit), by = join_by(aparticipant_id))

df_lfsc_episode_fu_time_pp <- calculate_episode_fu_time(df_lfsc_episode_dates, year_in_days = YEAR_IN_DAYS)  

df_lfsc_no_episode_fu_time_pp <- df_overall_fu_time_pp |> 
  anti_join(df_lfsc_episode_fu_time_pp, by = join_by(aparticipant_id))

df_lfsc_fu_time_pp <- bind_rows(df_lfsc_episode_fu_time_pp, df_lfsc_no_episode_fu_time_pp) |> 
  left_join(df_age_sex, by = join_by(aparticipant_id)) |> 
  arrange(site, aparticipant_id, event_number) |> 
  add_site_overall()

# by site
df_lfsc_inc_site <- df_lfsc_fu_time_pp |> calculate_stratified_rates("site") |> left_join(df_lfsc_rdt_pos_site, by = "site")

# by site & age
df_lfsc_inc_site_age <- df_lfsc_fu_time_pp |> calculate_stratified_rates(c("site", "age_group_5")) |> left_join(df_lfsc_rdt_pos_site_age, by = c("site", "age_group_5"))

# by site & sex
df_lfsc_inc_site_sex <- df_lfsc_fu_time_pp |> calculate_stratified_rates(c("site", "sex")) |> left_join(df_lfsc_rdt_pos_site_sex, by = c("site", "sex"))

### Prepare data LFCC ----------------------------------------------------------

#### Malaria positivity --------------------------------------------------

df_lfcc_rdt <- df_confcase_all |>
  filter(site_short %in% SITE_TO_KEEP, res_rdt_combined %in% c("Positive", "Negative")) |>
  add_site_overall()

# By site only
df_lfcc_rdt_pos_site <- calculate_rdt_positivity(df_lfcc_rdt, group_vars = "site")

# By site & age
df_lfcc_rdt_pos_site_age <- calculate_rdt_positivity(
  df_lfcc_rdt, 
  group_vars = c("site", "age_group_5")
)

# By site & sex
df_lfcc_rdt_pos_site_sex <- calculate_rdt_positivity(
  df_lfcc_rdt, 
  group_vars = c("site", "sex")
  )

#### LFCC incidence ----------------------------------------------------------


df_lfcc_fu_time_pp <- df_conf_case_incid |>
  filter(site_short %in% SITE_TO_KEEP, fu_time_y > 0) |>  # 1 case in SLE was never seen after enrollment, we remove it to avoid Inf in offset
  rename(sex = ahouseh_member_gender) |> 
  add_site_overall()

# by site
df_lfcc_inc_site <- df_lfcc_fu_time_pp |> calculate_stratified_rates(
  strata_vars = "site",
  id_col = "aparticipant_id",
  cluster_col = "hh_id",
  event_col = "confcase"
) |> arrange(desc(n_events)) |> 
  left_join(df_lfcc_rdt_pos_site, by = c("site"))


# by site & age
df_lfcc_inc_site_age <- df_lfcc_fu_time_pp |> 
  calculate_stratified_rates(strata_vars = c("site", "age_group_5"), id_col = "aparticipant_id", cluster_col = "hh_id", event_col = "confcase") |> 
  arrange(desc(n_events)) |> 
  left_join(df_lfcc_rdt_pos_site_age, by = c("site", "age_group_5")) |> 
  replace_na(list(n_rdt_tested = 0, n_rdt_positive = 0))
  
# by site & sex
df_lfcc_inc_site_sex <- df_lfcc_fu_time_pp |> 
  calculate_stratified_rates(strata_vars = c("site", "sex"), id_col = "aparticipant_id", cluster_col = "hh_id", event_col = "confcase") |> 
  arrange(desc(n_events)) |> 
  left_join(df_lfcc_rdt_pos_site_sex, by = c("site", "sex")) |> 
  replace_na(list(n_rdt_tested = 0, n_rdt_positive = 0))

# sensitivity analysis: remove last 6 months FU in Nigeria

df_lfcc_fu_time_pp_sa <- df_conf_case_incid |>
  filter(site_short %in% SITE_TO_KEEP, fu_time_y > 0) |>  # 1 case in SLE was never seen after enrollment, we remove it to avoid Inf in offset
  mutate(
    fu_time_y = if_else(site == "Nigeria-Edo", pmin(fu_time_y, 2), fu_time_y),
    confcase = if_else(
      site == "Nigeria-Edo" &
        confcase &
        gdate_of_admission > as.Date("2023-01-01"),
      FALSE,
      confcase
    )
  ) |>
  rename(sex = ahouseh_member_gender) |>
  add_site_overall()

df_lfcc_inc_site_sa <- df_lfcc_fu_time_pp_sa |> calculate_stratified_rates(
  strata_vars = "site",
  id_col = "aparticipant_id",
  cluster_col = "hh_id",
  event_col = "confcase"
) |> arrange(desc(n_events)) |> 
  left_join(df_lfcc_rdt_pos_site, by = c("site"))

## Incidence over time ---------------------------------------------------------------

### LFSC  ---------------------------------------

df_lfsc_events <- df_sce_all_edited |>
  filter(is_LF_suspect_case, site_short %in% SITE_TO_KEEP) |>
  mutate(
    year_month = format(date_sce, "%Y-%m"),
    calendar_month = month(date_sce, label = TRUE, abbr = TRUE),
    calendar_year = year(date_sce)
  )

# calculate res_rdt_combined positivity by month
df_lfsc_rdt_pos_month <- df_lfsc_events |> add_site_overall() |> 
  calculate_rdt_positivity(group_vars = c("site", "calendar_month"))

# calculate fu time
df_wide <- df_overall_fu_time_pp
df_events <- df_lfsc_events |> select(aparticipant_id, date_sce)

df_lfsc_fu_time_month <- calculate_fu_time_by_month(
  wide_data = df_wide,
  long_data = df_events,
  id_col = "aparticipant_id",
  entry_col = "date_of_initial_visit",
  exit_col = "date_exit",
  event_date_col = "date_sce",
  year_in_days = YEAR_IN_DAYS
) 

df_lfsc_fu_time_pp_month <- df_lfsc_fu_time_month |> left_join(df_age_sex, by = join_by(aparticipant_id))

# keep the 4 passive FU in January 2023, when active FU was stopped waiting for ethics approval
pid_nga_keep_jan23 <- df_lfsc_fu_time_pp_month |> filter(site == "Nigeria-Edo", year_month == "2023-01", event == 1) |> pull(aparticipant_id)

df_lfsc_fu_time_pp_month_corrected <- df_lfsc_fu_time_pp_month |> filter(!(site == "Nigeria-Edo" & year_month == "2023-01" & !aparticipant_id %in% pid_nga_keep_jan23))

df_lfsc_fu_time_pp_month_corrected_add_overall <- df_lfsc_fu_time_pp_month_corrected |> add_site_overall()

df_lfsc_inc_month <- df_lfsc_fu_time_pp_month_corrected_add_overall |> 
  calculate_stratified_rates(c("site", "calendar_month")) |> 
  left_join(df_lfsc_rdt_pos_month, by = join_by(site, calendar_month))
  

# scaling_fct <- 100/(max(df_lfsc_inc_month$inc_lfsc__max)*1000)
# 
# ggplot(df_lfsc_inc_month, aes(x = month)) +
#   geom_col(aes(y = inc_lfsc__mean*1000)) +
#   geom_linerange(aes(ymin = inc_lfsc__min*1000, ymax = inc_lfsc__max*1000)) +
#   geom_line(aes(y = p_rdt_positive*100/scaling_fct, group = 1)) +
#   scale_y_continuous(sec.axis = sec_axis(~.*scaling_fct, name = "RDT positivity (%)")) +
# theme_light()


### LFCC  -------------------------------------------------------

df_lfcc_events <- df_confcase_all |> 
  filter(site_short %in% SITE_TO_KEEP) |> 
  mutate(
    date_lfcc = coalesce(ulasv_rt_pcr_status_date_sce, gdate_of_admission),
    year_month = format(date_lfcc, "%Y-%m"),
    calendar_month = month(date_lfcc, label = TRUE, abbr = TRUE),
    calendar_year = year(date_lfcc)
    )

# calculate res_rdt_combined positivity by month
df_lfcc_rdt_pos_month <- df_lfcc_events |> add_site_overall() |> 
  calculate_rdt_positivity(group_vars = c("site", "calendar_month"))


# calculate fu time
df_wide <- df_overall_fu_time_pp
df_events <- df_lfcc_events |> select(aparticipant_id, date_lfcc)

df_lfcc_fu_time_month <- calculate_fu_time_by_month(
  wide_data = df_wide,
  long_data = df_events,
  id_col = "aparticipant_id",
  entry_col = "date_of_initial_visit",
  exit_col = "date_exit",
  event_date_col = "date_lfcc",
  year_in_days = YEAR_IN_DAYS
) 

df_lfcc_fu_time_pp_month <- df_lfcc_fu_time_month |> left_join(df_age_sex, by = join_by(aparticipant_id)) |> 
  left_join(df_study_termination |> select(aparticipant_id, hh_id), by = join_by(aparticipant_id))

# we don't remove NGA Jan23 here because there was one case reported during that period (passively).
df_lfsc_fu_time_pp_month_add_overall <- df_lfcc_fu_time_pp_month |> add_site_overall()

df_lfcc_inc_month <- df_lfsc_fu_time_pp_month_add_overall |> 
  calculate_stratified_rates(strata_vars = c("site", "calendar_month"), id_col = "aparticipant_id", cluster_col = "hh_id") |> 
  left_join(df_lfcc_rdt_pos_month, by = join_by(site, calendar_month))


### Plot --------------------------------------------------------

df_inc_month_combined <- df_lfsc_inc_month|> mutate(label = "lfsc") |>
  bind_rows(df_lfcc_inc_month |> mutate(label = "lfcc")) |> 
  filter(site == "Overall") |> 
  mutate(
    p_rdt_positive = 100*p_rdt_positive,
    label = label |> fct(levels = c("lfsc", "lfcc")) |> recode(lfsc = "LF suspected cases", lfcc = "LF confirmed cases"),
  )


# LFSC with malaria RDT positivity
scaling_fct_lfsc <- 100/max(df_lfsc_inc_month |> filter(site == "Overall") |> pull(incidence_rate))
(
  p_inc_lfsc_month <- df_inc_month_combined |> filter(label == "LF suspected cases") |> 
    ggplot(aes(x = calendar_month, fill = site)) +
    # facet_wrap( ~ label, ncol = 1, scales = "free_y") +
    geom_col(aes(y = incidence_rate)) +
    geom_linerange(aes(ymin = ci_lower, ymax = ci_upper)) +
    geom_line(aes(y = p_rdt_positive/scaling_fct_lfsc, group = 1), linetype = "dashed") +
    scale_fill_brewer(
      "Site",
      palette = "Dark2",
      limits = c("Benin", "Liberia", "Nigeria-Edo", "Overall")
    ) +
    scale_y_continuous("Monthly incidence of\nLF suspected cases\n(per 1000 person-years)", sec.axis = sec_axis(~.*scaling_fct_lfsc, name = "Malaria RDT positivity (%)", breaks = seq(0, 100, 20))) +
    scale_x_discrete("Month") +
    theme_light() +
    theme(legend.position = "none")
)


# LFCC (without malaria RDT positivity)
scaling_fct_lfcc <- 100/max(df_lfcc_inc_month$incidence_rate)
(
  p_inc_lfcc_month <- df_inc_month_combined |> filter(label == "LF confirmed cases") |> 
    ggplot(aes(x = calendar_month, fill = site)) +
    # facet_wrap( ~ label, ncol = 1, scales = "free_y") +
    geom_col(aes(y = incidence_rate)) +
    geom_linerange(aes(ymin = ci_lower, ymax = ci_upper)) +
    # geom_line(aes(y = p/scaling_fct_lfcc, group = 1)) +
    scale_fill_brewer(
      "Site",
      palette = "Dark2",
      limits = c("Benin", "Liberia", "Nigeria-Edo", "Overall")
    ) +
    # scale_y_continuous("Incidence (per 1000 person-months)", sec.axis = sec_axis(~.*scaling_fct_lfcc, name = "Malaria RDT positivity (%)")) +
    scale_y_continuous("Monthly incidence of\nLF confirmed cases\n(per 1000 person-years)", breaks = 0:6) +
    scale_x_discrete("Month") +
    theme_light() +
    theme(legend.position = "none")
)

## LF confirmed cases by month and site
df_plot_lf_cases <- df_lfcc_inc_month |> 
  filter(site != "Overall") |> 
  mutate(
    label = "LF confirmed cases"
  )
  
(
  p_cases_month <- ggplot(df_plot_lf_cases, aes(x = calendar_month, y = n_events, fill = site)) +
    # facet_wrap( ~ label, ncol = 1, scales = "free_y") +
    geom_col() + 
    scale_fill_brewer("Site", palette = "Dark2", limits = c("Benin", "Liberia", "Nigeria-Edo", "Overall")) +
    scale_y_continuous("\nMonthly\nLF confirmed cases") +
    scale_x_discrete("Month") +
    theme_light() +
    theme(legend.position = "none")
)

# Combined incidence --------------------------------------------------------

## Prepare data ---------------------------------------------------------
df_lfsc_inc <- bind_rows(
  df_lfsc_inc_site |> mutate(event = "lfsc", variable = "site", level = site),
  df_lfsc_inc_site_age |> mutate(event = "lfsc", variable = "age_group") |> rename(level = age_group_5),
  df_lfsc_inc_site_sex |> mutate(event = "lfsc", variable = "sex") |> rename(level = sex),
  df_lfsc_inc_month |> mutate(event = "lfsc", variable = "month", calendar_month = factor(calendar_month, levels = levels(calendar_month), ordered = FALSE)) |> rename(level = calendar_month))

df_lfcc_inc <- bind_rows(
  df_lfcc_inc_site |> mutate(event = "lfcc", variable = "site", level = site),
  df_lfcc_inc_site_age |> mutate(event = "lfcc", variable = "age_group") |> rename(level = age_group_5),
  df_lfcc_inc_site_sex |> mutate(event = "lfcc", variable = "sex") |> rename(level = sex),
  df_lfcc_inc_month |> mutate(event = "lfcc", variable = "month", calendar_month = factor(calendar_month, levels = levels(calendar_month), ordered = FALSE)) |> rename(level = calendar_month))

## Plot --------------------------------------------------------------------

all_levels <- c("Overall", df_confcase_all$site |> levels(), df_confcase_all$sex |> levels(), df_confcase_all$age_group_5 |> levels())

df_inc_plot <- df_lfsc_inc |> bind_rows(df_lfcc_inc) |> 
  filter(
    ((variable == "site") | (variable != "site" & site == "Overall")) & variable != "month",
         ) |> 
  mutate(
    event = event |> fct(levels = c("lfsc", "lfcc")) |> recode(lfsc = "LF suspected cases", lfcc = "LF confirmed cases"),
    variable = variable |> fct(levels = c("site", "age_group", "sex")) |> recode(site = "Site", age_group = "Age group", sex = "Sex")
    # level = level |> fct(levels = all_levels)
    )

scaling_fct_cat <- 100/max(df_inc_plot$ci_upper)

(
  p_lfsc_inc_cat <- df_inc_plot |> filter(event == "LF suspected cases") |> ggplot(aes(
    x = level,
    ymin = ci_lower,
    ymax = ci_upper,
    fill = site
  )) +
    facet_grid(. ~ variable, scales = "free_x", space = "free_x") +
    geom_col(aes(y = incidence_rate)) +
    # geom_line(aes(y = 100*p_rdt_positive/scaling_fct_cat, group = 1), linetype = "dashed") +
    scale_fill_brewer("Site", palette = "Dark2", limits = c("Benin", "Liberia", "Nigeria-Edo", "Overall")) +
    scale_x_discrete("") +
    scale_y_continuous("Incidence of LF suspected cases\n(per 1000 person-years)") +
    # scale_y_continuous("Incidence of LF suspceted cases\n(per 1000 person-years)", sec.axis = sec_axis(~.*scaling_fct_cat, name = "Malaria RDT positivity (%)")) +
    geom_linerange() +
    theme_light() +
    theme(legend.position = "none")
    # theme(legend.position = c(0.1, 0.37))
  
)

(
  p_lfcc_inc_cat <- df_inc_plot |> filter(event == "LF confirmed cases") |> ggplot(aes(
    x = level,
    ymin = ci_lower,
    ymax = ci_upper,
    fill = site
  )) +
    facet_grid(. ~ variable, scales = "free_x", space = "free_x") +
    geom_col(aes(y = incidence_rate)) +
    scale_fill_brewer("Site", palette = "Dark2", limits = c("Benin", "Liberia", "Nigeria-Edo", "Overall")) +
    scale_x_discrete("") +
    scale_y_continuous("Incidence of LF confirmed cases\n(per 1000 person-years)") +
    geom_linerange() +
    theme_light() +
    # theme(legend.position = "none")
    theme(legend.position = c(0.1, 0.7))
  
)


fig_name <- "fig_inc_combined"
width <- 14
height <- 7
if("SLE" %in% SITE_TO_KEEP){
  fig_name <- paste(fig_name, "with_SLE", sep = "_")
  p_lfsc_inc_cat <- p_lfsc_inc_cat + theme(axis.text.x = element_text(angle = 15, vjust = 1, hjust=1))
  p_lfcc_inc_cat <- p_lfcc_inc_cat + theme(axis.text.x = element_text(angle = 15, vjust = 1, hjust=1))
  width <- 16
  height <- 9
} 

plot_inc_combined <- (((p_lfsc_inc_cat / p_lfcc_inc_cat) | (p_inc_lfsc_month / p_inc_lfcc_month / p_cases_month)) + plot_layout(widths = c(1.3, 1))) + plot_annotation(tag_levels = 'A', tag_suffix = ")")
ggsave(path(dir_output, fig_name, ext = "png"), plot_inc_combined, width = width, height = height)  

## Table -------------------------------------------------------------------


### Overall -----------------------------------------------------------------

all_levels_with_months <- c(all_levels, month.abb)

df_inc_tab1 <- df_lfsc_inc |> bind_rows(df_lfcc_inc) |> ungroup() |> 
  filter((variable == "site") | (variable != "site" & site == "Overall"))

(gt_inc_opt1 <- make_tab_incidence(df_inc_tab1, levels = all_levels_with_months))


if("SLE" %in% SITE_TO_KEEP){
  saveRDS(gt_inc_opt1, path(dir_output, "gt_inc_opt1_with_SLE.rds"))
  gt::gtsave(gt_inc_opt1, path(dir_output, "gt_inc_opt1_with_SLE.html"))
  gt::gtsave(gt_inc_opt1, path(dir_output, "tab_inc_opt1_with_SLE.docx"))
} else {
  saveRDS(gt_inc_opt1, path(dir_output, "gt_inc_opt1.rds"))
  gt::gtsave(gt_inc_opt1, path(dir_output, "gt_inc_opt1.html"))
  gt::gtsave(gt_inc_opt1, path(dir_output, "tab_inc_opt1.docx"))
  
}

### By site -----------------------------------------------------------

for(my_site in site_disease_label[SITE_TO_KEEP]) {
  
  all_levels_one_site <- c(
    my_site,
    df_confcase_all$age_group_5 |> levels(),
    df_confcase_all$sex |> levels(),
    month.abb
  )
  
  df_inc_tab1_one_site <- df_lfsc_inc |> bind_rows(df_lfcc_inc) |> ungroup() |>
    filter(site == my_site)
  
  (
    gt_inc_opt1_one_site <- make_tab_incidence(df_inc_tab1_one_site, levels = all_levels_one_site)
  )
  
  site_label <- names(which(site_disease_label == my_site))
  
  saveRDS(gt_inc_opt1_one_site, path(dir_output, glue::glue("gt_inc_opt1_{site_label}.rds")))
  gt::gtsave(gt_inc_opt1_one_site, path(dir_output, glue::glue("gt_inc_opt1_{site_label}.html")))
  gt::gtsave(gt_inc_opt1_one_site, path(dir_output, glue::glue("tab_inc_opt1_{site_label}.docx")))
  
}

# Risk factor analysis --------------------------------------------------------------

## Prepare data ------------------------------------------------------------

# get number of LFSC episodes per participant until time to FU to adjust for reporting behavior
# for confirmed cases it means that we count SCEs until date of PCR confirmation
# this is to avoid bias such as survivors reporting SCEs more frequently than before confirmation
df_last_fu_date <- df_conf_case_incid |> select(aparticipant_id, last_fu_date)
df_n_sce_pp <- df_sce_all_edited |> 
  left_join(df_last_fu_date, by = "aparticipant_id") |> 
  filter(date_sce <= last_fu_date) |> 
  count(aparticipant_id, name = "n_sce")

# similar for fever episode
df_n_fev_pp <- df_fev_all |> filter(efever_last_two_weeks_logical) |> 
  left_join(df_last_fu_date, by = "aparticipant_id") |> 
  filter(edate_visit <= last_fu_date) |> 
  count(aparticipant_id, name = "n_fev")


### Individual dataset ------------------------------------------------------

df_hh_risk_pp <- df_conf_case_incid |> 
  left_join(df_n_sce_pp, by = "aparticipant_id") |>
  left_join(df_n_fev_pp, by = "aparticipant_id") |>
  replace_na(list(n_sce = 0, n_fev = 0)) |> 
  rename(sex = ahouseh_member_gender) |> 
  filter(site_short %in% SITE_TO_KEEP) |> 
  mutate(
    site = fct_rev(site),
    n_sce_cat = cut(n_sce, breaks = c(-0.1, 0, 1, 3, Inf), labels = c("0", "1", "2-3", "4+")),
    hh_size_group_2 = cut(hh_size, breaks = c(0, 9, Inf), labels = c("1-9", "10+")),
    hh_size_group_3 = cut(hh_size, breaks = c(0, 5, 9, Inf), labels = c("1-5", "6-9", "10+")),
    any_sce = (n_sce > 0),
    any_fev = (n_fev > 0),
    any_fev_sce = (any_sce | any_fev),
    site = fct_drop(site),
    age_group_2 = fct_rev(age_group_2),
    risk_rodent = risk_apresence_rodent_burrow + risk_aproblems_rodents, # + risk_aconsump_rodent_meat,
    risk_rodent = factor(risk_rodent, levels = 0:2, labels = c("Low", "Medium", "High")),
    job = if_else(age_group_2 == "2-17y", "Under 18y", occup_small),
    # job = fct_recode(job2, Other = "Farmer", Other = "Student", Other = "Unemployed"),
    house_doors_windows_yn = if_else(house_adoors_windows_dont_fit_well, "Yes", "No"),
    risk_rodent_burrow_yn = if_else(risk_apresence_rodent_burrow, "Yes", "No"),
    risk_rodent_home_yn = if_else(risk_aproblems_rodents, "Yes", "No"),
    risk_rodent_eat_yn = if_else(risk_aconsump_rodent_meat, "Yes", "No"),
    risk_tradi_burial_yn = if_else(risk_atraditional_burial, "Yes", "No"),
    risk_previous_lassa_yn = if_else(risk_anyone_infected_lassa, "Yes", "No"),
    risk_hcw_yn = if_else(risk_amembers_health_workers, "Yes", "No"),
    risk_food_yn = if_else(risk_afood_stored_out_open, "Yes", "No")
  ) |> calculate_house_vulnerability_score()

### Household dataset ------------------------------------------------------

df_hh_risk <- df_hh_risk_pp |>
  summarise(
    .by = c(
      hh_id,
      site,
      cluster_id,
      hh_size,
      hh_size_group_3,
      house_structure_cat,
      starts_with("risk_")
    ),
    n_participants = n(),
    n_lf_cases = sum(lfdisease, na.rm = TRUE),
    any_lf_case = as.numeric(n_lf_cases > 0),
    n_kid = sum(age_group_2 == "2-17y"),
    any_kid = n_kid > 0,
    prop_kid = n_kid/n(),
    n_female = sum(sex == "Female"),
    any_female = n_female > 0,
    prop_female = n_female/n(),
    fu_time_y = sum(fu_time_y)
  )




# Logistic regression -------------------------------------------------

variable_analysis_hh_risk <- c(
  # site = "Site",
  # sex = "Sex",
  # age_group_2 = "Age",
  # n_fev = "Any symptom reported",
  hh_size_group_3 = "Household size",
  house_structure_cat = "House vulnerability",
  # house_material = "House material",
  # house_type_of_ceiling = "House ceiling",
  # house_doors_windows_yn = "Doors/windows don't fit well",
  # risk_rodent = "Rodent exposure",
  risk_rodent_burrow_yn = "Rodent burrows\naround the house",
  risk_rodent_home_yn = "Rodents\nat home",
  risk_rodent_eat_yn = "Eat\nrodent meat",
  # bhad_lassa_fever = "Self-reported history\nof Lassa fever by participant",
  # job = "Occupation",
  risk_previous_lassa_yn = "Self-reported history of\nLassa fever in the household",
  risk_tradi_burial_yn = "Traditional\nburial",
  risk_hcw_yn = "Healthcare workers\nin the household",
  risk_food_yn = "Food stored\nin the open air"
)


outcome_hh_risk <- "any_lf_case"
adjustment_hh_risk <- c(n_participants = "Number of participants in household", fu_time_y = "Person-time of follow-up (years)")
confounder_hh_risk <- c(site = "Site")
random_hh_risk <- "cluster_id"

df_hh_risk_reg <- df_hh_risk |> select(hh_id, all_of(c(names(variable_analysis_hh_risk), outcome_hh_risk, names(adjustment_hh_risk), names(confounder_hh_risk), random_hh_risk))) |> na.omit()

tab_logistic_hh_risk <- get_tab_logistic(
  df_data = df_hh_risk_reg,
  variable = variable_analysis_hh_risk,
  adjustment = adjustment_hh_risk,
  confounder = confounder_hh_risk,
  random = random_hh_risk,
  outcome = outcome_hh_risk,
  outcome_label = c('0' = "ANo LF case", '1' = "Any LF case"),
  use_glm = USE_GLM,
  event_label = "**Households**",
  run_only_mv = TRUE
)

# tab_logistic_hh_risk$tab_event_aor

saveRDS(tab_logistic_hh_risk, path(dir_output, "model_logistic_hh_risk.rds"))
gt::gtsave(as_gt(tab_logistic_hh_risk$tab_event_aor), path(dir_output, "gt_logistic_hh_risk.html"))
gt::gtsave(as_gt(tab_logistic_hh_risk$tab_event_aor), path(dir_output, "tab_logistic_hh_risk.docx"))


## Sensitivity analysis ------------------------------------
#  Reporting behavior: only include HH with at least one SCE reported
hh_with_sce <- df_hh_risk_pp |> filter(any_sce | lfdisease == 1) |> pull(hh_id) |> unique()
df_hh_risk_reg_sa <- df_hh_risk_reg |> filter(hh_id %in% hh_with_sce)

USE_GLM <- FALSE
tab_logistic_hh_risk_sa <- get_tab_logistic(
  df_data = df_hh_risk_reg_sa,
  variable = variable_analysis_hh_risk,
  adjustment = adjustment_hh_risk,
  confounder = confounder_hh_risk,
  random = random_hh_risk,
  outcome = outcome_hh_risk,
  outcome_label = c('0' = "ANo LF case", '1' = "Any LF case"),
  use_glm = USE_GLM,
  event_label = "**Households**",
  run_only_mv = TRUE
)

# tab_logistic_hh_risk_sa$tab_event_aor

saveRDS(tab_logistic_hh_risk_sa, path(dir_output, "model_logistic_hh_risk_sa.rds"))
gt::gtsave(as_gt(tab_logistic_hh_risk_sa$tab_event_aor), path(dir_output, "gt_logistic_hh_risk_sa.html"))
gt::gtsave(as_gt(tab_logistic_hh_risk_sa$tab_event_aor), path(dir_output, "tab_logistic_hh_risk_sa.docx"))



# Site, Age & sex difference ----------------------------------------------------

## events
df_lfcc_inc_site <- df_lfcc_fu_time_pp |> 
  filter(site != "Overall") |> 
  calculate_stratified_rates(strata_vars = c("site"), id_col = "aparticipant_id", cluster_col = "hh_id", event_col = "confcase") |> 
  rename(label = site) |> mutate(var_label = "Site", label = fct_rev(label)) |> 
  arrange(label)

df_lfcc_inc_age <- df_lfcc_fu_time_pp |> 
  filter(site == "Overall") |> 
  calculate_stratified_rates(strata_vars = c("age_group_5"), id_col = "aparticipant_id", cluster_col = "hh_id", event_col = "confcase") |> 
  rename(label = age_group_5) |> mutate(var_label = "Age")

df_lfcc_inc_sex <- df_lfcc_fu_time_pp |> 
  filter(site == "Overall") |> 
  calculate_stratified_rates(strata_vars = c("sex"), id_col = "aparticipant_id", cluster_col = "hh_id", event_col = "confcase") |> 
  rename(label = sex) |> mutate(var_label = "Sex")


df_tab_siteagesex <- bind_rows(df_lfcc_inc_site, df_lfcc_inc_sex, df_lfcc_inc_age)


## Cluster-robust standard errors
df_data_siteagesex <- df_lfcc_fu_time_pp |> filter(site != "Overall") |> mutate(site = fct_rev(site))

m_siteagesex <- glm(
  lfdisease ~ site + sex + age_group_5,
  offset = log(fu_time_y),
  family = poisson(),
  data = df_data_siteagesex
  )

(
  tbl_siteagesex <- tbl_regression(
    m_siteagesex,
    include = c(site, age_group_5, sex),
    tidy_fun = broom.mixed::tidy,
    exponentiate = TRUE,
    label = list(site = "Site", age_group_5 = "Age", sex = "Sex"),
    add_estimate_to_reference_rows = TRUE,
    pvalue_fun = purrr::partial(style_pvalue, digits = 2))
)


df_reg_siteagesex <- tbl_siteagesex$table_body |> filter(!is.na(estimate)) |> dplyr::select(var_label, label, estimate, conf.low, conf.high, p.value)


df_combine_siteagesex <- df_tab_siteagesex |> left_join(df_reg_siteagesex, by = join_by(var_label, label))

(
tab_irr_siteagesex <- df_combine_siteagesex |> gt(groupname_col = "var_label") |>
  gt::cols_merge(columns = c(ci_lower, ci_upper), pattern = "{1}, {2}") |>
  gt::cols_merge(columns = c(conf.low, conf.high), pattern = "{1}, {2}") |> 
  gt::cols_label(
    label = "Variable",
    n_participants ~ "N participants",
    n_events ~ "LF cases",
    person_years ~ "Person-years",
    incidence_rate ~ "IR",
    ci_lower ~ "95% CI",
    estimate ~ "aIRR",
    conf.low ~ "95% CI",
    p.value ~ "p-value"
  ) |> 
  gt::tab_spanner(
    label = "Crude incidence rate (per 1000 person-years)",
    columns = c(incidence_rate, ci_lower),
  ) |> 
  gt::tab_spanner(
    label = "Adjusted incidence rate ratio",
    columns = estimate:p.value
  ) |> 
  gt::fmt_number(column = c(incidence_rate, ci_lower, ci_upper, estimate, conf.low, conf.high), decimals = 2, drop_trailing_dec_mark = FALSE) |> 
  gt::fmt_number(column = c(p.value), n_sigfig = 2, drop_trailing_dec_mark = FALSE) |> 
  gt::fmt_number(column = c(n_events, person_years), decimals = 0, drop_trailing_dec_mark = TRUE) |> 
  gt::fmt_missing(missing_text = "—")  
)


saveRDS(tab_irr_siteagesex, path(dir_output, "gt_irr_siteagesex.rds"))
gt::gtsave(tab_irr_siteagesex, path(dir_output, "gt_irr_siteagesex.html"))
gt::gtsave(tab_irr_siteagesex, path(dir_output, "tab_irr_siteagesex.docx"))



# Reviewer's queries ------------------------------------------------------
# It would be interesting to know if any individuals with a 
# self-reported history of Lassa fever in the enable cohort had SCE 
# and whether any tested positive for Lassa fever.
df_hh_risk_pp |> count(bhad_lassa_fever, lfdisease)
df_hh_risk_pp |> filter(as.logical(bhad_lassa_fever)) |> count(n_sce)





