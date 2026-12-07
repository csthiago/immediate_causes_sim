
library(tidyverse)
library(arrow)
library(PHEindicatormethods)
library(gtsummary)
library(prais)
library(segmented)
library(scales)
library(patchwork)
library(officer)
library(flextable)
library(readxl)
library(ggbump)   # install.packages("ggbump")
# Prep -----
source("helper_fun.R")
study_years <- 2005:2024
sepsis_label <- "A41"
regions_num <- c("1", "2", "3", "4", "5")
regions_all <- c("0", regions_num)
region_levels <- c("North", "Northeast", "Southeast", "South", "Central-west")
region_ord <- c("Brazil", region_levels)
race_levels <- c("White", "Black", "Mixed", "Yellow", "Indigenous", "Missing")

region_lbl <- c(
  "0" = "Brazil", "1" = "North", "2" = "Northeast",
  "3" = "Southeast", "4" = "South", "5" = "Central-west"
)
age_levels <- c(
  "0", "1_4", "5_9", "10_14", "15_19", "20_24", "25_29", "30_34",
  "35_39", "40_44", "45_49", "50_54", "55_59", "60_64", "65_69",
  "70_74", "75_79", "80"
)


race_colors <- c(
  Black = "#208CC0FF", 
  White = "#A82203FF",
  Indigenous = "#A1ACC8FF", 
  Mixed = "#637B31FF",
  Yellow = "#F1AF3AFF",
  Missing = "#332627FF"
)
c("#D76E9AFF", "", "#AD3C36FF", "", "#EACACFFF", "#AA6B77FF")

X_BY <- 3
PT_SIZE <- 1.3
LN_SIZE <- 1.2
RIBBON_A <- 0.12
# ---- 1. Load data -----------------------------------------------------------
dados_comorb <- read_parquet("dados_comorb0524_151126.parquet")



# ---- 2. Transformations ----------------------------------------------------
dados_comorb <- dados_comorb |>
  mutate(
    age_group = case_when(
      age < 1 ~ "0",     age < 5 ~ "1_4",   age < 10 ~ "5_9",
      age < 15 ~ "10_14", age < 20 ~ "15_19", age < 25 ~ "20_24",
      age < 30 ~ "25_29", age < 35 ~ "30_34", age < 40 ~ "35_39",
      age < 45 ~ "40_44", age < 50 ~ "45_49", age < 55 ~ "50_54",
      age < 60 ~ "55_59", age < 65 ~ "60_64", age < 70 ~ "65_69",
      age < 75 ~ "70_74", age < 80 ~ "75_79", age >= 80 ~ "80"
    ),
    age_bin = if_else(age < 60, "<60", "\u226560"), # 2 faixas -> Tabela 1
    sex = if_else(SEXO == 2, "female", "male"),
    race_ethnicity = forcats::fct_na_value_to_level(
      as.factor(race_ethnicity), "Missing"
    ),
    immediate_cause_clean = if_else(immediate_cause_grouped %in% c("E10","E11","E14"),"DM",
                                    immediate_cause_grouped)
  )
# Presentation copy for the gtsummary tables (labels + ordering).
dados_tab <- dados_comorb |>
  mutate(
    age_group = factor(age_group, levels = age_levels),
    sex = factor(sex, levels = c("female", "male")),
    region_lbl = factor(
      recode(as.character(region),
             `1` = "North",     `2` = "Northeast",
             `3` = "Southeast", `4` = "South",
             `5` = "Central-west"
      ),
      levels = region_levels
    ),
    race_ethnicity = forcats::fct_na_value_to_level(
      as.factor(race_ethnicity), "Missing"
    ),
    race_ethnicity = factor(race_ethnicity, levels = race_levels),
    number_commorbidities = factor(number_commorbidities, levels = c(1, 2, 3))
  )


dados_comorb <- dados_comorb |>
  mutate(
    all = 1
  )


study_years <- 2005:2024


# Race ####

table3_final <- tbl_merge(
  tbls = list(
    tbl2_base(dados_tab |> filter(race_ethnicity=="White")),
    tbl2_base(dados_tab |> filter(race_ethnicity=="Mixed")),
    tbl2_base(dados_tab |> filter(race_ethnicity=="Black")),
    tbl2_base(dados_tab |> filter(race_ethnicity=="Yellow")),
    tbl2_base(dados_tab |> filter(race_ethnicity=="Indigenous")),
    tbl2_base(dados_tab |> filter(race_ethnicity=="Missing"))
  ),
  tab_spanner = c(
    "**White**", 
    "**Mixed**",
    "**Black**",
    "**Yellow**",
    "**Indigenous**",
    "**Missing**"
  )
) 


# ---- Figure 1: #####
# sup figure 1 region ####
pill_has <- prop_race(dados_comorb |> filter(has == 1), cause_plot =  "Ill defined",
                      y_lab= "Proportion of ill-defined as\nimmediate cause of death")
pill_dm <- prop_race(dados_comorb |> filter(dm == 1),cause_plot =  "Ill defined",
                     y_lab= "Proportion of ill-defined as\nimmediate cause of death")
pill_ckd <- prop_race(dados_comorb |> filter(ckd == 1),cause_plot =  "Ill defined",
                      y_lab= "Proportion of ill-defined as\nimmediate cause of death")

pill_ckd/pill_dm/(pill_has & labs(x="Year"))+
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold"))

psepsis_has <- prop_race(dados_comorb |> filter(has == 1), cause_plot =  "A41",
                         y_lab= "Proportion of sepsis as\nimmediate cause of death")
psepsis_dm <- prop_race(dados_comorb |> filter(dm == 1),cause_plot =  "A41",
                        y_lab= "Proportion of sepsis as\nimmediate cause of death")
psepsis_ckd <- prop_race(dados_comorb |> filter(ckd == 1),cause_plot =  "A41",
                         y_lab= "Proportion of sepsis as\nimmediate cause of death")

psepsis_ckd/psepsis_dm/(psepsis_has & labs(x="Year"))+
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold"))
