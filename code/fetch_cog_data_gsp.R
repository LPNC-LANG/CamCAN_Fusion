################################################################################
# Written by Clément Guichet, PhD Student
# LPNC - CNRS UMR 5105
# 2024

################################################################################

library(tidyverse)
library(readxl)
library(data.table)
library(rio)

rm(list = ls())
setwd("E:/Research_Projects/CamCAN_Fusion/")
################################################################################
# CREATE N x B matrix where N is #subjects and B is #behavioral/neuropsy scores
################################################################################

# Load all subjects'ID
participants <- read_excel("./data/raw_cognitive/participant_data.xlsx")[, c(1:3, 5:6)] %>% 
  mutate(gender_code = case_when(gender_code == 1 ~ -0.5, gender_code == 2 ~ 0.5)) %>% #-0.5 is MALE, 0.5 is FEMALE
  mutate_at(vars(tiv_cubicmm), funs(as.numeric(.)))

# Replace missing TIV value by the mean-gender-matched value
participants %>% group_by(gender_code) %>% rstatix::get_summary_stats(tiv_cubicmm, type = "mean_sd")

participants[88,'tiv_cubicmm'] <- 1367718
participants[554,'tiv_cubicmm'] <- 1367718

# Load mean FD
mean_fd <- rio::import("./data/raw_cognitive/camcan_framewise_displacement.csv") %>% 
  mutate(Observations = substring(subject,5)) %>% dplyr::select(-subject)

# Load CAMCAN Cognitive data
CAMCAN_cognitive_data <- read_excel("./data/raw_cognitive/CognitiveData_CamCAN_Apr2022.xlsx") %>%
  filter(Observations %in% participants$Observations) %>%
  dplyr::rename(Age_Cog = Age) %>%
  dplyr::select(c(
    Observations,
    MMSE,
    Age_Cog,
    Cattell, # Cattell Fluid intelligence
    Proverbs_Summary__Score, # Proverb comprehension (abstraction & EF)
    Picture__Primming_Summary_ACC_baseline_all, # Picture-picture priming (word production)
    TOT_Summary_ToT_ratio # Tip-of-the-tongue
  )) %>%
  dplyr::rename(Proverb = Proverbs_Summary__Score) %>%
  dplyr::rename(Naming = Picture__Primming_Summary_ACC_baseline_all) %>%
  dplyr::rename(ToT_Ratio = TOT_Summary_ToT_ratio) %>%
  mutate_at(vars(MMSE, Age_Cog), funs(as.numeric(.)))


# Load CAMCAN Supplementary Cognitive data
CAMCAN_cognitive_data_supp <- read_excel("./data/raw_cognitive/CognitiveData_CamCAN_Supplement.xlsx") %>%
  filter(Observations %in% participants$Observations) %>%
  dplyr::select(c(
    Observations,
    Hotel_Task, # EF
    Sentence_Comprehension_c, # Semantic
    Story_Recall, # Memory
    Verbal_Fluency # Language in interaction
  )) %>%
  mutate_at(vars(Hotel_Task, Sentence_Comprehension_c, Story_Recall, Verbal_Fluency), funs(as.numeric(.)))


CAMCAN_CogData_FULL <- merge(CAMCAN_cognitive_data, CAMCAN_cognitive_data_supp, by = "Observations") %>%
  merge(., participants, by = "Observations")

################################################################################
# DATA IMPUTATION

# Exclude subjects with > 3 missing scores
# Impute the median age-decile score for the remaining
# Excluding CC510015 from middle-aged sample
################################################################################

# Exclusion
CAMCAN_CogData_FULL_exclusion <- CAMCAN_CogData_FULL %>%
  mutate(
    E0 = ifelse(is.na(MMSE) | is.nan(MMSE), 1, 0),
    E1 = ifelse(is.na(Cattell) | is.nan(Cattell), 1, 0),
    E2 = ifelse(is.na(Proverb) | is.nan(Cattell), 1, 0),
    E3 = ifelse(is.na(Naming) | is.nan(Cattell), 1, 0),
    E4 = ifelse(is.na(ToT_Ratio) | is.nan(ToT_Ratio), 1, 0),
    E5 = ifelse(is.na(Hotel_Task) | is.nan(Hotel_Task), 1, 0),
    E6 = ifelse(is.na(Sentence_Comprehension_c) | is.nan(Sentence_Comprehension_c), 1, 0),
    E7 = ifelse(is.na(Story_Recall) | is.nan(Story_Recall), 1, 0),
    E8 = ifelse(is.na(Verbal_Fluency) | is.nan(Verbal_Fluency), 1, 0),
    E_tot = E0 + E1 + E2 + E3 + E4 + E5 + E6 + E7 + E8
  ) %>% # Total number of missing scores
  filter(E_tot <= 3) # Discard subjects with more 3 or more



# Age-decile binning
binned <- CAMCAN_CogData_FULL_exclusion %>%
  mutate(Age_Cog_decile = ifelse(Age_Cog <= 29, 25,
                                 ifelse(Age_Cog <= 39, 35,
                                        ifelse(Age_Cog <= 49, 45,
                                               ifelse(Age_Cog <= 59, 55,
                                                      ifelse(Age_Cog <= 69, 65,
                                                             ifelse(Age_Cog <= 79, 75, 85)
                                                      )
                                               )
                                        )
                                 )
  )) %>%
  group_by(Age_Cog_decile, .all = TRUE) %>%
  group_split()

# For each age decile
imputed_list <- list()
for (i in 1:length(binned)) {
  tmp <- rbindlist(lapply(binned[i], as.data.table)) %>% as.data.frame()
  tmp_select <- tmp[, c(2, 4:11)] # Select the cog measures
  # getting median of each column using apply()
  all_column_median <- apply(tmp_select, 2, median, na.rm = TRUE)
  # imputing median value
  for (j in colnames(tmp_select)) {
    tmp_select[, j][is.na(tmp_select[, j])] <- all_column_median[j]
  }
  tmp_imputed <- cbind(
    tmp[, c(1, # Subj_ID
            3, # Age at time of assessment
            12:15) # Demographics of interest
        ],
    tmp_select
  )
  imputed_list[[i]] <- tmp_imputed
}

CAMCAN_cognitive_data_imputed <- rbindlist(imputed_list)


cog_data <- CAMCAN_cognitive_data_imputed %>% 
  subset(Observations != "CC621199") %>% # Lack of handedness value
  dplyr::mutate(ToT_Ratio = 1-ToT_Ratio, # Staying consistent with higher is better
                Hotel_Task = 1-log(Hotel_Task)) %>%  # Staying consistent with higher is better / log transformation because reaction times
  left_join(., mean_fd, by = "Observations")

write.csv(cog_data, "./data/processed_cognitive/cog_data.csv")