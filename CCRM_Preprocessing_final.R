########
# Preprocessing Gorilla output files
# Author: Patti Adank & CoPilot
# Date 30 May 2026
########

######## Load packages 
suppressPackageStartupMessages({
  library(plyr)
  library(dplyr)
  library(tidyverse)
  library(tidyr)
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library("stringr")
  library(lubridate)
})

#########
# PREPROCESSING CRM data
#########

#### load in data file
setwd("/Volumes/PATTI8/projects/Voice/IntelliClone/data/StreamSegregation/") # change this to your directory with the raw datafiles from Gorilla in them
Dat <- read.csv(file.choose()) # you will need to choose the file named "data_exp_268960-vall_tasks.cvs", which should be the file with all tasks data

# print(colnames(Dat))

### Data wrangling:
# Fix date and time column
Dat <- Dat %>%
  mutate(
    Date = as.Date(UTC.Date.and.Time, format = "%d/%m/%Y"),  # Convert to proper Date type
    Time = format(strptime(UTC.Date.and.Time, format = "%d/%m/%Y %H:%M"), "%H:%M")
  )
# Remove unnecessary columns
CRM <- Dat %>%
  filter(Task.Name == "CRM (Clone)"| Task.Name == "CRM (Main)") %>% # filter out useless rows and only include actual participants
  filter(Participant.Public.ID %in% c(
    "Participant 1", "Participant 2", "Participant 3", "Participant 4",
    "Participant 5", "Participant 6", "Participant 7", "Participant 8",
    "Participant 9", "Participant 10", "Participant 11", "Participant 12",
    "Participant 13", "Participant 14", "Participant 15", "Participant 16",
    "Participant 17", "Participant 18", "Participant 19", "Participant 20",
    "Participant 31", "Participant 32", "Participant 33", "Participant 34",
    "Participant 35", "Participant 36", "Participant 37", "Participant 38",
    "Participant 39", "Participant 40", "Participant 41", "Participant 42",
    "Participant 43", "Participant 44", "Participant 45", "Participant 46",
    "Participant 47", "Participant 48", "participant 49",
    "Participant 50"
  )) %>%
  select(Event.Index, Experiment.Version, Participant.Public.ID,	Task.Name, Task.Version, Manipulation..Targets, Manipulation..Maskers, SNR..dB.,  Response,	Correct,	Target, Masker.1)


# Fix issues with Correct
CRM$Correct <- as.numeric(replace(CRM$Correct, is.na(CRM$Correct), 0)) # Replace NAs in Correct with 0

# Rename participant column and compute Condition BEFORE block detection
names(CRM)[names(CRM) == "Participant.Public.ID"] <- "Participant"
names(CRM)[names(CRM) == "SNR..db"] <- "SNR"

# Add columns for Condition, Target, Masker, TargetVoice, MaskerVoice
CRM$Target <- ifelse(grepl("HumanTarget", CRM$Manipulation..Targets), 1, 2)
CRM$Masker <- ifelse(grepl("HumanMasker", CRM$Manipulation..Maskers), 1, 2)
CRM$TargetVoice <- ifelse(grepl("^A", CRM$Manipulation..Targets), 1, 2)
CRM$MaskerVoice <- ifelse(grepl("^A", CRM$Manipulation..Maskers), 1, 2)
# --- Collapse into 4 conditions ---
CRM$Condition <- NA
CRM$Condition[CRM$Target == 1 & CRM$Masker == 1] <- 1
CRM$Condition[CRM$Target == 1 & CRM$Masker == 2] <- 2
CRM$Condition[CRM$Target == 2 & CRM$Masker == 1] <- 3
CRM$Condition[CRM$Target == 2 & CRM$Masker == 2] <- 4

# --- Convert to labelled factors ---
CRM$Target <- factor(CRM$Target, levels = c(1, 2), labels = c("Human", "Clone"))
CRM$Masker <- factor(CRM$Masker, levels = c(1, 2), labels = c("Human", "Clone"))
CRM$TargetVoice <- factor(CRM$TargetVoice, levels = c(1, 2), labels = c("A", "B"))
CRM$MaskerVoice <- factor(CRM$MaskerVoice, levels = c(1, 2), labels = c("A", "B"))
CRM$Condition <- factor(CRM$Condition, levels = c(1, 2, 3, 4),
                        labels = c("HumanHuman", "HumanClone", "CloneHuman", "CloneClone"))

CRM$Block.Start <- as.integer(CRM$Event.Index == 1)

CRM$Block <- ave(
  CRM$Event.Index == 1 &
    CRM$Block.Start == 1 &
    CRM$SNR == 12,
  CRM$Participant,
  FUN = cumsum
)
length(unique(CRM$Participant))

aggregate(Block ~ Participant,
          data = CRM,
          FUN = function(x) paste(sort(unique(x)), collapse = ", "))

block_check <- aggregate(Block ~ Participant,
                         data = CRM,
                         FUN = function(x) length(unique(x)))

block_check[block_check$Block != 8, ]

write.csv(CRM, "CRM_RAW.csv") # saves the files with the SNRs per trial for each participant/condition 

# Levitt = mean of all values after the 3rd reversal, Mean_SRT is mean of all values after the 3rd reversal
compute_Mean_SRT <- function(snr, discard = 3) {
  
  if (length(snr) < 2) return(NA)
  diff_snr <- diff(snr)
  direction <- sign(diff_snr)
  if (length(direction) < 2) return(NA)
  for (i in 2:length(direction)) {
    if (direction[i] == 0) {
      direction[i] <- direction[i - 1]
    }
  }
  
  rev_idx <- which(diff(direction) != 0) + 1
  
  if (length(rev_idx) < discard) return(NA)
  
  cut_point <- rev_idx[discard] + 1
  
  if (cut_point > length(snr)) return(NA)
  mean(snr[cut_point:length(snr)])
}

# Mean of reversal values after the 3rd reversal
compute_Levitt_SRT <- function(snr, discard = 3) {
  
  if (length(snr) < 2) return(NA)
  diff_snr <- diff(snr)
  direction <- sign(diff_snr)
  if (length(direction) < 2) return(NA)
  for (i in 2:length(direction)) {
    if (direction[i] == 0) {
      direction[i] <- direction[i - 1]
    }
  }
  
  rev_idx <- which(diff(direction) != 0) + 1
  
  if (length(rev_idx) <= discard) return(NA)
  mean(snr[rev_idx[(discard + 1):length(rev_idx)]])
}

CRM$Mean_SRT <- NA
CRM$Levitt_SRT <- NA

for (p in unique(CRM$Participant)) {
  for (b in unique(CRM$Block[CRM$Participant == p])) {
    idx <- CRM$Participant == p & CRM$Block == b
    CRM$Mean_SRT[idx] <-
      compute_Mean_SRT(CRM$SNR[idx], discard = 3)
    CRM$Levitt_SRT[idx] <-
      compute_Levitt_SRT(CRM$SNR[idx], discard = 3)
  }
}

cor(CRM_output$Mean_SRT,
    CRM_output$Levitt_SRT,
    use = "complete.obs")

mean(CRM_output$Levitt_SRT - CRM_output$Mean_SRT,
     na.rm = TRUE)

CRM_output <- CRM[
  !duplicated(paste(CRM$Participant, CRM$Block)),
  c("Experiment.Version",
    "Participant",
    "Task.Name",
    "Task.Version",
    "Block",
    "Target",
    "Masker",
    "TargetVoice",
    "MaskerVoice",
    "Condition",
    "Mean_SRT",
    "Levitt_SRT")
]

# Clean row names
rownames(CRM_output) <- NULL

# Get an exploratory plot
CRM_output$Condition <- factor(
  CRM_output$Condition,
  levels = c("HumanHuman", "HumanClone", "CloneHuman", "CloneClone")
)

# Boxplot
ggplot(CRM_output, aes(x = Condition, y = Mean_SRT)) +
  geom_boxplot() +
  labs(
    x = "Condition",
    y = "SRT (dB)"
  ) +
  theme_minimal()

# Identify and exclude outlier participants (+/- 2 SD from the group mean)

participant_means <- aggregate(
  Levitt_SRT ~ Participant,
  data = CRM_output,
  FUN = mean,
  na.rm = TRUE
)

group_mean <- mean(participant_means$Levitt_SRT, na.rm = TRUE)
group_sd <- sd(participant_means$Levitt_SRT, na.rm = TRUE)
lower_bound <- group_mean - 2 * group_sd
upper_bound <- group_mean + 2 * group_sd
outliers <- participant_means[
  participant_means$SRT < lower_bound |
    participant_means$SRT > upper_bound,
]

outliers #none for Levitt_SRT and just participant #2 for Mean_SRT

CRM_output_no_outliers <- CRM_output[ # exclude outliers
  !(CRM_output$Participant %in% outliers$Participant),
]

write.csv(CRM_output_no_outliers, "CRM_SRTs.csv") # saves the files with the SRTs per participant per condition 

#########
# Classification task
#########
Dat <- read.csv(file.choose()) # choose the file named "data_exp_268960-vall_tasks.cvs", which should be the file with all tasks data

# Filter out useless columns
Classification <- Dat %>%
  filter(Task.Name == "Classification"& Zone.Type == "response_button_text") %>% # filter out useless rows
  select(UTC.Date.and.Time, Experiment.Version, Participant.Public.ID, Trial.Number, audio, Reaction.Time, Zone.Name, Zone.Type, Response.1, display)  %>%
filter(Participant.Public.ID %in% c(
  "Participant 1", "Participant 2", "Participant 3", "Participant 4",
  "Participant 5", "Participant 6", "Participant 7", "Participant 8",
  "Participant 9", "Participant 10", "Participant 11", "Participant 12",
  "Participant 13", "Participant 14", "Participant 15", "Participant 16",
  "Participant 17", "Participant 18", "Participant 19", "Participant 20",
  "Participant 31", "Participant 32", "Participant 33", "Participant 34",
  "Participant 35", "Participant 36", "Participant 37", "Participant 38",
  "Participant 39", "Participant 40", "Participant 41", "Participant 42",
  "Participant 43", "Participant 44", "Participant 45", "Participant 46",
  "Participant 47", "Participant 48", "participant 49",
  "Participant 50"
))
# Determine correct answer from audio prefix
Classification$CorrectAnswer <- ifelse(
  grepl("^spkAC|^spkBC", Classification$audio), "Clone",
  ifelse(grepl("^spkAH|^spkBH", Classification$audio), "Human", NA)
)

# Compute Correct (1 = correct, 0 = incorrect)
Classification$Correct <- ifelse(
  Classification$Response.1 == Classification$CorrectAnswer, 1, 0
)
Classification <- Classification[, !(names(Classification) %in% c("CorrectAnswer", "Zone.Type"))]
names(Classification)[names(Classification) == "Response.1"] <- "Response"
names(Classification)[names(Classification) == "audio"] <- "Wavname"
names(Classification)[names(Classification) == "Participant.Public.ID"] <- "Participant"

Classification <- Classification[Classification$display != "practice", ] # delete the practice trial

Classification$display <- NULL # delete "display" as it has served its purpose

# Check how many unique participants you have 
frequency_table <- as.data.frame(table(Classification$Participant ))
colnames(frequency_table) <- c("Participant", "Count")
frequency_table <- subset(frequency_table, Count > 0)
print(frequency_table)

# Calculate % Correct per participant
participant_accuracy <- aggregate(
  Correct ~ Participant,
  data = Classification,
  FUN = function(x) c(
    Trials = length(x),
    Correct_Trials = sum(x, na.rm = TRUE),
    Percent_Correct = 100 * sum(x, na.rm = TRUE) / length(x)
  )
)
participant_accuracy <- data.frame(
  Participant = participant_accuracy$Participant,
  participant_accuracy$Correct
)
participant_accuracy <- participant_accuracy[
  order(-participant_accuracy$Percent_Correct),
]
print(participant_accuracy)

# Divide into 
Classification$StimulusType <- ifelse(grepl("spk[A-Z]H", Classification$Wavname), "Human", "Clone")
participant_accuracy <- aggregate(Correct ~ Participant + StimulusType,
                                  Classification,
                                  function(x) mean(x) * 100)

ggplot(participant_accuracy, aes(StimulusType, Correct)) +
  geom_boxplot()

cat(
  "Overall =", round(100 * mean(Classification$Correct), 1), "%\n",
  "Human =", round(100 * mean(Classification$Correct[grepl("spk[A-Z]H", Classification$Wavname)]), 1), "%\n",
  "Clone =", round(100 * mean(Classification$Correct[grepl("spk[A-Z]C", Classification$Wavname)]), 1), "%\n"
)

# Calculate d' per participant:

dprime <- by(Classification, Classification$Participant, function(x) {
  hit_rate <- mean(x$Response[x$StimulusType == "Clone"] == "Clone")
  fa_rate <- mean(x$Response[x$StimulusType == "Human"] == "Clone")
  hit_rate <- min(max(hit_rate, .01), .99)
  fa_rate <- min(max(fa_rate, .01), .99)
  qnorm(hit_rate) - qnorm(fa_rate)
})

dprime_df <- data.frame(  Participant = names(dprime),  dprime = as.numeric(dprime) )

mean(dprime_df$dprime) # d' is 0.2836367, so a bit better than chance, need to report d' to avoid response bias, plus the following
# Overall = 55.1%
# Human = 58.3%
# Clone = 51.8%

write.csv(dprime_df, "dprime_classification.csv") 
write.csv(Classification, "Classification.csv") 

#########
# Naturalness task
#########
Dat <- read.csv(file.choose()) # you will need to choose the file named "data_exp_268960-vall_tasks.cvs", which should be the file with all tasks data

# Filter out useless columns
Naturalness <- Dat %>%
  filter(Task.Name == "Naturalness"& Response.Type.1 =="response") %>% # filter out useless rows
  select(UTC.Date.and.Time, Experiment.Version, Participant.Public.ID, Spreadsheet..audio, Response.1) %>%
  mutate(    Response.1 = ifelse(Response.1 == "timeout", NA, Response.1),    Response.1 = as.numeric(Response.1))  %>%
               filter(Participant.Public.ID %in% c(
                 "Participant 1", "Participant 2", "Participant 3", "Participant 4",
                 "Participant 5", "Participant 6", "Participant 7", "Participant 8",
                 "Participant 9", "Participant 10", "Participant 11", "Participant 12",
                 "Participant 13", "Participant 14", "Participant 15", "Participant 16",
                 "Participant 17", "Participant 18", "Participant 19", "Participant 20",
                 "Participant 31", "Participant 32", "Participant 33", "Participant 34",
                 "Participant 35", "Participant 36", "Participant 37", "Participant 38",
                 "Participant 39", "Participant 40", "Participant 41", "Participant 42",
                 "Participant 43", "Participant 44", "Participant 45", "Participant 46",
                 "Participant 47", "Participant 48", "participant 49",
                 "Participant 50"
               ))

Naturalness$Rating <- Naturalness$Response.1
Naturalness$Rating[is.na(Naturalness$Rating)] <- 50

# Rename some variables
names(Naturalness)[names(Naturalness) == "Spreadsheet..audio"] <- "Wavname"
names(Naturalness)[names(Naturalness) == "Participant.Public.ID"] <- "Participant"

# Add Speaker and Type Columns
Naturalness$Speaker <- ifelse(
  grepl("^spkA", Naturalness$Wavname), 0, 1
)

Naturalness$Type <- ifelse(
  grepl("^spkAC|^spkBC", Naturalness$Wavname), 1,
  ifelse(grepl("^spkAH|^spkBH", Naturalness$Wavname), 0, NA)
)

Naturalness$Speaker <- factor(
  Naturalness$Speaker,
  levels = c(0, 1),
  labels = c("A", "B")
)

Naturalness$Type <- factor(
  Naturalness$Type,
  levels = c(0, 1),
  labels = c("Human", "Clone")
)

# A simple boxplot to inspect some basic results (might need some adjusting)
ggplot(Naturalness, aes(x = Type, y = Rating, fill = Speaker)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    x = "Type",
    y = "Naturalness rating",
    fill = "Speaker"
  ) +
  theme_minimal()

write.csv(Naturalness, "Naturalness.csv") 




