########
# Analysis CCRM clone project
# Author: Patti Adank & CoPilot & CLaude
# Date 7 October 2026
########

# Load packages
library(lme4)
library(afex)
library(bayestestR)
library(effectsize)
library(emmeans)
library(dplyr)
library(ggplot2)
library(psych)
library(performance)

# ----  Load and prepare data ------------------------------------
setwd("/Volumes/PATTI8/projects/Voice/IntelliClone/data/StreamSegregation/") 
dat <- read.csv(file.choose()) 

# Create Voice factor to de-confound relationship between Voice
dat <- dat %>%
  mutate(Participant = factor(Participant), 
         Target      = factor(Target, levels = c("Human", "Clone")), 
         Masker      = factor(Masker, levels = c("Human", "Clone")), 
         Voice       = factor(TargetVoice),                          
         Block_c     = as.numeric(scale(Block, scale = FALSE))) %>%  
  filter(!is.na(Levitt_SRT))                                         

# Quick checks
with(dat, table(Target, Masker, Voice))   
describe(dat$Levitt_SRT)

dat %>% group_by(Target, Masker) %>%
  summarise(n = n(), mean = mean(Levitt_SRT), sd = sd(Levitt_SRT), .groups = "drop") # creates a tibble with main means and SDs
hist(dat$Levitt_SRT, breaks = 30) 

# -----   Fit a Gaussian mixed model   -----------
# Saturated model
m_sat <- lmer(
  Levitt_SRT ~ Target * Masker * Voice + Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)
m_sat
summary(m_sat)

# Removal of highest order interaction Target:Masker:Voice
m_no3way <- lmer(
  Levitt_SRT ~ (Target + Masker + Voice)^2 +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)
m_no3way

# Next, remove Masker:Voice
m_no_MV <- lmer(
  Levitt_SRT ~ Target * Masker +
    Target * Voice +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)
anova(m_no3way, m_no_MV)

m_no_TV <- lmer(
  Levitt_SRT ~ Target * Masker +
    Voice +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)
anova(m_no_MV, m_no_TV)

m_no_TM <- lmer(
  Levitt_SRT ~ Target +
    Masker +
    Target * Voice +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)
anova(m_no_MV, m_no_TM)

# The final model with the fixed effect and the two remaining two-way interactions
m_final <- lmer(
  Levitt_SRT ~ Target * Masker +
    Target * Voice +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)
summary(m_final)
# The final model with the fixed effect and the two remaining two-way interactions

# BF10s
m_no_Masker <- lmer(
  Levitt_SRT ~ Target +
    Voice +
    Target:Voice +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)

m_no_Voice <- lmer(
  Levitt_SRT ~ Target +
    Masker +
    Target:Masker +
    Block_c +
    (1 | Participant),
  data = dat,
  REML = FALSE
)

m_no_Block <- lmer(
  Levitt_SRT ~ Target * Masker +
    Target * Voice +
    (1 | Participant),
  data = dat,
  REML = FALSE
)

bayesfactor_models(m_final, m_no_Masker)
bayesfactor_models(m_final, m_no_Voice)
bayesfactor_models(m_final, m_no_Block)

# Explained variance by the final model
r2(m_final) 

# ----  Linear mixed model with afex::mixed ----------------------
# Full model
m_int <- mixed(
  Levitt_SRT ~ Target * Masker * Voice + Block_c +
    (1 | Participant),
  data = dat,
  method = "S"
)
m_int

eta_squared(m_int, partial = TRUE)

# Final model:
m_final_afex <- mixed(
  Levitt_SRT ~ Target * Masker +
    Target * Voice +
    Block_c +
    (1 | Participant),
  data = dat,
  method = "S"
)
m_final_afex
eta_squared(m_final_afex, partial = TRUE)

# Decomposition of the two significant interactions using emmeans:
emmeans(m_final_afex, pairwise ~ Target | Masker)
emmeans(m_final_afex, pairwise ~ Target | Voice)

# Classification task d prime data analysis 

setwd("/Volumes/PATTI8/projects/Voice/IntelliClone/data/StreamSegregation/") 
dat <- read.csv(file.choose()) 

t.test(dat$dprime, mu = 0)

# Need to recreate  a new dataset based on the original classification raw data first:
dat <- read.csv(file.choose()) 

dat$Voice <- ifelse(grepl("^spkA", dat$Wavname), "A", "B")

dprime_voice <- by(dat, list(dat$Participant, dat$Voice), function(x) {
  hit <- mean(x$Response[x$StimulusType == "Clone"] == "Clone")
  fa  <- mean(x$Response[x$StimulusType == "Human"] == "Clone")
  qnorm(min(max(hit, .01), .99)) - qnorm(min(max(fa, .01), .99))
})

dprime_voice <- setNames(as.data.frame(as.table(dprime_voice)),
                         c("Participant", "Voice", "dprime"))
aggregate(dprime ~ Voice, dprime_voice, mean)
aggregate(dprime ~ Voice, dprime_voice, sd)

dprime_wide <- reshape(dprime_voice, idvar = "Participant",
                       timevar = "Voice", direction = "wide")

t.test(dprime_wide$dprime.A, dprime_wide$dprime.B, paired = TRUE)

# Voice B much higher d' than voice A (0.49 higher) 
aggregate(dprime ~ Voice, dprime_voice, mean)
aggregate(dprime ~ Voice, dprime_voice, sd)

aggregate(Correct ~ Voice + StimulusType,
          dat,
          function(x) round(mean(x) * 100, 1))

# Naturalness task
dat <- read.csv(file.choose()) 
dat$Participant <- factor(dat$Participant)
dat$Speaker <- factor(dat$Speaker)
dat$Type <- factor(dat$Type, levels = c("Human", "Clone"))

aggregate(Rating ~ Type, dat, mean)
aggregate(Rating ~ Type, dat, sd)
aggregate(Rating ~ Speaker + Type, dat, mean)

# LME
m_nat <- lmer(
  Rating ~ Speaker * Type +
    (1 | Participant),
  data = dat
)
summary(m_nat)

anova(m_nat)
emmeans(m_nat, pairwise ~ Type | Speaker)
eta_squared(anova(m_nat), partial = TRUE)
