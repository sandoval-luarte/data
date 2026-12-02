# This script aims to explore changes in body composition and behavior in females and males CD1 offspring
#exposed to perinatal BPA 50 ug/kg and fed with HFD (D12451i, research diets) or HCD (D12451Hi, research diets)

#libraries----
library(dplyr) #to use pipe
library(ggplot2) #to graph
library(readr) #to read csv
library(tidyr)  # to use drop-na()
library(ggpubr) 
library(purrr)
library(Hmisc)
library(lme4)
library(lmerTest)
library(emmeans)
library(pracma)
library(lubridate)
library(stringr)
library(forcats)
library(patchwork)
library(ggpattern)
library(car)
library(broom) 
library(rstatix)

# BPA effects on dams----
dams_data <- read_csv("../data/DAMSBPAINFO.csv") %>% 
  mutate(SEX = ifelse(SEX == FALSE, "F",
                      ifelse(SEX == TRUE, "M", as.character(SEX)))) %>% 
  group_by(ID) %>% 
  mutate(F_M_sexratio = female_pups_number / male_pups_number) %>% 
  ungroup()

# Add female/male sex ratio
dams_data <- dams_data %>%
  mutate(F_M_sexratio = female_pups_number / male_pups_number)

####histogram check data distribution for litter size-----

dams_data  %>% 
  group_by(BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) 

ggplot(dams_data , aes(x = Liter_size)) +
  geom_histogram(bins = 30, color = "black", fill = "skyblue") +
  theme_classic() #clearly here we have an "outlayer" but the issue is we are underpowered
#he histogram is mostly decorative rather than diagnostically powerful

ggplot(dams_data, aes(sample = Liter_size)) +
  stat_qq() +
  stat_qq_line() +
  theme_classic()

shapiro.test(dams_data$Liter_size) #W = 0.82607, p-value = 0.04034

#With such a small sample, distributional plots (histogram, QQ plot, Shapiro) are inherently unstable.
#Given the small sample size per group (n = 4–5) and the presence of an extreme value
#data were summarized using median and IQR and compared using a non-parametric Wilcoxon test

#####STATS for Liter size----

wilcox_test <- wilcox.test(Liter_size ~ BPA_EXPOSURE,
                           data = dams_data,
                           exact = FALSE)

wilcox_test

# get the median
dams_data %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    median = median(Liter_size),
    IQR_low = quantile(Liter_size, 0.25),
    IQR_high = quantile(Liter_size, 0.75)
  )

ggplot(dams_data, aes(x = BPA_EXPOSURE, y = Liter_size)) +
  geom_boxplot(width = 0.4, outlier.shape = NA, alpha = 0.3) +
  geom_jitter(width = 0.08, size = 3) +
  stat_summary(fun = median,
               geom = "point",
               size = 6,
               shape = 18,
               color = "red") +
  theme_classic() +
  labs(y = "Litter size",
       x = "BPA Exposure")

####histogram check data distribution for females-----

ggplot(dams_data , aes(x = female_pups_number)) +
  geom_histogram(bins = 30, color = "black", fill = "skyblue") +
  theme_classic()

ggplot(dams_data, aes(sample = female_pups_number)) +
  stat_qq() +
  stat_qq_line() +
  theme_classic()

shapiro.test(dams_data$female_pups_number) #W = 0.83547, p-value = 0.05142
#The data is not normally distributed so analyzing the mean is not correct
#I should say let see what what happen with the median

####histogram check data distribution for males-----

ggplot(dams_data , aes(x = male_pups_number)) +
  geom_histogram(bins = 30, color = "black", fill = "skyblue") +
  theme_classic()

ggplot(dams_data, aes(sample = male_pups_number)) +
  stat_qq() +
  stat_qq_line() +
  theme_classic()

shapiro.test(dams_data$male_pups_number) #W = 0.89631, p-value = 0.2314
#The data is normally distributed so analyzing the mean is  correct
#I should say let see what what happen with the median


summary_stats <- dams_data %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    mean_Liter_size = mean(Liter_size, na.rm = TRUE),
    sem_Liter_size  = sd(Liter_size, na.rm = TRUE) / sqrt(n()),
    n_Liter_size    = n(),
    
    mean_gestation_days = mean(gestation_lenght_days, na.rm = TRUE),
    sem_gestation_days  = sd(gestation_lenght_days, na.rm = TRUE) / sqrt(n()),
    n_gestation_days    = n(),
    
    mean_female_pups = mean(female_pups_number, na.rm = TRUE),
    sem_female_pups  = sd(female_pups_number, na.rm = TRUE) / sqrt(n()),
    n_female_pups    = n(),
    
    mean_male_pups = mean(male_pups_number, na.rm = TRUE),
    sem_male_pups  = sd(male_pups_number, na.rm = TRUE) / sqrt(n()),
    n_male_pups    = n(),
    
    mean_F_M_sexratio = mean(F_M_sexratio, na.rm = TRUE),
    sem_F_M_sexratio  = sd(F_M_sexratio, na.rm = TRUE) / sqrt(n()),
    n_F_M_sexratio    = n()
  )


# First, define fill manually: YES -> grey pattern, NO -> white
summary_stats <- summary_stats %>%
  mutate(fill_color = ifelse(BPA_EXPOSURE == "YES", "pattern", "black"))

# Panel A example
pA <- ggplot(summary_stats, aes(x = BPA_EXPOSURE, y = mean_gestation_days)) +
  # draw NO and YES bars separately
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="NO"),
           aes(y = mean_gestation_days),
           fill = "black", color = "black", width = 0.6) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="YES"),
           aes(y = mean_gestation_days),
           fill = "gray", color = "black", width = 0.6) +
  geom_errorbar(aes(ymin = mean_gestation_days - sem_gestation_days,
                    ymax = mean_gestation_days + sem_gestation_days),
                width = 0.2, color = "black", size = 0.8) +
  labs(y = "Gestational days", x = "") +
  theme_classic(base_size = 14)

pA

# Panel B: Liter size
pB <- ggplot(summary_stats, aes(x = BPA_EXPOSURE, y = mean_Liter_size)) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="NO"),
           fill = "black", color = "black", width = 0.6) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="YES"),
           fill = "gray", color = "black", width = 0.6) +
  geom_errorbar(aes(ymin = mean_Liter_size - sem_Liter_size,
                    ymax = mean_Liter_size + sem_Liter_size),
                width = 0.2, color = "black", size = 0.8) +
  labs(y = "Liter size", x = "") +
  theme_classic(base_size = 14)

# Panel C: Female pups
pC <- ggplot(summary_stats, aes(x = BPA_EXPOSURE, y = mean_female_pups)) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="NO"),
           fill = "black", color = "black", width = 0.6) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="YES"),
           fill = "gray", color = "black", width = 0.6) +
  geom_errorbar(aes(ymin = mean_female_pups - sem_female_pups,
                    ymax = mean_female_pups + sem_female_pups),
                width = 0.2, color = "black", size = 0.8) +
  labs(y = "Female pups", x = "") +
  theme_classic(base_size = 14)

# Panel D: Male pups
pD <- ggplot(summary_stats, aes(x = BPA_EXPOSURE, y = mean_male_pups)) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="NO"),
           fill = "black", color = "black", width = 0.6) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="YES"),
           fill = "gray", color = "black", width = 0.6) +
  geom_errorbar(aes(ymin = mean_male_pups - sem_male_pups,
                    ymax = mean_male_pups + sem_male_pups),
                width = 0.2, color = "black", size = 0.8) +
  labs(y = "Male pups", x = "") +
  theme_classic(base_size = 14)

# Panel E: Female/male sex ratio
pE <- ggplot(summary_stats, aes(x = BPA_EXPOSURE, y = mean_F_M_sexratio)) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="NO"),
           fill = "black", color = "black", width = 0.6) +
  geom_col(data = summary_stats %>% filter(BPA_EXPOSURE=="YES"),
           fill = "gray", color = "black", width = 0.6) +
  geom_errorbar(aes(ymin = mean_F_M_sexratio - sem_F_M_sexratio,
                    ymax = mean_F_M_sexratio + sem_F_M_sexratio),
                width = 0.2, color = "black", size = 0.8) +
  labs(y = "Female/male sex ratio", x = "BPA EXPOSURE") +
  theme_classic(base_size = 14)

##plot---- 
(pA | pB) /
  (pC | pD) /
  pE +
  plot_annotation(tag_levels = 'A')

## stats of BPA on dams----
# List of parameters
parameters <- c("gestation_lenght_days", "Liter_size",
                "female_pups_number", "male_pups_number", "F_M_sexratio")

#Function to run appropriate test comparing YES vs NO
run_comparison <- function(param) {
  
  # Check normality per group
  normality <- dams_data %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      shapiro_p = if(length(unique(get(param))) > 1) {
        shapiro.test(get(param))$p.value
      } else {
        NA  # cannot test if all identical
      },
      .groups = "drop"
    )
  
  # Decide which test to use
  use_wilcox <- any(normality$shapiro_p < 0.05, na.rm = TRUE) | any(is.na(normality$shapiro_p))
  
  if (use_wilcox) {
    test_res <- wilcox.test(get(param) ~ BPA_EXPOSURE, data = dams_data)
    test_name <- "Wilcoxon"
  } else {
    test_res <- t.test(get(param) ~ BPA_EXPOSURE, data = dams_data)
    test_name <- "t-test"
  }
  
  data.frame(
    parameter = param,
    test = test_name,
    p_value = test_res$p.value
  )
}

# Run for all parameters and combine results
comparison_results <- lapply(parameters, run_comparison) %>% bind_rows()

comparison_results

#BODY WEIGHT (BW) ANALYSIS----
## BW separated by diet (HFD or HCD) ----
METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
filter(!grepl("-", ID)) %>%  #I eliminate from metadata all animals that were measured for NORT
  mutate(ID = as.numeric(ID)) 

BW_data <- read_csv("../data/BW.csv") %>% 
  filter(COHORT %in% c(16, 18)) %>% 
 filter(!ID ==9406) %>%  #9406 has a  weird pattern in locomotion
  mutate(DATE = ymd(DATE)) %>% 
  arrange(DATE) %>% 
  group_by(ID) %>% 
  mutate(
    bw_rel = 100 * (BW - first(BW)) / first(BW),
    body_lag = (lag(BW) - BW),
    day_rel = as.integer(as.Date(DATE) - as.Date(first(DATE)))
  ) %>% 
  left_join(METABPA, by= "ID") %>% 
  select(
    -SEX.y,
    -DIET_FORMULA.y,
    -COHORT.y
  ) %>% 
  rename(
    SEX = SEX.x,
    DIET_FORMULA = DIET_FORMULA.x,
    COHORT = COHORT.x
  ) %>% 
  mutate(
    week_rel = day_rel / 7
  ) %>% 
  mutate(week_rel = round( week_rel)) %>% 
  filter(week_rel<=18) 

BW_data  %>% 
  group_by(ID,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
 print(n = Inf)

BW_ID_summary <- BW_data %>% 
  group_by(ID, BPA_EXPOSURE, DIET_FORMULA) %>%
  summarise(
    n_ID = n_distinct(ID),
    .groups = "drop"
  )
# Export to CSV
write.csv(
  BW_ID_summary,
  "BW_ID_summary.csv",
  row.names = FALSE
)

BW_summary <- BW_data %>%
  group_by(week_rel,BPA_EXPOSURE,SEX,DIET_FORMULA) %>%
  summarise(
    mean_BW = mean(BW, na.rm = TRUE),
    sem_BW  = sd(BW, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) 

n_per_week <- BW_data %>%
  group_by(week_rel, SEX, BPA_EXPOSURE, DIET_FORMULA) %>%
  summarise(
    n_ID = n_distinct(ID),
    .groups = "drop"
  ) %>%
  arrange(SEX, DIET_FORMULA, BPA_EXPOSURE, week_rel)

print(n_per_week, n = Inf) #ok week 2 is a mess because actually there is no data for week 2 for cohort 3


### STATS females in HCD----
bw_fem_hcd <- BW_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(bw_fem_hcd)   # should be > 0
table(bw_fem_hcd$BPA_EXPOSURE)

fem_bw_hcd <- lmer(
  BW ~ week_rel * BPA_EXPOSURE + (1 | ID),
  data = bw_fem_hcd
)

anova(fem_bw_hcd)

emm_week_fem_hcd <- emmeans(
  fem_bw_hcd,
  ~ BPA_EXPOSURE | week_rel,
  at = list(week_rel = sort(unique(bw_fem_hcd$week_rel)))
)

week_contrasts_fem_hcd <- contrast(
  emm_week_fem_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

week_stats_fem_hcd <- as.data.frame(week_contrasts_fem_hcd) 
week_stats_fem_hcd
#so for females in HCD after week 8 BPA females are heavier than controls
#this difference in BW is extended until the end of the study (week 18)

### STATS females in HFD----

bw_fem_hfd <- BW_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(bw_fem_hfd)   # should be > 0
table(bw_fem_hfd$BPA_EXPOSURE)

fem_bw_hfd <- lmer(
  BW ~ week_rel * BPA_EXPOSURE + (1 | ID),
  data = bw_fem_hfd
)

anova(fem_bw_hfd)

emm_week_fem_hfd <- emmeans(
  fem_bw_hfd,
  ~ BPA_EXPOSURE | week_rel,
  at = list(week_rel = sort(unique(bw_fem_hfd$week_rel)))
)

week_contrasts_fem_hfd <- contrast(
  emm_week_fem_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

week_stats_fem_hfd <- as.data.frame(week_contrasts_fem_hfd) 
week_stats_fem_hfd 
#so for females in HFD they started with different BWs at week 0 so we can say nothing

### STATS males in HCD----

bw_male_hcd <- BW_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(bw_male_hcd)   # should be > 0
table(bw_male_hcd$BPA_EXPOSURE)

male_bw_hcd <- lmer(
  BW ~ week_rel * BPA_EXPOSURE + (1 | ID),
  data = bw_male_hcd
)

anova(male_bw_hcd)

emm_week_male_hcd <- emmeans(
  male_bw_hcd,
  ~ BPA_EXPOSURE | week_rel,
  at = list(week_rel = sort(unique(bw_male_hcd$week_rel)))
)

week_contrasts_male_hcd <- contrast(
  emm_week_male_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

week_stats_male_hcd <- as.data.frame(week_contrasts_male_hcd) 
week_stats_male_hcd
#so for males in HCD there is no weeks in which BPA in HCD males are heavier than controls

### STATS males in HFD----

bw_male_hfd <- BW_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(bw_male_hfd)   # should be > 0
table(bw_male_hfd$BPA_EXPOSURE)

male_bw_hfd <- lmer(
  BW ~ week_rel * BPA_EXPOSURE + (1 | ID),
  data = bw_male_hfd
)

anova(male_bw_hfd)

emm_week_male_hfd <- emmeans(
  male_bw_hfd,
  ~ BPA_EXPOSURE | week_rel,
  at = list(week_rel = sort(unique(bw_male_hfd$week_rel)))
)

week_contrasts_male_hfd <- contrast(
  emm_week_male_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

week_stats_male_hfd <- as.data.frame(week_contrasts_male_hfd) 
week_stats_male_hfd 
#so for males in HFD, the ones exposed to BPA are heavier than control after week 3 onward

### overal mix model ----
model <-lmer(
  BW ~ week_rel * BPA_EXPOSURE * SEX * DIET_FORMULA +
    (1 | ID),
  data = BW_data
)
emmeans(model, pairwise ~ BPA_EXPOSURE | SEX * DIET_FORMULA * week_rel)

#### STATS with baseline as a covariate (adjusts for BW starting differences)----

#Do BPA animals gain weight differently over time, independent of where they started?

baseline_bw <- BW_data %>%
  filter(week_rel == 0) %>%   # baseline timepoint
  select(ID, baseline_BW = BW)
BW_data2 <- BW_data %>%
  left_join(baseline_bw, by = "ID")
BW_data2 <- BW_data2 %>%
  select(ID, week_rel, BW, baseline_BW,SEX,BPA_EXPOSURE,DIET_FORMULA) 
BW_data2_no0 <- BW_data2 %>%
  filter(week_rel > 0)
#“Do BPA animals gain weight differently over time, controlling for baseline?
lmer(
  BW ~ week_rel * BPA_EXPOSURE * SEX * DIET_FORMULA +
    baseline_BW +
    (1 | ID),
  data = BW_data2_no0
)
emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "week_rel")

pairs(emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "week_rel"))

#After adjusting for baseline body weight
#BPA increases body weight gain rate in females and males under HFD
#Also BPA increases body weight gain rate in females under HCD but that is not true for males

#### plot A: BW over time separated by diet----

remove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)

BW_summary <- BW_data %>%
  group_by(week_rel, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_BW = mean(BW, na.rm = TRUE),
    sem_BW  = sd(BW, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

plot_bw_sex <- ggplot(
  BW_summary,
  aes(
    x = week_rel,
    y = mean_BW,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE
  )
) +
  geom_line(linewidth = 1) +
  geom_ribbon(
    aes(
      ymin = mean_BW - sem_BW,
      ymax = mean_BW + sem_BW
    ),
    alpha = 0.15,
    color = NA
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    x = "Weeks",
    y = "BW (g)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  theme_classic(base_size = 14)#+
 # scale_x_continuous(
 #   limits = c(0, 19),
  #  breaks = seq(0, 19, by = 2)
#  )

plot_bw_sex

####plot B: slopes of BW over time (Rate of BW gain (g/week)) ----

slopes <- as.data.frame(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "week_rel")
)
pairs(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "week_rel")
)

plot_bw_slopes <- ggplot(
  slopes,
  aes(x = BPA_EXPOSURE,
      y = week_rel.trend,
      color = BPA_EXPOSURE,
      shape = BPA_EXPOSURE)
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c("D12450Hi" = "HCD",
                       "D12451i"  = "HFD")
    )
  ) +
  labs(
    y = "Rate of BW gain (g/week)",
    x = "BPA exposure"
  ) +
  theme_classic(base_size = 14)+
  scale_shape_manual(values = c("NO" = 16, "YES" = 17))
plot_bw_slopes

#### BW at baseline (week 0) separated by diet----

BW_week0_raw <- BW_data %>% 
  filter(week_rel == 0)

BW_week0_sum <- BW_week0_raw %>% 
  group_by(BPA_EXPOSURE,SEX,DIET_FORMULA) %>% 
  summarise(
    mean_BW = mean(BW, na.rm = TRUE),
    sem_BW  = sd(BW, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )
#### STATS BW at baseline (week 0) separated by diet----
bw_week0HCF <- BW_week0_raw %>% 
  filter(DIET_FORMULA=="D12450Hi")
bw_week0HFD <- BW_week0_raw %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week0HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week0HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week0HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week0HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 
#No significant differences in BW at baseline between BPA-exposed and control groups within any sex and diet condition.
#### plot C: BW at baseline (week 0)----
plot_wk_0 <- ggplot(BW_week0_sum,
                    aes(x = BPA_EXPOSURE, y = mean_BW, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_BW - sem_BW,
        ymax = mean_BW + sem_BW),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = BW_week0_raw,
    aes(x = BPA_EXPOSURE, y = BW),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "BW (g) at baseline",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_wk_0 

#Baseline body weight did not differ significantly between BPA-exposed and control groups
#within each sex and diet condition, although small numerical differences were observed in some groups.

#### BW at week 18 separated by diet----

BW_week18_raw <- BW_data %>% 
  filter(week_rel == 18)

BW_week18_sum <- BW_week18_raw %>% 
  group_by(BPA_EXPOSURE,SEX,DIET_FORMULA) %>% 
  summarise(
    mean_BW = mean(BW, na.rm = TRUE),
    sem_BW  = sd(BW, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )
#### STATS BW at week 18 separated by diet----
bw_week18HCF <- BW_week18_raw %>% 
  filter(DIET_FORMULA=="D12450Hi")
bw_week18HFD <- BW_week18_raw %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week18HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week18HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week18HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  BW ~ BPA_EXPOSURE,
  data = bw_week18HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

# significant differences in BW at week 18 between BPA-exposed and control females in both OD. 

#### plot D: BW at week 18----
plot_wk_18<- ggplot(BW_week18_sum,
                    aes(x = BPA_EXPOSURE, y = mean_BW, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_BW - sem_BW,
        ymax = mean_BW + sem_BW),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = BW_week18_raw,
    aes(x = BPA_EXPOSURE, y = BW),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "BW (g) at week 18",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_wk_18

# FIGURE 1 BW  ----
y_min <- min(c(BW_week0_raw$BW, BW_week18_raw$BW), na.rm = TRUE)
y_max <- max(c(BW_week0_raw$BW, BW_week18_raw$BW), na.rm = TRUE)

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

sex_colors <- c("F" = "#CC79A7", "M" = "#009E73")  # optional if plotting sex directly

plot_bw_sex <- plot_bw_sex +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+ 
   remove_facet_frames


plot_bw_slopes <- plot_bw_slopes +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme(legend.position = "none")+ 
  remove_facet_frames

plot_wk_0 <- plot_wk_0 +
  labs(tag = "C") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+ 
  remove_facet_frames

plot_wk_18 <- plot_wk_18 +
  labs(tag = "D") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+ 
  remove_facet_frames

combined_plot <- (plot_bw_sex | plot_bw_slopes) /
  (plot_wk_0   | plot_wk_18) 


combined_plot

# BODY COMPOSITION ANALYSIS----

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv")%>% 
  filter(!grepl("-", ID)) %>%  #I eliminate from metadata all animals that were measured for NORT
  mutate(ID = as.numeric(ID)) 

echoMRI_data <- read_csv("~/Documents/GitHub/data/data/echomri.csv") %>%
  filter(COHORT %in% c(15,16,18)) %>% 
  filter(!grepl("-", ID)) 

echoMRI_data <- echoMRI_data %>% 
  mutate(ID = as.numeric(ID)) %>% 
  filter(!ID ==9406) %>%  #9406 has a  weird pattern in locomotion %>%  #9406 has a  weird pattern in locomotion so we exclude this animal from all the analyses
  #9354 last measurement were done after 26 wks with the OD 
group_by(ID) %>%
  arrange(Date) %>% 
  select(ID, Date, Fat, Lean, adiposity_index,COHORT,DIET_FORMULA,Weight) %>% 
  left_join(METABPA, by= "ID") %>% 
  ungroup() %>% 
  select(
    -DIET_FORMULA.y,
    -COHORT.y) %>% 
  rename(
    DIET_FORMULA = DIET_FORMULA.x,
    COHORT = COHORT.x) %>% 
  filter(!(DIET_FORMULA == "2918_teklad_Irradiated_Global_18%_Protein_Rodent_Diet"))

echoMRI_data <- echoMRI_data %>% 
  ungroup() %>% 
  group_by(ID) %>% 
  mutate(fat_perc = (Fat/Weight)*100,
         lean_perc = (Lean/Weight)*100)

## Date assignation for longitudinal analysis ----

echoMRI_data %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

echoMRI_data_comparisons_collapsed <- echoMRI_data %>% 
  mutate(
    n_measurement= case_when(
      COHORT == 15 & Date == "2025-04-29" ~ "0",
      COHORT == 16 & Date == "2025-08-04" ~ "0",
      COHORT == 18 & Date %in% c("2026-01-21", "2026-01-23") ~ "0",
      COHORT == 15 & Date == "2025-05-28" ~ "4",
      COHORT == 16 & Date == "2025-09-09" ~ "4", #really this is 5 wks
      COHORT == 18 & Date == "2026-02-23" ~ "4", #really this is 4.5 wks
      COHORT == 15 & Date == "2025-07-07" ~ "10",
      COHORT == 16 & Date == "2025-10-07" ~ "10", #really 9 wks
      COHORT == 18 & Date == "2026-04-01" ~  "10",
      COHORT == 15 & Date == "2025-08-01" ~ "13",
      COHORT == 16 & Date == "2025-11-17" ~ "13", #really this is 15 wks
      COHORT == 18 & Date == "2026-04-29" ~ "13",  
      COHORT == 15 & Date == "2025-09-09" ~ "19", #ID 9354 was not measured 
      COHORT == 16 & Date == "2025-12-18" ~ "19",
      COHORT == 18 & Date == "2026-06-03" ~ "19",
      COHORT == 15 & Date == "2025-10-07" ~ "23",
      COHORT == 16 & Date == "2026-01-09" ~ "23", #really this is 22 wks ,
      COHORT == 18 & Date == "2026-07-08" ~ "23"
    )) %>% 
  mutate(
    n_measurement = as.numeric(
      n_measurement,
      levels = c("0", "4", "10", "13", "19", "23")
    )
  ) %>% 
  filter(!n_measurement ==23) %>%   # for being consistent with BW data we will consider end of the study as week 19
 ungroup()

echoMRI_data_comparisons_collapsed %>% 
  group_by(n_measurement) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) #we have 1 animal less than BW analysis, ID 9354 was not measured 

### ADIPOSITY INDEX----
### plot A: Adiposity index over time separated by diet ----

AI_summary <- echoMRI_data_comparisons_collapsed %>%
  group_by(n_measurement, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_ai = mean(adiposity_index, na.rm = TRUE),
    sem_ai  = sd(adiposity_index, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

plot_ai_sex <- ggplot(
  AI_summary,
  aes(
    x = n_measurement,
    y = mean_ai,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE,
    group = BPA_EXPOSURE
  )
) +
  geom_line(linewidth = 1) +
  #geom_point(size = 2) +
  geom_ribbon(
    aes(
      ymin = mean_ai - sem_ai,
      ymax = mean_ai + sem_ai
    ),
    alpha = 0.15,
    color = NA
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    x = "Weeks",
    y = "Adiposity index (fat/lean mass)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "gray40")) +
  theme_classic(base_size = 14) 

plot_ai_sex

### STATS females in HCD----

ai_data <- echoMRI_data_comparisons_collapsed %>% 
  select(ID,Date,adiposity_index,SEX,BPA_EXPOSURE,COHORT,n_measurement,DIET_FORMULA)

ai_fem_hcd <- ai_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(ai_fem_hcd)   # should be > 0
table(ai_fem_hcd$BPA_EXPOSURE)

fem_ai_hcd <- lmer(
  adiposity_index ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = ai_fem_hcd
)

anova(fem_ai_hcd)

emm_n_measurement_fem_hcd <- emmeans(
  fem_ai_hcd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(ai_fem_hcd$n_measurement)))
)

n_measurement_contrasts_fem_hcd <- contrast(
  emm_n_measurement_fem_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_fem_hcd <- as.data.frame(n_measurement_contrasts_fem_hcd) 
n_measurement_stats_fem_hcd
#so for females in HCD after week 13 BPA females has more ai than controls
#this difference in ai is extended until the end of the study (week 19)


### STATS females in HFD----

ai_fem_hfd <- ai_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(ai_fem_hfd)   # should be > 0
table(ai_fem_hfd$BPA_EXPOSURE)

fem_ai_hfd <- lmer(
  adiposity_index ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = ai_fem_hfd
)

anova(fem_ai_hfd)

emm_n_measurement_fem_hfd <- emmeans(
  fem_ai_hfd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(ai_fem_hfd$n_measurement)))
)

n_measurement_contrasts_fem_hfd <- contrast(
  emm_n_measurement_fem_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_fem_hfd <- as.data.frame(n_measurement_contrasts_fem_hfd) 
n_measurement_stats_fem_hfd
#so for females in HFD after week 10 BPA females has more ai than controls
#this difference in ai is extended until the end of the study (week 19)

### STATS males in HCD----

ai_m_hcd <- ai_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(ai_m_hcd)   # should be > 0
table(ai_m_hcd$BPA_EXPOSURE)

m_ai_hcd <- lmer(
  adiposity_index ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = ai_m_hcd
)

anova(m_ai_hcd)

emm_n_measurement_m_hcd <- emmeans(
  m_ai_hcd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(ai_m_hcd$n_measurement)))
)

n_measurement_contrasts_m_hcd <- contrast(
  emm_n_measurement_m_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_m_hcd <- as.data.frame(n_measurement_contrasts_m_hcd) 
n_measurement_stats_m_hcd
#so for males in HCD there is no weeks in which BPA males has more ai than controls


### STATS males in HFD----

ai_m_hfd <- ai_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(ai_m_hfd)   # should be > 0
table(ai_m_hfd$BPA_EXPOSURE)

m_ai_hfd <- lmer(
  adiposity_index ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = ai_m_hfd
)

anova(m_ai_hfd)

emm_n_measurement_m_hfd <- emmeans(
  m_ai_hfd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(ai_m_hfd$n_measurement)))
)

n_measurement_contrasts_m_hfd <- contrast(
  emm_n_measurement_m_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_m_hfd <- as.data.frame(n_measurement_contrasts_m_hfd) 
n_measurement_stats_m_hfd
#so for males in HfD there is no weeks in which BPA males has more ai than controls

### STATS Adiposity index with baseline as a covariate (adjusts for AI starting differences)----
baseline_AI <- echoMRI_data_comparisons_collapsed %>%
  filter(n_measurement ==0) %>%   # baseline timepoint
  select(ID, baseline_ai = adiposity_index)
AI_data2 <- echoMRI_data_comparisons_collapsed %>%
  left_join(baseline_AI, by = "ID")
AI_data2 <- AI_data2 %>%
  select(ID, n_measurement, adiposity_index, baseline_ai,SEX,BPA_EXPOSURE,DIET_FORMULA) 

#Do BPA animals change adiposity index differently over time, after accounting for where they started, within each sex and diet?
AI_data2_no0 <- AI_data2 %>%
  filter(n_measurement >0)

#“Do BPA animals gain weight differently over time, controlling for baseline?
model <- lmer(
  adiposity_index ~ n_measurement * BPA_EXPOSURE * SEX * DIET_FORMULA +
    baseline_ai +
    (1 | ID),
  data = AI_data2_no0
)

###plot B: slopes of adiposity index over time (Rate of change in adiposity index (per week))----

emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")

pairs(emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement"))

slopes_ai <- as.data.frame(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
)
slopes_ai 

plot_ai_slopes <- ggplot(
  slopes_ai,
  aes(
    x = BPA_EXPOSURE,
    y = n_measurement.trend,
    color = BPA_EXPOSURE,
    shape = BPA_EXPOSURE
  )
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    y = "Rate of change in adiposity index (per week)",
    x = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

plot_ai_slopes

### Adiposity index at baseline (week 0) separated by diet----
AI_week0<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 0) 

AI_week0 %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

AI_week0_sum <- AI_week0  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_AI_0 = mean(adiposity_index, na.rm = TRUE),
    sem_AI_0  = sd(adiposity_index, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for adiposity index at baseline (week 0)----
ai_week0HCF <- AI_week0 %>% 
  filter(DIET_FORMULA=="D12450Hi")
ai_week0HFD <-  AI_week0 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  adiposity_index ~ BPA_EXPOSURE,
  data = ai_week0HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  adiposity_index  ~ BPA_EXPOSURE,
  data = ai_week0HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  adiposity_index  ~ BPA_EXPOSURE,
  data = ai_week0HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  adiposity_index  ~ BPA_EXPOSURE,
  data = ai_week0HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot C: adiposity index at baseline (week 0)----
plot_ai_0 <- ggplot(AI_week0_sum ,
                    aes(x = BPA_EXPOSURE, y = mean_AI_0, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_AI_0 - sem_AI_0,
        ymax = mean_AI_0 + sem_AI_0),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = AI_week0,
    aes(x = BPA_EXPOSURE, y = adiposity_index),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "Adiposity index at baseline",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_ai_0 

### Adiposity index at week 19 separated by diet----
AI_week19<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 19) 

AI_week19 %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

AI_week19_sum <- AI_week19  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_AI_19 = mean(adiposity_index, na.rm = TRUE),
    sem_AI_19  = sd(adiposity_index, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for adiposity index at week 19----
ai_week19HCF <- AI_week19 %>% 
  filter(DIET_FORMULA=="D12450Hi")
ai_week19HFD <-  AI_week19 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  adiposity_index ~ BPA_EXPOSURE,
  data = ai_week19HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  adiposity_index  ~ BPA_EXPOSURE,
  data = ai_week19HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  adiposity_index  ~ BPA_EXPOSURE,
  data = ai_week19HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  adiposity_index  ~ BPA_EXPOSURE,
  data = ai_week19HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot D: adiposity index at week 19----
plot_ai_19 <- ggplot(AI_week19_sum ,
                    aes(x = BPA_EXPOSURE, y = mean_AI_19, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_AI_19 - sem_AI_19,
        ymax = mean_AI_19 + sem_AI_19),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = AI_week19,
    aes(x = BPA_EXPOSURE, y = adiposity_index),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "Adiposity index at week 19",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_ai_19

# FIGURE 2 ADIPOSITY INDEX  ----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Common y-axis for week 0 and week 19 AI plots
y_min <- min(c(AI_week0$adiposity_index, AI_week19$adiposity_index), na.rm = TRUE)
y_max <- max(c(AI_week0$adiposity_index, AI_week19$adiposity_index), na.rm = TRUE)


remove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)
# Figure AI ----

plot_ai_sex <- plot_ai_sex +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  remove_facet_frames

plot_ai_slopes <- plot_ai_slopes +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme(legend.position = "none")+
  remove_facet_frames

plot_ai_0 <- plot_ai_0 +
  labs(tag = "C") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+
  remove_facet_frames

plot_ai_19 <- plot_ai_19 +
  labs(tag = "D") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+
  remove_facet_frames

combined_plot <- (plot_ai_sex | plot_ai_slopes) /
  (plot_ai_0   | plot_ai_19)

combined_plot

#ALTERNATIVE ANALYSIS ----
#delta Adiposity index, lean mass and fat mass
## data preparation

echoMRI_data_comparisons_collapsed_delta <- echoMRI_data_comparisons_collapsed %>% 
  filter(n_measurement %in% c(0, 19)) %>% 
  filter(COHORT %in% c(15, 16)) %>%   # Cohort 18 is still in progress
  select(ID, SEX, DIET_FORMULA, COHORT, BPA_EXPOSURE, n_measurement, Fat,Lean,adiposity_index) %>% 
  tidyr::pivot_wider(
    names_from = n_measurement,
    values_from = c(Fat, Lean, adiposity_index),
    names_prefix = "wk_"
  ) %>% 
  mutate(
    delta_Fat = Fat_wk_19 - Fat_wk_0,
    delta_Lean = Lean_wk_19 - Lean_wk_0,
    delta_adiposity_index = adiposity_index_wk_19 - adiposity_index_wk_0
  )

#### plot B: delta adiposity index ( week 19 - week 0) 
delta_adiposity_indexplot <- ggplot(echoMRI_data_comparisons_collapsed_delta,
                                    aes(x = BPA_EXPOSURE, y = delta_adiposity_index, fill = BPA_EXPOSURE)) +
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black"
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "black")) +
  labs(
    x = "BPA exposure",
    y = expression(Delta*" adiposity index (week 19–0)")
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

delta_adiposity_indexplot

### STATS delta adiposity index ( week 19 - week 0) 
echoMRI_data_comparisons_collapsed_delta %>%
  group_by(SEX, DIET_FORMULA) %>%
  group_modify(~ tidy(t.test(delta_adiposity_index ~ BPA_EXPOSURE, data = .x)))

##Figure alternative ADIPOSITY INDEX
plot_ai_sex  <- plot_ai_sex  + labs(tag = "A")+
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "gray40"))
delta_adiposity_indexplot <- delta_adiposity_indexplot + labs(tag = "B") + 
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) 
  plot_ai_slopes<- plot_ai_slopes + labs(tag = "C")+ 
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17))+
  theme(legend.position = "none")

combined_plot <- plot_ai_sex | delta_adiposity_indexplot| plot_ai_slopes
combined_plot

#### STATS delta Fat ( week 19 - week 0) 
echoMRI_data_comparisons_collapsed_delta %>%
  group_by(SEX, DIET_FORMULA) %>%
  group_modify(~ tidy(t.test(delta_Fat ~ BPA_EXPOSURE, data = .x)))
##### plot alternative: delta fat mass ( week 19 - week 0) 
delta_fatplot <- ggplot(echoMRI_data_comparisons_collapsed_delta,
                        aes(x = BPA_EXPOSURE, y = delta_Fat, fill = BPA_EXPOSURE)) +
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black"
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "black")) +
  labs(
    x = "BPA exposure",
    y = expression(Delta*" Fat mass (g, week 19–0)")
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

delta_fatplot

#### STATS delta lean ( week 19 - week 0) 
echoMRI_data_comparisons_collapsed_delta %>%
  group_by(SEX, DIET_FORMULA) %>%
  group_modify(~ tidy(t.test(delta_Lean ~ BPA_EXPOSURE, data = .x)))

#BPA increases lean mass gain in females under HFD
# BPA does not significantly affect fat mass gain
# BPA effects in males are minimal or absent
# Δ analyses show trends consistent with longitudinal models but are less sensitive


##### plot alternative: delta lean mass ( week 19 - week 0) 
delta_leanplot <- ggplot(echoMRI_data_comparisons_collapsed_delta,
                        aes(x = BPA_EXPOSURE, y = delta_Lean, fill = BPA_EXPOSURE)) +
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black"
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "black")) +
  labs(
    x = "BPA exposure",
    y = expression(Delta*" Lean mass (g, week 19–0)")
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

delta_leanplot

### FAT MASS ---
## plot A: fat mass  separated by diet over time----

fat_summary <- echoMRI_data_comparisons_collapsed %>%
  group_by(n_measurement, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_fat = mean(Fat, na.rm = TRUE),
    sem_fat  = sd(Fat, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

plot_fat_sex <- ggplot(
  fat_summary,
  aes(
    x = n_measurement,
    y = mean_fat,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE,
    group = BPA_EXPOSURE
  )
) +
  geom_line(linewidth = 1) +
  #geom_point(size = 2) +
  geom_ribbon(
    aes(
      ymin = mean_fat - sem_fat,
      ymax = mean_fat + sem_fat
    ),
    alpha = 0.15,
    color = NA
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    x = "Weeks",
    y = "Fat mass in g",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "gray40")) +
  theme_classic(base_size = 14)

plot_fat_sex

## STATS with baseline as a covariate (adjusts for fat mass starting differences)----

baseline_fat <- echoMRI_data_comparisons_collapsed %>%
  filter(n_measurement ==0) %>%   # baseline timepoint
  select(ID, baseline_fat = Fat)
fat_data2 <- echoMRI_data_comparisons_collapsed %>%
  left_join(baseline_fat, by = "ID")
fat_data2 <- fat_data2 %>%
  select(ID, n_measurement,Fat, baseline_fat,SEX,BPA_EXPOSURE,DIET_FORMULA) 

#Do BPA animals change fat mass differently over time, after accounting for where they started, within each sex and diet?
fat_data2_no0 <- fat_data2 %>%
  filter(n_measurement >0)

#“Do BPA animals gain fat mass differently over time, controlling for baseline?
model <- lmer(
  Fat ~ n_measurement * BPA_EXPOSURE * SEX * DIET_FORMULA +
    baseline_fat +
    (1 | ID),
  data = fat_data2_no0
)

emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")

pairs(emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement"))

####plot B: slopes of fat mass over time (Rate of fat mass gain (g/week)) ----

slopes_fat <- as.data.frame(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
)


plot_fat_slopes <- ggplot(
  slopes_fat,
  aes(
    x = BPA_EXPOSURE,
    y = n_measurement.trend,
    color = BPA_EXPOSURE,
    shape = BPA_EXPOSURE
  )
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    y = "Rate of fat mass gain (g/week)",
    x = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

plot_fat_slopes

### Fat mass at baseline (week 0) separated by diet----
fat_week0<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 0) 

fat_week0 %>% 
  group_by(SEX,BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

fat_week0_sum <- fat_week0  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_fat_0 = mean(Fat, na.rm = TRUE),
    sem_fat_0  = sd(Fat, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for fat mass at baseline (week 0)----
fat_week0HCF <- fat_week0 %>% 
  filter(DIET_FORMULA=="D12450Hi")
fat_week0HFD <-  fat_week0 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  Fat ~ BPA_EXPOSURE,
  data = fat_week0HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  Fat  ~ BPA_EXPOSURE,
  data =fat_week0HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  Fat  ~ BPA_EXPOSURE,
  data = fat_week0HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  Fat  ~ BPA_EXPOSURE,
  data = fat_week0HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot C: fat mass at baseline (week 0)----
plot_fat_0 <- ggplot(fat_week0_sum ,
                    aes(x = BPA_EXPOSURE, y = mean_fat_0, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_fat_0 - sem_fat_0,
        ymax = mean_fat_0 + sem_fat_0),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = fat_week0,
    aes(x = BPA_EXPOSURE, y = Fat),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "Fat mass (g) at baseline",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_fat_0 

### Fat mass at week 19 separated by diet----
fat_week19<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 19) 

fat_week19 %>% 
  group_by(SEX,BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

fat_week19_sum <- fat_week19  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_fat_19_perc = mean(fat_perc, na.rm = TRUE),
    sem_fat_19_perc  = sd(fat_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for fat mass at week 19----
fat_week19HCF <- fat_week19 %>% 
  filter(DIET_FORMULA=="D12450Hi")
fat_week19HFD <-  fat_week19 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  fat_perc ~ BPA_EXPOSURE,
  data = fat_week19HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_week19HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_week19HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_week19HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot D: fat mass at week 19----
plot_fat_19 <- ggplot(fat_week19_sum ,
                     aes(x = BPA_EXPOSURE, y = mean_fat_19_perc, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_fat_19_perc - sem_fat_19_perc,
        ymax = mean_fat_19_perc + sem_fat_19_perc),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = fat_week19,
    aes(x = BPA_EXPOSURE, y = fat_perc),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "Fat mass (%) at week 19 [(fat mass/BW)*100]",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_fat_19

## FIGURE FAT MASS  ----
# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Common y-axis for baseline and week 19 plots
y_min <- min(c(fat_week0$fat_perc, fat_week19$fat_perc), na.rm = TRUE)
y_max <- max(c(fat_week0$fat_perc, fat_week19$fat_perc), na.rm = TRUE)

## Figure fat mass ----

plot_fat_sex <- plot_fat_sex +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)

plot_fat_slopes <- plot_fat_slopes +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme(legend.position = "none")

plot_fat_0 <- plot_fat_0 +
  labs(tag = "C") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")

plot_fat_19 <- plot_fat_19 +
  labs(tag = "D") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")

combined_plot <- (plot_fat_sex | plot_fat_slopes) /
  (plot_fat_0   | plot_fat_19)

combined_plot

### LEAN MASS----
## plot A: lean mass separated by diet over time----
lean_summary <- echoMRI_data_comparisons_collapsed %>%
  group_by(n_measurement, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_lean = mean(Lean, na.rm = TRUE),
    sem_lean  = sd(Lean, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

plot_lean_sex <- ggplot(
  lean_summary,
  aes(
    x = n_measurement,
    y = mean_lean,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE,
    group = BPA_EXPOSURE
  )
) +
  geom_line(linewidth = 1) +
  #geom_point(size = 2) +
  geom_ribbon(
    aes(
      ymin = mean_lean - sem_lean,
      ymax = mean_lean + sem_lean
    ),
    alpha = 0.15,
    color = NA
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    x = "Weeks",
    y = "Lean mass (g)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "gray40")) +
  theme_classic(base_size = 14)

plot_lean_sex

## STATS with baseline as a covariate (adjusts for lean mass starting differences)----

baseline_lean <- echoMRI_data_comparisons_collapsed %>%
  filter(n_measurement ==0) %>%   # baseline timepoint
  select(ID, baseline_lean = Lean)
lean_data2 <- echoMRI_data_comparisons_collapsed %>%
  left_join(baseline_lean, by = "ID")
lean_data2 <- lean_data2 %>%
  select(ID, n_measurement, Lean, baseline_lean,SEX,BPA_EXPOSURE,DIET_FORMULA) 

#Do BPA animals change lean mass differently over time, after accounting for where they started, within each sex and diet?
lean_data2_no0 <- lean_data2 %>%
  filter(n_measurement >0)

#“Do BPA animals lean mass differently over time, controlling for baseline?
model <- lmer(
  Lean ~ n_measurement * BPA_EXPOSURE * SEX * DIET_FORMULA +
    baseline_lean +
    (1 | ID),
  data = lean_data2_no0
)

emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
pairs(emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement"))

####plot B: slopes of lean mass over time (Rate of lean mass gain (g/week)) ----

slopes_lean <- as.data.frame(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
)
plot_lean_slopes <- ggplot(
  slopes_lean,
  aes(
    x = BPA_EXPOSURE,
    y = n_measurement.trend,
    color = BPA_EXPOSURE,
    shape = BPA_EXPOSURE
  )
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    y = "Rate of lean mass gain (g/week)",
    x = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")
plot_lean_slopes

### lean mass at baseline (week 0) separated by diet----
lean_week0<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 0) 

lean_week0 %>% 
  group_by(SEX,BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

lean_week0_sum <- lean_week0  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_lean_0 = mean(Lean, na.rm = TRUE),
    sem_lean_0  = sd(Lean, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for lean mass at baseline (week 0)----
lean_week0HCF <- lean_week0 %>% 
  filter(DIET_FORMULA=="D12450Hi")
lean_week0HFD <-  lean_week0 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  Lean ~ BPA_EXPOSURE,
  data = lean_week0HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  Lean  ~ BPA_EXPOSURE,
  data =lean_week0HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
 Lean  ~ BPA_EXPOSURE,
  data = lean_week0HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  Lean  ~ BPA_EXPOSURE,
  data = lean_week0HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot C: lean mass at baseline (week 0)----
plot_lean_0 <- ggplot(lean_week0_sum ,
                     aes(x = BPA_EXPOSURE, y = mean_lean_0, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_lean_0 - sem_lean_0,
        ymax = mean_lean_0 + sem_lean_0),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = lean_week0,
    aes(x = BPA_EXPOSURE, y = Lean),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "Lean mass (g) at baseline",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_lean_0 

### lean mass at week 19 separated by diet----
lean_week19<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 19) 

lean_week19 %>% 
  group_by(SEX,BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

lean_week19_sum <- lean_week19  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_lean_19 = mean(Lean, na.rm = TRUE),
    sem_lean_19  = sd(Lean, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for lean mass at week 19----
lean_week19HCF <- lean_week19 %>% 
  filter(DIET_FORMULA=="D12450Hi")
lean_week19HFD <-  lean_week19 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  Lean ~ BPA_EXPOSURE,
  data = lean_week19HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  Lean  ~ BPA_EXPOSURE,
  data = lean_week19HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  Lean  ~ BPA_EXPOSURE,
  data = lean_week19HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
 Lean ~ BPA_EXPOSURE,
  data = lean_week19HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot D: lean mass at week 19----
plot_lean_19 <- ggplot(lean_week19_sum ,
                      aes(x = BPA_EXPOSURE, y = mean_lean_19, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_lean_19 - sem_lean_19,
        ymax = mean_lean_19 + sem_lean_19),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = lean_week19,
    aes(x = BPA_EXPOSURE, y = Lean),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "Lean mass (g) at week 19",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_lean_19

# FIGURE 4 LEAN MASS  ----
# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Common y-axis for week 0 and week 19 lean mass plots
y_min <- min(c(lean_week0$Lean, lean_week19$Lean), na.rm = TRUE)
y_max <- max(c(lean_week0$Lean, lean_week19$Lean), na.rm = TRUE)

# Panel A: longitudinal lean mass
plot_lean_sex <- plot_lean_sex +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)

# Panel B: rate of lean mass gain
plot_lean_slopes <- plot_lean_slopes +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme(legend.position = "none")

# Panel C: lean mass at baseline
plot_lean_0 <- plot_lean_0 +
  labs(tag = "C") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")


# Panel D: lean mass at week 19
plot_lean_19 <- plot_lean_19 +
  labs(tag = "D") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")

# Combined figure
combined_plot <- (plot_lean_sex | plot_lean_slopes) /
  (plot_lean_0   | plot_lean_19)

combined_plot

# FAT MASS PERCENTAGE----

## plot A: fat % (fat mass/bw) separated by diet over time----
fat_perc_summary <- echoMRI_data_comparisons_collapsed %>%
  group_by(n_measurement, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_fat_perc = mean(fat_perc, na.rm = TRUE),
    sem_fat_perc  = sd(fat_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

echoMRI_data_comparisons_collapsed %>% 
select(ID,Date,DIET_FORMULA,BPA_EXPOSURE,SEX,fat_perc,n_measurement) %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 


plot_fat_perc_sex <- ggplot(
  fat_perc_summary,
  aes(
    x = n_measurement,
    y = mean_fat_perc,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE,
    group = BPA_EXPOSURE
  )
) +
  geom_line(linewidth = 1) +
  #geom_point(size = 2) +
  geom_ribbon(
    aes(
      ymin = mean_fat_perc - sem_fat_perc,
      ymax = mean_fat_perc + sem_fat_perc
    ),
    alpha = 0.15,
    color = NA
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    x = "Weeks",
    y = "% fat  (fat mass/BW)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "gray40")) +
  theme_classic(base_size = 14)

plot_fat_perc_sex


### STATS % fat mass (generalities)----

fatper_data <- echoMRI_data_comparisons_collapsed %>% 
  select(ID,Date,fat_perc,SEX,BPA_EXPOSURE,COHORT,n_measurement,DIET_FORMULA)

#### females in HCD----

fatper_fem_hcd <- fatper_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(fatper_fem_hcd)   # should be > 0
table(fatper_fem_hcd$BPA_EXPOSURE)

fem_fatper_hcd <- lmer(
  fat_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = fatper_fem_hcd
)

anova(fem_fatper_hcd)

emm_n_measurement_fem_hcd <- emmeans(
  fem_fatper_hcd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(fatper_fem_hcd$n_measurement)))
)

n_measurement_contrasts_fem_hcd <- contrast(
  emm_n_measurement_fem_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_fem_hcd <- as.data.frame(n_measurement_contrasts_fem_hcd) 
n_measurement_stats_fem_hcd
#so for females in HCD after week 10 and before 13 BPA females has more fat percentage than controls
#this difference in ai is extended until the end of the study (week 19)

#### females in HFD----

fatper_fem_hfd <- fatper_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(fatper_fem_hfd)   # should be > 0
table(fatper_fem_hfd$BPA_EXPOSURE)

fem_fatper_hfd <- lmer(
  fat_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = fatper_fem_hfd
)

anova(fem_fatper_hfd)

emm_n_measurement_fem_hfd <- emmeans(
  fem_fatper_hfd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(fatper_fem_hfd$n_measurement)))
)

n_measurement_contrasts_fem_hfd <- contrast(
  emm_n_measurement_fem_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_fem_hfd <- as.data.frame(n_measurement_contrasts_fem_hfd) 
n_measurement_stats_fem_hfd
#so for females in HFD after week 10 BPA females has more fat percentage than controls
#this difference in fat % is extended until the end of the study (week 19)

#### males in HCD----

fatper_m_hcd <- fatper_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(fatper_m_hcd)   # should be > 0
table(fatper_m_hcd$BPA_EXPOSURE)

m_fatper_hcd <- lmer(
  fat_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = fatper_m_hcd
)

anova(m_fatper_hcd)

emm_n_measurement_m_hcd <- emmeans(
  m_fatper_hcd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(fatper_m_hcd$n_measurement)))
)

n_measurement_contrasts_m_hcd <- contrast(
  emm_n_measurement_m_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_m_hcd <- as.data.frame(n_measurement_contrasts_m_hcd) 
n_measurement_stats_m_hcd
#so for males in HCD there is no days in which BPA exposed ones 
#showed higuer fat mass percentage than controls

####males in HFD----

fatper_m_hfd <- fatper_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(fatper_m_hfd)   # should be > 0
table(fatper_m_hfd$BPA_EXPOSURE)

m_fatper_hfd <- lmer(
  fat_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = fatper_m_hfd
)

anova(m_fatper_hfd)

emm_n_measurement_m_hfd <- emmeans(
  m_fatper_hfd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(fatper_m_hfd$n_measurement)))
)

n_measurement_contrasts_m_hfd <- contrast(
  emm_n_measurement_m_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_m_hfd <- as.data.frame(n_measurement_contrasts_m_hfd) 
n_measurement_stats_m_hfd
#so for males in HFD there is no days in which BPA exposed ones 
#showed higuer fat mass percentage than controls

## STATS with baseline as a covariate (adjusts for % fat mass starting differences)----

baseline_fat_perc <- echoMRI_data_comparisons_collapsed %>%
  filter(n_measurement ==0) %>%   # baseline timepoint
  select(ID, baseline_fat_perc = fat_perc)
fat_perc_data2 <- echoMRI_data_comparisons_collapsed %>%
  left_join(baseline_fat_perc, by = "ID")
fat_perc_data2 <- fat_perc_data2 %>%
  select(ID, n_measurement, fat_perc, baseline_fat_perc,SEX,BPA_EXPOSURE,DIET_FORMULA) 

fat_perc_data2  %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

#Do BPA animals change % fat mass differently over time, after accounting for where they started, within each sex and diet?
fat_perc_data2_no0 <- fat_perc_data2 %>%
  filter(n_measurement >0)

#“Do BPA animals % fat mass differently over time, controlling for baseline?
model <- lmer(
  fat_perc ~ n_measurement * BPA_EXPOSURE * SEX * DIET_FORMULA +
    baseline_fat_perc +
    (1 | ID),
  data = fat_perc_data2_no0
)

emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
pairs(emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement"))

####plot B: slopes of % fat mass over time (Rate of % fat gain (g/week)) ----

slopes_fat_perc <- as.data.frame(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
)
plot_fat_perc_slopes <- ggplot(
  slopes_fat_perc,
  aes(
    x = BPA_EXPOSURE,
    y = n_measurement.trend,
    color = BPA_EXPOSURE,
    shape = BPA_EXPOSURE
  )
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    y = "Rate of % fat gain (g/week)",
    x = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")
plot_fat_perc_slopes

### fat mass percentage (fat/BW)*100 at baseline (week 0) separated by diet----
fat_perc_week0<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 0) 

fat_perc_week0 %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

fat_perc_week0_sum <- fat_perc_week0  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_fat_perc_0 = mean(fat_perc, na.rm = TRUE),
    sem_fat_perc_0  = sd(fat_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )
### STATS for percentage of fat at baseline (week 0)----
fat_perc_week0HCF <- fat_perc_week0 %>% 
  filter(DIET_FORMULA=="D12450Hi")
fat_perc_week0HFD <-  fat_perc_week0 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  fat_perc ~ BPA_EXPOSURE,
  data = fat_perc_week0HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data =fat_perc_week0HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_perc_week0HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_perc_week0HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot C: % fat mass at baseline (week 0)----
plot_fat_perc_0 <- ggplot(fat_perc_week0_sum ,
                      aes(x = BPA_EXPOSURE, y = mean_fat_perc_0, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_fat_perc_0 - sem_fat_perc_0,
        ymax = mean_fat_perc_0 + sem_fat_perc_0),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = fat_perc_week0,
    aes(x = BPA_EXPOSURE, y = fat_perc),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "% of fat relative to BW at baseline",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_fat_perc_0 

### Percentage of fat/bw at week 19 separated by diet----
fat_perc_week19<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 19) 

fat_perc_week19 %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) #we have 1 animal less than BW analysis, ID 9354 was not measured 

fat_perc_week19_sum <- fat_perc_week19  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_fat_perc_19 = mean(fat_perc, na.rm = TRUE),
    sem_fat_perc_19  = sd(fat_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for fat percentage at week 19----
fat_perc_week19HCF <- fat_perc_week19 %>% 
  filter(DIET_FORMULA=="D12450Hi")
fat_perc_week19HFD <-  fat_perc_week19 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  fat_perc ~ BPA_EXPOSURE,
  data = fat_perc_week19HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_perc_week19HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  fat_perc  ~ BPA_EXPOSURE,
  data = fat_perc_week19HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  fat_perc ~ BPA_EXPOSURE,
  data = fat_perc_week19HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot D: % fat mass/bw at week 19----
plot_fat_perc_19 <- ggplot(fat_perc_week19_sum ,
                       aes(x = BPA_EXPOSURE, y = mean_fat_perc_19, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_fat_perc_19 - sem_fat_perc_19,
        ymax = mean_fat_perc_19 + sem_fat_perc_19),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = fat_perc_week19,
    aes(x = BPA_EXPOSURE, y = fat_perc),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "% of fat relative to BW at week 19",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_fat_perc_19

# FIGURE PERCENTAGE OF FAT RELATIVE TO BW  ----
# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Common y-axis for week 0 and week 19 percentage of fat mass/bw plots
y_min <- min(c(fat_perc_week0$fat_perc, fat_perc_week19$fat_perc), na.rm = TRUE)
y_max <- max(c(fat_perc_week0$fat_perc, fat_perc_week19$fat_perc), na.rm = TRUE)

remove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)

# Panel A: longitudinal percentage of fat mass
plot_fat_perc_sex <- plot_fat_perc_sex +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  remove_facet_frames

# Panel B: rate of % fat mass gain
plot_fat_perc_slopes <- plot_fat_perc_slopes +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme(legend.position = "none")+
  remove_facet_frames

# Panel C: %fat mass at baseline
plot_fat_perc_0 <- plot_fat_perc_0 +
  labs(tag = "C") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+
  remove_facet_frames

# Panel D: % of fat mass at week 19
plot_fat_perc_19 <- plot_fat_perc_19 +
  labs(tag = "D") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+
  remove_facet_frames

# Combined figure
combined_plot <- (plot_fat_perc_sex | plot_fat_perc_slopes) /
  (plot_fat_perc_0   | plot_fat_perc_19)

combined_plot

# LEAN MASS PERCENTAGE----

## plot A: lean % (lean mass/bw) separated by diet over time----
lean_perc_summary <- echoMRI_data_comparisons_collapsed %>%
  group_by(n_measurement, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_lean_perc = mean(lean_perc, na.rm = TRUE),
    sem_lean_perc  = sd(lean_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

echoMRI_data_comparisons_collapsed %>% 
  select(ID,Date,DIET_FORMULA,BPA_EXPOSURE,SEX,lean_perc,n_measurement) %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 


plot_lean_perc_sex <- ggplot(
  lean_perc_summary,
  aes(
    x = n_measurement,
    y = mean_lean_perc,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE,
    group = BPA_EXPOSURE
  )
) +
  geom_line(linewidth = 1) +
  #geom_point(size = 2) +
  geom_ribbon(
    aes(
      ymin = mean_lean_perc - sem_lean_perc,
      ymax = mean_lean_perc + sem_lean_perc
    ),
    alpha = 0.15,
    color = NA
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    x = "Weeks",
    y = "% lean  (lean mass/BW)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "gray40")) +
  theme_classic(base_size = 14)

plot_lean_perc_sex

### STATS % lean mass (generalities)----

leanper_data <- echoMRI_data_comparisons_collapsed %>% 
  select(ID,Date,lean_perc,SEX,BPA_EXPOSURE,COHORT,n_measurement,DIET_FORMULA)

#### females in HCD----

leanper_fem_hcd <- leanper_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(leanper_fem_hcd)   # should be > 0
table(leanper_fem_hcd$BPA_EXPOSURE)

fem_leanper_hcd <- lmer(
  lean_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = leanper_fem_hcd
)

anova(fem_leanper_hcd)

emm_n_measurement_fem_hcd <- emmeans(
  fem_leanper_hcd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(leanper_fem_hcd$n_measurement)))
)

n_measurement_contrasts_fem_hcd <- contrast(
  emm_n_measurement_fem_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_fem_hcd <- as.data.frame(n_measurement_contrasts_fem_hcd) 
n_measurement_stats_fem_hcd
#so for females in HCD after week 10 BPA females has less lean mass percentage than controls
#this difference in % lean mass is extended until the end of the study (week 19)

#### females in HFD----

leanper_fem_hfd <- leanper_data %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(leanper_fem_hfd)   # should be > 0
table(leanper_fem_hfd$BPA_EXPOSURE)

fem_leanper_hfd <- lmer(
  lean_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = leanper_fem_hfd
)

anova(fem_leanper_hfd)

emm_n_measurement_fem_hfd <- emmeans(
  fem_leanper_hfd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(leanper_fem_hfd$n_measurement)))
)

n_measurement_contrasts_fem_hfd <- contrast(
  emm_n_measurement_fem_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_fem_hfd <- as.data.frame(n_measurement_contrasts_fem_hfd) 
n_measurement_stats_fem_hfd
#So for females in HFD, BPA females has more fat percentage than controls this difference is extended until the end of the study (week 19)

#### males in HCD----

leanper_m_hcd <- leanper_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12450Hi",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(leanper_m_hcd)   # should be > 0
table(leanper_m_hcd$BPA_EXPOSURE)

m_leanper_hcd <- lmer(
  lean_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = leanper_m_hcd
)

anova(m_leanper_hcd)

emm_n_measurement_m_hcd <- emmeans(
  m_leanper_hcd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(leanper_m_hcd$n_measurement)))
)

n_measurement_contrasts_m_hcd <- contrast(
  emm_n_measurement_m_hcd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_m_hcd <- as.data.frame(n_measurement_contrasts_m_hcd) 
n_measurement_stats_m_hcd
#so for males in HCD there is no days in which BPA exposed ones 
#showed lower lean mass percentage than controls

####males in HFD----

leanper_m_hfd <- leanper_data %>%
  filter(
    SEX == "M",
    DIET_FORMULA == "D12451i",
    BPA_EXPOSURE %in% c("YES", "NO")
  )

nrow(leanper_m_hfd)   # should be > 0
table(leanper_m_hfd$BPA_EXPOSURE)

m_leanper_hfd <- lmer(
  lean_perc ~ n_measurement * BPA_EXPOSURE + (1 | ID),
  data = leanper_m_hfd
)

anova(m_leanper_hfd)

emm_n_measurement_m_hfd <- emmeans(
  m_leanper_hfd,
  ~ BPA_EXPOSURE | n_measurement,
  at = list(n_measurement = sort(unique(leanper_m_hfd$n_measurement)))
)

n_measurement_contrasts_m_hfd <- contrast(
  emm_n_measurement_m_hfd,
  method = "pairwise",
  adjust = "fdr"   # multiple testing correction
)

n_measurement_stats_m_hfd <- as.data.frame(n_measurement_contrasts_m_hfd) 
n_measurement_stats_m_hfd
#so for males in HFD there is no days in which BPA exposed ones 
#showed lower lean mass percentage than controls

#STATS with baseline as a covariate (adjusts for % lean mass starting differences)----

baseline_lean_perc <- echoMRI_data_comparisons_collapsed %>%
  filter(n_measurement ==0) %>%   # baseline timepoint
  select(ID, baseline_lean_perc = lean_perc)
lean_perc_data2 <- echoMRI_data_comparisons_collapsed %>%
  left_join(baseline_lean_perc, by = "ID")
lean_perc_data2 <- lean_perc_data2 %>%
  select(ID, n_measurement, lean_perc, baseline_lean_perc,SEX,BPA_EXPOSURE,DIET_FORMULA) 

lean_perc_data2  %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

#Do BPA animals change % lean mass differently over time, after accounting for where they started, within each sex and diet?
lean_perc_data2_no0 <- lean_perc_data2 %>%
  filter(n_measurement >0)

#“Do BPA animals % lean mass differently over time, controlling for baseline?
model <- lmer(
  lean_perc ~ n_measurement * BPA_EXPOSURE * SEX * DIET_FORMULA +
    baseline_lean_perc +
    (1 | ID),
  data = lean_perc_data2_no0
)

emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
pairs(emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement"))

####plot B: slopes of % lean mass over time (Rate of % lean loss (g/week)) ----

slopes_lean_perc <- as.data.frame(
  emtrends(model, ~ BPA_EXPOSURE | SEX * DIET_FORMULA, var = "n_measurement")
)
plot_lean_perc_slopes <- ggplot(
  slopes_lean_perc,
  aes(
    x = BPA_EXPOSURE,
    y = n_measurement.trend,
    color = BPA_EXPOSURE,
    shape = BPA_EXPOSURE
  )
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  labs(
    y = "Rate of % lean mass loss (g/week)",
    x = "BPA exposure"
  ) +
  scale_color_manual(values = c("NO" = "gray50", "YES" = "black")) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")
plot_lean_perc_slopes

### lean mass percentage (lean/BW)*100 at baseline (week 0) separated by diet----
lean_perc_week0<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 0) 

lean_perc_week0 %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

lean_perc_week0_sum <- lean_perc_week0  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_lean_perc_0 = mean(lean_perc, na.rm = TRUE),
    sem_lean_perc_0  = sd(lean_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )
### STATS for percentage of lean mass at baseline (week 0)----
lean_perc_week0HCF <- lean_perc_week0 %>% 
  filter(DIET_FORMULA=="D12450Hi")
lean_perc_week0HFD <-  lean_perc_week0 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  lean_perc ~ BPA_EXPOSURE,
  data = lean_perc_week0HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  lean_perc  ~ BPA_EXPOSURE,
  data =lean_perc_week0HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  lean_perc  ~ BPA_EXPOSURE,
  data = lean_perc_week0HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  lean_perc  ~ BPA_EXPOSURE,
  data = lean_perc_week0HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot C: % lean mass at baseline (week 0)----
plot_lean_perc_0 <- ggplot(lean_perc_week0_sum ,
                          aes(x = BPA_EXPOSURE, y = mean_lean_perc_0, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_lean_perc_0 - sem_lean_perc_0,
        ymax = mean_lean_perc_0 + sem_lean_perc_0),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = lean_perc_week0,
    aes(x = BPA_EXPOSURE, y = lean_perc),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "% of lean mass relative to BW at baseline",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_lean_perc_0 

### Percentage of lean mass at week 19 separated by diet----
lean_perc_week19<- echoMRI_data_comparisons_collapsed  %>% 
  filter(n_measurement == 19) 

lean_perc_week19 %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) #we have 1 animal less than BW analysis, ID 9354 was not measured 

lean_perc_week19_sum <- lean_perc_week19  %>% 
  group_by(BPA_EXPOSURE, SEX,DIET_FORMULA) %>% 
  summarise(
    mean_lean_perc_19 = mean(lean_perc, na.rm = TRUE),
    sem_lean_perc_19  = sd(lean_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

### STATS for lean mass percentage at week 19----
lean_perc_week19HCF <- lean_perc_week19 %>% 
  filter(DIET_FORMULA=="D12450Hi")
lean_perc_week19HFD <-  lean_perc_week19 %>% 
  filter(DIET_FORMULA=="D12451i")
# Females in HCD
t_femaleHCD <- t.test(
  lean_perc ~ BPA_EXPOSURE,
  data = lean_perc_week19HCF  %>% filter(SEX == "F"))
# Females in HFD
t_femaleHFD <- t.test(
  lean_perc  ~ BPA_EXPOSURE,
  data = lean_perc_week19HFD  %>% filter(SEX == "F")
)
# Males in HCD
t_maleHCD <- t.test(
  lean_perc  ~ BPA_EXPOSURE,
  data = lean_perc_week19HCF  %>% filter(SEX == "M"))
# Males in HFD
t_maleHFD <- t.test(
  lean_perc ~ BPA_EXPOSURE,
  data = lean_perc_week19HFD  %>% filter(SEX == "M")
)
t_femaleHCD 
t_femaleHFD 
t_maleHCD
t_maleHFD 

### plot D: % lean mass/bw at week 19----
plot_lean_perc_19 <- ggplot(lean_perc_week19_sum ,
                           aes(x = BPA_EXPOSURE, y = mean_lean_perc_19, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(ymin = mean_lean_perc_19 - sem_lean_perc_19,
        ymax = mean_lean_perc_19 + sem_lean_perc_19),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = lean_perc_week19,
    aes(x = BPA_EXPOSURE, y = lean_perc),
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black",
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  labs(
    y = "% of lean mass relative to BW at week 19",
    x = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")+
  scale_color_manual(values = c("NO" = "gray80", "YES" = "black")) +
  scale_fill_manual(values = c("NO" = "gray50", "YES" = "black"))
plot_lean_perc_19

# FIGURE PERCENTAGE OF LEAN MASS RELATIVE TO BW  ----
# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Common y-axis for week 0 and week 19 percentage of fat mass/bw plots
y_min <- min(c(lean_perc_week0$lean_perc, lean_perc_week19$lean_perc), na.rm = TRUE)
y_max <- max(c(lean_perc_week0$lean_perc, lean_perc_week19$lean_perc), na.rm = TRUE)

remove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)

# Panel A: longitudinal percentage of lean mass %
plot_lean_perc_sex <- plot_lean_perc_sex +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  remove_facet_frames

# Panel B: rate of % lean mass loss
plot_lean_perc_slopes <- plot_lean_perc_slopes +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors) +
  scale_shape_manual(values = c("NO" = 16, "YES" = 17)) +
  theme(legend.position = "none")+
  remove_facet_frames

# Panel C: %lean mass at baseline
plot_lean_perc_0 <- plot_lean_perc_0 +
  labs(tag = "C") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+
  remove_facet_frames

# Panel D: % of lean mass at week 19
plot_lean_perc_19 <- plot_lean_perc_19 +
  labs(tag = "D") +
  scale_fill_manual(values = bpa_fills) +
  coord_cartesian(ylim = c(y_min, y_max)) +
  theme(legend.position = "none")+
  remove_facet_frames

# Combined figure
combined_plot <- (plot_lean_perc_sex | plot_lean_perc_slopes) /
  (plot_lean_perc_0   | plot_lean_perc_19)

combined_plot

# BODY COMPOSITION ANALYSIS FOR ANIMALS IN CHOW----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")


METABPA_chow <- read_csv("~/Documents/GitHub/data/data/METABPA.csv")%>% 
  filter(grepl("-", ID))   #I will keep metadata all animals that were measured in chow


echoMRI_data_chow <- read_csv("~/Documents/GitHub/data/data/echomri.csv") %>%
  filter(COHORT %in% c(15,16,18)) %>% 
  filter(grepl("-", ID)) 

echoMRI_data_chow <- echoMRI_data_chow %>% 
  group_by(ID) %>%
  arrange(Date) %>% 
  select(ID, Date, Fat, Lean, adiposity_index,Weight) %>% 
  left_join(METABPA_chow, by= "ID") %>% 
  ungroup()


echoMRI_data_chow <- echoMRI_data_chow %>% 
  ungroup() %>% 
  group_by(ID) %>% 
  mutate(fat_perc = (Fat/Weight)*100,
         lean_perc = (Lean/Weight)*100)


echoMRI_data_chow_summary <- echoMRI_data_chow  %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    mean_BW = mean(Weight, na.rm = TRUE),
    sem_BW  = sd(Weight, na.rm = TRUE) / sqrt(n()),
    mean_fat = mean(Fat, na.rm = TRUE),
    sem_fat  = sd(Fat, na.rm = TRUE) / sqrt(n()),
    mean_fat_perc = mean(fat_perc, na.rm = TRUE),
    sem_fat_perc  = sd(fat_perc, na.rm = TRUE) / sqrt(n()),
    mean_lean = mean(Lean, na.rm = TRUE),
    sem_lean  = sd(Lean, na.rm = TRUE) / sqrt(n()),
    mean_lean_perc = mean(lean_perc, na.rm = TRUE),
    sem_lean_perc  = sd(lean_perc, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

echoMRI_data_chow %>% 
  group_by(BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf) 

bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")


##### BW----

echoMRI_data_chow_plot_BW <- ggplot(
  echoMRI_data_chow,
  aes(
    x = BPA_EXPOSURE,
    y = Weight,
    fill = BPA_EXPOSURE
  )
) +
  # Mean columns
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    alpha = 0.7
  ) +
  
  # SEM
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.15,
    linewidth = 0.9,
    color = "black"
  ) +
  
  # Individual animals
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  
  labs(
    x = "BPA exposure",
    y = "BW (g)"
  ) +
  
  scale_fill_manual(
    values = bpa_fills
  ) +
  scale_color_manual(
    values = bpa_colors
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none"
  )

echoMRI_data_chow_plot_BW


##### fat----

echoMRI_data_chow_plot_fat <- ggplot(
  echoMRI_data_chow,
  aes(
    x = BPA_EXPOSURE,
    y = Fat,
    fill = BPA_EXPOSURE
  )
) +
  # Mean columns
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    alpha = 0.7
  ) +
  
  # SEM
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.15,
    linewidth = 0.9,
    color = "black"
  ) +
  
  # Individual animals
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  
  labs(
    x = "BPA exposure",
    y = "Fat mass (g)"
  ) +
  
  scale_fill_manual(
    values = bpa_fills
  ) +
  scale_color_manual(
    values = bpa_colors
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none"
  )

echoMRI_data_chow_plot_fat

##### fat %----

echoMRI_data_chow_plot_fat_perc <- ggplot(
  echoMRI_data_chow,
  aes(
    x = BPA_EXPOSURE,
    y = fat_perc,
    fill = BPA_EXPOSURE
  )
) +
  # Mean columns
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    alpha = 0.7
  ) +
  
  # SEM
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.15,
    linewidth = 0.9,
    color = "black"
  ) +
  
  # Individual animals
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  
  labs(
    x = "BPA exposure",
    y = "Fat % (fat mass/BW)"
  ) +
  
  scale_fill_manual(
    values = bpa_fills
  ) +
  scale_color_manual(
    values = bpa_colors
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none"
  )

echoMRI_data_chow_plot_fat_perc


#### lean----


echoMRI_data_chow_plot_lean <- ggplot(
  echoMRI_data_chow,
  aes(
    x = BPA_EXPOSURE,
    y = Lean,
    fill = BPA_EXPOSURE
  )
) +
  # Mean columns
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    alpha = 0.7
  ) +
  
  # SEM
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.15,
    linewidth = 0.9,
    color = "black"
  ) +
  
  # Individual animals
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  
  labs(
    x = "BPA exposure",
    y = "Lean mass (g)"
  ) +
  
  scale_fill_manual(
    values = bpa_fills
  ) +
  scale_color_manual(
    values = bpa_colors
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none"
  )

echoMRI_data_chow_plot_lean

#### lean % ----


echoMRI_data_chow_plot_lean_perc <- ggplot(
  echoMRI_data_chow,
  aes(
    x = BPA_EXPOSURE,
    y = lean_perc,
    fill = BPA_EXPOSURE
  )
) +
  # Mean columns
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    alpha = 0.7
  ) +
  
  # SEM
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.15,
    linewidth = 0.9,
    color = "black"
  ) +
  
  # Individual animals
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  
  labs(
    x = "BPA exposure",
    y = "% lean mass (lean mass/BW)"
  ) +
  
  scale_fill_manual(
    values = bpa_fills
  ) +
  scale_color_manual(
    values = bpa_colors
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none"
  )

echoMRI_data_chow_plot_lean_perc


#####stats----

# Body weight
t.test(Weight ~ BPA_EXPOSURE, data = echoMRI_data_chow)

# Fat mass
t.test(Fat ~ BPA_EXPOSURE, data = echoMRI_data_chow)

# Fat percentage
t.test(fat_perc ~ BPA_EXPOSURE, data = echoMRI_data_chow)

# Lean mass
t.test(Lean ~ BPA_EXPOSURE, data = echoMRI_data_chow)

# Lean percentage
t.test(lean_perc ~ BPA_EXPOSURE, data = echoMRI_data_chow)

####combined plot----

echoMRI_data_chow_plot_BW <- echoMRI_data_chow_plot_BW +
  labs(tag = "A") +
  scale_color_manual(values = bpa_colors)

echoMRI_data_chow_plot_fat <- echoMRI_data_chow_plot_fat +
  labs(tag = "B") +
  scale_color_manual(values = bpa_colors)

echoMRI_data_chow_plot_fat_perc <- echoMRI_data_chow_plot_fat_perc +
  labs(tag = "C") +
  scale_color_manual(values = bpa_colors)

echoMRI_data_chow_plot_lean <- echoMRI_data_chow_plot_lean +
  labs(tag = "D") +
  scale_color_manual(values = bpa_colors)

echoMRI_data_chow_plot_lean_perc <- echoMRI_data_chow_plot_lean_perc +
  labs(tag = "E") +
  scale_color_manual(values = bpa_colors)

combined_plot <- echoMRI_data_chow_plot_BW /(echoMRI_data_chow_plot_fat  | echoMRI_data_chow_plot_fat_perc) /
  (echoMRI_data_chow_plot_lean   |echoMRI_data_chow_plot_lean_perc)

combined_plot

#LENGTH ANALYSIS----

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  filter(!grepl("-", ID)) %>%  #I eliminate from metadata all animals that were measured for NORT
  mutate(ID = as.numeric(ID))

length_data <- read_csv("../data/METABPA_LENGTH.csv") %>% 
  left_join(METABPA, by= "ID") %>% 
  group_by(ID) %>% 
  mutate(
    DATE = mdy(DATE),
    DOB  = mdy(DOB),
    age_weeks = as.numeric(difftime(DATE, DOB, units = "weeks")))%>%
  mutate(age_week_round = round(age_weeks)) %>% 
  ungroup() 

length_data <- length_data %>%
  mutate(
    age_week_round = if_else(age_week_round == 7, 8, age_week_round)
  ) %>% ungroup()

length_data %>% 
  group_by(age_week_round,SEX,DIET_FORMULA,BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) %>% 
  print(n = Inf)

length_data_summary <- length_data %>% 
  group_by(age_week_round,SEX,BPA_EXPOSURE,DIET_FORMULA) %>% #we collapsed for diet to increase stat power and because in F there is a consistent effect in fat mass with HFD AND HCD
  summarise(
    mean_length = mean(LENGTH_CM, na.rm = TRUE),
    sem_length  = sd(LENGTH_CM, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  ) 

ggplot(
  length_data_summary,
  aes(
    x = factor(age_week_round),
    y = mean_length,
    fill = BPA_EXPOSURE
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7,
    color = "black"
  ) +
  geom_errorbar(
    aes(
      ymin = mean_length - sem_length,
      ymax = mean_length + sem_length
    ),
    position = position_dodge(width = 0.8),
    width = 0.2
  ) +
  facet_wrap(
   SEX ~  DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_fill_manual(
    values = c(
      "NO" = "gray80",
      "YES" = "#0072B2"
    )
  ) +
  theme_classic(base_size = 14) +
  labs(
    x = "Age (weeks)",
    y = "Body length (cm)",
    fill = "BPA exposure"
  )+
  geom_jitter(
    data = length_data,
    aes(
      x = factor(age_week_round),
      y = LENGTH_CM,
      fill = BPA_EXPOSURE
    ),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    shape = 21,
    color = "black",
    size = 2
  )

##### stats----

length_ttests <- length_data %>%
  group_by(age_week_round,DIET_FORMULA) %>% #keep an eye here because is collapsing by sex
  t_test(
    LENGTH_CM ~ BPA_EXPOSURE,
    var.equal = FALSE   # Welch t-test
  ) #%>%
#  adjust_pvalue(method = "BH") %>%
 # add_significance("p.adj")

length_ttests

#this means I can not run this analysis because we have 1 control F per diet, cuek

####delta length ----

delta_length <- length_data %>%
  filter(age_week_round %in% c(8, 17, 27)) %>%
  select(ID, age_week_round, LENGTH_CM,SEX,BPA_EXPOSURE) %>%
  tidyr::pivot_wider(
    names_from = age_week_round,
    values_from = LENGTH_CM,
    names_prefix = "week_"
  ) %>%
  mutate(
    delta_length = week_27 - week_8
  ) %>% 
  rename(
    length_start = `week_8`,
    length_end   = `week_27`) 

delta_length_summary <- delta_length %>% 
  select(ID,SEX,BPA_EXPOSURE, delta_length) %>% 
  ungroup() %>% 
  group_by(BPA_EXPOSURE,SEX) %>% 
  summarise(
    mean_delta_length = mean(delta_length, na.rm = TRUE),
    sem_delta_length  = sd(delta_length, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

ggplot(
  delta_length_summary,
  aes(
    x = BPA_EXPOSURE,
    y = mean_delta_length,
    fill = BPA_EXPOSURE
  )
) +
  geom_col(
    width = 0.7,
    color = "black"
  ) +
  geom_errorbar(
    aes(
      ymin = mean_delta_length - sem_delta_length,
      ymax = mean_delta_length + sem_delta_length
    ),
    width = 0.2
  ) +
  geom_jitter(
    data = delta_length,
    aes(
      x = BPA_EXPOSURE,
      y = delta_length
    ),
    width = 0.15,
    shape = 21,
    fill = "white",
    color = "black",
    size = 2
  ) +
  scale_fill_manual(
    values = c(
      "NO" = "gray80",
      "YES" = "#0072B2"
    )
  ) +
  theme_classic(base_size = 14) +
  labs(
    x = "BPA exposure",
    y = expression(Delta*" body length (cm, week 27 - week 8)")
  ) +
  theme(legend.position = "none")+
  facet_wrap(~SEX)


  length_data %>% 
  group_by(SEX,BPA_EXPOSURE,age_week_round) %>%
  summarise(n_ID = n_distinct(ID)) 
  
  ##### delta lengh stats----
  
  # Females
  t.test(
    delta_length ~ BPA_EXPOSURE,
    data = delta_length %>% filter(SEX == "F")
  )
  
  # Males
  t.test(
    delta_length ~ BPA_EXPOSURE,
    data = delta_length %>% filter(SEX == "M")
  )
  
  
  ####Lee index----

  BW_len <- echoMRI_data %>%
    filter(COHORT == 18) %>%
    select(ID, Date, Weight) %>%
    rename(BW=Weight, DATE=Date) %>% 
    filter(DATE %in% c("2026-02-23", "2026-04-29", "2026-07-08"))
  
  BW_len  %>% 
    group_by(DATE) %>%
    summarise(n_ID = n_distinct(ID)) %>% 
    print(n = Inf)
  
lee <- length_data %>% 
  left_join(BW_len, by= c("ID","DATE")) 

    lee <- lee %>%
    mutate(
      BW = ifelse(
        ID == 9441 & DATE == as.Date("2026-02-23"),
        41.1,
        BW
      )
    ) %>%  #there is an typo error for id 9441 for bw for day 2026-02-23
  mutate(
    lee_index = (BW^(1/3) / LENGTH_CM) * 1000
  )
    
    lee  %>% 
      group_by(DATE) %>%
      summarise(n_ID = n_distinct(ID)) %>% 
      print(n = Inf)
    
    lee_index <- lee %>% 
      ungroup() %>% 
      group_by(BPA_EXPOSURE,SEX,DATE) %>% 
      summarise(
        mean_delta_lee = mean(lee_index, na.rm = TRUE),
        sem_delta_lee = sd(lee_index, na.rm = TRUE) / sqrt(n()),
        n = n(),
        .groups = "drop"
      )
    
    ggplot(
      lee_index ,
      aes(
        x = BPA_EXPOSURE,
        y = mean_delta_lee,
        fill = BPA_EXPOSURE
      )
    ) +
      geom_col(
        width = 0.7,
        color = "black"
      ) +
      geom_errorbar(
        aes(
          ymin = mean_delta_lee - sem_delta_lee,
          ymax = mean_delta_lee + sem_delta_lee
        ),
        width = 0.2
      ) +
      geom_jitter(
        data = lee,
        aes(
          x = BPA_EXPOSURE,
          y = lee_index
        ),
        width = 0.15,
        shape = 21,
        fill = "white",
        color = "black",
        size = 2
      ) +
      scale_fill_manual(
        values = c(
          "NO" = "gray80",
          "YES" = "#0072B2"
        )
      ) +
      theme_classic(base_size = 14) +
      labs(
        x = "BPA exposure",
        y = "lee index"
      ) +
      theme(legend.position = "none")+
      facet_wrap(~SEX*DATE)
    
    
    ##### stats----
    
   lee_index <- lee %>%
      group_by(SEX, DATE) %>%
      t_test(
        lee_index ~ BPA_EXPOSURE,
        var.equal = FALSE   # Welch t-test
      ) %>%
      adjust_pvalue(method = "BH") %>%
     add_significance("p.adj")
    
    lee_index
  


#### correlation analysis ----

delta_bodycomp <- echoMRI_data_comparisons_collapsed %>% 
  select(
    ID, Date, Lean, Fat, adiposity_index,
    DIET_FORMULA, BPA_EXPOSURE, SEX
  ) %>% 
  filter(Date %in% c("2026-02-23", "2026-04-29")) %>% 
  mutate(Date = as.character(Date)) %>%
  pivot_wider(
    names_from = Date,
    values_from = c(Lean, Fat, adiposity_index)
  ) %>%
  rename(
    lean_start = `Lean_2026-02-23`,
    lean_end   = `Lean_2026-04-29`,
    Fat_start = `Fat_2026-02-23`,
    Fat_end   = `Fat_2026-04-29`,
    adiposity_index_start = `adiposity_index_2026-02-23`,
    adiposity_index_end   = `adiposity_index_2026-04-29`
  ) %>% mutate(
    delta_lean = lean_end - lean_start,
    delta_fat = Fat_end - Fat_start,
    delta_adiposity_index = adiposity_index_end - adiposity_index_start)

  
BW_2 <- BW_data %>% 
  ungroup() %>% 
  filter(COHORT ==18) %>% 
  select(ID,SEX,DIET_FORMULA,BPA_EXPOSURE,BW,DATE) %>% 
  filter(DATE %in% c("2026-02-18", "2026-04-29"))%>% 
  mutate(DATE = as.character(DATE)) %>%
  pivot_wider(
    names_from = DATE,
    values_from = BW ) %>%
  rename(
   BW_start = `2026-02-18`,
    BW_end   = `2026-04-29`) %>% 
  mutate(
    delta_BW = BW_end - BW_start) %>% 
  select(ID, delta_BW, BW_end, BW_start)

delta_length2 <- delta_length %>% 
  select(ID,delta_length, length_start, length_end)
  
  delta_bodycomp_2 <- delta_bodycomp %>% 
  select(
    ID, delta_lean, delta_fat, delta_adiposity_index,
    DIET_FORMULA, BPA_EXPOSURE, SEX
  ) %>% 
  left_join(delta_length2, by= "ID") %>% 
  select(
    ID, delta_lean, delta_fat, delta_adiposity_index,
    DIET_FORMULA, BPA_EXPOSURE, SEX, delta_length, length_start,
    length_end
  )
  
  delta_bodycomp_3 <- delta_bodycomp_2 %>% 
    left_join(BW_2, by= "ID") %>% 
    ungroup() #chck if for ID 9452 length start = lenght end in Baylee notes on monday
  
  
##### bw vs fat-----
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      n = sum(!is.na(delta_fat) & !is.na(delta_BW)),
      r = cor(
        delta_fat,
        delta_BW,
        use = "complete.obs",
        method = "pearson"
      ),
      .groups = "drop"
    )
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      tidy(cor.test(delta_fat, delta_BW)),
      .groups = "drop"
    ) %>%
    select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)
  
  summary(
    lm(
      delta_fat ~ delta_BW * BPA_EXPOSURE,
      data = delta_bodycomp_3
    )
  )
  
  ggplot(
    delta_bodycomp_3,
    aes(x = delta_fat, y = delta_BW)
  ) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", se = TRUE, color = "blue") +
    stat_cor(
      method = "pearson",
      aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
      label.x.npc = "left",
      label.y.npc = "top",
      size = 5
    ) +
    facet_wrap(~ BPA_EXPOSURE) +
    theme_classic(base_size = 14) +
    labs(
      x = expression(Delta*" fat (g)"),
      y = expression(Delta*" BW (g)")
    )  

  #ok we expect a positive correlation between variations in BW and variations in body fat
  
   ##### bw vs lean-----
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      n = sum(!is.na(delta_lean) & !is.na(delta_BW)),
      r = cor(
        delta_lean,
        delta_BW,
        use = "complete.obs",
        method = "pearson"
      ),
      .groups = "drop"
    )
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      tidy(cor.test(delta_lean, delta_BW)),
      .groups = "drop"
    ) %>%
    select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)
  
  summary(
    lm(
      delta_lean ~ delta_BW * BPA_EXPOSURE,
      data = delta_bodycomp_3
    )
  )
  
  ggplot(
    delta_bodycomp_3,
    aes(x = delta_lean, y = delta_BW)
  ) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", se = TRUE, color = "blue") +
    stat_cor(
      method = "pearson",
      aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
      label.x.npc = "left",
      label.y.npc = "top",
      size = 5
    ) +
    facet_wrap(~ BPA_EXPOSURE) +
    theme_classic(base_size = 14) +
    labs(
      x = expression(Delta*" lean (g)"),
      y = expression(Delta*" BW (g)")
    )  
  
# what does it means, I am confused
  
##### bw vs adiposity index-----
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      n = sum(!is.na(delta_adiposity_index) & !is.na(delta_BW)),
      r = cor(
        delta_adiposity_index,
        delta_BW,
        use = "complete.obs",
        method = "pearson"
      ),
      .groups = "drop"
    )
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      tidy(cor.test(delta_adiposity_index, delta_BW)),
      .groups = "drop"
    ) %>%
    select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)
  
  summary(
    lm(
      delta_adiposity_index ~ delta_BW * BPA_EXPOSURE,
      data = delta_bodycomp_3
    )
  )
  
  ggplot(
    delta_bodycomp_3,
    aes(x = delta_adiposity_index, y = delta_BW)
  ) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", se = TRUE, color = "blue") +
    stat_cor(
      method = "pearson",
      aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
      label.x.npc = "left",
      label.y.npc = "top",
      size = 5
    ) +
    facet_wrap(~ BPA_EXPOSURE) +
    theme_classic(base_size = 14) +
    labs(
      x = expression(Delta*" adiposity index (fat/lean)"),
      y = expression(Delta*" BW (g)")
    )  
  
  # we expected a positive correlation between variations in adiposity index and BW
  
##### bw vs length----
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      n = sum(!is.na(delta_length) & !is.na(delta_BW)),
      r = cor(
        delta_length,
        delta_BW,
        use = "complete.obs",
        method = "pearson"
      ),
      .groups = "drop"
    )
  
  delta_bodycomp_3 %>%
    group_by(BPA_EXPOSURE) %>%
    summarise(
      tidy(cor.test(delta_length, delta_BW)),
      .groups = "drop"
    ) %>%
    select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)
  
  summary(
    lm(
      delta_BW ~ delta_length * BPA_EXPOSURE,
      data = delta_bodycomp_3
    )
  )
  
  ggplot(
    delta_bodycomp_3,
    aes(x = delta_length, y = delta_BW)
  ) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", se = TRUE, color = "blue") +
    stat_cor(
      method = "pearson",
      aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
      label.x.npc = "left",
      label.y.npc = "top",
      size = 5
    ) +
    facet_wrap(~ BPA_EXPOSURE) +
    theme_classic(base_size = 14) +
    labs(
      x = expression(Delta*" Length (cm)"),
      y = expression(Delta*" BW (g)")
    )  
  

  ##### lean vs length----

delta_bodycomp_3 %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    n = sum(!is.na(delta_length) & !is.na(delta_lean)),
    r = cor(
      delta_length,
      delta_lean,
      use = "complete.obs",
      method = "pearson"
    ),
    .groups = "drop"
  )

delta_bodycomp_3 %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    tidy(cor.test(delta_length, delta_lean)),
    .groups = "drop"
  ) %>%
  select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)

summary(
  lm(
    delta_lean ~ delta_length * BPA_EXPOSURE,
    data = delta_bodycomp_3
  )
)

ggplot(
  delta_bodycomp_3,
  aes(x = delta_length, y = delta_lean)
) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  stat_cor(
    method = "pearson",
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    label.x.npc = "left",
    label.y.npc = "top",
    size = 5
  ) +
  facet_wrap(~ BPA_EXPOSURE) +
  theme_classic(base_size = 14) +
  labs(
    x = expression(Delta*" Length (cm)"),
    y = expression(Delta*" Lean mass (g)")
  )

##### fat vs length----

delta_bodycomp_2 %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    n = sum(!is.na(delta_length) & !is.na(delta_fat)),
    r = cor(
      delta_length,
      delta_fat,
      use = "complete.obs",
      method = "pearson"
    ),
    .groups = "drop"
  )

delta_bodycomp_2 %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    tidy(cor.test(delta_length, delta_fat)),
    .groups = "drop"
  ) %>%
  select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)

summary(
  lm(
    delta_fat ~ delta_length * BPA_EXPOSURE,
    data = delta_bodycomp_2
  )
)

ggplot(
  delta_bodycomp_2,
  aes(x = delta_length, y = delta_fat)
) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  stat_cor(
    method = "pearson",
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    label.x.npc = "left",
    label.y.npc = "top",
    size = 5
  ) +
  facet_wrap(~ BPA_EXPOSURE) +
  theme_classic(base_size = 14) +
  labs(
    x = expression(Delta*" Length (cm)"),
    y = expression(Delta*" Fat mass (g)")
  )

##### adiposity index vs length----

delta_bodycomp_2 %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    n = sum(!is.na(delta_length) & !is.na(delta_adiposity_index)),
    r = cor(
      delta_length,
      delta_adiposity_index,
      use = "complete.obs",
      method = "pearson"
    ),
    .groups = "drop"
  )

delta_bodycomp_2 %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    tidy(cor.test(delta_length, delta_adiposity_index)),
    .groups = "drop"
  ) %>%
  select(BPA_EXPOSURE, estimate, p.value, conf.low, conf.high)

summary(
  lm(
    delta_adiposity_index ~ delta_length * BPA_EXPOSURE,
    data = delta_bodycomp_2
  )
)

ggplot(
  delta_bodycomp_2,
  aes(x = delta_length, y = delta_adiposity_index)
) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  stat_cor(
    method = "pearson",
    aes(label = paste(..r.label.., ..p.label.., sep = "~`,`~")),
    label.x.npc = "left",
    label.y.npc = "top",
    size = 5
  ) +
  facet_wrap(~ BPA_EXPOSURE) +
  theme_classic(base_size = 14) +
  labs(
    x = expression(Delta*" Length (cm)"),
    y = expression(Delta*" adiposity index (fat/lean mass)")
  )

#GRID TEST, PHYSICAL PERFORMANCE ----

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  filter(!grepl("-", ID)) %>%  #I eliminate from metadata all animals that were measured for NORT
  mutate(ID = as.numeric(ID)) 

date1 <- read_csv("~/Documents/GitHub/data/data/MBC_Kotz_GS 4_28_26.csv")
date2 <- read_csv("~/Documents/GitHub/data/data/MBC_Kotz_GS 6_29_26.csv")

date3<- bind_rows(date1, date2) %>% 
  select(-`Animal #`) 

date3<- date3 %>% 
  rename(DATE="date")

grid <- read_csv("~/Documents/GitHub/data/data/CD1_gridtest.csv")

grid2 <- grid %>%
  left_join(METABPA, by = "ID") %>% 
  rowwise()

gridtest <- grid2 %>%
  left_join(date3, by= c("ID","DATE")) %>% 
  select(ID,DATE,t1,t2,t3,t4,BW,BPA_EXPOSURE,SEX,DIET_FORMULA,DOB,COHORT,ID_DAM_ORIGEN,`Fatigue Score`, `% Fatigue` )

gridtest  %>% 
  group_by(DATE) %>%
  summarise(n_ID = n_distinct(ID)) 

## latency to fall (s) standarized per BW ----

gridtest <- gridtest %>%
  group_by(ID,DATE) %>% 
  mutate(
    mean_latency = mean(c_across(t1:t4), na.rm = TRUE),
    max_latency = max(c_across(t1:t4), na.rm = TRUE)
  ) %>%
  ungroup()

gridtest2 <- gridtest %>%
  mutate(
    mean_latency_stand = mean_latency / BW,
    max_latency_stand  = max_latency / BW
  )

gridtest2  %>% 
  group_by(DATE) %>%
  summarise(n_ID = n_distinct(ID)) 

gridtest3 <- gridtest2 %>%
  select(ID,DATE,BW, BPA_EXPOSURE,SEX,DIET_FORMULA,DOB,COHORT,ID_DAM_ORIGEN,`Fatigue Score`, `% Fatigue`, mean_latency_stand,max_latency_stand ) %>% 
  filter(SEX=="M")

summary_grid <- gridtest3 %>%
  group_by(BPA_EXPOSURE,DATE,DIET_FORMULA) %>%
  summarise(
    group_mean_latency_stand = mean(mean_latency_stand, na.rm = TRUE),
    sem_latency_stand = sd(mean_latency_stand, na.rm = TRUE) / sqrt(sum(!is.na(mean_latency_stand))),
    n = sum(!is.na(mean_latency_stand)),
    .groups = "drop"
  ) 

#### plot latency to fall----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")


plot_latency <- ggplot(summary_grid, aes(x = BPA_EXPOSURE, y = group_mean_latency_stand, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(
      ymin = group_mean_latency_stand - sem_latency_stand,
      ymax = group_mean_latency_stand + sem_latency_stand
    ),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = gridtest3,
    aes(
      x = BPA_EXPOSURE,
      y = mean_latency_stand
    ),
    width = 0.12,
    size = 3,
    shape = 21,
    color = "black"
  ) +
  facet_wrap(
    ~  DATE*DIET_FORMULA,
        labeller = labeller(
          DATE = c(
            "4/28/26" = "13 weeks",
            "6/29/26"  = "23 weeks"
          )
        )
      )+
  scale_fill_manual(values = c("NO" = "gray70", "YES" = "black")) +
  labs(
    x = "BPA Exposure",
    y = "Mean latency to fall (s)/BW"
  ) +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )+
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)

plot_latency

## STATS----
# collapsing for diet formula because we dont have enough stat power
ttest_results <- gridtest3 %>%
  group_by(DATE,DIET_FORMULA) %>%
  do(
    tidy(t.test(mean_latency_stand ~ BPA_EXPOSURE, data = .))
  )

ttest_results

#ok it seems females after around 9 weeks with HCD or HFD females trend to reduce the latency to fall 
#which could be translated to reduced muscular endurance
#this is consistent with the fact that females accumulated more fat over time and not males

## fatigue rate----

gridtest4 <- gridtest3 %>% 
  select(ID,DATE,BW,BPA_EXPOSURE,SEX,DIET_FORMULA,DOB,COHORT,ID_DAM_ORIGEN,`Fatigue Score`, `% Fatigue` )

summary_grid_fatigue <- gridtest4 %>%
  group_by(SEX,BPA_EXPOSURE,DATE,DIET_FORMULA) %>%
  summarise(
    mean_fatigue = mean(`Fatigue Score`, na.rm = TRUE),
    sem_fatigue = sd(`Fatigue Score`, na.rm = TRUE) / sqrt(sum(!is.na(`Fatigue Score`))),
    n = sum(!is.na(`Fatigue Score`)),
    .groups = "drop"
  ) %>% 
  filter(SEX=="M")

#### plot fatigue----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")


plot_fatigue <- ggplot(summary_grid_fatigue, aes(x = BPA_EXPOSURE, y = mean_fatigue, fill = BPA_EXPOSURE)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(
    aes(
      ymin = mean_fatigue- sem_fatigue,
      ymax = mean_fatigue + sem_fatigue
    ),
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    data = gridtest4,
    aes(
      x = BPA_EXPOSURE,
      y = `Fatigue Score`
    ),
    width = 0.12,
    size = 3,
    shape = 21,
    color = "black"
  ) +
  facet_wrap(
   ~   DIET_FORMULA*DATE,
    labeller = labeller(
      DATE = c(
        "4/28/26" = "13 weeks",
        "6/29/26"  = "23 weeks"
      )
    )
  )+
  scale_fill_manual(values = c("NO" = "gray70", "YES" = "black")) +
  labs(
    x = "BPA Exposure",
    y = "Mean fatigue"
  ) +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )+
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)

plot_fatigue

## STATS----
# collapsing for diet formula because we dont have enough stat power
ttest_results <- gridtest4 %>%
  group_by(DATE,DIET_FORMULA) %>%
  do(
    tidy(t.test(`Fatigue Score` ~ BPA_EXPOSURE, data = .))
  )

ttest_results

# FOOD INTAKE ANALYSIS----

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  filter(!grepl("-", ID)) %>%  #I eliminate from metadata all animals that were measured for NORT
  mutate(ID = as.numeric(ID)) 

FI_data <- read_csv("../data/FI.csv") %>% 
  filter(COHORT %in% c(15,16,18)) %>% 
  mutate(DATE = ymd(DATE)) %>% 
  arrange(DATE) %>% 
  group_by(ID) %>% 
  mutate(
    day_rel = as.integer(as.Date(DATE) - as.Date(first(DATE)))
  ) %>% 
  left_join(METABPA, by= "ID") %>% 
  select(
    -SEX.y,
    -DIET_FORMULA.y,
    -DIET_FORMULA.x,
    -COHORT.y
  ) %>% 
  rename(
    SEX = SEX.x,
    COHORT = COHORT.x
  ) %>% 
  mutate(
    FIcumulative = cumsum(corrected_intake_kcal)) %>% 
  ungroup() %>% 
 # filter(!ID ==9406) %>% #9406 has a  weird pattern in locomotion
  mutate(week_rel = day_rel / 7) %>%  
  mutate(week_rel = round( week_rel)) %>%  #Mice did not get fed on 2/9, staff misread calendar
  filter(week_rel<=18) 

FI_data   %>% 
  group_by(week_rel) %>%
  summarise(n_ID = n_distinct(ID)) #we have consistently 56 animals across all weeks.

####histogram check data distribution-----

model <- lmer(
  FIcumulative ~ week_rel * BPA_EXPOSURE + (1|ID),
  data = FI_data
)

qqnorm(residuals(model))
qqline(residuals(model))

shapiro.test(residuals(model))

####FI separated by diet----

FI_final <- FI_data %>%
  arrange(ID, DATE) %>%
  group_by(ID) %>%
  slice_tail(n = 1) %>%
  ungroup()

##### Stats-----

FI_final %>%
  group_by(SEX, DIET_FORMULA) %>%
  group_modify(~ tidy(
    t.test(FIcumulative ~ BPA_EXPOSURE, data = .x)
  )) %>%
  select(
    SEX,
    DIET_FORMULA,
    estimate,
    estimate1,
    estimate2,
    p.value,
    conf.low,
    conf.high
  )

FI_plotA <- ggplot(
  FI_final,
  aes(x = BPA_EXPOSURE, y = FIcumulative, fill = BPA_EXPOSURE)
) +
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black"
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_fill_manual(values = c("NO" = "gray80", "YES" = "black")) +
  labs(
    y = "Cumulative food intake (kcal) up to week 18",
    x = "BPA exposure"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

FI_plotA

##### Do males eat more than females within each diet, collapsing BPA?

FI_final %>%
  group_by(DIET_FORMULA) %>%
  group_modify(~ tidy(t.test(FIcumulative ~ SEX, data = .x)))

#There is no evidence that males ate more than females within either diet when BPA groups are collapsed.
#Differences in BW are likely not driven by food intake

FI_plotB <-ggplot(
  FI_final,
  aes(x = SEX, y = FIcumulative, fill = SEX)
) +
  
  # Mean bars
  stat_summary(
    fun = mean,
    geom = "col",
    width = 0.6,
    color = "black"
  ) +
  
  # SEM
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    linewidth = 0.8
  ) +
  
  # Individual animals
  geom_jitter(
    width = 0.15,
    size = 2,
    shape = 21,
    fill = "white",
    color = "black"
  ) +
  
  # Separate by diet
  facet_wrap(
    ~ DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  # Colors
  scale_fill_manual(values = c("F" = "gray70", "M" = "black")) +
  
  # Labels
  labs(
    x = "Sex",
    y = "Cumulative food intake (kcal) up to week 18 "
  ) +
  
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

FI_plotB 

# Figure 5 (Cumulative food intake at week 19) ----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

sex_colors <- c("F" = "#CC79A7", "M" = "#009E73")  # optional if plotting sex directly

emove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)

FI_plotA <- FI_plotA + 
  labs(tag = "A")+
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  remove_facet_frames 
FI_plotB <- FI_plotB + 
  labs(tag = "B")+
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  remove_facet_frames 

combined_plot <- FI_plotA | FI_plotB
combined_plot #what else can I quantify using FI data? maybe energy efficiency?

#### energy efficiency----

BW_data %>%
  filter(week_rel %in% c(0, 18)) %>%
  pivot_wider(
    names_from = week_rel,
    values_from = BW,
    names_prefix = "week_"
  ) %>%
  names()

energy_efic <- BW_data %>% 
  ungroup() %>% 
  filter(week_rel %in% c(0, 18)) %>% 
  select(
    ID, SEX, COHORT, STRAIN, DIET_FORMULA, BPA_EXPOSURE,
    week_rel, BW
  ) %>% 
  pivot_wider(
    id_cols = c(
      ID, SEX, COHORT, STRAIN, DIET_FORMULA, BPA_EXPOSURE
    ),
    names_from = week_rel,
    values_from = BW,
    names_prefix = "week_"
  ) %>% 
  mutate(
    delta_BW = week_18 - week_0
  ) %>% 
  select(ID,delta_BW,SEX, COHORT, STRAIN, DIET_FORMULA, BPA_EXPOSURE)

FI_energy_efic <- FI_data %>% 
  ungroup() %>% 
  filter(week_rel %in% c(0, 18)) %>% 
  group_by(
    ID, SEX, COHORT, STRAIN,
    DIET_FORMULA, BPA_EXPOSURE, week_rel
  ) %>% 
  summarise(
    FIcumulative = max(FIcumulative, na.rm = TRUE),
    .groups = "drop"
  ) %>% 
  pivot_wider(
    id_cols = c(
      ID, SEX, COHORT, STRAIN,
      DIET_FORMULA, BPA_EXPOSURE
    ),
    names_from = week_rel,
    values_from = FIcumulative,
    names_prefix = "week_"
  ) %>% 
  mutate(
    delta_fi_cumulative = week_18 - week_0
  ) %>% 
  select(ID, delta_fi_cumulative)

energy_efficiency <- energy_efic %>%
  select(
    ID, SEX, BPA_EXPOSURE, DIET_FORMULA, COHORT,
    delta_BW
  ) %>%
  left_join(
    FI_energy_efic %>%
      select(ID, delta_fi_cumulative),
    by = "ID"
  ) %>%
  mutate(
    energy_efficiency =
      100 * delta_BW / delta_fi_cumulative
  )

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

sex_colors <- c("F" = "#CC79A7", "M" = "#009E73")  # optional if plotting sex directly


energy_efic_plot <- ggplot(
  energy_efficiency,
  aes(
    x = BPA_EXPOSURE,
    y = energy_efficiency,
    fill = BPA_EXPOSURE
  )
) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2,
    alpha = 0.8
  ) +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  facet_wrap(~ SEX*DIET_FORMULA,
             labeller = labeller(
               DIET_FORMULA = c(
                 "D12450Hi" = "HCD",
                 "D12451i"  = "HFD" ))) +
  labs(
    title = "Energy Efficiency from Week 0 to Week 18",
    x = "BPA exposure",
    y = "Energy efficiency (g BW gained per 100 kcal)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

energy_efic_plot


energy_stats <- energy_efficiency %>%
  group_by(SEX, DIET_FORMULA) %>%
  t_test(
    energy_efficiency ~ BPA_EXPOSURE,
    var.equal = FALSE   # Welch's t-test (recommended)
  ) %>%
  adjust_pvalue(method = "none") %>%
  add_significance()

energy_stats

#### correlation ----

echoMRI_data_comparisons_collapsed_delta <- echoMRI_data_comparisons_collapsed %>% 
  filter(n_measurement %in% c(0, 19)) %>% 
  filter(COHORT %in% c(15, 16)) %>%   # Cohort 18 is still in progress
  select(ID, SEX, DIET_FORMULA, COHORT, BPA_EXPOSURE, n_measurement, Fat,Lean,adiposity_index) %>% 
  tidyr::pivot_wider(
    names_from = n_measurement,
    values_from = c(Fat, Lean, adiposity_index),
    names_prefix = "wk_"
  ) %>% 
  mutate(
    delta_Fat = Fat_wk_19 - Fat_wk_0,
    delta_Lean = Lean_wk_19 - Lean_wk_0,
    delta_adiposity_index = adiposity_index_wk_19 - adiposity_index_wk_0
  ) %>% drop_na()

energy_fat <- energy_efficiency %>%
  left_join(
    echoMRI_data_comparisons_collapsed_delta %>%
      select(ID, delta_Fat, delta_Lean, delta_adiposity_index),
    by = "ID"
  ) %>% drop_na()

energy_fat_females <- energy_fat %>%
  filter(
    SEX == "F",
    !is.na(delta_Fat),
    !is.na(energy_efficiency)
  )

cor.test(
  energy_fat_females$energy_efficiency,
  energy_fat_females$delta_Fat,
  method = "pearson"
)

bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

corr_f <- ggplot(
  energy_fat_females,
  aes(
    x = energy_efficiency,
    y = delta_Fat,
    color = BPA_EXPOSURE,
    fill = BPA_EXPOSURE
  )
) +
  geom_point(
    size = 3,
    alpha = 0.9
  ) +
  geom_smooth(
    method = "lm",
    aes(fill = BPA_EXPOSURE),
    alpha = 0.20,
    linewidth = 1
  ) +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills) +
  labs(
    title = "Higher Energy Efficiency Is Associated with Greater Fat Mass Gain",
    x = "Energy efficiency (g BW gained per 100 kcal)",
    y = expression(Delta*" Fat mass (g)"),
    color = "BPA Exposure",
    fill = "BPA Exposure"
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    hjust = 1.1,
    vjust = 1.6,
    size = 5,
    fontface = "bold",
    label = "r = 0.69\np = 0.0014"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    legend.position = "top"
  )

corr_f


energy_fat_females %>%
  group_by(BPA_EXPOSURE) %>%
  summarise(
    n = n(),
    r = cor(energy_efficiency, delta_Fat),
    p = cor.test(energy_efficiency, delta_Fat)$p.value,
    .groups = "drop"
  )

ggplot(
  energy_fat_females,
  aes(
    x = energy_efficiency,
    y = delta_Fat,
    color = BPA_EXPOSURE
  )
) +
  geom_point(size = 3) +
  geom_smooth(
    method = "lm",
    se = FALSE
  ) +
  scale_color_manual(values = bpa_colors) +
  theme_classic()

cor_interaction_model <- lm(
  delta_Fat ~ energy_efficiency * BPA_EXPOSURE,
  data = energy_fat_females
)

summary(cor_interaction_model)
anova(cor_interaction_model)

cor_additive_model <- lm(
  delta_Fat ~ energy_efficiency + BPA_EXPOSURE,
  data = energy_fat_females
)

summary(cor_additive_model)
anova(cor_additive_model)

# OGTT----

#OGTT WAS DONE FOR COHORT 15,16 AND 18 WHEN ALL ANIMALS WERE 27 WEEK OLD

#cohort 15: D.O.B 4/10/2025 - 10/13/2025 = 26.6 wks
#cohort 16: D.O.B 7/13/2025 - 1/19/2026 = 27.1 wks
#cohort 18: D.O.B 12/31/2025 and 1/2/2026 - 07/06/2026 = 27 wks

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  mutate(ID= as.numeric(ID))

OGTT <- read_csv("~/Documents/GitHub/data/data/OGTT_CD1.csv") %>% 
  mutate(DATE = mdy(DATE)) %>% 
  arrange(DATE) %>% 
  group_by(ID)%>% 
  left_join(METABPA, by= "ID") #%>% 
 # filter(!ID ==9406)  #9406 has a  weird pattern in locomotion
  
ogtt_long <- OGTT  %>% 
  pivot_longer(
    cols = starts_with("time_"),
    names_to = "time_min",
    values_to = "glucose"
  ) %>% 
  mutate(
    time_min = gsub("time_", "", time_min),  # remove "time_"
    time_min = as.numeric(time_min)           # convert to numeric
  )

ogtt_long_summary <- ogtt_long %>%
  group_by(time_min, BPA_EXPOSURE, SEX, DIET_FORMULA) %>%
  summarise(
    mean_glu = mean(glucose, na.rm = TRUE),
    sem_glu  = sd(glucose, na.rm = TRUE) / sqrt(n()),
    n = n(),
    .groups = "drop"
  )

plot_ogtt_time <- ggplot() +
  
  # Individual mouse curves
  geom_line(
    data = ogtt_long,
    aes(
      x = time_min,
      y = glucose,
      group = interaction(ID, BPA_EXPOSURE),
      color = BPA_EXPOSURE
    ),
    linewidth = 0.5,
    alpha = 0.20
  ) +
  
  # Bold group mean
  geom_line(
    data = ogtt_long_summary,
    aes(
      x = time_min,
      y = mean_glu,
      group = BPA_EXPOSURE,
      color = BPA_EXPOSURE
    ),
    linewidth = 1.4
  ) +
  
  # Optional points on the mean curve
  geom_point(
    data = ogtt_long_summary,
    aes(
      x = time_min,
      y = mean_glu,
      color = BPA_EXPOSURE
    ),
    size = 2.5
  ) +
  
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  
  scale_color_manual(
    values = c(
      "NO"  = "gray70",
      "YES" = "#0072B2"
    )
  ) +
  
  scale_x_continuous(
    breaks = c(0, 15, 30, 60, 90)
  ) +
  
  labs(
    x = "Minutes",
    y = "Glucose (mg/dL)",
    color = "BPA exposure"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "top"
  )

plot_ogtt_time

####stats----

ogtt_stats <- ogtt_long %>%
  group_by(SEX, DIET_FORMULA, time_min) %>%
  t_test(
    glucose ~ BPA_EXPOSURE,
    var.equal = FALSE
  ) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

ogtt_stats

####OGTT separated by diet----

ogtt_long %>% 
  group_by(SEX,BPA_EXPOSURE,DIET_FORMULA) %>%
  summarise(n_ID = n_distinct(ID)) 

auc_df <- ogtt_long %>% 
  arrange(ID, time_min) %>% 
  group_by(ID, BPA_EXPOSURE,SEX,DIET_FORMULA) %>% 
  summarise(
    AUC = trapz(time_min, glucose),
    .groups = "drop"
  )
plot_ogtt_area_diet <- ggplot(
  auc_df,
  aes(
    x = BPA_EXPOSURE,
    y = AUC,
    fill = BPA_EXPOSURE
  )
) +
  stat_summary(
    fun = mean,
    geom = "bar",
    width = 0.7,
    color = "black"
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    linewidth = 0.7
  ) +
  geom_jitter(
    aes(color = BPA_EXPOSURE),
    width = 0.12,
    size = 2,
    alpha = 0.7
  ) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  labs(
    x = "BPA exposure",
    y = "Glucose AUC (0–90 min)"
  ) +
  theme_classic(base_size = 14)

plot_ogtt_area_diet

#####STATS ----

auc_tests <- auc_df %>%
  group_by(SEX, DIET_FORMULA) %>%
  t_test(
    AUC ~ BPA_EXPOSURE,
    var.equal = FALSE
  ) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

auc_tests

#### combined figure ----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

sex_colors <- c("F" = "#CC79A7", "M" = "#009E73")  # optional if plotting sex directly

remove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)

plot_ogtt_time <- plot_ogtt_time + 
  labs(tag = "A")+
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  remove_facet_frames
plot_ogtt_area_diet  <- plot_ogtt_area_diet  + 
  labs(tag = "B")+
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills)+
  theme(
    legend.position = "none"
  )+
  remove_facet_frames

combined_plot <- plot_ogtt_time | plot_ogtt_area_diet
combined_plot 


# INDIRECT CALORIMETRY / COLUMBUS DATA ANALYSIS ----

#cohort 15: D.O.B 4/10/2025 - 08/24/2025 = 19.4 wks
#cohort 16: D.O.B 7/13/2025 - 11/24/2025 = 19.1 wks
#cohort 18: D.O.B 12/31/2025 and 1/2/2026 - 05/18/2026 = 19.4 wks

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  mutate(ID= as.numeric(ID))

##counts /locomotion ----
ical_data_counts_coh15 <- read_csv("~/Documents/GitHub/data/data/iCal_Kotz_082425_counts.csv") %>% 
  rename(ID = Subject) %>% 
  mutate(ID = as.numeric(paste0("93", ID))) %>% 
  select(-`8/27/25 11:00`, #we want to keep just 24 hours
         -`8/27/25 12:00`,
         -`8/27/25 13:00`,
         -`8/27/25 14:00`,
         -`8/27/25 15:00`,
         -`8/27/25 16:00`,
         -`8/27/25 17:00`,
         -`8/27/25 18:00`,
         -`8/27/25 19:00`,
         -`8/28/25 20:00`,
         -`8/28/25 21:00`,
         -`8/28/25 22:00`,
         -`8/28/25 23:00`,
         -`8/29/25 0:00`,
         -`8/29/25 1:00`,
         -`8/29/25 2:00`,
         -`8/29/25 3:00`,
         -`8/29/25 4:00`,
         -`8/29/25 5:00`,
         -`8/29/25 6:00`,
         -`8/29/25 7:00`,
         -`8/29/25 8:00`,
         -`8/29/25 9:00`,
         -`8/29/25 10:00`)

ical_data_counts_coh16 <- read_csv("~/Documents/GitHub/data/data/ical analysis 11262025_counts.csv") %>% 
  rename(ID = Subject) %>% 
  mutate(ID = as.numeric(paste0("9", ID))) %>% 
  select(-`11/24/25 9:00`, #we want to keep just 24 hours
         -`11/24/25 10:00`,
         -`11/24/25 11:00`,
         -`11/24/25 12:00`,
         -`11/24/25 13:00`,
         -`11/24/25 14:00`,
         -`11/24/25 15:00`,
         -`11/24/25 16:00`,
         -`11/24/25 17:00`,
         -`11/24/25 18:00`,
         -`11/24/25 19:00`,
         -`11/25/25 20:00`,
         -`11/25/25 21:00`,
         -`11/25/25 22:00`,
         -`11/25/25 23:00`,
         -`11/26/25 0:00`,
         -`11/26/25 1:00`,
         -`11/26/25 2:00`,
         -`11/26/25 3:00`,
         -`11/26/25 4:00`,
         -`11/26/25 5:00`,
         -`11/26/25 6:00`,
         -`11/26/25 7:00`,
         -`11/26/25 8:00`,
         -`11/26/25 9:00`)

ical_data_counts_coh18 <- read_csv("~/Documents/GitHub/data/data/iCal_Kotz_051826_counts.csv") %>% 
  rename(ID = Subject) %>% 
  select(-`5/18/26 11:00`, #we want to keep just 24 hours
         -`5/18/26 12:00`,
         -`5/18/26 13:00`,
         -`5/18/26 14:00`,
         -`5/18/26 15:00`,
         -`5/18/26 16:00`,
         -`5/18/26 17:00`,
         -`5/18/26 18:00`,
         -`5/18/26 19:00`,
         -`5/19/26 20:00`,
         -`5/19/26 21:00`,
         -`5/19/26 22:00`,
         -`5/19/26 23:00`,
         -`5/20/26 0:00`,
         -`5/20/26 1:00`,
         -`5/20/26 2:00`,
         -`5/20/26 3:00`,
         -`5/20/26 4:00`,
         -`5/20/26 5:00`,
         -`5/20/26 6:00`,
         -`5/20/26 7:00`,
         -`5/20/26 8:00`,
         -`5/20/26 9:00`,
         -`5/20/26 10:00`,
         -`5/20/26 11:00`)


ical_long15 <- ical_data_counts_coh15 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "count") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long16 <- ical_data_counts_coh16 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "count") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long18 <- ical_data_counts_coh18 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "count") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long15 <- ical_long15 %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long16 <- ical_long16 %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long18 <- ical_long18 %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long15 <- ical_long15 %>%
  mutate(cohort = 15)

ical_long16 <- ical_long16 %>%
  mutate(cohort = 16)

ical_long18 <- ical_long18 %>%
  mutate(cohort = 18)

common_cols <- Reduce(
  intersect,
  list(names(ical_long15), names(ical_long16), names(ical_long18))
)

ical_long15 <- ical_long15 %>% select(all_of(common_cols))
ical_long16 <- ical_long16 %>% select(all_of(common_cols))
ical_long18 <- ical_long18 %>% select(all_of(common_cols))

ical_long_all <- bind_rows(ical_long15, ical_long16, ical_long18) #%>% #this is key, here we combined
 # filter(!ID %in% c(9406, 9443))
 #9406 has a  weird pattern in locomotion
 #9443 had a technical issue in the recording
  
ical_long_all %>% 
group_by(SEX) %>%
  summarise(n_ID = n_distinct(ID)) #OK 2 LESS ANIMALS

ical_long_all <- ical_long_all %>%
  mutate(
    # shift so experimental day starts at 20:00
    datetime_shifted = datetime - hours(20),
    
    # experimental day (20:00 → 19:59)
    exp_day = as.integer(
      as.Date(datetime_shifted) -
        min(as.Date(datetime_shifted))
    ) + 1,
    
    # clock hour
    hour = hour(datetime),
    
    # ordering variable: 20 → 43 (20–23, then 0–19)
    hour_ordered = if_else(hour < 20, hour + 24, hour)
  ) %>%
  arrange(ID, exp_day, hour_ordered) %>%
  group_by(ID, exp_day) %>%
  mutate(count_total = cumsum(count)) %>%
  ungroup() %>% 
 filter(!ID %in% c(9406, 9443)) %>% #9367 has a weird pattern of locomotion
group_by(ID, exp_day) %>%
   mutate(
    relative_total_count = count_total - first(count_total))

ical_long_all %>%
  filter(ID == min(ID)) %>%
  select(datetime, exp_day, hour, hour_ordered, count_total) %>%
  arrange(datetime)

ical_long_all <- ical_long_all %>%
  mutate(
    hour_label = factor(
      hour_ordered,
      levels = 20:43,
      labels = c(20:23, 0:19)
    )
  ) %>% 
  mutate(
    lights = if_else(
      hour >= 20 | hour < 6,
      "OFF",
      "ON"
    )
  )

#### individual locomotion data----

ggplot( 
  ical_long_all,
  aes(
    x = hour_label,
    y = relative_total_count,
    group = interaction(ID, exp_day)
  )
) +
  geom_line(size = 1) +
  facet_wrap(~ ID) +
  labs(
    x = "Time (20:00 → 19:00)",
    y = "relative cumulative Count"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    strip.text = element_text(size = 8)
  )

ical_long_allgrouped <- ical_long_all %>% 
  filter(!ID %in% c(9406, 9443)) %>% #9367 also has a weird pattern of locomotion
  group_by(hour_label, SEX, BPA_EXPOSURE,DIET_FORMULA) %>% 
  summarise(
    mean_counts = mean(relative_total_count, na.rm = TRUE),
    sem_counts  = sd(relative_total_count, na.rm = TRUE) / sqrt(n_distinct(ID)),
    n_ID = n_distinct(ID),
    .groups = "drop"
  ) %>% 
  ungroup()

dark_phase <- data.frame(
  xmin = 1,
  xmax = 11,
  ymin = -Inf,
  ymax = Inf
)

#### cumulative locomotion separated by diet----

ggplot(
  ical_long_allgrouped,
  aes(
    x = as.numeric(hour_label),
    y = mean_counts,
    group = BPA_EXPOSURE,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE
  )
) +
  # DARK PHASE BACKGROUND
  geom_rect(
    data = dark_phase,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "grey85",
    alpha = 0.5
  ) +
  geom_ribbon(
    aes(
      ymin = mean_counts - sem_counts,
      ymax = mean_counts + sem_counts
    ),
    alpha = 0.25,
    color = NA
  ) +
  geom_line(size = 1) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_x_continuous(
    breaks = 1:24,
    labels = levels(ical_long_allgrouped$hour_label)
  ) +
  labs(
    x = "Time (20:00 → 19:00)",
    y = "Relative cumulative count (mean ± SEM)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    strip.text = element_text(size = 10)
  )

# Summarize relative_total_count at hour == 19 including SEX and BPA_EXPOSURE so this means locomotion over 24h
relative_count_at_19 <- ical_long_all %>%
  filter(hour == 19) %>%                # keep only rows at hour 19
  group_by(ID) %>%
  summarise(
    relative_total_count_19 = first(relative_total_count),  # value at 19:00
    cohort = first(cohort),
    SEX = first(SEX),
    BPA_EXPOSURE = first(BPA_EXPOSURE),
    .groups = "drop"
  ) %>% 
  filter(!ID %in% c(9406, 9443,9367))  #9367 also has a weird pattern of locomotion
  
  relative_count_at_19 %>% 
  group_by(SEX) %>%
  summarise(n_ID = n_distinct(ID)) 
  
  ical_long_all_count_at_19 <- bind_rows(
    ical_long15,
    ical_long16,
    ical_long18
  ) %>%
    filter(!ID %in% c(9406, 9443)) %>%
    arrange(ID, datetime) %>%
    group_by(ID) %>%
    mutate(
      BW = if_else(row_number() == 1, BW, NA_real_)
    ) %>%
    ungroup() %>% drop_na(BW) %>% 
    select(ID,BW)
  
  relative_count_at_19_stand <- relative_count_at_19 %>% 
    left_join(ical_long_all_count_at_19, by = "ID")

# STATS locomotion Run unpaired t-test within each sex ----

# Check variance within each sex
variance_check <- relative_count_at_19 %>%
  group_by(SEX) %>%
  summarise(
    var_test = list(
      var.test(
        relative_total_count_19 ~ BPA_EXPOSURE, 
        data = cur_data()
      )
    ),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    f_statistic = var_test$statistic,
    df1 = var_test$parameter[1],
    df2 = var_test$parameter[2],
    p_value = var_test$p.value
  ) %>%
  select(SEX, f_statistic, df1, df2, p_value)

variance_check #so because the assumption of equal variance is violated, so Welch’s t-test is justified.

# Compute mean and SEM per SEX × BPA_EXPOSURE
summary_19 <- relative_count_at_19 %>%
  group_by(SEX, BPA_EXPOSURE) %>%
  summarise(
    mean_count = mean(relative_total_count_19),
    sem_count = sd(relative_total_count_19) / sqrt(n()),
    .groups = "drop"
  )

relative_count_at_19 <- ical_long_all %>%
  filter(hour == 19) %>%
  group_by(ID) %>%
  summarise(
    relative_total_count_19 = first(relative_total_count),
    BW = first(BW),
    cohort = first(cohort),
    SEX = first(SEX),
    BPA_EXPOSURE = first(BPA_EXPOSURE),
    DIET_FORMULA = first(DIET_FORMULA),
    .groups = "drop"
  ) %>%
  filter(!ID %in% c(9406, 9443, 9367))

locomotion_models <- relative_count_at_19 %>%
  group_by(SEX, DIET_FORMULA) %>%
  group_modify(
    ~ tidy(
      lm(
        relative_total_count_19 ~ BW + BPA_EXPOSURE,
        data = .x
      ),
      conf.int = TRUE
    )
  ) %>%
  ungroup()

locomotion_models

library(emmeans)

locomotion_contrasts <- relative_count_at_19 %>%
  group_by(SEX, DIET_FORMULA) %>%
  nest() %>%
  mutate(
    model = map(
      data,
      ~ lm(
        relative_total_count_19 ~ BW + BPA_EXPOSURE,
        data = .x
      )
    ),
    contrast = map(
      model,
      ~ pairs(
        emmeans(.x, "BPA_EXPOSURE")
      ) %>%
        summary(infer = TRUE)
    )
  ) %>%
  select(SEX, DIET_FORMULA, contrast) %>%
  unnest(contrast)

locomotion_contrasts

locomotion_emmeans <- relative_count_at_19 %>%
  group_by(SEX, DIET_FORMULA) %>%
  nest() %>%
  mutate(
    model = map(
      data,
      ~ lm(
        relative_total_count_19 ~ BW + BPA_EXPOSURE,
        data = .x
      )
    ),
    emmeans = map(
      model,
      ~ emmeans(.x, pairwise ~ BPA_EXPOSURE)
    )
  )

locomotion_emmeans 

adjusted_means <- locomotion_emmeans %>%
  transmute(
    SEX,
    DIET_FORMULA,
    results = map(
      emmeans,
      ~ as.data.frame(.x$emmeans)
    )
  ) %>%
  unnest(results)

adjusted_means

adjusted_individuals <- relative_count_at_19 %>%
  group_by(SEX, DIET_FORMULA) %>%
  nest() %>%
  mutate(
    
    # Same model used to calculate the EMMs
    model = map(
      data,
      ~ lm(
        relative_total_count_19 ~ BW + BPA_EXPOSURE,
        data = .x
      )
    ),
    
    # Adjust every mouse to the mean BW of its Sex × Diet subgroup
    data_adjusted = map2(
      data,
      model,
      ~ {
        beta_BW <- coef(.y)[["BW"]]
        reference_BW <- mean(.x$BW, na.rm = TRUE)
        
        .x %>%
          mutate(
            reference_BW = reference_BW,
            
            adjusted_count =
              relative_total_count_19 -
              beta_BW * (BW - reference_BW)
          )
      }
    )
  ) %>%
  select(SEX, DIET_FORMULA, data_adjusted) %>%
  unnest(data_adjusted) %>%
  ungroup()

adjusted_check <- adjusted_individuals %>%
  group_by(SEX, DIET_FORMULA, BPA_EXPOSURE) %>%
  summarise(
    mean_adjusted_individual = mean(adjusted_count),
    .groups = "drop"
  ) %>%
  left_join(
    adjusted_means %>%
      select(
        SEX,
        DIET_FORMULA,
        BPA_EXPOSURE,
        emmean
      ),
    by = c(
      "SEX",
      "DIET_FORMULA",
      "BPA_EXPOSURE"
    )
  ) %>%
  mutate(
    difference = mean_adjusted_individual - emmean
  )


adjusted_check

remove_facet_frames <- theme(
  strip.background = element_rect(
    fill = NA,
    color = NA,
    linewidth = 0
  )
)

plot_locomotion_adjusted <- ggplot() +
  
  geom_col(
    data = adjusted_means,
    aes(
      x = BPA_EXPOSURE,
      y = emmean,
      fill = BPA_EXPOSURE
    ),
    width = 0.58,
    color = "black",
    linewidth = 0.7,
    alpha = 0.65
  ) +
  
  geom_errorbar(
    data = adjusted_means,
    aes(
      x = BPA_EXPOSURE,
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.16,
    linewidth = 0.8,
    color = "black"
  ) +
  
  geom_jitter(
    data = adjusted_individuals,
    aes(
      x = BPA_EXPOSURE,
      y = adjusted_count,
      fill = BPA_EXPOSURE
    ),
    width = 0.12,
    height = 0,
    shape = 21,
    size = 2.8,
    stroke = 0.7,
    color = "black",
    alpha = 0.9
  ) +
  
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i" = "HFD"
      )
    )
  ) +
  
  scale_fill_manual(values = bpa_fills) +
  
  labs(
    x = "BPA exposure",
    y = "BW-adjusted locomotor counts over 24 h"
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )+
  remove_facet_frames 

plot_locomotion_adjusted

## locomotion analysis separated by light period ----

ical_phase <- ical_long_all %>%
  filter(!ID %in% c(9406, 9443)) %>%   #9367 also has a weird pattern of locomotion
  mutate(
    phase = case_when(
      hour >= 20 | hour < 6  ~ "dark",   # 20:00–05:59
      hour >= 6  & hour < 20 ~ "light"   # 06:00–19:59
    )
  )

ical_phase <- ical_phase %>%
  mutate(
    phase_hour_order = case_when(
      phase == "dark"  & hour >= 20 ~ hour,
      phase == "dark"  & hour < 6   ~ hour + 24,
      phase == "light"              ~ hour
    )
  ) %>%
  arrange(ID, exp_day, phase, phase_hour_order)

ical_phase <- ical_phase %>%
  group_by(ID, exp_day, phase) %>%
  mutate(
    phase_cumsum = cumsum(count),
    relative_phase_cumsum = phase_cumsum - first(phase_cumsum)
  ) %>%
  ungroup()

ical_phase <- ical_phase %>%
  mutate(
    lights_phase = if_else(phase == "dark", "lights_off", "lights_on")
  )

phase_summary <- ical_phase %>%
  group_by(ID, SEX, BPA_EXPOSURE, lights_phase) %>%
  summarise(
    total_relative_counts = max(relative_phase_cumsum, na.rm = TRUE),
    .groups = "drop"
  )

##### STATS for females in lights off----
dark_fem <- phase_summary %>%
  filter(
    SEX == "F",
    lights_phase == "lights_off"
  )

t.test(
  total_relative_counts ~ BPA_EXPOSURE,
  data = dark_fem
)

##### STATS for females in lights on ----
light_fem <- phase_summary %>%
  filter(
    SEX == "F",
    lights_phase == "lights_on"
  )

t.test(
  total_relative_counts ~ BPA_EXPOSURE,
  data = light_fem
)

##### STATS for males in lights off----
dark_male <- phase_summary %>%
  filter(
    SEX == "M",
    lights_phase == "lights_off"
  )

t.test(
  total_relative_counts ~ BPA_EXPOSURE,
  data = dark_male
)

##### STATS for males in lights on----
light_male <- phase_summary %>%
  filter(
    SEX == "M",
    lights_phase == "lights_on"
  )

t.test(
  total_relative_counts ~ BPA_EXPOSURE,
  data = light_male
)

phase_plot_df <- phase_summary %>%
  group_by(SEX, lights_phase, BPA_EXPOSURE) %>%
  summarise(
    mean_counts = mean(total_relative_counts, na.rm = TRUE),
    sem_counts  = sd(total_relative_counts, na.rm = TRUE) / sqrt(n_distinct(ID)),
    n_ID = n_distinct(ID),
    .groups = "drop"
  )

phase_plot_df <- phase_plot_df %>%
  mutate(
    lights_phase = factor(
      lights_phase,
      levels = c("lights_off", "lights_on"),
      labels = c("Lights OFF", "Lights ON")
    )
  )

phase_summary <- phase_summary %>%
  mutate(
    lights_phase = factor(
      lights_phase,
      levels = c("lights_off", "lights_on"),
      labels = c("Lights OFF", "Lights ON")
    )
  )

## supplementary figure 8C (SF8C) locomotion separated by light and not for diet ----
sf8c <- ggplot(
  phase_plot_df,
  aes(
    x = lights_phase,
    y = mean_counts,
    fill = BPA_EXPOSURE
  )
) +
  # Bars (means)
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65,
    alpha = 0.7
  ) +
  # SEM error bars
  geom_errorbar(
    aes(
      ymin = mean_counts - sem_counts,
      ymax = mean_counts + sem_counts
    ),
    width = 0.2,
    position = position_dodge(width = 0.75)
  ) +
  # Individual animal points
  geom_jitter(
    data = phase_summary,
    aes(
      x = lights_phase,
      y = total_relative_counts,
      color = BPA_EXPOSURE
    ),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.75
    ),
    size = 2,
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ SEX) +
  labs(
    x = "Light cycle",
    y = "Counts",
    fill = "BPA exposure",
    color = "BPA exposure"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 12),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.position = "top"
  ) +
  # Set BPA_EXPOSURE colors manually
  scale_fill_manual(values = c("NO" = "black", "YES" = "gray")) +
  scale_color_manual(values = c("NO" = "black", "YES" = "gray"))

sf8c

###### plot locomotion ----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Shared format to match FI-style plots
theme_FI <- theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, color = "black"),
    legend.position = "top",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    plot.tag = element_text(face = "bold", size = 16)
  )

sf8a <- sf8a +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  theme_FI +
  labs(
    x = "BPA Exposure",
    y = "Counts over 24 h"
  )

sf8b <- sf8b +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  theme_FI +
  labs(
    x = "Diet",
    y = "Counts over 24 h"
  )+
  theme(legend.position = "none")

sf8c <- sf8c +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  theme_FI +
  labs(
    x = "Light cycle",
    y = "Counts over 24 h"
  )+
  theme(legend.position = "none")

combined_plot_locomotion <- 
  (sf8a + labs(tag = "A")) /
  (sf8b + labs(tag = "B")) /
  (sf8c + labs(tag = "C"))

combined_plot_locomotion

##Total energy expenditure (TEE) ####

METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  mutate(ID= as.numeric(ID))

ical_data_heat_coh15 <- read_csv("~/Documents/GitHub/data/data/iCal_Kotz_082425_heat.csv") %>% 
  rename(ID = Subject) %>% 
  mutate(ID = as.numeric(paste0("93", ID))) %>% 
  select(-`8/27/25 11:00`, #we want to keep just 24 hours
         -`8/27/25 12:00`,
         -`8/27/25 13:00`,
         -`8/27/25 14:00`,
         -`8/27/25 15:00`,
         -`8/27/25 16:00`,
         -`8/27/25 17:00`,
         -`8/27/25 18:00`,
         -`8/27/25 19:00`,
         -`8/28/25 20:00`,
         -`8/28/25 21:00`,
         -`8/28/25 22:00`,
         -`8/28/25 23:00`,
         -`8/29/25 0:00`,
         -`8/29/25 1:00`,
         -`8/29/25 2:00`,
         -`8/29/25 3:00`,
         -`8/29/25 4:00`,
         -`8/29/25 5:00`,
         -`8/29/25 6:00`,
         -`8/29/25 7:00`,
         -`8/29/25 8:00`,
         -`8/29/25 9:00`,
         -`8/29/25 10:00`)

ical_data_heat_coh16 <- read_csv("~/Documents/GitHub/data/data/ical analysis 11262025_heat.csv") %>% 
  rename(ID = Subject) %>% 
  mutate(ID = as.numeric(paste0("9", ID))) %>% 
  select(-`11/24/25 9:00`, #we want to keep just 24 hours
         -`11/24/25 10:00`,
         -`11/24/25 11:00`,
         -`11/24/25 12:00`,
         -`11/24/25 13:00`,
         -`11/24/25 14:00`,
         -`11/24/25 15:00`,
         -`11/24/25 16:00`,
         -`11/24/25 17:00`,
         -`11/24/25 18:00`,
         -`11/24/25 19:00`,
         -`11/25/25 20:00`,
         -`11/25/25 21:00`,
         -`11/25/25 22:00`,
         -`11/25/25 23:00`,
         -`11/26/25 0:00`,
         -`11/26/25 1:00`,
         -`11/26/25 2:00`,
         -`11/26/25 3:00`,
         -`11/26/25 4:00`,
         -`11/26/25 5:00`,
         -`11/26/25 6:00`,
         -`11/26/25 7:00`,
         -`11/26/25 8:00`,
         -`11/26/25 9:00`)

ical_data_heat_coh18 <- read_csv("~/Documents/GitHub/data/data/iCal_Kotz_051826_heat.csv") %>% 
  rename(ID = Subject) %>% 
  select(-`5/18/26 11:00`, #we want to keep just 24 hours
         -`5/18/26 12:00`,
         -`5/18/26 13:00`,
         -`5/18/26 14:00`,
         -`5/18/26 15:00`,
         -`5/18/26 16:00`,
         -`5/18/26 17:00`,
         -`5/18/26 18:00`,
         -`5/18/26 19:00`,
         -`5/19/26 20:00`,
         -`5/19/26 21:00`,
         -`5/19/26 22:00`,
         -`5/19/26 23:00`,
         -`5/20/26 0:00`,
         -`5/20/26 1:00`,
         -`5/20/26 2:00`,
         -`5/20/26 3:00`,
         -`5/20/26 4:00`,
         -`5/20/26 5:00`,
         -`5/20/26 6:00`,
         -`5/20/26 7:00`,
         -`5/20/26 8:00`,
         -`5/20/26 9:00`,
         -`5/20/26 10:00`,
         -`5/20/26 11:00`)


ical_long15heat <- ical_data_heat_coh15 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "kcal_hr") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long16heat <- ical_data_heat_coh16 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "kcal_hr") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long18heat <- ical_data_heat_coh18 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "kcal_hr") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long15heat <- ical_long15heat %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long16heat <- ical_long16heat %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long18heat <- ical_long18heat %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long15heat <- ical_long15heat %>%
  mutate(cohort = 15)

ical_long16heat <- ical_long16heat %>%
  mutate(cohort = 16)

ical_long18heat <- ical_long18heat %>%
  mutate(cohort = 18)


common_cols <- Reduce(
  intersect,
  list(names(ical_long15heat), names(ical_long16heat), names(ical_long18heat))
)

ical_long15heat <- ical_long15heat %>% select(all_of(common_cols))
ical_long16heat <- ical_long16heat %>% select(all_of(common_cols))
ical_long18heat <- ical_long18heat %>% select(all_of(common_cols))

ical_long_allheat <- bind_rows(ical_long15heat, ical_long16heat, ical_long18heat) #%>% #this is key, here we combined
#filter(!ID %in% c(9404, 9403)) #these animals are responsible for a skew behavior of the normal curve in locomotion data
#  filter(!ID %in% c(9406, 9443))

ical_long_allheat %>% 
  group_by(COHORT) %>%
  summarise(n_ID = n_distinct(ID)) 

ical_long_allheat <- ical_long_allheat %>%
  mutate(
    # shift so experimental day starts at 20:00
    datetime_shifted = datetime - hours(20),
    
    # experimental day (20:00 → 19:59)
    exp_day = as.integer(
      as.Date(datetime_shifted) -
        min(as.Date(datetime_shifted))
    ) + 1,
    
    # clock hour
    hour = hour(datetime),
    
    # ordering variable: 20 → 43 (20–23, then 0–19)
    hour_ordered = if_else(hour < 20, hour + 24, hour)
  ) %>%
  arrange(ID, exp_day, hour_ordered) %>%
  group_by(ID, exp_day) %>%
  mutate(kcal_hr_total = cumsum(kcal_hr)) %>%
  ungroup() %>% 
  filter(!ID %in% c(9406, 9443)) %>% 
group_by(ID, exp_day) %>%
  mutate(
    relative_total_kcal_hr = kcal_hr_total - first(kcal_hr_total))

ical_long_allheat %>%
  filter(ID == min(ID)) %>%
  select(datetime, exp_day, hour, hour_ordered, kcal_hr_total) %>%
  arrange(datetime)

ical_long_allheat <- ical_long_allheat %>%
  mutate(
    hour_label = factor(
      hour_ordered,
      levels = 20:43,
      labels = c(20:23, 0:19)
    )
  ) %>% 
  mutate(
    lights = if_else(
      hour >= 20 | hour < 6,
      "OFF",
      "ON"
    )
  )

#### individual kcal_hr data----

ggplot( 
  ical_long_allheat,
  aes(
    x = hour_label,
    y = relative_total_kcal_hr,
    group = interaction(ID, exp_day)
  )
) +
  geom_line(size = 1) +
  facet_wrap(~ ID) +
  labs(
    x = "Time (20:00 → 19:00)",
    y = "relative kcal per hr"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    strip.text = element_text(size = 8)
  )+
  facet_wrap(~COHORT) #there is two animals that looks weird here

ical_long_allgroupedheat <- ical_long_allheat %>% 
  filter(!ID %in% c(9406, 9443)) %>% 
  group_by(hour_label, SEX, BPA_EXPOSURE,DIET_FORMULA) %>% 
  summarise(
    mean_kcal_hr = mean(relative_total_kcal_hr, na.rm = TRUE),
    sem_kcal_hr  = sd(relative_total_kcal_hr, na.rm = TRUE) / sqrt(n_distinct(ID)),
    n_ID = n_distinct(ID),
    .groups = "drop"
  )

dark_phase <- data.frame(
  xmin = 1,
  xmax = 11,
  ymin = -Inf,
  ymax = Inf
)

#### cumulative kcal_hr separated by diet----

ggplot(
  ical_long_allgroupedheat,
  aes(
    x = as.numeric(hour_label),
    y = mean_kcal_hr,
    group = BPA_EXPOSURE,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE
  )
) +
  # DARK PHASE BACKGROUND
  geom_rect(
    data = dark_phase,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "grey85",
    alpha = 0.5
  ) +
  geom_ribbon(
    aes(
      ymin = mean_kcal_hr - sem_kcal_hr,
      ymax = mean_kcal_hr + sem_kcal_hr
    ),
    alpha = 0.25,
    color = NA
  ) +
  geom_line(size = 1) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_x_continuous(
    breaks = 1:24,
    labels = levels(ical_long_allgrouped$hour_label)
  ) +
  labs(
    x = "Time (20:00 → 19:00)",
    y = "Relative kcal per hr (mean ± SEM)",
    color = "BPA exposure",
    fill  = "BPA exposure"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    strip.text = element_text(size = 10)
  )

# Summarize relative_total_kcal_hr at hour == 19 including SEX and BPA_EXPOSURE so this means kcal over 24h
relative_kcal_hr_at_19 <- ical_long_allheat %>%
  filter(hour == 19) %>%                # keep only rows at hour 19
  group_by(ID) %>%
  summarise(
    relative_total_kcal_hr_19 = first(relative_total_kcal_hr),  # value at 19:00
    cohort = first(cohort),
    SEX = first(SEX),
    BPA_EXPOSURE = first(BPA_EXPOSURE),
    .groups = "drop"
  ) %>% 
  filter(!ID %in% c(9406, 9443)) 
  
relative_kcal_hr_at_19%>% 
  group_by(SEX,BPA_EXPOSURE) %>%
  summarise(n_ID = n_distinct(ID)) 

####histogram check data distribution-----

ggplot(relative_kcal_hr_at_19, aes(x =  relative_total_kcal_hr_19 )) +
  geom_histogram(bins = 30, color = "black", fill = "skyblue") +
  theme_classic() #so clearly we have left skewed curve

ggplot(relative_kcal_hr_at_19, aes(sample = relative_total_kcal_hr_19)) +
  stat_qq() +
  stat_qq_line() +
  facet_grid(SEX ~ BPA_EXPOSURE) +
  theme_classic()

shapiro.test(relative_kcal_hr_at_19$relative_total_kcal_hr_19) #our variable relative_total_kcal_hr_19 is not normally distributed.

#median
# Compute median and 25/75th percentiles for each group
summary_relative_kcal_hr_at_19 <- relative_kcal_hr_at_19 %>%
  group_by(BPA_EXPOSURE, SEX) %>%
  summarise(
    med = median(relative_total_kcal_hr_19),
    ymin = quantile(relative_total_kcal_hr_19, 0.25),
    ymax = quantile(relative_total_kcal_hr_19, 0.75)
  )

# Plot median
plot_summary_relative_kcal_hr_at_19 <- ggplot(relative_kcal_hr_at_19, aes(x = BPA_EXPOSURE, y = relative_total_kcal_hr_19)) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  geom_point(data = summary_relative_kcal_hr_at_19, aes(x = BPA_EXPOSURE, y = med), size = 3) +
  geom_errorbar(data = summary_relative_kcal_hr_at_19, aes(x = BPA_EXPOSURE, y = med, ymin = ymin, ymax = ymax), width = 0.2) +
  facet_wrap(~ SEX) +
  labs(
    x = "BPA exposure",
    y = "median TEE (kcal over 24g)"
  ) +
  theme_classic()
plot_summary_relative_kcal_hr_at_19 

#median collapsed by sex
# Compute median and 25/75th percentiles for each group
summary_relative_kcal_hr_at_19 <- relative_kcal_hr_at_19 %>%
  ungroup() %>% 
  group_by(SEX) %>%
  summarise(
    med = median(relative_total_kcal_hr_19),
    ymin = quantile(relative_total_kcal_hr_19, 0.25),
    ymax = quantile(relative_total_kcal_hr_19, 0.75)
  )

# Plot median
plot_summary_relative_kcal_hr_at_19 <- ggplot(relative_kcal_hr_at_19, aes(x = SEX, y = relative_total_kcal_hr_19)) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  geom_point(data = summary_relative_kcal_hr_at_19, aes(x = SEX, y = med), size = 3) +
  geom_errorbar(data = summary_relative_kcal_hr_at_19, aes(x = SEX, y = med, ymin = ymin, ymax = ymax), width = 0.2) +
 # facet_wrap(~ SEX) +
  labs(
    x = "BPA exposure",
    y = "median TEE (kcal over 24g)"
  ) +
  theme_classic()
plot_summary_relative_kcal_hr_at_19 #we expected males spent more calories than females because they tend to have more lean mass


# STATS kcal hr Run unpaired t-test within each sex ----

# Check variance within each sex
variance_checkheat <- relative_kcal_hr_at_19 %>%
  group_by(SEX) %>%
  summarise(
    var_test = list(
      var.test(
        relative_total_kcal_hr_19 ~ BPA_EXPOSURE, 
        data = cur_data()
      )
    ),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    f_statistic = var_test$statistic,
    df1 = var_test$parameter[1],
    df2 = var_test$parameter[2],
    p_value = var_test$p.value
  ) %>%
  select(SEX, f_statistic, df1, df2, p_value)

variance_checkheat #so because the assumption of equal variance is violated, so Welch’s t-test is justified.

t_test_resultsheat <- relative_kcal_hr_at_19 %>%
  group_by(SEX) %>%
  summarise(
    t_test = list(t.test(
      relative_total_kcal_hr_19 ~ BPA_EXPOSURE,  # formula: group comparison
      data = cur_data(),
      var.equal = FALSE                        # Welch's t-test (does not assume equal variance)
    )),
    .groups = "drop"
  ) %>%
  mutate(
    t_statistic = map_dbl(t_test, ~ .x$statistic),
    df = map_dbl(t_test, ~ .x$parameter),
    p_value = map_dbl(t_test, ~ .x$p.value),
    mean_NO = map_dbl(t_test, ~ .x$estimate[1]),   # mean for BPA_EXPOSURE == NO
    mean_YES = map_dbl(t_test, ~ .x$estimate[2])   # mean for BPA_EXPOSURE == YES
  ) %>%
  select(SEX, mean_NO, mean_YES, t_statistic, df, p_value)

t_test_resultsheat

# Compute mean and SEM per SEX × BPA_EXPOSURE
summary_19heat <- relative_kcal_hr_at_19 %>%
  group_by(SEX, BPA_EXPOSURE) %>%
  summarise(
    mean_kcal_hr = mean(relative_total_kcal_hr_19),
    sem_kcal_hr = sd(relative_total_kcal_hr_19) / sqrt(n()),
    .groups = "drop"
  )

relative_kcal_hr_at_19 <- ical_long_allheat %>%
  filter(hour == 19) %>%
  group_by(ID) %>%
  summarise(
    relative_total_kcal_hr_19 = first(relative_total_kcal_hr),
    BW = first(BW),
    SEX = first(SEX),
    DIET_FORMULA = first(DIET_FORMULA),
    BPA_EXPOSURE = first(BPA_EXPOSURE),
    .groups = "drop"
  )

heat_models <- relative_kcal_hr_at_19 %>%
  group_by(SEX, DIET_FORMULA) %>%
  nest() %>%
  mutate(
    model = map(
      data,
      ~ lm(
        relative_total_kcal_hr_19 ~ BW + BPA_EXPOSURE,
        data = .x
      )
    )
  )


heat_emmeans <- heat_models %>%
  mutate(
    emmeans = map(
      model,
      ~ emmeans(.x, "BPA_EXPOSURE")
    )
  )

heat_contrasts <- heat_emmeans %>%
  mutate(
    contrast = map(
      emmeans,
      ~ pairs(.x) %>% summary(infer = TRUE)
    )
  ) %>%
  select(SEX, DIET_FORMULA, contrast) %>%
  unnest(contrast)
heat_contrasts 

heat_adjusted <- relative_kcal_hr_at_19 %>%
  group_by(SEX, DIET_FORMULA) %>%
  nest() %>%
  mutate(
    model = map(
      data,
      ~ lm(
        relative_total_kcal_hr_19 ~ BW + BPA_EXPOSURE,
        data = .x
      )
    ),
    data_adjusted = map2(
      data,
      model,
      ~{
        beta_BW <- coef(.y)[["BW"]]
        reference_BW <- mean(.x$BW)
        
        .x %>%
          mutate(
            adjusted_heat =
              relative_total_kcal_hr_19 -
              beta_BW * (BW - reference_BW)
          )
      }
    )
  ) %>%
  select(SEX, DIET_FORMULA, data_adjusted) %>%
  unnest(data_adjusted)

heat_adjusted 

# T-test results
t_test_summaryheat <- relative_kcal_hr_at_19 %>%
  group_by(SEX) %>%
  do(tidy(t.test(relative_total_kcal_hr_19 ~ BPA_EXPOSURE, data = .))) %>%
  ungroup() %>%
  select(SEX, estimate1, estimate2, statistic, p.value)

t_test_summaryheat

## supplementary figure 9A (SF9A) kcal over 24h ----
sf9a <- ggplot(summary_19heat, aes(x = BPA_EXPOSURE, y = mean_kcal_hr, fill = BPA_EXPOSURE)) +
  geom_col(alpha = 0.7, width = 0.6) +  # bars
  geom_errorbar(aes(ymin = mean_kcal_hr - sem_kcal_hr, ymax = mean_kcal_hr + sem_kcal_hr),
                width = 0.2) +           # SEM
  geom_jitter(
    data = relative_kcal_hr_at_19,
    aes(x = BPA_EXPOSURE, y = relative_total_kcal_hr_19, color = BPA_EXPOSURE),
    width = 0.15,
    size = 2,
    alpha = 0.7,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ SEX) +
  scale_fill_manual(values = c("NO" = "black", "YES" = "gray")) +
  scale_color_manual(values = c("NO" = "black", "YES" = "gray")) +
  labs(
    x = "BPA Exposure",
    y = "kcal over 24h",
    fill = "BPA Exposure",
    color = "BPA Exposure"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 12),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.position = "top"
  )+
  coord_cartesian(ylim = c(0, 20))  # <-- set y-axis limits

sf9a


# Summarize relative_total_kcal_hr at hour == 19 including SEX and BPA_EXPOSURE and DIET so this means kcal spend over 24h
relative_kcal_hr_at_19_diet <- ical_long_allheat %>%
  filter(hour == 19) %>%
  group_by(ID) %>%
  summarise(
    relative_total_kcal_hr_19 = first(relative_total_kcal_hr),
    cohort = first(cohort),
    SEX = first(SEX),
    BPA_EXPOSURE = first(BPA_EXPOSURE),
    DIET_FORMULA = first(DIET_FORMULA),
    .groups = "drop"
  ) %>%
  mutate(
    DIET_FORMULA = dplyr::recode(DIET_FORMULA,
                                 "D12450Hi" = "HCD",
                                 "D12451i"  = "HFD")
  )


# females
model_fheat <- lm(relative_total_kcal_hr_19 ~ BPA_EXPOSURE * DIET_FORMULA,
              data = relative_kcal_hr_at_19_diet %>% filter(SEX == "F"))

anova(model_fheat)
summary(model_fheat)

# males
model_mheat <- lm(relative_total_kcal_hr_19 ~ BPA_EXPOSURE * DIET_FORMULA,
              data = relative_kcal_hr_at_19_diet %>% filter(SEX == "M"))

anova(model_mheat)
summary(model_mheat)


# females
emmeans(model_fheat, pairwise ~ BPA_EXPOSURE | DIET_FORMULA)

# males
emmeans(model_mheat, pairwise ~ BPA_EXPOSURE | DIET_FORMULA)

## supplementary figure 9B (SF9B) kcal over 24h separated by diet ----
# Mean and SEM per SEX × BPA × DIET
summary_19_dietheat <- relative_kcal_hr_at_19_diet %>%
  group_by(SEX, DIET_FORMULA, BPA_EXPOSURE) %>%
  summarise(
    mean_kcal_hr = mean(relative_total_kcal_hr_19),
    sem_kcal_hr = sd(relative_total_kcal_hr_19) / sqrt(n()),
    .groups = "drop"
  )

sf9b <- ggplot(summary_19_dietheat,
               aes(x = DIET_FORMULA,
                   y = mean_kcal_hr,
                   fill = BPA_EXPOSURE)) +
  
  geom_col(position = position_dodge(width = 0.7),
           alpha = 0.7,
           width = 0.6) +
  
  geom_errorbar(
    aes(ymin = mean_kcal_hr - sem_kcal_hr,
        ymax = mean_kcal_hr + sem_kcal_hr),
    position = position_dodge(width = 0.7),
    width = 0.2
  ) +
  
  geom_jitter(
    data = relative_kcal_hr_at_19_diet,
    aes(x = DIET_FORMULA,
        y = relative_total_kcal_hr_19,
        color = BPA_EXPOSURE),
    position = position_jitterdodge(jitter.width = 0.15,
                                    dodge.width = 0.7),
    size = 2,
    alpha = 0.7,
    inherit.aes = FALSE
  ) +
  
  facet_wrap(~ SEX) +
  
  scale_fill_manual(values = c("NO" = "black", "YES" = "gray")) +
  scale_color_manual(values = c("NO" = "black", "YES" = "gray")) +
  
  labs(
    x = "Diet",
    y = "kcal over 24h",
    fill = "BPA Exposure",
    color = "BPA Exposure"
  ) +
  
  theme_minimal() +
  theme(
    strip.text = element_text(size = 12),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.position = "top"
  )

sf9b

## kcal analysis separated by light period ----

ical_phaseheat <- ical_long_allheat %>%
  filter(!ID %in% c(9406, 9443)) %>% 
  mutate(
    phase = case_when(
      hour >= 20 | hour < 6  ~ "dark",   # 20:00–05:59
      hour >= 6  & hour < 20 ~ "light"   # 06:00–19:59
    )
  )

ical_phaseheat <- ical_phaseheat %>%
  mutate(
    phase_hour_order = case_when(
      phase == "dark"  & hour >= 20 ~ hour,
      phase == "dark"  & hour < 6   ~ hour + 24,
      phase == "light"              ~ hour
    )
  ) %>%
  arrange(ID, exp_day, phase, phase_hour_order)

ical_phaseheat <- ical_phaseheat %>%
  group_by(ID, exp_day, phase) %>%
  mutate(
    phase_cumsum = cumsum(kcal_hr),
    relative_phase_cumsum = phase_cumsum - first(phase_cumsum)
  ) %>%
  ungroup()

ical_phaseheat <- ical_phaseheat %>%
  mutate(
    lights_phase = if_else(phase == "dark", "lights_off", "lights_on")
  )

phase_summaryheat <- ical_phaseheat %>%
  group_by(ID, SEX, BPA_EXPOSURE, lights_phase) %>%
  summarise(
    total_relative_kcal_hr = max(relative_phase_cumsum, na.rm = TRUE),
    .groups = "drop"
  )

##### STATS for females in lights off----
dark_femheat <- phase_summaryheat %>%
  filter(
    SEX == "F",
    lights_phase == "lights_off"
  )

t.test(
  total_relative_kcal_hr ~ BPA_EXPOSURE,
  data = dark_femheat
)

##### STATS for females in lights on ----
light_femheat <- phase_summaryheat %>%
  filter(
    SEX == "F",
    lights_phase == "lights_on"
  )

t.test(
  total_relative_kcal_hr ~ BPA_EXPOSURE,
  data = light_femheat
)

##### STATS for males in lights off----
dark_maleheat <- phase_summaryheat %>%
  filter(
    SEX == "M",
    lights_phase == "lights_off"
  )

t.test(
  total_relative_kcal_hr ~ BPA_EXPOSURE,
  data = dark_maleheat
)

##### STATS for males in lights on----
light_maleheat <- phase_summaryheat %>%
  filter(
    SEX == "M",
    lights_phase == "lights_on"
  )

t.test(
  total_relative_kcal_hr ~ BPA_EXPOSURE,
  data = light_maleheat
)

phase_plot_dfheat <- phase_summaryheat %>%
  group_by(SEX, lights_phase, BPA_EXPOSURE) %>%
  summarise(
    mean_kcal_hr = mean(total_relative_kcal_hr, na.rm = TRUE),
    sem_kcal_hr  = sd(total_relative_kcal_hr, na.rm = TRUE) / sqrt(n_distinct(ID)),
    n_ID = n_distinct(ID),
    .groups = "drop"
  )

phase_plot_dfheat <- phase_plot_dfheat %>%
  mutate(
    lights_phase = factor(
      lights_phase,
      levels = c("lights_off", "lights_on"),
      labels = c("Lights OFF", "Lights ON")
    )
  )

phase_summaryheat <- phase_summaryheat %>%
  mutate(
    lights_phase = factor(
      lights_phase,
      levels = c("lights_off", "lights_on"),
      labels = c("Lights OFF", "Lights ON")
    )
  )

## supplementary figure 9C (SF9C) kcal separated by light and not for diet ----
sf9c <- ggplot(
  phase_plot_dfheat,
  aes(
    x = lights_phase,
    y = mean_kcal_hr,
    fill = BPA_EXPOSURE
  )
) +
  # Bars (means)
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65,
    alpha = 0.7
  ) +
  # SEM error bars
  geom_errorbar(
    aes(
      ymin = mean_kcal_hr - sem_kcal_hr,
      ymax = mean_kcal_hr + sem_kcal_hr
    ),
    width = 0.2,
    position = position_dodge(width = 0.75)
  ) +
  # Individual animal points
  geom_jitter(
    data = phase_summaryheat,
    aes(
      x = lights_phase,
      y = total_relative_kcal_hr,
      color = BPA_EXPOSURE
    ),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.75
    ),
    size = 2,
    alpha = 0.6,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ SEX) +
  labs(
    x = "Light cycle",
    y = "Kcal",
    fill = "BPA exposure",
    color = "BPA exposure"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 12),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.position = "top"
  ) +
  # Set BPA_EXPOSURE colors manually
  scale_fill_manual(values = c("NO" = "black", "YES" = "gray")) +
  scale_color_manual(values = c("NO" = "black", "YES" = "gray"))

sf9c

# supplementary figure 9 (SF9A + SF9B + SF9C)----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

# Shared theme to match locomotion / FI style
theme_FI <- theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, color = "black"),
    legend.position = "top",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    plot.tag = element_text(face = "bold", size = 16)
  )

pvals_sf9a <- t_test_summaryheat %>%
  mutate(
    y_position = max(relative_kcal_hr_at_19$relative_total_kcal_hr_19, na.rm = TRUE) * 1.05,
    label = paste0("p = ", signif(p.value, 2))
  )

pvals_sf9b <- bind_rows(
  emmeans(model_fheat, pairwise ~ BPA_EXPOSURE | DIET_FORMULA)$contrasts %>%
    broom::tidy() %>%
    mutate(SEX = "F"),
  
  emmeans(model_mheat, pairwise ~ BPA_EXPOSURE | DIET_FORMULA)$contrasts %>%
    broom::tidy() %>%
    mutate(SEX = "M")
) %>%
  mutate(
    y_position = max(relative_kcal_hr_at_19_diet$relative_total_kcal_hr_19, na.rm = TRUE) * 1.05,
    label = paste0("p = ", signif(p.value, 2))
  )

pvals_sf9c <- tibble::tribble(
  ~SEX, ~lights_phase, ~p_value,
  "F", "Lights OFF", 0.09688,
  "F", "Lights ON",  0.1545,
  "M", "Lights OFF", 0.1509,
  "M", "Lights ON",  0.08612
) %>%
  mutate(
    lights_phase = factor(lights_phase, levels = c("Lights OFF", "Lights ON")),
    y_position = max(phase_summaryheat$total_relative_kcal_hr, na.rm = TRUE) * 1.05,
    label = paste0("p = ", signif(p_value, 2))
  )

sf9a <- sf9a +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  geom_text(
    data = pvals_sf9a,
    aes(x = 1.5, y = y_position, label = label),
    inherit.aes = FALSE,
    size = 4
  ) +
  labs(
    x = "BPA Exposure",
    y = "TEE over 24 h (kcal)"
  ) +
  coord_cartesian(ylim = c(0, max(pvals_sf9a$y_position) * 1.05)) +
  theme_FI
sf9a 


sf9b <- sf9b +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  geom_text(
    data = pvals_sf9b,
    aes(x = DIET_FORMULA, y = y_position, label = label),
    inherit.aes = FALSE,
    size = 4
  ) +
  labs(
    x = "Diet",
    y = "TEE over 24 h (kcal)"
  ) +
  coord_cartesian(ylim = c(0, max(pvals_sf9b$y_position) * 1.05)) +
  theme_FI+
  theme(
    legend.position = "none")
sf9b


sf9c <- sf9c +
  scale_fill_manual(values = bpa_fills) +
  scale_color_manual(values = bpa_colors) +
  geom_text(
    data = pvals_sf9c,
    aes(x = lights_phase, y = y_position, label = label),
    inherit.aes = FALSE,
    size = 4
  ) +
  labs(
    x = "Light cycle",
    y = "TEE over 24 h (kcal)"
  ) +
  coord_cartesian(ylim = c(0, max(pvals_sf9c$y_position) * 1.05)) +
  theme_FI+
  theme(
    legend.position = "none")
sf9c 

combined_plot_kcal_hr <-
  (sf9a + labs(tag = "A")) /
  (sf9b + labs(tag = "B")) /
  (sf9c + labs(tag = "C"))

combined_plot_kcal_hr


#####alternative analysis tee and BW----

relative_kcal_hr_at_19_diet <- ical_long_allheat %>%
  filter(hour == 19) %>%
  group_by(ID) %>%
  summarise(
    relative_total_kcal_hr_19 = first(relative_total_kcal_hr),
    BW = first(BW),                 # <- add this
    cohort = first(cohort),
    SEX = first(SEX),
    BPA_EXPOSURE = first(BPA_EXPOSURE),
    DIET_FORMULA = first(DIET_FORMULA),
    .groups = "drop"
  ) 

relative_kcal_hr_at_19_diet <- relative_kcal_hr_at_19_diet %>%
  mutate(
    DIET_FORMULA = case_when(
      DIET_FORMULA == "D12450Hi" ~ "HCD",
      DIET_FORMULA == "D12451i"  ~ "HFD",
      TRUE ~ DIET_FORMULA
    )
  )

model_fheat_bw <- lm(
  relative_total_kcal_hr_19 ~ BW + BPA_EXPOSURE * DIET_FORMULA,
  data = relative_kcal_hr_at_19_diet %>% filter(SEX == "F")
)

anova(model_fheat_bw)
summary(model_fheat_bw)

library(car)

Anova(model_fheat_bw, type = 3)

cor.test(
  relative_kcal_hr_at_19_diet$BW[relative_kcal_hr_at_19_diet$SEX == "F"],
  relative_kcal_hr_at_19_diet$relative_total_kcal_hr_19[
    relative_kcal_hr_at_19_diet$SEX == "F"
  ]
)

lm(relative_total_kcal_hr_19 ~ BW,
   data = relative_kcal_hr_at_19_diet %>% filter(SEX == "F"))


#In females, absolute 24-hour energy expenditure was positively correlated
#with body weight (r = 0.49, P = 0.013). 
#However, after adjusting for body weight using ANCOVA, 
#there were no significant effects of BPA exposure, diet, 
#or their interaction on energy expenditure, 
#suggesting that the differences observed in the unadjusted 
#analysis were largely attributable to variation in body size.


emm <- emmeans(
  model_fheat_bw,
  ~ BPA_EXPOSURE | DIET_FORMULA
)

emm_df <- as.data.frame(emm)

stats <- relative_kcal_hr_at_19_diet %>%
  group_by(SEX) %>%
  summarise(
    r = cor(BW, relative_total_kcal_hr_19),
    p = cor.test(BW, relative_total_kcal_hr_19)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0(
      "r = ", round(r,2),
      "\nP = ", signif(p,2)
    ),
    x = Inf,
    y = Inf
  )

ggplot(relative_kcal_hr_at_19_diet,
       aes(BW,
           relative_total_kcal_hr_19,
           color = BPA_EXPOSURE)) +
  
  geom_point(size = 3) +
  
  geom_smooth(method = "lm",
              color = "black",
              se = TRUE) +
  
  facet_wrap(~SEX) +
  
  geom_text(data = stats,
            aes(x = x,
                y = y,
                label = label),
            inherit.aes = FALSE,
            hjust = 1.1,
            vjust = 1.2,
            size = 5) +
  
  theme_classic(base_size = 14)

# Females
emm_f <- emmeans(model_fheat_bw,
                 ~ BPA_EXPOSURE * DIET_FORMULA)

emm_f <- as.data.frame(emm_f)
emm_f$SEX <- "Female"

# Males

model_mheat_bw <- lm(
  relative_total_kcal_hr_19 ~ BW + BPA_EXPOSURE * DIET_FORMULA,
  data = relative_kcal_hr_at_19_diet %>%
    filter(SEX == "M")
)

summary(model_mheat_bw)
Anova(model_mheat_bw, type = 3)
emm_m <- emmeans(model_mheat_bw,
                 ~ BPA_EXPOSURE * DIET_FORMULA)

emm_m <- as.data.frame(emm_m)
emm_m$SEX <- "Male"

# Combine
emm_all <- rbind(emm_f, emm_m)


ggplot(emm_all,
       aes(x = BPA_EXPOSURE,
           y = emmean,
           fill = BPA_EXPOSURE)) +
  
  geom_col(width = 0.6,
           alpha = 0.8) +
  
  geom_errorbar(
    aes(ymin = lower.CL,
        ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  
  facet_grid(SEX ~ DIET_FORMULA) +
  
  scale_fill_manual(values = c("NO" = "black",
                               "YES" = "gray70")) +
  
  labs(
    x = "BPA exposure",
    y = "Body weight-adjusted 24-h TEE (kcal)",
    fill = "BPA"
  ) +
  
  theme_classic(base_size = 14)


##Respiratory Exchange Ratio analysis####
ical_data_RER_coh15 <- read_csv("~/Documents/GitHub/data/data/iCal_Kotz_082425_RER.csv") %>% 
  rename(ID = Subject) %>% 
  mutate(ID = as.numeric(paste0("93", ID))) %>% 
  select(-`8/27/25 11:00`, #we want to keep just 24 hours
         -`8/27/25 12:00`,
         -`8/27/25 13:00`,
         -`8/27/25 14:00`,
         -`8/27/25 15:00`,
         -`8/27/25 16:00`,
         -`8/27/25 17:00`,
         -`8/27/25 18:00`,
         -`8/27/25 19:00`,
         -`8/28/25 20:00`,
         -`8/28/25 21:00`,
         -`8/28/25 22:00`,
         -`8/28/25 23:00`,
         -`8/29/25 0:00`,
         -`8/29/25 1:00`,
         -`8/29/25 2:00`,
         -`8/29/25 3:00`,
         -`8/29/25 4:00`,
         -`8/29/25 5:00`,
         -`8/29/25 6:00`,
         -`8/29/25 7:00`,
         -`8/29/25 8:00`,
         -`8/29/25 9:00`,
         -`8/29/25 10:00`)

ical_data_RER_coh16 <- read_csv("~/Documents/GitHub/data/data/ical analysis 11262025_RER.csv") %>% 
  rename(ID = Subject) %>% 
  mutate(ID = as.numeric(paste0("9", ID))) %>% 
  select(-`11/24/25 9:00`, #we want to keep just 24 hours
         -`11/24/25 10:00`,
         -`11/24/25 11:00`,
         -`11/24/25 12:00`,
         -`11/24/25 13:00`,
         -`11/24/25 14:00`,
         -`11/24/25 15:00`,
         -`11/24/25 16:00`,
         -`11/24/25 17:00`,
         -`11/24/25 18:00`,
         -`11/24/25 19:00`,
         -`11/25/25 20:00`,
         -`11/25/25 21:00`,
         -`11/25/25 22:00`,
         -`11/25/25 23:00`,
         -`11/26/25 0:00`,
         -`11/26/25 1:00`,
         -`11/26/25 2:00`,
         -`11/26/25 3:00`,
         -`11/26/25 4:00`,
         -`11/26/25 5:00`,
         -`11/26/25 6:00`,
         -`11/26/25 7:00`,
         -`11/26/25 8:00`,
         -`11/26/25 9:00`)

ical_data_RER_coh18 <- read_csv("~/Documents/GitHub/data/data/iCal_Kotz_051826_RER.csv") %>% 
  rename(ID = Subject) %>% 
  select(-`5/18/26 11:00`, #we want to keep just 24 hours
         -`5/18/26 12:00`,
         -`5/18/26 13:00`,
         -`5/18/26 14:00`,
         -`5/18/26 15:00`,
         -`5/18/26 16:00`,
         -`5/18/26 17:00`,
         -`5/18/26 18:00`,
         -`5/18/26 19:00`,
         -`5/19/26 20:00`,
         -`5/19/26 21:00`,
         -`5/19/26 22:00`,
         -`5/19/26 23:00`,
         -`5/20/26 0:00`,
         -`5/20/26 1:00`,
         -`5/20/26 2:00`,
         -`5/20/26 3:00`,
         -`5/20/26 4:00`,
         -`5/20/26 5:00`,
         -`5/20/26 6:00`,
         -`5/20/26 7:00`,
         -`5/20/26 8:00`,
         -`5/20/26 9:00`,
         -`5/20/26 10:00`,
         -`5/20/26 11:00`)


ical_long15RER <- ical_data_RER_coh15 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "RER") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long16RER <- ical_data_RER_coh16 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "RER") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long18RER <- ical_data_RER_coh18 %>%
  pivot_longer(cols = -c(ID, BW), 
               names_to = "datetime_raw", 
               values_to = "RER") %>% 
  left_join(METABPA, by = "ID") %>% 
  mutate(datetime = mdy_hm(datetime_raw))

ical_long15RER <- ical_long15RER %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long16RER <- ical_long16RER %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long18RER <- ical_long18RER %>% 
  group_by(ID) %>%
  mutate(
    day = as.integer(as.Date(datetime) - min(as.Date(datetime))) + 1
  ) %>%
  ungroup() %>% 
  mutate(
    datetime_day = paste0(
      "day ", day, " ",
      format(datetime, "%H:%M")
    )
  )

ical_long15RER <- ical_long15RER %>%
  mutate(cohort = 15)

ical_long16RER <- ical_long16RER %>%
  mutate(cohort = 16)

ical_long18RER <- ical_long18RER %>%
  mutate(cohort = 18)

common_cols <- Reduce(
  intersect,
  list(names(ical_long15RER), names(ical_long16RER), names(ical_long18RER))
)


ical_long15RER <- ical_long15RER %>% select(all_of(common_cols))
ical_long16RER <- ical_long16RER %>% select(all_of(common_cols))
ical_long18RER <- ical_long18RER %>% select(all_of(common_cols))

ical_long_allRER <- bind_rows(ical_long15RER, ical_long16RER, ical_long18RER) #this is key, here we combined

ical_long_allRER %>% 
  filter(!ID %in% c(9406, 9443)) %>% 
group_by(BPA_EXPOSURE,SEX) %>%
  summarise(n_ID = n_distinct(ID)) 

ical_long_allRER <- ical_long_allRER %>%
  mutate(
    # shift so experimental day starts at 20:00
    datetime_shifted = datetime - hours(20),
    
    # experimental day (20:00 → 19:59)
    exp_day = as.integer(
      as.Date(datetime_shifted) -
        min(as.Date(datetime_shifted))
    ) + 1,
    
    # clock hour
    hour = hour(datetime),
    
    # ordering variable: 20 → 43 (20–23, then 0–19)
    hour_ordered = if_else(hour < 20, hour + 24, hour)
  ) %>%
  arrange(ID, exp_day, hour_ordered) %>%
  group_by(ID, exp_day) %>%
  mutate(RER_mean = mean(RER)) %>%
  ungroup() %>% 
  filter(!ID %in% c(9406, 9443)) %>% 
group_by(ID, exp_day) 

ical_long_allRER %>%
  filter(ID == min(ID)) %>%
  select(datetime, exp_day, hour, hour_ordered, RER_mean) %>%
  arrange(datetime)

ical_long_allRER <- ical_long_allRER%>%
  mutate(
    hour_label = factor(
      hour_ordered,
      levels = 20:43,
      labels = c(20:23, 0:19)
    )
  ) %>% 
  mutate(
    lights = if_else(
      hour >= 20 | hour < 6,
      "OFF",
      "ON"
    )
  )

#### individual RER data----

ggplot( 
  ical_long_allRER,
  aes(
    x = hour_label,
    y = RER_mean,
    group = interaction(ID, exp_day)
  )
) +
  geom_line(size = 1) +
  facet_wrap(~ ID) +
  labs(
    x = "Time (20:00 → 19:00)",
    y = "mean RER"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    strip.text = element_text(size = 8)
  )

ical_long_allgroupedRER <- ical_long_allRER %>% 
  filter(!ID %in% c(9406, 9443)) %>% 
group_by(hour_label, SEX, BPA_EXPOSURE,DIET_FORMULA) %>% 
  summarise(
    mean_RER = mean(RER, na.rm = TRUE),
    sem_RER  = sd(RER, na.rm = TRUE) / sqrt(n_distinct(ID)),
    n_ID = n_distinct(ID),
    .groups = "drop"
  )

dark_phase <- data.frame(
  xmin = 1,
  xmax = 11,
  ymin = -Inf,
  ymax = Inf
)

#### cumulative RER separated by diet----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

theme_FI <- theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 14),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12, color = "black"),
    axis.text.x = element_text(angle = 90, vjust = 0.5),
    legend.position = "top",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    plot.tag = element_text(face = "bold", size = 16)
  )

dark_phase <- data.frame(
  xmin = 1,
  xmax = 11,
  ymin = -Inf,
  ymax = Inf
)

rer_24h_plot <- ggplot(
  ical_long_allgroupedRER,
  aes(
    x = as.numeric(hour_label),
    y = mean_RER,
    group = BPA_EXPOSURE,
    color = BPA_EXPOSURE,
    fill  = BPA_EXPOSURE
  )
) +
  geom_rect(
    data = dark_phase,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,
    fill = "gray90",
    alpha = 0.7
  ) +
  geom_ribbon(
    aes(
      ymin = mean_RER - sem_RER,
      ymax = mean_RER + sem_RER
    ),
    alpha = 0.25,
    color = NA
  ) +
  geom_line(linewidth = 1.1) +
  facet_wrap(
    ~ SEX * DIET_FORMULA,
    labeller = labeller(
      DIET_FORMULA = c(
        "D12450Hi" = "HCD",
        "D12451i"  = "HFD"
      )
    )
  ) +
  scale_color_manual(values = bpa_colors) +
  scale_fill_manual(values = bpa_fills) +
  scale_x_continuous(
    breaks = 1:24,
    labels = levels(ical_long_allgroupedRER$hour_label)
  ) +
  labs(
    x = "Time (20:00 → 19:00)",
    y = "RER",
    color = "BPA Exposure",
    fill  = "BPA Exposure"
  ) +
  theme_FI

rer_24h_plot

#RER ≈ 0.7: Mostly fat oxidation
#RER ≈ 0.85: Mix of fat and carbohydrate oxidation
#RER ≈ 1.0: Mostly carbohydrate oxidation


##### stats-----

rer_model <- lmer(
  RER ~ BPA_EXPOSURE * hour_label * SEX * DIET_FORMULA +
    (1 | ID),
  data = ical_long_allRER
)

anova(rer_model)


female_hfd <- ical_long_allRER %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12451i"
  )

model_fhfd <- lmer(
  RER ~ BPA_EXPOSURE * hour_label +
    (1|ID),
  data = female_hfd
)

anova(model_fhfd)


rer_phase <- female_hfd %>%
  group_by(ID, BPA_EXPOSURE, lights) %>%
  summarise(
    mean_RER = mean(RER),
    .groups = "drop"
  )

rer_phase %>%
  filter(lights == "OFF") %>%
  t.test(mean_RER ~ BPA_EXPOSURE, data = .)

rer_phase %>%
  filter(lights == "ON") %>%
  t.test(mean_RER ~ BPA_EXPOSURE, data = .)


female_hcd <- ical_long_allRER %>%
  filter(
    SEX == "F",
    DIET_FORMULA == "D12450Hi"
  )

model_fhcd <- lmer(
  RER ~ BPA_EXPOSURE * hour_label +
    (1 | ID),
  data = female_hcd
)

anova(model_fhcd)

#NORT (NOVEL OBJECT RECOGNITION TEST) ----

#Read me: 
#Data.csv- raw data for cohort 15 (7/15/25)
#Data-2.csv- Raw data for cohort 16 (11/10/2025) #Zander comment (12/21/25): The Data-2 was cut short. Due to technical issues we had to start late and we had to rush because another lab group was telling us they needed the room. We for sure got the 0-5 minute window for all mice though.
#Data-3.csv- Raw data for cohort 15 and cohort 16 (10/13/2025) 
#Data-4.csv- raw data for cohort 16 (1/15/2026) #habituation was not correctly recordered. Zander did not recorded 300 - 600 secs section of the test in the habituation phase. Also he ran the same day habituation, familiarization and recognition phases
#Data-5.cvs raw data for cohort 18 (4/6/2026)

####Data import----

# Color palettes
bpa_colors <- c("NO" = "gray70", "YES" = "#0072B2")
bpa_fills  <- c("NO" = "gray80", "YES" = "#0072B2")

sex_colors <- c("F" = "#CC79A7", "M" = "#009E73")  # optional if plotting sex directly


METABPA <- read_csv("~/Documents/GitHub/data/data/METABPA.csv") %>% 
  rename(Animal = ID) %>% 
  filter(grepl("-", Animal) | Animal %in% c("9408", "9409"))   #I want to keep just IDs that were measured for NORT for cohort 1, 2 and 3

data <- read_csv("~/Documents/GitHub/data/data/Data.csv")%>% 
  mutate(Animal = gsub("\\.", "-", as.character(Animal))) %>% 
  mutate(Animal= as.character(Animal),Animal = case_when(
    Animal == "1"  ~ "9389-1",
    Animal == "2"  ~ "9389-2",
    Animal == "3"  ~ "9389-3",
    Animal == "4"  ~ "9389-4",
    Animal == "5"  ~ "9380-1",
    Animal == "6"  ~ "9380-2",
    Animal == "7"  ~ "9380-3",
    Animal == "8"  ~ "9391-1",
    Animal == "9"  ~ "9391-2",
    Animal == "10" ~ "9392-1",
    Animal == "11" ~ "9392-2",
    Animal == "12" ~ "9392-3",
    Animal == "13" ~ "9385-1",
    Animal == "14" ~ "9385-2",
    Animal == "15" ~ "9385-3",
    Animal == "16" ~ "9385-4",
    TRUE       ~ Animal))

#data2 <- read_csv("~/Documents/GitHub/data/data/Data-2.csv")%>% 
 # mutate(Animal = gsub("\\.", "-", as.character(Animal))) 

data3 <- read_csv("~/Documents/GitHub/data/data/Data-3.csv")%>% 
  mutate(Animal = gsub("\\.", "-", as.character(Animal))) 
data4 <- read_csv("~/Documents/GitHub/data/data/Data-4.csv")%>% 
  mutate(Animal = gsub("\\.", "-", as.character(Animal))) 
data5 <- read_csv("~/Documents/GitHub/data/data/Data-5.csv")%>% 
  mutate(Animal = gsub("\\.", "-", as.character(Animal))) %>% 
  mutate(
    Animal = sub("[NLR]$", "", Animal)) 

data_all <- bind_rows(data, data3, data4, data5)%>% 
  left_join(METABPA, by= "Animal") %>% 
  mutate(
    Date = mdy(Date),
    DOB  = mdy(DOB),
    age_weeks = as.numeric(difftime(Date, DOB, units = "weeks")))%>%
  mutate(age_week_round = round(age_weeks),
         age_week_round = case_when(
           age_week_round %in% c(13, 14) ~ 13.5,
           TRUE ~ age_week_round )) %>% 
  rename(ID = Animal) 
  
data_all   %>% 
  group_by(SEX,BPA_EXPOSURE,age_week_round) %>%
  summarise(n_ID = n_distinct(ID))
  
#####exploration 
####### hypothesis N1: animals prefers periphery than center ----
# we can expect the animals will trend to avoid open spaces
#so they will spend more time in the periphery area
#this behavior will be independent of the age, BPA exposure, sex and Stage

data_raw <- data_all%>% 
  select(ID, Stage, `Segment of test`,
         `Center : time (s)`, `Periphery : time (s)`, BPA_EXPOSURE, age_week_round,SEX,COHORT)

data_raw   %>% 
  group_by(SEX,BPA_EXPOSURE,Stage) %>%
  summarise(n_ID = n_distinct(ID))

data_summary <- data_raw %>% 
  group_by(Stage, `Segment of test`,age_week_round,SEX) %>% 
  summarise(
    n = n(),
    mean_time_center = mean(`Center : time (s)`, na.rm = TRUE),
    sem_time_center  = sd(`Center : time (s)`, na.rm = TRUE)/sqrt(n),
    mean_time_periphery = mean(`Periphery : time (s)`, na.rm = TRUE),
    sem_time_periphery  = sd(`Periphery : time (s)`, na.rm = TRUE)/sqrt(n),
    .groups = "drop"
  )

data_raw_long <- data_raw %>% 
  pivot_longer(
    cols = c(`Center : time (s)`, `Periphery : time (s)`),
    names_to = "Location",
    values_to = "time"
  )

data_summary_long <- data_summary %>%
  pivot_longer(
    cols = -c(Stage, `Segment of test`, n, age_week_round,SEX),
    names_to = c(".value", "Location"),
    names_pattern = "(mean_time|sem_time)_(.*)")

data_raw_long$Stage <- factor(data_raw_long$Stage,
                              levels = c("Habituation",
                                         "Familiarization",
                                         "Recognition"))

data_summary_long$Stage <- factor(data_summary_long$Stage,
                                  levels = c("Habituation",
                                             "Familiarization",
                                             "Recognition"))
ggplot() +
  
  geom_col(data = data_summary_long,
           aes(x = `Segment of test`,
               y = mean_time,
               fill = Location),
           position = position_dodge(width = 0.8),
           alpha = 0.6) +
  
  geom_errorbar(data = data_summary_long,
                aes(x = `Segment of test`,
                    ymin = mean_time - sem_time,
                    ymax = mean_time + sem_time,
                    group = Location),
                position = position_dodge(width = 0.8),
                width = 0.2) +
  
  geom_jitter(data = data_raw_long,
              aes(x = `Segment of test`,
                  y = time,
                  color = Location),
              position = position_jitterdodge(
                jitter.width = 0.15,
                dodge.width = 0.8
              ),
              alpha = 0.8,
              size = 2,
              show.legend = FALSE) +
  facet_wrap(~Stage*age_week_round*SEX) +
  labs(y = "Time (seconds)",
       x = "Segment of the test",
       fill = "Zone") +
  theme_classic()

#conclusion> great, most animals spent more time in the periphery than in the center of the arena indepent of the stage
#conclusion 2 > In the recognition stage for the 27-week-old animals, the 5–10 minute period was not fully recorded, cuek

####### hypothesis N2: In the familiarization stage animals will spend the same time with both objects ----
# we can expect the animals will spend the same amount of time with the two identical objects independent of age, Segment of the test and BPA exposure 

data_fam <- data_all %>% 
  select(ID, Stage, `Segment of test`,
         `Familiar Object 1 : time investigating (s)`,
         `Familiar Object 2 : time investigating (s)`,
         BPA_EXPOSURE, SEX, COHORT, age_week_round) %>% 
  filter(Stage =='Familiarization') 

data_fam   %>% 
  group_by(SEX,Stage) %>%
  summarise(n_ID = n_distinct(ID))  


data_summary_fam <- data_fam %>% 
  group_by(`Segment of test`, age_week_round,SEX) %>% 
  summarise(
    n = n(),
    mean_time_fam1 = mean( `Familiar Object 1 : time investigating (s)`, na.rm = TRUE),
    sem_time_fam1  = sd( `Familiar Object 1 : time investigating (s)`, na.rm = TRUE)/sqrt(n),
    mean_time_fam2 = mean( `Familiar Object 2 : time investigating (s)`, na.rm = TRUE),
    sem_time_fam2  = sd( `Familiar Object 2 : time investigating (s)`, na.rm = TRUE)/sqrt(n),
    .groups = "drop"
  )

data_raw_long_fam <- data_fam %>% 
  pivot_longer(
    cols = c(`Familiar Object 1 : time investigating (s)`,  `Familiar Object 2 : time investigating (s)`),
    names_to = "Object",
    values_to = "time"
  )

data_raw_long_fam <- data_raw_long_fam %>%
  mutate(Object = as.character(Object),
         Object = case_when(
           Object == "Familiar Object 1 : time investigating (s)" ~ "1",
           Object == "Familiar Object 2 : time investigating (s)" ~ "2",
           TRUE ~ Object  # leave any unexpected values as-is
         ),
         Object = factor(Object, levels = c("1", "2"))) %>% 
  filter(`Segment of test`=="300 - 600 secs." ) %>%  
  #	9380-3 and 9391-1 does not have fam data so we should eliminate them
  #from the analysis
  drop_na()
  
  
data_summary_long_fam <- data_summary_fam %>%
  pivot_longer(
    cols = -c(`Segment of test`, age_week_round,SEX),
    names_to = c(".value", "Object"),
    names_pattern = "(mean_time|sem_time)_fam(\\d)"
  ) %>%
  mutate(Object = case_when(
    Object == "1" ~ "1",
    Object == "2" ~ "2"
  ),
  Object = factor(Object, levels = c("1", "2"))) %>% 
  filter(`Segment of test`=="300 - 600 secs." ) %>% 
  drop_na()


ggplot(data_summary_long_fam, aes(x = Object, y = mean_time, fill = Object)) +
  geom_col(alpha = 0.6) +
  geom_errorbar(aes(ymin = mean_time - sem_time,
                    ymax = mean_time + sem_time),
                width = 0.2) +
  geom_jitter(data = data_raw_long_fam,
              aes(x = Object, y = time, color = Object),
              width = 0.15, size = 2, alpha = 0.8, show.legend = FALSE) +
  facet_wrap(SEX~age_week_round) +
  labs(x = "Object", y = "Time Investigating (s)", fill = "Object") +
  theme_classic()

##### STATS----
# Make sure we are using only Familiarization stage
data_fam_wide <- data_raw_long_fam %>%
  select(ID, Object, time,age_week_round,BPA_EXPOSURE,SEX,COHORT) %>%
  pivot_wider(
    names_from = Object,
    values_from = time,
    names_prefix = "Object_"
  ) %>% 
  drop_na()
data_fam_wide

t_test_results <- data_fam_wide %>%
  group_by(SEX,age_week_round) %>%
  summarise(
    t_test = list(t.test(Object_1, Object_2, paired = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(t_test = map(t_test, broom::tidy)) %>%
  unnest(t_test)
t_test_results

#conclusion> males at 13.5 week old were not prepared to go to recognition test
#because they showed preference for object 1 

#we need to run this analysis by cohort and just include the ones do not show preference for one object

#projections> to calculate discrimination indexes (DI) defined as (Tn-Tf)/(Tn+Tf) and/or to compare the novel object preference (%) = ((Tn)/(Tn+Tf))*100
# Tn: time spent with the novel object
# Tf: time spent with the familiar object

####hypothesis N3: In the familiarization stage animals have a discrimination index (Di) close to zero independent of age, Segment of the test and BPA exposure ----

dat_fam_di <- data_fam %>% 
  ungroup() %>% 
  group_by(ID,`Segment of test`,BPA_EXPOSURE,SEX) %>% 
  mutate(Di =(`Familiar Object 1 : time investigating (s)` - `Familiar Object 2 : time investigating (s)`)/(`Familiar Object 1 : time investigating (s)` + `Familiar Object 2 : time investigating (s)`)) %>% 
  drop_na(Di)

data_summary_fam_di <- dat_fam_di %>% 
  ungroup() %>% 
  group_by(`Segment of test`,age_week_round,SEX) %>% 
  summarise(
    n = n(),
    mean_time_Di = mean(Di),
    sem_time_Di  = sd(Di)/sqrt(n),
    .groups = "drop"
  ) %>% 
  ungroup()

data_raw_long_fam_di <- dat_fam_di %>% 
  pivot_longer(
    cols = c(Di),
    names_to = "Object",
    values_to = "Di_value"
  )

ggplot(data_summary_fam_di, aes(x = `Segment of test`, y = mean_time_Di)) +
  geom_col(alpha = 0.6, fill = "grey70") +
  geom_errorbar(aes(ymin = mean_time_Di - sem_time_Di,
                    ymax = mean_time_Di + sem_time_Di),
                width = 0.2) +
  geom_jitter(data = dat_fam_di,
              aes(x = `Segment of test`, y = Di),
              width = 0.1, size = 2, alpha = 0.8) +
  labs(x = "Segment of test",
       y = "Discrimination index (Di)") +
  facet_wrap(SEX~age_week_round, ncol = 2, nrow = 3) +
  theme_classic()

#####STATS----

t_test_di <- dat_fam_di %>%
  group_by(`Segment of test`, age_week_round,SEX) %>%
  summarise(
    t_test = list(t.test(Di, mu = 0)),
    .groups = "drop"
  ) %>%
  mutate(t_test = map(t_test, tidy)) %>%
  unnest(t_test)

t_test_di %>%
  mutate(p.adj = p.adjust(p.value, method = "BH")) %>%
  select(`Segment of test`, age_week_round, SEX, estimate, p.value, p.adj)

#A nominally significant deviation from zero was observed in 13.5-week-old 
#males during the 300–600 s segment (Di = 0.138, p = 0.011), 
#but this effect did not remain significant after correction
#for multiple comparisons (adjusted p = 0.087).

#####hypothesis N4: In the recognition stage animals exposed to BPA will decrease Novel object preference % (NOP %) ----
#NOP (%) = ((TN)/(TN+TF))*100 where TN = time spent interacting with novel object
#TF = Time spent interacting with familiar object. 
#Reductions in preference is indicative of impaired learning and memory.

dat_recog <- data_all%>% 
    ungroup() %>% 
    group_by(`Segment of test`) %>% 
    filter(Stage =='Recognition') %>% 
    mutate(NOP = ((`Novel Object : time investigating (s)`) /
                    (`Familiar Object 1 : time investigating (s)` + 
                       `Novel Object : time investigating (s)`)) * 100) %>% 
    select(ID, `Segment of test`, BPA_EXPOSURE, SEX, COHORT, 
           age_week_round, NOP) %>% 
  filter(`Segment of test` == "0 - 300 secs.") %>%   #because this person recorded just the first part of the test and not the entire test =/
  filter(!ID %in% c("9380-3", "9391-1")) %>% 
  filter(SEX=="M")


data_summary_recog <- dat_recog %>% 
    ungroup() %>% 
    group_by(`Segment of test`,age_week_round,BPA_EXPOSURE,SEX) %>% 
    summarise(
      n = n(),
      mean_time_NOP = mean(NOP),
      sem_time_NOP  = sd(NOP)/sqrt(n),
      .groups = "drop"
    ) %>% 
    ungroup() 


data_raw_long_recog <- dat_recog %>% 
  pivot_longer(
    cols = c(NOP),
    names_to = "Object",
    values_to = "NOP_value"
  ) 

ggplot(data_summary_recog,
       aes(x = BPA_EXPOSURE, y = mean_time_NOP, fill = BPA_EXPOSURE)) +
  geom_col(alpha = 0.6) +
  geom_errorbar(aes(ymin = mean_time_NOP - sem_time_NOP,
                    ymax = mean_time_NOP + sem_time_NOP),
                width = 0.2) +
  geom_jitter(data = dat_recog,
              aes(x = BPA_EXPOSURE, y = NOP,
                  color = BPA_EXPOSURE),
              width = 0.1, size = 2, alpha = 0.8) +
  scale_fill_manual(values = bpa_fills,
                    labels = c("NO" = "Control", "YES" = "BPA")) +
  scale_color_manual(values = bpa_colors,
                     labels = c("NO" = "Control", "YES" = "BPA")) +
  labs(x = "BPA perinatal exposure",
       y = "% of novel object preference (NOP%)",
       fill = "BPA exposure",
       color = "BPA exposure") +
  facet_wrap(~age_week_round) +
  theme_classic()

t_test_NOP <- dat_recog %>%
  group_by(age_week_round) %>%
  summarise(t_test = list(t.test(NOP ~ BPA_EXPOSURE)),
            .groups = "drop") %>%
  mutate(t_test = map(t_test, broom::tidy)) %>%
  unnest(t_test)  
t_test_NOP 

