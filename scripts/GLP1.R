#This script aims to evaluate effect of BPA exposure in CD1 mice offspring in GLP-1 circulation levels in plasma
#libraries
library(readr)
library(drc)
library(dplyr)
library(ggplot2)
library(dplyr)
library(tidyr)

#read data----
cc_curve <- read_csv("~/Documents/GitHub/data/data/Active GLP-1 ELISA  - Kotz lab.csv") %>% 
  drop_na(Well)

cc_curve  <- cc_curve %>% 
  dplyr::select(Well,Type,`RFU 1`,`RFU 2` ) %>% 
  group_by(Well) %>% 
  mutate(mean = rowMeans(across(c(`RFU 1`, `RFU 2`)), na.rm = TRUE)) %>% 
  drop_na()

cc_curve <- cc_curve %>% 
  filter(!str_starts(Well, "9")) 

blank_mean <- cc_curve %>% 
  filter(Type == "Blank") %>% 
  pull(mean)

blank_mean <- cc_curve %>% 
  filter(Type == "Blank") %>% 
  summarise(blank = mean(mean, na.rm = TRUE)) %>% 
  pull(blank)


cc_curve <- cc_curve %>% 
  ungroup() %>% 
  mutate(mean_corrected = mean - blank_mean)

cc_curve <- cc_curve %>% 
  dplyr::select(Well, Type, mean_corrected) %>% 
  mutate(
    Well = factor(
      Well,
      levels = c("2pM", "5pM", "10pM", "20pM", "50pM",
                 "100pM", "blank", "QC 1", "QC 2")
    )
  ) %>% 
 filter(Well != "100pM")


ggplot(
  cc_curve %>% filter(Type == "Standard"),
  aes(x = as.numeric(gsub("pM", "", as.character(Well))),
      y = mean_corrected)
) +
  geom_point(size = 3) +
  geom_line() +
  scale_x_log10(
    breaks = c(2, 5, 10, 20, 50, 100)
  ) +
  labs(
    title = "GLP-1 ELISA Standard Curve",
    x = "GLP-1 concentration (pM)",
    y = "Blank-corrected RFU"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "Arial", size = 12),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) 

#THE FIRST THING I SEE IS THIS CURVE IS NOT LINEAL, IS potentially SIGMOIDEAL 
#so we should use 4-parameter logistic (4PL) regression 
#because ELISA standard curves generally have a sigmoidal (S-shaped) 
#relationship between analyte concentration and signal intensity.


#----

cc_standards_no100 <- cc_standards %>%
  filter(concentration != 100)


model_linear <- lm(
  mean_corrected ~ concentration,
  data = cc_standards_no100
)

summary(model_linear)

ggplot(cc_standards_no100,
       aes(x = concentration, y = mean_corrected)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_x_continuous(breaks = c(2, 5, 10, 20, 50)) +
  labs(
    title = "GLP-1 ELISA Standard Curve (Linear)",
    x = "GLP-1 concentration (pM)",
    y = "Blank-corrected RFU"
  ) +
  theme_classic() +
  theme(
    text = element_text(family = "Arial", size = 12),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

summary(model_linear) #0.9687	96.87% of RFU variation is explained by concentration

# Your current linear model is:
# RFU = -4.3057 + 1.0075[GLP1] R² = 0.9687.

#residual diagnostic----
par(mfrow = c(2, 2))
plot(model_linear)
par(mfrow = c(1, 1))

# interpolation analysis----

interpolation <- cc_curve %>% 
  filter(str_starts(Well, "9")) %>% 
  dplyr::select(Well,,`RFU 1`,`RFU 2` ) 
  



