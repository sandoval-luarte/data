# This script aims to explore:
#changes XYZ gene expression from reference gene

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
library(ARTool)
library(ggrepel)

#initial navigation/exploration

qpcr_data1 <- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  ANOVA Results_ANOVA.csv") 
qpcr_data2<- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  End Point Results_SYBR.csv")
qpcr_data3<- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  Melt Curve Derivative Results_SYBR.csv")
qpcr_data4<- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  Melt Curve Peak Results.csv")
qpcr_data5<- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  Melt Curve Plate View Results_SYBR.csv")
qpcr_data6<- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  Melt Curve RFU Results_SYBR.csv")
qpcr_data7<- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  Melt Curve Summary.csv")

#The melt curves show a clear pattern. 
#Columns 1-3 melt at about 79 °C and columns 4-6 at about 81 °C. , Which target is the reference gene (79 °C or 81 °C)?
#Each column group is a single clean peak, so this looks like two different amplicons (two primer sets, probably two genes). 
#Each is run in triplicate, with rows A-F as six samples or conditions.

qpcr_data <- read_csv("~/Documents/GitHub/data/data/20261120_133910_CT025094_202611_LMCN -  Quantification Summary.csv") %>% 
  select(
    Well,Cq
  ) %>% 
  drop_na() #we should decide which target is the reference (housekeeping) gene and which is the gene of interest.

#then, ΔCq = Cq(gene of interest) − Cq(reference), per sample.
#ΔΔCq = ΔCq(sample) − ΔCq(control sample).
