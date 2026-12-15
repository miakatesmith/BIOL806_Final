## ----warning = FALSE, message = FALSE, echo = FALSE------------------------------------------
#Loading packages

library(lme4)
library(tidyverse)
library(lmerTest)
library(dplyr)
library(tidyr)
library(emmeans)
library(ggplot2)
library(stringr)
library(scales)
library(plotly)
library(lubridate)
library(readxl)
library(pbkrtest)


## ----warning = FALSE, message = FALSE, echo = FALSE------------------------------------------
#To ensure code doesn't run off page
knitr::opts_chunk$set(echo = TRUE, tidy.opts = list(width.cutoff=30), tidy = TRUE)

#Loading datasets
div_brix <- read_excel("div_brix.xlsx")
div_weight <- read_excel("div_weight.xlsx")
graft_brix <- read_excel("graft_brix.xlsx")
graft_weight <- read_excel("graft_weight.xlsx")

#Cleaning brix data to only include value not timestamp
graft_brix <- graft_brix |>
  mutate(brix = sub(",.*", "", brix))

div_brix <- div_brix |>
  mutate(brix = sub(",.*", "", brix))

#Removing weird NA column
graft_brix <- graft_brix |>
  select(where(~ !all(is.na(.x))))

#creating a function "clean_id" which converts id to text and removes any spaces
clean_id <- function(x) {trimws(as.character(x))}

#creating objects with only unique id's in weight for matchup w/brix
valid_div <- unique(clean_id(div_weight$observation))
valid_graft <- unique(clean_id(graft_weight$observation))

#Creating function to standardize accession names
extract_accession <- function(x, prefix) 
{x |>
    #Removes trial name
    str_remove(paste0("^", prefix, "_")) |>
    #removes "plant" and any characters after it
    str_remove("_plant_\\d+$") |>
    #Removes "_MEL_" and characters after it
    str_remove("_MEL_.*$")}

#using extracting function, not perfect (doesn't work for all samples) but will move forward with only samples it works for
div_brix_cc <- div_brix |>
  mutate(accession = extract_accession(observation, "262MELDIV"))

graft_brix_cc <- graft_brix |>
  mutate(accession = extract_accession(observation, "262MELGRAFT"))

div_weight_cc <- div_weight |>
  mutate(accession = extract_accession(observation, "262MELDIV"))

graft_weight_cc <- graft_weight |>
  mutate(accession = extract_accession(observation, "262MELGRAFT"))

#Adding in column for grafted/ungrafted to keep track
div_brix_F <- div_brix_cc |>
  mutate(trial = "Ungrafted")

graft_brix_F <- graft_brix_cc |>
  mutate(trial = "Grafted")

div_weight_F <- div_weight_cc |>
  mutate(trial = "Ungrafted")

graft_weight_F <- graft_weight_cc |>
  mutate(trial = "Grafted")

#removing NA values from brix
div_brix_F <- div_brix_F |>
  filter(!is.na(brix))

graft_brix_F <- graft_brix_F |>
  filter(!is.na(brix))

# Keep only div accessions that also exist in graft
div_brix_matched <- div_brix_F |>
  semi_join(graft_brix_F, by = "accession")

# Keep only graft accessions that also exist in div
graft_brix_matched <- graft_brix_F |>
  semi_join(div_brix_F, by = "accession")

# Same for weight
div_weight_matched <- div_weight_F |>
  semi_join(graft_weight_F, by = "accession")

graft_weight_matched <- graft_weight_F |>
  semi_join(div_weight_F, by = "accession")

#Convert data to numeric, group by accession and find means
div_brix_mean <- div_brix_matched |>
  mutate(brix = as.numeric(brix)) |>
  group_by(accession) |>
  summarise(div_mean = mean(brix))

graft_brix_mean <- graft_brix_matched |>
  mutate(brix = as.numeric(brix)) |>
  group_by(accession) |>
  summarise(graft_mean = mean(brix))

div_weight_mean <- div_weight_matched |>
  mutate(brix = as.numeric(weight)) |>
  group_by(accession) |>
  summarise(div_mean = mean(weight))

graft_weight_mean <- graft_weight_matched |>
  mutate(brix = as.numeric(weight)) |>
  group_by(accession) |>
  summarise(graft_mean = mean(weight))

#Joining datasets
brix_joined <- left_join(div_brix_mean, graft_brix_mean, by = "accession")

weight_joined <- left_join(div_weight_mean, graft_weight_mean, by = "accession")

#pivoting dataset for graphing
brix_plot <- brix_joined |>
  pivot_longer(
    cols = c(div_mean, graft_mean),
    names_to = "trial",
    values_to = "mean_brix")

#graphing dataset 
ggplot(brix_plot, aes(x = trial, y = mean_brix, fill = trial)) +
  geom_boxplot() +
  labs(x = "Trial", y = "Melon Mean % Brix") +
  scale_x_discrete(labels = c(div_mean = "Ungrafted", graft_mean = "Grafted")) +
  theme_bw() +
  theme(legend.position = "none")

#pivoting dataset for graphing
weight_plot <- weight_joined |>
  pivot_longer( cols = c(div_mean, graft_mean), names_to = "trial", values_to = "mean_weight")

#graphing dataset
ggplot(weight_plot, aes(x = trial, y = mean_weight, fill = trial)) + geom_boxplot() + 
  labs(x = "Trial", y = "Melon Mean Weight (g)") + 
  scale_x_discrete(labels = c(div_mean = "Ungrafted", graft_mean = "Grafted")) + 
  theme_bw() + 
  theme(legend.position = "none")

#shapiro test to ensure that the data is normally distributed
weight_diff <- weight_joined$graft_mean - weight_joined$div_mean
shapiro.test(weight_diff)

brix_diff <- brix_joined$graft_mean - brix_joined$div_mean
shapiro.test(brix_diff)

#Paired t-test to show significance
t.test(weight_joined$graft_mean,
  weight_joined$div_mean,
  paired = TRUE)

t.test(brix_joined$graft_mean,
  brix_joined$div_mean,
  paired = TRUE)



## ----warning = FALSE, message = FALSE, echo = FALSE------------------------------------------
#Loading data for boxplots

X262MELDIV_Brix <- read_excel("262MELDIV_BRIX.xlsx")
X262MELDIV_Weight <- read_excel("262MELDIV_Weight.xlsx")
X262MELDIV_Storage <- read_excel("262MELDIVcsv_Storage.xlsx")
X262MELDIV_Fem_Flower <- read_excel("262MELDIV_Fem_Flower.xlsx")

X262MELGRAFT_Brix <- read_excel("262MELGRAFT_BRIX.xlsx")
X262MELGRAFT_Weight <- read_excel("262MELGRAFT_Weight.xlsx")
X262MELGRAFT_Storage <- read_excel("262MELGRAFT_Storage.xlsx")
X262MELGRAFT_Fem_Flower <- read_excel("262MELGRAFT_Fem_Flower.xlsx")

Hort_Types <- read_excel("Hort_Types.xlsx")

#Creating function to extract plot numbers
extract_plot <- function(x) 
  {x |>
    #Removing "_plant_" and any characters after it
    str_remove("_plant_\\d+$") |>
    #Returns plot number- three digits at end of accession
    str_extract("\\d{3}$")}

#Standardizing accession names
Dweight <- X262MELDIV_Weight |>
  #using function to extract "plant" name from "accession"
  mutate(plot      = extract_plot(accession),
         accession = extract_accession(accession, "262MELDIV"),
         accession = str_remove(accession, "_\\d{3}$"),
         #Creating a new column to show graft status
         graft     = "Ungrafted")

Gweight <- X262MELGRAFT_Weight |>
  mutate(plot      = extract_plot(accession),
         accession = extract_accession(accession, "262MELGRAFT"),
         accession = str_remove(accession, "_\\d{3}$"),
         graft     = "Grafted")

#Dropping NA's from datasets
Dweight <- drop_na(Dweight)
Gweight <- drop_na(Gweight)

#Adding column for block and assigning plots to rows/blocks
Dweight <- Dweight |>
  mutate(blk = case_when(
    between(as.numeric(plot),   1,  44) ~ 1,
    between(as.numeric(plot),  47,  90) ~ 2,
    between(as.numeric(plot),  91, 134) ~ 3,
    between(as.numeric(plot), 137, 180) ~ 4,
    between(as.numeric(plot), 181, 224) ~ 5,
    between(as.numeric(plot), 227, 270) ~ 6),
    blk = factor(blk))

Gweight <- Gweight |>
  mutate(blk = case_when(
    between(as.numeric(plot),   1,  34) ~ 7,
    between(as.numeric(plot),  35,  68) ~ 8,
    between(as.numeric(plot),  69, 102) ~ 9,
    between(as.numeric(plot), 103, 136) ~ 10,
    between(as.numeric(plot), 137, 168) ~ 11),
    blk = factor(blk))

#Filtering both datasets down to accessions in common and calculating average weight
div_weight_mean <- Dweight |>
  semi_join(Gweight, by = "accession") |>
  group_by(accession, blk) |>
  summarise(frtwt = mean(weight), .groups = "drop") |>
  mutate(graft = "ungrafted")

graft_weight_mean <- Gweight |>
  semi_join(Dweight, by = "accession") |>
  group_by(accession, blk) |>
  summarise(frtwt = mean(weight), .groups = "drop") |>
  mutate(graft = "grafted")

#Joining div and graft datasets and creating new column for horticultural groups
weight_hort_groups <- bind_rows(div_weight_mean, graft_weight_mean) |>
  left_join(Hort_Types, by = "accession")

#Converting "graft/ungraft" to categorical factor
weight_hort_groups <- weight_hort_groups |>
  mutate(graft = factor(graft, levels = c("ungrafted", "grafted")))

#Calculating log response ratio between grafted and ungrafted fruit weights
weightlogratio <- weight_hort_groups |>
  #removing rows with missing hort groups
  filter(!is.na(group)) |>
  #grouping data so calcs happen individually
  group_by(accession, group, graft) |>
  #taking natural log of fruit weight and averaging across blocks
  summarise(lw = mean(log(frtwt), na.rm = TRUE), .groups = "drop") |>
  #reshaping from long to wide format
  pivot_wider(names_from = graft, values_from = lw) |>
  #subtracting ungrafted mean from grafted , giving log ratio
  mutate(log_ratio = grafted - ungrafted) |>
  #Dropping any NA's created
  filter(is.finite(log_ratio))

#Create a model to see if there is an overall effect on grafting or an interaction between grafting and group
Wmodel <- lmer(log(frtwt) ~ graft * group + (1 | accession) + (1| accession:graft) + (1 | graft:blk), data = weight_hort_groups)

#Checking efficacy of random effects & impacts on data
isSingular(Wmodel)
VarCorr(Wmodel)

#Residual checks
plot(Wmodel)
qqnorm(resid(Wmodel)); qqline(resid(Wmodel))

#ANOVA
anova(Wmodel, ddf= "Kenward-Roger")

# Compare grafting effects within groups
Wemm <- emmeans(Wmodel, ~ graft | group, type = "response")
Wcon <- contrast(Wemm, "revpairwise")
#Compare grafting effects between groups
contrast(emmeans(Wmodel, ~ graft * group), interaction = "revpairwise")

#Adding asterisks for significance
Wres <- summary(con, infer = TRUE, adjust = "none") |>
  as.data.frame() |>
  mutate(p_adj = p.adjust(p.value, method = "BH"),
         label = case_when(
           p_adj < 0.001 ~ "***",
           p_adj < 0.01  ~ "**",
           p_adj < 0.05  ~ "*",
           TRUE          ~ ""))

Wsig <- Wres |>
  filter(label != "") |>
  select(group, label)

cols <- c("#6B8E7F", "#C9A66B", "#8E7DBE", "#C97B7B", "#6B9AC4",
          "#B5A642", "#A0674B", "#7F7F7F", "#4F6D7A")

#If you want to undo natural log for plotting to make it easier to intrpret visually
#logratiotoexp <- logratio |> mutate(ratio = exp(log_ratio)) 

#To add n labels
n_labels <- weightlogratio |>
  count(group) |>
  mutate(label = paste0(group, " (n = ", n, ")"))

lab_vec <- setNames(n_labels$label, n_labels$group)

#To filter down to only four groups
keep <- c("Ameri", "Cantalupensis", "Inodorus", "Reticulatus")  

wl_sub   <- weightlogratio %>% filter(group %in% keep)
Wsig_sub <- Wsig           %>% filter(group %in% keep)

#Plotting results
weight_boxplot <- ggplot(wl_sub, aes(x = group, y = log_ratio, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5) +
  #geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  geom_text(
    data = Wsig_sub,
    aes(x = group, y = Inf, label = label),
    inherit.aes = FALSE,
    size = 6,
    vjust = 1.2
  ) +
  facet_wrap(~ group, scales = "free_x",
             labeller = labeller(group = lab_vec)) +
  scale_fill_manual(values = cols) +
  scale_x_discrete(expand = expansion(add = 0.4)) +
  scale_y_continuous(breaks = seq(-1, 1, 0.5),
                     expand = expansion(mult = 0)) +
  coord_cartesian(ylim = c(-0.5, 1), clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4))

weight_boxplot


## ----warning = FALSE, message = FALSE, echo = FALSE------------------------------------------
#Standardizing accession names
Dbrix <- X262MELDIV_Brix |>
  #using function to extract "plant" name from "accession"
  mutate(plot      = extract_plot(accession),
         accession = extract_accession(accession, "262MELDIV"),
         accession = str_remove(accession, "_\\d{3}$"),
         #Creating a new column to show graft status
         graft     = "Ungrafted")

Gbrix <- X262MELGRAFT_Brix |>
  mutate(plot      = extract_plot(accession),
         accession = extract_accession(accession, "262MELGRAFT"),
         accession = str_remove(accession, "_\\d{3}$"),
         graft     = "Grafted")

#Dropping NA's from datasets
Dbrix <- drop_na(Dbrix)
Gbrix <- drop_na(Gbrix)


#Removing timestamp from data 
Dbrix <- Dbrix |>
  mutate(brix = sub(",.*", "", brix))

Gbrix <- Gbrix |>
  mutate(brix = sub(",.*", "", brix))

#Adding column for block and assigning plots to rows/blocks
Dbrix <- Dbrix |>
  mutate(blk = case_when(
    between(as.numeric(plot),   1,  44) ~ 1,
    between(as.numeric(plot),  47,  90) ~ 2,
    between(as.numeric(plot),  91, 134) ~ 3,
    between(as.numeric(plot), 137, 180) ~ 4,
    between(as.numeric(plot), 181, 224) ~ 5,
    between(as.numeric(plot), 227, 270) ~ 6),
    blk = factor(blk))

Gbrix <- Gbrix |>
  mutate(blk = case_when(
    between(as.numeric(plot),   1,  34) ~ 7,
    between(as.numeric(plot),  35,  68) ~ 8,
    between(as.numeric(plot),  69, 102) ~ 9,
    between(as.numeric(plot), 103, 136) ~ 10,
    between(as.numeric(plot), 137, 168) ~ 11),
    blk = factor(blk))

#Filtering both datasets down to accessions in common and calculating average weight
div_brix_mean <- Dbrix |>
  semi_join(Gbrix, by = "accession") |>
  mutate(brix = as.numeric(brix)) |>
  group_by(accession, blk) |>
  summarise(brix = mean(brix), .groups = "drop") |>
  mutate(graft = "ungrafted")

graft_brix_mean <- Gbrix |>
  semi_join(Dbrix, by = "accession") |>
  mutate(brix = as.numeric(brix)) |>
  group_by(accession, blk) |>
  summarise(brix = mean(brix), .groups = "drop") |>
  mutate(graft = "grafted")

#Joining div and graft datasets and creating new column for horticultural groups
brix_hort_groups <- bind_rows(div_brix_mean, graft_brix_mean) |>
  left_join(Hort_Types, by = "accession")

#Converting "graft/ungraft" to categorical factor
brix_hort_groups <- brix_hort_groups |>
  mutate(graft = factor(graft, levels = c("ungrafted", "grafted")))

#Calculating log response ratio between grafted and ungrafted fruit weights
brixlogratio <- brix_hort_groups |>
  #removing rows with missing hort groups
  filter(!is.na(group)) |>
  #grouping data so calcs happen individually
  group_by(accession, group, graft) |>
  #taking natural log of fruit weight and averaging across blocks
  summarise(lw = mean(log(brix), na.rm = TRUE), .groups = "drop") |>
  #reshaping from long to wide format
  pivot_wider(names_from = graft, values_from = lw) |>
  #subtracting ungrafted mean from grafted , giving log ratio
  mutate(log_ratio = grafted - ungrafted) |>
  #Dropping any NA's created
  filter(is.finite(log_ratio))

#Create a model to see if there is an overall effect on grafting or an interaction between grafting and group
Bmodel <- lmer(log(brix) ~ graft * group + (1 | accession) + (1| accession:graft) + (1 | graft:blk), data = brix_hort_groups)

#Checking efficacy of random effects & impacts on data
isSingular(Bmodel)
VarCorr(Bmodel)

#Residual checks
plot(Bmodel)
qqnorm(resid(Bmodel)); qqline(resid(Bmodel))

#ANOVA
anova(Bmodel, ddf= "Kenward-Roger")

# Compare grafting effects within groups
Bemm <- emmeans(Bmodel, ~ graft | group, type = "response")
Bcon <- contrast(Bemm, "revpairwise")
#Compare grafting effects between groups
contrast(emmeans(model, ~ graft * group), interaction = "revpairwise")

#Plotting results
ggplot(brixlogratio, aes(x = group, y = log_ratio, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1) +
  facet_wrap(~ group, scales = "free_x") +
  scale_fill_manual(values = cols) +
  labs(x = NULL, y = "Log Ratio of Melon Brix % (Grafted / Ungrafted)") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text.x = element_blank())


## ----warning = FALSE, message = FALSE, echo = FALSE------------------------------------------
Dstore <- X262MELDIV_Storage |>
  #using function to extract "plant" name from "accession"
  mutate(plot      = extract_plot(accession),
         accession = extract_accession(accession, "262MELDIV"),
         accession = str_remove(accession, "_\\d{3}$"),
         #Creating a new column to show graft status
         graft     = "Ungrafted")

Gstore <- X262MELGRAFT_Storage |>
  #using function to extract "plant" name from "accession"
  mutate(plot      = extract_plot(accession),
         accession = extract_accession(accession, "262MELGRAFT"),
         accession = str_remove(accession, "_\\d{3}$"),
         #Creating a new column to show graft status
         graft     = "Grafted")

Dstore <- drop_na(Dstore)
Gstore <- drop_na(Gstore)

#Creating function to clean up date with timestamp
clean_date <- function(x) {
  x <- as.character(x)
  # Remove everything after the first comma
  x <- str_trim(str_split_fixed(x, ",", 2)[, 1])
  # Identify Excel serial dates
  is_serial <- str_detect(x, "^\\d{5}$")
  # Convert Excel serial dates
  x[is_serial] <- as.character(
    as.Date(as.numeric(x[is_serial]),
            origin = "1899-12-30"))
  # Trim timestamps and convert to Date
  as.Date(substr(x, 1, 10), format = "%Y-%m-%d")}

#Using function to make date clean
Gstore <- Gstore |>
  mutate(discard_date = clean_date(discard_date)) |>
  mutate(harvest_date = clean_date(harvest_date))

Dstore <- Dstore |>
  mutate(discard_date = clean_date(discard_date)) |>
  mutate(harvest_date = clean_date(harvest_date))

#Add replicate number
Gstore <- Gstore |>
  group_by(plot) |>
  mutate(replicate = row_number()) |>
  ungroup()

Dstore <- Dstore |>
  group_by(plot) |>
  mutate(replicate = row_number()) |>
  ungroup()

#add storage days column
Gstore <- Gstore |>
  mutate(storage_days = as.numeric(discard_date - harvest_date))

Dstore <- Dstore |>
  mutate(storage_days = as.numeric(discard_date - harvest_date))

#Adding column for block and assigning plots to rows/blocks
Dstore <- Dstore |>
  mutate(block = case_when(
    between(as.numeric(plot),   1,  44) ~ 1,
    between(as.numeric(plot),  47,  90) ~ 2,
    between(as.numeric(plot),  91, 134) ~ 3,
    between(as.numeric(plot), 137, 180) ~ 4,
    between(as.numeric(plot), 181, 224) ~ 5,
    between(as.numeric(plot), 227, 270) ~ 6),
    block = factor(block))

Gstore <- Gstore |>
  mutate(block = case_when(
    between(as.numeric(plot),   1,  34) ~ 7,
    between(as.numeric(plot),  35,  68) ~ 8,
    between(as.numeric(plot),  69, 102) ~ 9,
    between(as.numeric(plot), 103, 136) ~ 10,
    between(as.numeric(plot), 137, 168) ~ 11),
    block = factor(block))

#Joining datasets
storage_joined <- bind_rows(Dstore, Gstore)

#standardizing data
storage_joined <- storage_joined |>
  mutate(accession = as.character(accession),
    plot = as.character(plot),
    replicate = as.factor(replicate),
    block = as.factor(block),
    storage_days = as.numeric(storage_days),
    graft = factor(graft,
                   levels = c("Ungrafted", "Grafted")))

#Graphing dataset
ggplot(storage_joined, aes(x = reorder(accession, storage_days, FUN = median),y = storage_days)) +
  geom_boxplot(fill = "lightblue", alpha = 0.7) +
  geom_jitter(aes(color = graft),
              width = 0.15, alpha = 0.7) +
  labs(title = "Storage Life by Accession",
    x = "Accession",
    y = "Storage Days",
    color = "Grafting Status") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 2))

# Identify accessions with median storage > 20 days
high_storage <- storage_joined |>
  group_by(accession) |>
  filter(median(storage_days, na.rm = TRUE) > 20) |>
  ungroup()

# Graphing dataset
ggplot(high_storage, aes( x = reorder(accession, storage_days, FUN = median),y = storage_days)) + geom_boxplot( fill = "lightgray",color = "gray30",width = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = graft), width = 0.2, alpha = 0.7, size = 2) +
  scale_color_manual(values = c("Ungrafted" = "#2878A5",
      "Grafted" = "#D98236")) +
  labs( title = "Storage Life of High-Performing Melon Accessions",
    subtitle = "Accessions with median storage duration > 20 days",
    x = "Accession",
    y = "Storage Days",
    color = "Grafting Status") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 5),
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14))
#Mixed model to determine if some accessions are higher-performing for storage
storage_accession <- lmer(storage_days ~ accession + (1 | block) + (1 | block:accession:plot), data = storage_joined, REML = TRUE)

#anova
anova(storage_accession)

accession_results <- as.data.frame(emmeans(storage_accession, ~ accession)) |>
  arrange(desc(emmean))
head(accession_results, 20)

#To see grafting effects
storage_grafting <- lmer(
  storage_days ~ accession * graft +
    (1 | block) +
    (1 | block:accession:plot),
  data = shared_accessions,
  REML = TRUE)

anova(storage_grafting)

#Graphing top 20 best storage
accession_results |>
  slice_max(emmean, n = 20) |>
  ggplot(aes( x = reorder(accession, emmean), y = emmean)) +
  geom_point(color = "#2878A5", size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.2,
    color = "gray40") +
  coord_flip() +
  labs(title = "Top 20 Melon Accessions for Storage Duration",
    subtitle = "Estimated marginal means from mixed-effects model",
    x = "Accession",
    y = "Estimated Storage Duration (days)" ) +
  theme_classic(base_size = 12)

