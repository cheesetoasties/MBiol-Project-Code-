# Intervention analysis – pre-intervention = 2024, post-intervention = 2025

library(tidyverse)
library(readxl)
library(janitor)
library(stringr)
library(lubridate)
library(ggplot2)
library(vegan)
library(knitr)
library(gt)
library(pals)

# Oxford colours
oxford_blue  <- "#002147"
oxford_mid   <- "#4B92DB"
oxford_light <- "#93B1CC"

theme_poster <- function(){
  theme_minimal(base_size = 16) +
    theme(
      plot.title = element_text(face="bold", colour=oxford_blue),
      axis.title = element_text(face="bold"),
      panel.grid.major.x = element_blank(),
      legend.position="top"
    )
}

culture_file <- "InterventionCultureData_Final.xlsx"
enrol_file   <- "EnrolementData.xlsx"

# Helper functions
parse_mixed_excel_date <- function(x){
  
  x <- as.character(x)
  x <- str_trim(x)
  x[x=="" | is.na(x)] <- NA
  
  serial <- !is.na(x) & str_detect(x,"^\\d{4,6}$")
  
  out <- rep(as.Date(NA), length(x))
  
  if(any(serial)){
    out[serial] <- as.Date(as.numeric(x[serial]), origin="1899-12-30")
  }
  
  remaining <- !serial & !is.na(x)
  
  if(any(remaining)){
    out[remaining] <- as.Date(parse_date_time(x[remaining],
                                              orders=c("dmy","ymd","mdy")))
  }
  
  out
}

clean_species <- function(x){
  x %>%
    as.character() %>%
    str_trim() %>%
    str_replace_all("_"," ") %>%
    str_replace_all("\\s+"," ") %>%
    str_to_sentence()
}

# Load enrolment
enrol <- read_excel(enrol_file) %>%
  clean_names()

cutoff_2024 <- as.Date("2024-06-24")
cutoff_2025 <- as.Date("2025-06-24")

enrol_patients <- enrol %>%
  mutate(
    doen_date=parse_mixed_excel_date(doen),
    year=year(doen_date),
    patient_id=paste0("MOW",str_pad(as.integer(patient),3,"left","0"))
  ) %>%
  filter(year %in% c(2024,2025)) %>%
  filter(
    (year==2024 & doen_date>=cutoff_2024) |
      (year==2025 & doen_date>=cutoff_2025)
  ) %>%
  distinct(year,patient_id)

patients_enrolled_total <- enrol_patients %>%
  count(year,name="n_patients_enrolled")

# Load culture data
culture <- read_excel(culture_file) %>%
  clean_names() %>%
  mutate(
    sample_id=as.character(sample_id),
    patient_id=str_extract(sample_id,"^[A-Za-z]+[0-9]+"),
    date_of_collection=parse_mixed_excel_date(date_of_collection),
    year=year(date_of_collection),
    is_swab_infection=str_to_lower(microbiology_classification)=="infection",
    is_poly=str_detect(
      coalesce(poly_or_monomicrobial,""),
      regex("poly",ignore_case=TRUE)
    )
  ) %>%
  semi_join(enrol_patients,by="patient_id")

infection_swabs <- culture %>%
  filter(is_swab_infection) %>%
  select(sample_id,year,patient_id,date_of_collection,is_poly)



# First infection swab
first_inf_swab <- infection_swabs %>%
  arrange(patient_id,date_of_collection) %>%
  group_by(year,patient_id) %>%
  slice(1) %>%
  ungroup()

# Second infection swab (~5 day)
second_inf_swab <- infection_swabs %>%
  arrange(patient_id,date_of_collection) %>%
  group_by(year,patient_id) %>%
  slice(2) %>%
  ungroup()

# Extract isolates
species_cols <- names(culture) %>% str_subset("^isolate[0-9]+_species$")
status_cols  <- names(culture) %>% str_subset("^isolate[0-9]+_status$")

get_iso_num <- function(x) str_extract(x,"[0-9]+")

common_nums <- intersect(get_iso_num(species_cols),get_iso_num(status_cols))

species_cols <- species_cols[get_iso_num(species_cols)%in%common_nums]
status_cols  <- status_cols[get_iso_num(status_cols)%in%common_nums]

isolates_long <- culture %>%
  select(sample_id,all_of(species_cols),all_of(status_cols)) %>%
  mutate(row_id=row_number()) %>%
  pivot_longer(cols=all_of(species_cols),
               names_to="species_col",
               values_to="species") %>%
  mutate(isolate_num=get_iso_num(species_col)) %>%
  left_join(
    culture %>%
      select(all_of(status_cols)) %>%
      mutate(row_id=row_number()) %>%
      pivot_longer(cols=all_of(status_cols),
                   names_to="status_col",
                   values_to="status") %>%
      mutate(isolate_num=get_iso_num(status_col)),
    by=c("row_id","isolate_num")
  ) %>%
  filter(str_to_lower(status)=="infection") %>%
  mutate(species=clean_species(species)) %>%
  filter(!is.na(species),species!="") %>%
  select(sample_id,species)

### Clean up poor names from isolates_long
isolates_long <- isolates_long %>%
  mutate(species = str_replace(species, "Enterobacter clocae", "Enterobacter cloacae"),
         species = str_trim(str_replace(species, "\\s*\\(.*?\\)", "")))


# Infection incidence
patients_infection <- culture %>%
  filter(is_swab_infection) %>%
  distinct(year,patient_id) %>%
  count(year,name="n_patients_infection") %>%
  right_join(patients_enrolled_total,by="year") %>%
  mutate(
    n_patients_infection=replace_na(n_patients_infection,0),
    n_no_infection=n_patients_enrolled-n_patients_infection,
    incidence_pct=round(100*n_patients_infection/n_patients_enrolled,1)
  )

inc_mat <- patients_infection %>%
  select(n_patients_infection,n_no_infection) %>%
  as.matrix()

rownames(inc_mat) <- patients_infection$year
inc_fisher <- fisher.test(inc_mat)

p_incidence <- ggplot(patients_infection,
                      aes(x=factor(year),y=incidence_pct,fill=factor(year))) +
  geom_col(width=0.6,colour="black") +
  scale_fill_manual(values=c("2024"=oxford_light,"2025"=oxford_mid)) +
  labs(title="Patient infection incidence",
       x="Year",
       y="Infection incidence (%)") +
  theme_poster()

# Polymicrobial frequency
# Polymicrobial frequency

poly_first_tab <- first_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_second_tab <- second_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_plot_df <- bind_rows(
  poly_first_tab %>% mutate(swab_time="First infection swab"),
  poly_second_tab %>% mutate(swab_time="~5 day swab")
)

poly_plot_df$swab_time <- factor(
  poly_plot_df$swab_time,
  levels=c("First infection swab","~5 day swab")
)

p_poly <- ggplot(poly_plot_df,
                 aes(x=swab_time,
                     y=pct_poly,
                     fill=factor(year))) +
  
  geom_col(position=position_dodge(width=0.7),
           width=0.6,
           colour="black") +
  
  geom_text(aes(label=paste0(round(pct_poly,1),"%")),
            position=position_dodge(width=0.7),
            vjust=-0.35,
            size=5,
            fontface="bold") +
  
  scale_fill_manual(values=c("2024"=oxford_light,
                             "2025"=oxford_mid),
                    name="Year") +
  
  scale_y_continuous(limits=c(0,100),
                     expand=expansion(mult=c(0,0.05))) +
  
  coord_cartesian(clip="off") +
  
  labs(title="Polymicrobial wound infections",
       x=NULL,
       y="Polymicrobial infections (%)") +
  
  theme_poster()

# Polymicrobial at first infection swab - analysis
poly_first_tab <- first_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly,na.rm=TRUE),
    n_nonpoly=n_swabs-n_poly,
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_mat <- poly_first_tab %>%
  select(n_poly, n_nonpoly) %>%
  as.matrix()

rownames(poly_mat) <- poly_first_tab$year

poly_first_fisher <- fisher.test(poly_mat)

print(poly_first_fisher)

# Polymicrobial at second infection swab - analysis
poly_second_tab <- second_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly,na.rm=TRUE),
    n_nonpoly=n_swabs-n_poly,
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_mat <- poly_second_tab %>%
  select(n_poly, n_nonpoly) %>%
  as.matrix()

rownames(poly_mat) <- poly_second_tab$year

poly_second_fisher <- fisher.test(poly_mat)

print(poly_second_fisher)

# Species richness

richness_first <- isolates_long %>%
  semi_join(first_inf_swab, by="sample_id") %>%
  group_by(sample_id) %>%
  summarise(n_species=n_distinct(species)) %>%
  left_join(first_inf_swab, by="sample_id")

richness_day5 <- isolates_long %>%
  semi_join(second_inf_swab, by="sample_id") %>%
  group_by(sample_id) %>%
  summarise(n_species=n_distinct(species)) %>%
  left_join(second_inf_swab, by="sample_id")

# Species richness statistical tests

richness_first_test <- wilcox.test(
  n_species ~ year,
  data = richness_first
)

richness_day5_test <- wilcox.test(
  n_species ~ year,
  data = richness_day5
)

richness_first$swab_time <- "First infection swab"
richness_day5$swab_time <- "~5 day swab"

richness_plot_df <- bind_rows(richness_first, richness_day5)

richness_plot_df$swab_time <- factor(
  richness_plot_df$swab_time,
  levels=c("First infection swab","~5 day swab")
)

p_richness <- ggplot(richness_plot_df,
                     aes(x=factor(year),y=n_species,fill=factor(year))) +
  geom_boxplot(width=0.6,alpha=0.9,outlier.shape=21) +
  facet_wrap(~swab_time) +
  scale_fill_manual(values=c("2024"=oxford_light,"2025"=oxford_mid),
                    name="Year") +
  labs(title="Bacterial diversity in wound infections",
       x="Year",
       y="Species richness") +
  theme_poster()


# PERMANOVA
perm_df <- infection_swabs %>%
  select(sample_id,year) %>%
  left_join(isolates_long,by="sample_id") %>%
  distinct(sample_id,year,species) %>%
  mutate(present=1) %>%
  pivot_wider(names_from=species,
              values_from=present,
              values_fill=0)

meta <- perm_df %>% select(sample_id,year)

X <- perm_df %>%
  select(-sample_id,-year) %>%
  as.matrix()

perm_res <- adonis2(X~year,data=meta,method="jaccard")

dist_mat <- vegdist(X,method="jaccard")
dispersion <- betadisper(dist_mat,meta$year)
dispersion_test <- anova(dispersion)

print(perm_res)
print(dispersion_test)

# Save figures
if(!dir.exists("results")) dir.create("results")

ggsave("results/infection_incidence.png", p_incidence, width=6, height=4, dpi=300)

ggsave("results/polymicrobial_frequency.png", p_poly, width=6, height=4, dpi=300)

ggsave("results/species_richness.png", p_richness, width=6, height=4, dpi=300)

ggsave("results/los_comparison.png", p_los, width=6, height=4, dpi=300)

cat("\n==============================\n")
cat("Statistical results\n")
cat("==============================\n\n")

cat("Infection incidence\n")
cat("Fisher exact test p-value:",
    signif(inc_fisher$p.value,3), "\n\n")


cat("Polymicrobial frequency\n")
cat("First infection swab Fisher p:",
    signif(poly_first_fisher$p.value,3), "\n")

cat("~5 day swab Fisher p:",
    signif(poly_second_fisher$p.value,3), "\n\n")


cat("Species richness\n")

cat("First infection swab Wilcoxon p:",
    signif(richness_first_test$p.value,3), "\n")

cat("~5 day swab Wilcoxon p:",
    signif(richness_day5_test$p.value,3), "\n\n")


cat("Community composition\n")

cat("PERMANOVA R²:",
    round(perm_res$R2[1],3), "\n")

cat("PERMANOVA p-value:",
    signif(perm_res$`Pr(>F)`[1],3), "\n")

cat("Dispersion test p-value:",
    signif(dispersion_test$`Pr(>F)`[1],3), "\n\n")


###################### Length of Stay (LOS) data ##########################
###########################################################################
los_data <- enrol %>%
  clean_names() %>%
  mutate(
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0"))
  ) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)
  ) %>%
  select(year, patient_id, los) %>%
  distinct() %>%
  filter(!is.na(los)) %>%
  filter(los >= 0)
p
### Checking the distribution
ggplot(los_data, aes(x = los)) +
  geom_histogram(bins = 30) +
  facet_wrap(~year)

### Summary statistics
los_summary <- los_data %>%
  group_by(year) %>%
  summarise(
    n = n(),
    median_los = median(los),
    iqr_los = IQR(los),
    mean_los = mean(los)
  )
los_summary

### Wilcox test
wilcox.test(los ~ year, data = los_data)

### Box-plot for length of stay
p_los <- ggplot(los_data, aes(x = factor(year), y = los, fill = factor(year))) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.3, alpha = 0.6) +
  scale_fill_manual(values=c("2024"=oxford_light,"2025"=oxford_mid),
                    name="Year") +
  labs(title="Comparison of Length of Hospital Stay: 2024 vs 2025",
       x="Year",
       y="Length of Stay (days)") +
  theme_poster()

### Table of information of length of stay

los_summary_table <- los_data %>%
  group_by(year) %>%
  summarise(
    n = n(),
    median = median(los),
    IQR = IQR(los),
    min = min(los, na.rm = TRUE),
    max = max(los, na.rm = TRUE),
    mean = round(mean(los, na.rm = TRUE), 2),
    range = max - min
  )
los_summary_table

### make the table look pretty
library(gt)
los_summary_table |> 
  gt() |> 
  tab_header(title = 'Patient Length of Stay (days)') |>
  cols_align(align = 'left', columns = 'year') |> 
  cols_align(
    align = 'left', 
    columns = where(is.factor)
  ) |>
  cols_align(align = "right", columns = where(is.numeric)
  ) |>
  cols_width(
    everything() ~ px(60)
  ) |>
  tab_options(column_labels.padding = px(10)
  )


n(isolates_long)

###################### Patient demographic data ###########################
############################################################################

### Age stats
enrol_age <- enrol %>%
  clean_names() %>%
  mutate(
    age_raw = trimws(as.character(age)),
    age_num = suppressWarnings(as.numeric(na_if(age_raw, "NA"))),
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0"))
  ) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)) %>%
  distinct(year,patient_id, age_raw, age_num) %>%
  mutate(
    age_group = case_when(
      is.na(age_raw) | age_raw == "NA" ~ "NA",
      age_num >= 0  & age_num <= 20 ~ "0–20",
      age_num >= 21 & age_num <= 40 ~ "21–40",
      age_num >= 41 & age_num <= 60 ~ "41–60",
      age_num > 60              ~ "60+",
      TRUE ~ NA_character_
    )
  )

enrol_age <- enrol_age %>%
  mutate(
    age_group = factor(age_group,
                       levels = c("0–20", "21–40", "41–60", "60+", "NA"))
  )

age_summary <- enrol_age %>%
  distinct(year, patient_id, age_group) %>%
  count(year, age_group)

### Get mean age
mean_age <- enrol_age %>%
  group_by(year) %>%
  summarise(mean_age = round(mean(age_num, na.rm = TRUE), 2))

### combine it with the table
mean_age_row <- enrol_age %>%
  group_by(year) %>%
  summarise(mean_age = round(mean(age_num, na.rm = TRUE), 2), .groups = "drop") %>%
  pivot_wider(names_from = year, values_from = mean_age) %>%
  mutate(age_group = "Mean") %>%
  select(age_group, everything())



### mini table
age_table <- age_summary %>%
  pivot_wider(
    names_from = year,
    values_from = n,
    values_fill = 0
  )
age_table <- age_table %>%
  bind_rows(mean_age_row)
age_table

age_table <- age_table %>%
  mutate(age_group = ifelse(is.na(age_group), "NA", as.character(age_group)))


### summary table to make it look nice
age_table |> 
  gt() |> 
  tab_header(title = 'Patient Age') |>
  cols_width(
    everything() ~ px(60)
  ) |>
  tab_options(column_labels.padding = px(10)
  ) |>
  cols_label(age_group = "Age") |>
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = age_group == "Mean")) |>
  fmt_number(columns = -age_group, decimals = 0, rows = age_group != "Mean")


### Stats test
ggplot(enrol_age, aes(x = age_num)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~year)
wilcox.test(age_num ~ year, data = enrol_age)

enrol_age %>%
  filter(!is.na(age_num)) %>%
  group_by(year) %>%
  summarise(
    median_age = median(age_num),
    q1 = quantile(age_num, 0.25),
    q3 = quantile(age_num, 0.75),
    n = n()
  )

### INJURY TYPE
injury_data <- enrol %>%
  clean_names() %>%
  mutate(
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0"))
  ) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)
  ) %>%
  select(year, patient_id, injury_mechanism) %>%
  distinct() %>%
  filter(!is.na(injury_mechanism))

### Put it in a small table
injury_summary <- injury_data %>%
  group_by(year, injury_mechanism) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(year) %>%
  mutate(percent = round(100 * n / sum(n), 1))
injury_summary <- injury_summary %>%
  mutate(n_percent = paste0(n, " (", percent, "%)"))
injury_table <- injury_summary %>%
  select(year, injury_mechanism, n_percent) %>%
  pivot_wider(
    names_from = year,
    values_from = n_percent,
    values_fill = "0 (0%)"
  )
injury_table

injury_table <- injury_table %>%
  arrange(injury_mechanism == "Unknown", injury_mechanism)
### Nice table

injury_table |> 
  gt() |> 
  tab_header(title = 'Patient Injury Mechanism') |>
  cols_label(injury_mechanism = "Injury Type") |>
  cols_width(
    everything() ~ px(100)
  ) |>
  tab_options(column_labels.padding = px(10)
  )

### Stats

injury_matrix <- table(
  injury_data$year,
  injury_data$injury_mechanism
)
injury_matrix
fisher.test(injury_matrix)

### BODY PART
body_data <- enrol %>%
  clean_names() %>%
  mutate(
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0"))
  ) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)
  ) %>%
  select(year, patient_id, body) %>%
  distinct() %>%
  filter(!is.na(body))
body_data <- body_data %>%
  mutate(
    body = factor(body,
                  levels = c("leg", "arm", "foot", "torso", "leg + arm", "leg + head", "arm + foot", "arm + head", "unknown"))
  )

### small table
body_table <- body_data %>%
  group_by(year, body) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = year,
    values_from = n,
    values_fill = 0
  )

### nice table

body_table |> 
  gt() |> 
  tab_header(title = 'Injured Body Part') |>
  cols_label(body = "Body Part") |>
  cols_width(
    everything() ~ px(70)
  ) |>
  tab_options(column_labels.padding = px(10)
  )

### stats
body_matrix <- table(
  body_data$year,
  body_data$body
)
body_matrix
fisher.test(body_matrix)

### Surgery Type

surgery_order <- c(
  "debridement",
  "debridement + internal device",
  "debridement + external device",
  "amputation",
  "external device",
  "external device + amputation",
  "internal device",
  "internal device + external device",
  "incision and drainage",
  "implant removal",
  "debridement + implant removal",
  "stump revision",
  "none",
  "unknown"
)

surgery_data <- enrol %>%
  clean_names() %>%
  mutate(
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0")),
    surgery_type = str_squish(str_to_lower(surgery_type)),
    surgery_type = factor(surgery_type, levels = surgery_order)) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)
  ) %>%
  select(year, patient_id, surgery_type) %>%
  distinct() %>%
  filter(!is.na(surgery_type))

### small table
surgery_table <- surgery_data %>%
  group_by(year, surgery_type) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = surgery_type,
    values_from = n,
    values_fill = 0,
    names_expand = TRUE) %>%
  select(year, all_of(surgery_order))

### nice table

surgery_table |> 
  gt() |> 
  tab_header(title = 'Type of Surgery') |>
  cols_label(year = "Year") |>
  cols_width(
    everything() ~ px(96)
  ) |>
  tab_options(column_labels.padding = px(10)
  )

### Counting them separately

surgery_components <- surgery_data %>%
  mutate(
    debridement = str_detect(surgery_type, "debridement"),
    external_device = str_detect(surgery_type, "external device"),
    internal_device = str_detect(surgery_type, "internal device"),
    amputation = str_detect(surgery_type, "amputation"),
    incision_and_drainage = str_detect(surgery_type, "incision and drainage"),
    implant_removal = str_detect(surgery_type, "implant removal"),
    stump_revision = str_detect(surgery_type, "stump revision"),
    none = str_detect(surgery_type, "none"),
    unknown = str_detect(surgery_type, "unknown")
  )

surgery_component_summary <- surgery_components %>%
  pivot_longer(
    cols = c(debridement, external_device, internal_device, amputation,
             incision_and_drainage, implant_removal, stump_revision, none, unknown),
    names_to = "surgery_component",
    values_to = "present"
  ) %>%
  filter(present) %>%
  distinct(year, patient_id, surgery_component) %>%
  count(year, surgery_component)

surgery_component_table <- surgery_component_summary %>%
  pivot_wider(
    names_from = year,
    values_from = n,
    values_fill = 0
  )

surgery_component_summary <- surgery_component_summary %>%
  mutate(
    surgery_component = recode(
      surgery_component,
      debridement = "Debridement",
      external_device = "External device",
      internal_device = "Internal device",
      amputation = "Amputation",
      incision_and_drainage = "I&D",
      implant_removal = "Implant removal",
      stump_revision = "Stump revision",
      none = "None",
      unknown = "Unknown"
    )
  )

### Pie chart

surgery_levels <- unique(surgery_component_summary$surgery_component)
surgery_cols <- createPalette(
  length(surgery_levels),
  seedcolors = c("#002147", "#4B92DB", "#93B1CC", "#89023E", "#386641", "#5F1A37", "#86BA90", "#7c6a0a","#Dbcfb0" )
)
names(surgery_cols) <- surgery_levels


ggplot(surgery_component_summary, 
       aes(x = "", y = n, fill = surgery_component)) +
  geom_col(width = 1) +
  coord_polar(theta = "y") +
  facet_wrap(~year) +
  labs(
    title = "Distribution of Surgery Types by Year",
    fill = "Surgery type"
  ) +
  theme_void()


surgery_pie <- ggplot(surgery_component_summary,
                      aes(x = "", y = n, fill = surgery_component)) +
  geom_col(width = 1, colour = "white") +
  coord_polar(theta = "y") +
  facet_wrap(~year) +
  scale_fill_manual(values = surgery_cols) +
  labs(
    title = "Distribution of Surgery Types by Year",
    fill = "Surgery type"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(face = "bold", colour = "#002147", hjust = 0.5),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    strip.text = element_text(face = "bold", size = 12)
  )
### Stats
surgery_test_data <- surgery_components %>%
  pivot_longer(
    cols = c(debridement, external_device, internal_device,
             amputation, incision_and_drainage,
             implant_removal, stump_revision,
             none, unknown),
    names_to = "surgery_component",
    values_to = "present"
  ) %>%
  filter(present) %>%
  distinct(year, patient_id, surgery_component)
surgery_matrix <- table(
  surgery_test_data$year,
  surgery_test_data$surgery_component
)

surgery_matrix
fisher.test(surgery_matrix, simulate.p.value = TRUE)



###################### Polymicrobial infection data #######################
###########################################################################

### Based off of swab number 1, swab number 2 etc...
poly_first_tab <- first_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )
poly_second_tab <- second_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_third_tab <- third_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_fourth_tab <- fourth_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_fifth_tab <- fifth_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly, na.rm=TRUE),
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_plot_df_large <- bind_rows(
  poly_first_tab %>% mutate(swab_time="First infection swab"),
  poly_second_tab %>% mutate(swab_time="Second infection swab"),
  poly_third_tab %>% mutate(swab_time="Third infection swab"),
  poly_fourth_tab %>% mutate(swab_time="Fourth infection swab"),
  poly_fifth_tab %>% mutate(swab_time="Fifth infection swab")
)

poly_plot_df_large$swab_time <- factor(
  poly_plot_df_large$swab_time,
  levels=c("First infection swab","Second infection swab", "Third infection swab", "Fourth infection swab", "Fifth infection swab")
)

p_poly_large <- ggplot(poly_plot_df_large,
                       aes(x=swab_time,
                           y=pct_poly,
                           fill=factor(year))) +
  
  geom_col(position=position_dodge(width=0.7),
           width=0.6,
           colour="black") +
  
  geom_text(aes(label=paste0(round(pct_poly,1),"%")),
            position=position_dodge(width=0.7),
            vjust=-0.35,
            size=5,
            fontface="bold") +
  
  scale_fill_manual(values=c("2024"=oxford_light,
                             "2025"=oxford_mid),
                    name="Year") +
  
  scale_y_continuous(limits=c(0,100),
                     expand=expansion(mult=c(0,0.05))) +
  
  coord_cartesian(clip="off") +
  
  labs(title="Polymicrobial wound infections",
       x=NULL,
       y="Polymicrobial infections (%)") +
  
  theme_poster()

### Initial infection (first Inf swab Fisher test)
poly_first_tab <- first_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly,na.rm=TRUE),
    n_nonpoly=n_swabs-n_poly,
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_mat <- poly_first_tab %>%
  select(n_poly, n_nonpoly) %>%
  as.matrix()

rownames(poly_mat) <- poly_first_tab$year

poly_first_fisher <- fisher.test(poly_mat)

print(poly_first_fisher)

#### Polymicrobial test but with 2 week bins
first_inf_swab <- infection_swabs %>%
  arrange(patient_id,date_of_collection) %>%
  group_by(year,patient_id) %>%
  slice(1) %>%
  ungroup() %>%
  select(year, patient_id, first_swab_date = date_of_collection)


further_swabs_big <- infection_swabs %>%
  left_join(first_inf_swab, by = c("year", "patient_id")) %>%
  mutate(
    days_after_first = as.integer(date_of_collection - first_swab_date),
    swab_window = case_when(
      days_after_first == 0                      ~ "First swab (Day 1)",
      days_after_first >= 1  & days_after_first <= 13 ~ "Day 2-14",
      days_after_first >= 14  & days_after_first <= 27 ~ "Day 15-28",
      days_after_first >= 28 & days_after_first <= 41 ~ "Day 29-42",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(swab_window))

### Group so first swab gets priority
unique_further_swabs_big <- further_swabs_big %>%
  mutate(
    target_day = case_when(
      swab_window == "Day 2-14"   ~ 2,
      swab_window == "Day 15-28"  ~ 15,
      swab_window == "Day 29-42" ~ 29,
      TRUE ~ NA_real_
    )
  ) %>%
  group_by(year, patient_id, swab_window) %>%
  arrange(abs(days_after_first - target_day), date_of_collection) %>%
  slice(1) %>%
  ungroup()

poly_further_swab_tab_big <- unique_further_swabs_big %>%
  group_by(year, swab_window) %>%
  summarise(
    n_swabs = n(),
    n_poly = sum(is_poly, na.rm = TRUE),
    pct_poly = round(100 * n_poly / n_swabs, 1),
    .groups = "drop"
  )

poly_further_swab_tab_big$swab_window <- factor(
  poly_further_swab_tab_big$swab_window,
  levels = c(
    "First swab (Day 1)",
    "Day 2-14",
    "Day 15-28",
    "Day 29-42"
  )
)

poly_plot_df_further_big <- poly_further_swab_tab_big

poly_plot_df_further_big$swab_window <- factor(
  poly_plot_df_further_big$swab_window,
  levels=c("First swab (Day 1)", "Day 2-14", "Day 15-28", "Day 29-42")
)

### graph?
p_poly_swab_times_big <- ggplot(poly_plot_df_further_big,
                                aes(x=swab_window,
                                    y=pct_poly,
                                    fill=factor(year))) +
  
  geom_col(position=position_dodge(width=0.7),
           width=0.6,
           colour="black") +
  
  geom_text(aes(label=paste0(round(pct_poly,1),"%")),
            position=position_dodge(width=0.7),
            vjust=-0.35,
            size=5,
            fontface="bold") +
  
  scale_fill_manual(values=c("2024"=oxford_light,
                             "2025"=oxford_mid),
                    name="Year") +
  
  scale_y_continuous(limits=c(0,100),
                     expand=expansion(mult=c(0,0.05))) +
  
  coord_cartesian(clip="off") +
  
  labs(title="Polymicrobial wound infections",
       x=NULL,
       y="Polymicrobial infections (%)") +
  
  theme_poster()

### Polymicrobial Fisher test with larger bins
poly_first_tab <- first_inf_swab %>%
  group_by(year) %>%
  summarise(
    n_swabs=n(),
    n_poly=sum(is_poly,na.rm=TRUE),
    n_nonpoly=n_swabs-n_poly,
    pct_poly=round(100*n_poly/n_swabs,1),
    .groups="drop"
  )

poly_mat <- poly_first_tab %>%
  select(n_poly, n_nonpoly) %>%
  as.matrix()

rownames(poly_mat) <- poly_first_tab$year

poly_first_fisher <- fisher.test(poly_mat)

print(poly_first_fisher)



poly_day_windows_big <- unique_further_swabs_big %>%
  group_by(swab_window, year) %>%
  summarise(
    n_swabs = n(),
    n_poly = sum(is_poly, na.rm = TRUE),
    n_nonpoly = n_swabs - n_poly,
    .groups = "drop"
  )

poly_day_window_test_big <- poly_day_windows_big %>%
  group_by(swab_window) %>%
  group_modify(~{
    
    mat <- .x %>%
      select(n_poly, n_nonpoly) %>%
      as.matrix()
    
    rownames(mat) <- .x$year
    
    test <- fisher.test(mat)
    
    tibble(
      p_value = test$p.value
    )
  })


###################### Species richness data ##############################
###########################################################################



### Richness but with larger bins
day_2_14_swab <- unique_further_swabs_big %>%
  filter(swab_window == "Day 2-14")

day_15_28_swab <- unique_further_swabs_big %>%
  filter(swab_window == "Day 15-28")

day_29_42_swab <- unique_further_swabs_big %>%
  filter(swab_window == "Day 29-42")



### Calculate richness
richness_day_2_14 <- isolates_long %>%
  semi_join(day_2_14_swab, by="sample_id") %>%
  group_by(sample_id) %>%
  summarise(n_species=n_distinct(species)) %>%
  left_join(day_2_14_swab, by="sample_id")

richness_day_15_28 <- isolates_long %>%
  semi_join(day_15_28_swab, by="sample_id") %>%
  group_by(sample_id) %>%
  summarise(n_species=n_distinct(species)) %>%
  left_join(day_15_28_swab, by="sample_id")

richness_day_29_42 <- isolates_long %>%
  semi_join(day_29_42_swab, by="sample_id") %>%
  group_by(sample_id) %>%
  summarise(n_species=n_distinct(species)) %>%
  left_join(day_29_42_swab, by="sample_id")

richness_2_14_test <- wilcox.test(
  n_species ~ year,
  data = richness_day_2_14
)
richness_15_28_test <- wilcox.test(
  n_species ~ year,
  data = richness_day_15_28
)
richness_29_42_test <- wilcox.test(
  n_species ~ year,
  data = richness_day_29_42
)

richness_day_2_14 %>%
  group_by(year) %>%
  summarise(
    mean_richness = mean(n_species, na.rm = TRUE)
  )


### making the graph for day 2 - 42 - bigger bins
richness_first$swab_time <- "First infection swab"
richness_day_2_14$swab_time <- "Day 2-14"
richness_day_15_28$swab_time <- "Day 15-28"
richness_day_29_42$swab_time <- "Day 29-42"

richness_plot_df_days_big <- bind_rows(richness_first, richness_day_2_14, richness_day_15_28, richness_day_29_42)

richness_plot_df_days_big$swab_time <- factor(
  richness_plot_df_days_big$swab_time,
  levels=c("First infection swab", "Day 2-14","Day 15-28", "Day 28-42", "Day 29-42")
)

p_richness_days_big <- ggplot(richness_plot_df_days_big,
                              aes(x=factor(year),y=n_species,fill=factor(year))) +
  geom_boxplot(width=0.6,alpha=0.9,outlier.shape=21) +
  facet_wrap(~swab_time) +
  scale_fill_manual(values=c("2024"=oxford_light,"2025"=oxford_mid),
                    name="Year") +
  labs(title="Bacterial diversity in wound infections",
       x="Year",
       y="Species richness") +
  theme_poster()


###################### Species distribution data ##########################
###########################################################################

### Permanova and species counts for the first inf swab
species_first <- isolates_long %>%
semi_join(first_inf_swab, by="sample_id") %>%
distinct(sample_id, species)

denoms <- first_inf_swab %>%
  count(year, name="n_swabs")

first_inf_swab <- infection_swabs %>%
  arrange(patient_id, date_of_collection) %>%
  group_by(year, patient_id) %>%
  slice(1) %>%
  ungroup() %>%
  select(year, patient_id, sample_id, first_swab_date = date_of_collection)

first_species_counts <- first_inf_swab %>%
  select(sample_id, year) %>%
  left_join(species_first, by="sample_id") %>%
  group_by(year, species) %>%
  summarise(
    n_swabs_with_species=n_distinct(sample_id),
    .groups="drop"
  ) %>%
  left_join(denoms, by="year") %>%
  mutate(pct_swabs=round(100*n_swabs_with_species/n_swabs,1))

perm_df <- first_inf_swab %>%
  select(sample_id, year) %>%
  left_join(isolates_long, by="sample_id") %>%
  filter(!is.na(species)) %>%
  distinct(sample_id, year, species) %>%
  mutate(present=1) %>%
  pivot_wider(
    names_from=species,
    values_from=present,
    values_fill=0
  ) %>%
  arrange(sample_id)

# keep only rows with non-missing year
perm_df <- perm_df %>%
  filter(!is.na(year))

meta <- perm_df %>%
  select(sample_id, year)

X <- perm_df %>%
  select(-sample_id, -year)

X <- as.matrix(X)
mode(X) <- "numeric"
meta$year <- factor(meta$year)

perm_res <- vegan::adonis2(
  X ~ year,
  data=meta,
  method="jaccard",
  permutations=999
)

### pie chart
top_species <- first_species_counts %>%
  group_by(species) %>%
  pull(species)

pie_df <- first_species_counts %>%
  group_by(year, species) %>%
  summarise(n=sum(n_swabs_with_species),
            .groups="drop") %>%
  group_by(year) %>%
  mutate(pct=100*n/sum(n))

p_pie <- ggplot(pie_df, aes("", pct, fill=species)) +
  geom_col(color="white") +
  coord_polar("y") +
  facet_wrap(~year) +
  scale_fill_manual(values=c(brewer.pal(12,"Set3"),
                             brewer.pal(12,"Paired"),
                             "grey70")) +
  theme_void()

p_pie


p_pie <- ggplot(pie_df, aes("", pct, fill=species)) +
  geom_col(color="white") +
  coord_polar("y") +
  facet_wrap(~year) +
  scale_fill_manual(values=c(brewer.pal(12,"Set3"),
                             brewer.pal(12,"Paired"),
                             brewer.pal(8,"Dark2"),
                             "grey70")) +
  labs(title="Species distribution day 1") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5,
                                  face = "bold",
                                  colour = oxford_blue))

p_pie



###################################################################
###################################################################
###################################################################
######### Species distribution pie charts ########################

#### Colour scheme

all_pie_species <- unique(c(
  pie_df$species,
  pie_df_2_14$species,
  pie_df_15_28$species,
  pie_df_29_42$species
))
all_pie_species <- all_pie_species[!is.na(all_pie_species) & all_pie_species != ""]

pie_cols <- createPalette(length(all_pie_species),
                          seedcolors = c("#002147", "#4B92DB", "#93B1CC"))
names(pie_cols) <- all_pie_species


### Pie chart 1

p_pie <- ggplot(pie_df, aes("", pct, fill=species)) +
  geom_col(color="white") +
  coord_polar("y") +
  facet_wrap(~year) +
  scale_fill_manual(values = pie_cols) +
  labs(title="Species distribution day 1") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5,
                                  face = "bold",
                                  colour = oxford_blue))

p_pie



### Window 2-14
species_2_14 <- isolates_long %>%
  semi_join(day_2_14_swab, by="sample_id") %>%
  distinct(sample_id, species)

denoms_2_14 <- day_2_14_swab %>%
  count(year, name="n_swabs")

species_counts_2_14 <- day_2_14_swab %>%
  select(sample_id, year) %>%
  left_join(species_2_14, by="sample_id") %>%
  group_by(year, species) %>%
  summarise(
    n_swabs_with_species=n_distinct(sample_id),
    .groups="drop"
  ) %>%
  left_join(denoms_2_14, by="year") %>%
  mutate(pct_swabs=round(100*n_swabs_with_species/n_swabs,1))

perm_df_2_14 <- day_2_14_swab %>%
  select(sample_id, year) %>%
  left_join(isolates_long, by="sample_id") %>%
  filter(!is.na(species)) %>%
  distinct(sample_id, year, species) %>%
  mutate(present=1) %>%
  pivot_wider(
    names_from=species,
    values_from=present,
    values_fill=0
  ) %>%
  arrange(sample_id)

# keep only rows with non-missing year
perm_df_2_14 <- perm_df_2_14 %>%
  filter(!is.na(year))

meta <- perm_df_2_14 %>%
  select(sample_id, year)

X <- perm_df_2_14 %>%
  select(-sample_id, -year)

X <- as.matrix(X)
mode(X) <- "numeric"
meta$year <- factor(meta$year)

perm_res_2_14 <- vegan::adonis2(
  X ~ year,
  data=meta,
  method="jaccard",
  permutations=999
)

pie_df_2_14 <- species_counts_2_14 %>%
  group_by(year, species) %>%
  summarise(n=sum(n_swabs_with_species),
            .groups="drop") %>%
  group_by(year) %>%
  mutate(pct=100*n/sum(n))

p_pie_2_14 <- ggplot(pie_df_2_14, aes("", pct, fill=species)) +
  geom_col(color="white") +
  coord_polar("y") +
  facet_wrap(~year) +
  scale_fill_manual(values = pie_cols) +
  labs(title="Species distribution day 2-14") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5,
                                  face = "bold",
                                  colour = oxford_blue))

p_pie_2_14


### Window 15-28
species_15_28 <- isolates_long %>%
  semi_join(day_15_28_swab, by="sample_id") %>%
  distinct(sample_id, species)

denoms_15_28 <- day_15_28_swab %>%
  count(year, name="n_swabs")

species_counts_15_28 <- day_15_28_swab %>%
  select(sample_id, year) %>%
  left_join(species_15_28, by="sample_id") %>%
  group_by(year, species) %>%
  summarise(
    n_swabs_with_species=n_distinct(sample_id),
    .groups="drop"
  ) %>%
  left_join(denoms_15_28, by="year") %>%
  mutate(pct_swabs=round(100*n_swabs_with_species/n_swabs,1))

perm_df_15_28 <- day_15_28_swab %>%
  select(sample_id, year) %>%
  left_join(isolates_long, by="sample_id") %>%
  filter(!is.na(species)) %>%
  distinct(sample_id, year, species) %>%
  mutate(present=1) %>%
  pivot_wider(
    names_from=species,
    values_from=present,
    values_fill=0
  ) %>%
  arrange(sample_id)

# keep only rows with non-missing year
perm_df_15_28 <- perm_df_15_28 %>%
  filter(!is.na(year))

meta <- perm_df_15_28 %>%
  select(sample_id, year)

X <- perm_df_15_28 %>%
  select(-sample_id, -year)

X <- as.matrix(X)
mode(X) <- "numeric"
meta$year <- factor(meta$year)

perm_res_15_28 <- vegan::adonis2(
  X ~ year,
  data=meta,
  method="jaccard",
  permutations=999
)

pie_df_15_28 <- species_counts_15_28 %>%
  group_by(year, species) %>%
  summarise(n=sum(n_swabs_with_species),
            .groups="drop") %>%
  group_by(year) %>%
  mutate(pct=100*n/sum(n))

p_pie_15_28 <- ggplot(pie_df_15_28, aes("", pct, fill=species)) +
  geom_col(color="white") +
  coord_polar("y") +
  facet_wrap(~year) +
  scale_fill_manual(values = pie_cols) +
  labs(title="Species distribution day 15-28") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5,
                                  face = "bold",
                                  colour = oxford_blue))

p_pie_15_28


### Window 29-42
species_29_42 <- isolates_long %>%
  semi_join(day_29_42_swab, by="sample_id") %>%
  distinct(sample_id, species)

denoms_29_42 <- day_29_42_swab %>%
  count(year, name="n_swabs")

species_counts_29_42 <- day_29_42_swab %>%
  select(sample_id, year) %>%
  left_join(species_29_42, by="sample_id") %>%
  group_by(year, species) %>%
  summarise(
    n_swabs_with_species=n_distinct(sample_id),
    .groups="drop"
  ) %>%
  left_join(denoms_29_42, by="year") %>%
  mutate(pct_swabs=round(100*n_swabs_with_species/n_swabs,1))

perm_df_29_42 <- day_29_42_swab %>%
  select(sample_id, year) %>%
  left_join(isolates_long, by="sample_id") %>%
  filter(!is.na(species)) %>%
  distinct(sample_id, year, species) %>%
  mutate(present=1) %>%
  pivot_wider(
    names_from=species,
    values_from=present,
    values_fill=0
  ) %>%
  arrange(sample_id)

# keep only rows with non-missing year
perm_df_29_42 <- perm_df_29_42 %>%
  filter(!is.na(year))

meta <- perm_df_29_42 %>%
  select(sample_id, year)

X <- perm_df_29_42 %>%
  select(-sample_id, -year)

X <- as.matrix(X)
mode(X) <- "numeric"
meta$year <- factor(meta$year)

perm_res_29_42 <- vegan::adonis2(
  X ~ year,
  data=meta,
  method="jaccard",
  permutations=999
)

pie_df_29_42 <- species_counts_29_42 %>%
  group_by(year, species) %>%
  summarise(n=sum(n_swabs_with_species),
            .groups="drop") %>%
  group_by(year) %>%
  mutate(pct=100*n/sum(n))

p_pie_29_42 <- ggplot(pie_df_29_42, aes("", pct, fill=species)) +
  geom_col(color="white") +
  coord_polar("y") +
  facet_wrap(~year) +
  scale_fill_manual(values = pie_cols) +
  labs(title="Species distribution day 29-42") +
  theme_void() +
  theme(plot.title = element_text(hjust = 0.5,
                                  face = "bold",
                                  colour = oxford_blue))

p_pie_29_42

species_counts_29_42 %>%
  group_by(year) %>%
  summarise(n_unique_species = n_distinct(species))
pie_df_29_42 %>%
  arrange(year, desc(pct)) %>%
  print(n = Inf)

#### Stacked bar chart for inf swab 1

pie_df_complete <- pie_df %>%
  ungroup() %>%
  tidyr::complete(year, species, fill = list(n = 0))

p_species_distribution_counts <- ggplot(pie_df_complete,
                                        aes(x=species,
                                            y=n,
                                            fill=factor(year))) +
  
  geom_col(position=position_dodge(width=0.8),
           width=0.8,
           colour="black") +
  
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position=position_dodge(width=0.7),
            hjust=-0.1,
            size=4,
            fontface="bold") +
  
  scale_fill_manual(values=c("2024"=oxford_light,
                             "2025"=oxford_mid),
                    name="Year") +
  
  scale_y_continuous(breaks = seq(0, 20, by = 5),
                     expand = expansion(mult = c(0, 0.2))) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank()) +
  
  coord_cartesian(clip="off") +
  
  labs(title="Species present in first swab",
       x="Species",
       y="Bacterial presence") +
  
  theme_poster() +
  coord_flip()


p_species_distribution_counts <- ggplot(pie_df_complete,
                                        aes(x = species,
                                            y = n,
                                            fill = factor(year))) +
  geom_col(position = position_dodge(width = 0.8),
           width = 0.8,
           colour = "black") +
  geom_text(aes(label = ifelse(n > 0, n, "")),
            position = position_dodge(width = 0.8), 
            hjust = -0.2,                            
            size = 4,
            fontface = "bold") +
  scale_fill_manual(values = c("2024" = oxford_light,
                               "2025" = oxford_mid),
                    name = "Year") +
  scale_y_continuous(breaks = seq(0, 25, by = 5),  
                     limits = c(0, 19),            
                     expand = expansion(mult = c(0, 0))) +
  
  labs(title = "Species present in first swab",
       x = "Species",                                    
       y = "Number of isolates") +                     
  
  theme_poster() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line()) +
  
  coord_flip(clip = "off")  


#### TRYING A STACKED BAR PLOT WITH THIS DATA #########
all_species_counts <- bind_rows(
  pie_df %>% mutate(time_window = "Day 1"),
  pie_df_2_14 %>% mutate(time_window = "Day 2-14"),
  pie_df_15_28 %>% mutate(time_window = "Day 15-28"),
  pie_df_29_42 %>% mutate(time_window = "Day 29-42")
) %>%
  mutate(time_window = factor(time_window,
                              levels = c("Day 1", "Day 2-14",
                                         "Day 15-28", "Day 29-42")))

# Combine all time windows into one dataframe
all_species_counts <- bind_rows(
  pie_df %>% mutate(time_window = "Day 1"),
  pie_df_2_14 %>% mutate(time_window = "Day 2-14"),
  pie_df_15_28 %>% mutate(time_window = "Day 15-28"),
  pie_df_29_42 %>% mutate(time_window = "Day 29-42")
) %>%
  mutate(time_window = factor(time_window,
                              levels = c("Day 1", "Day 2-14",
                                         "Day 15-28", "Day 29-42")))

p_species_stacked <- ggplot(all_species_counts,
                            aes(x = factor(year),
                                y = n,
                                fill = species)) +
  geom_col(position = "stack",
           colour = "white",
           linewidth = 0.3) +
  facet_wrap(~ time_window, nrow = 1) +
  scale_fill_manual(values = pie_cols,
                    name = "Species") +
  scale_y_continuous(breaks = seq(0, 80, by = 5),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Species distribution across infection time points",
       x = "Year",
       y = "Number of isolates") +
  theme_poster() +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(),
    legend.text = element_text(size = 9,
                               face = "italic"),
    legend.title = element_text(size = 11,
                                face = "bold"),
    legend.key.size = unit(0.5, "cm"),
    strip.text = element_text(face = "bold",
                              size = 12))

p_species_stacked



#### PERMANOVA again
perm_df_first <- first_inf_swab %>%
  select(sample_id, year) %>%
  left_join(isolates_long, by="sample_id") %>%
  filter(!is.na(species)) %>%
  distinct(sample_id, year, species) %>%
  mutate(present=1) %>%
  pivot_wider(
    names_from=species,
    values_from=present,
    values_fill=0
  ) %>%
  arrange(sample_id)
p_species_distribution_counts





########################## Summary table for antibioitcs ##################
###########################################################################
###########################################################################

antibiotic_data <- enrol %>%
  clean_names() %>%
  mutate(
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0"))
  ) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)
  ) %>%
  select(year, patient_id, antibiotics_clean) %>%
  separate_rows(antibiotics_clean, sep = "\\s*\\+\\s*")

### counting them seperately 
antibiotic_summary <- antibiotic_data %>%
  group_by(year, antibiotics_clean) %>%
  summarise(n = n(), .groups = "drop")

### table
antibiotic_table <- antibiotic_summary %>%
  pivot_wider(
    names_from = year,
    values_from = n,
    values_fill = 0)

antibiotic_table <- antibiotic_table %>%
  bind_rows(
    summarise(
      antibiotic_table,
      antibiotics_clean = "Total",
      `2024` = sum(`2024`, na.rm = TRUE),
      `2025` = sum(`2025`, na.rm = TRUE)
    )
  )


antibiotic_table |> 
  gt() |> 
  tab_header(title = 'Prescribed Antibiotics') |>
  cols_label(antibiotics_clean = "Antibiotics") |>
  cols_width(
    everything() ~ px(100)
  ) |>
  tab_options(column_labels.padding = px(10)
  )



### pie chart
antibiotic_pie_df <- antibiotic_summary %>%
  group_by(year) %>%
  mutate(
    pct = 100 * n / sum(n)
  )

ggplot(antibiotic_pie_df, 
       aes(x = "", y = pct, fill = antibiotics_clean)) +
  geom_col(width = 1) +
  coord_polar(theta = "y") +
  facet_wrap(~year) +
  labs(
    title = "Antibiotic prescription by year",
    fill = "Antibiotic"
  ) +
  theme_void()

### Stacked bar plot? 

antibiotic_levels <- unique(antibiotic_summary$antibiotics_clean)
cols <- pals::alphabet()[1:length(antibiotic_levels)]
names(cols) <- antibiotic_levels

ggplot(antibiotic_summary,
       aes(x = factor(year), y = n, fill = antibiotics_clean)) +
  scale_fill_manual(values = cols) +
  geom_col() +
  labs(
    title = "Antibiotic prescription by year",
    x = "Year",
    y = "Number of prescriptions",
    fill = "Antibiotic"
  ) +
  theme_poster()

### extra bar plot

antibiotic_summary_complete <- antibiotic_summary %>%
  complete(year, antibiotics_clean, fill = list(n = 0))

p_antibiotics <- ggplot(antibiotic_summary_complete,
                        aes(x=antibiotics_clean,
                            y=n,
                            fill=factor(year))) +
  
  geom_col(position=position_dodge(width=0.8),
           width=0.8,
           colour="black") +
  
  geom_text(aes(label=n),
            position=position_dodge(width=0.7),
            vjust=-0.35,
            size=5,
            fontface="bold") +
  
  scale_fill_manual(values=c("2024"=oxford_light,
                             "2025"=oxford_mid),
                    name="Year") +
  
  scale_y_continuous(limits=c(0,35),
                     expand=expansion(mult=c(0,0.05))) +
  
  coord_cartesian(clip="off") +
  
  labs(title="Antibiotic pescription per year",
       x="Antibiotics",
       y="number of patients pescribed antibiotic") +
  
  theme_poster() +
  coord_flip()
print(p_antibiotics)


p_antibiotics <- ggplot(antibiotic_summary_complete,
                        aes(x = antibiotics_clean,
                            y = n,
                            fill = factor(year))) +
  
  geom_col(position = position_dodge(width = 0.8),
           width = 0.8,
           colour = "black") +
  
  geom_text(aes(label = ifelse(n > 0, n, "")),  # hide 0 labels
            position = position_dodge(width = 0.9),  # must match geom_col width
            hjust = -0.2,                            # use hjust not vjust after coord_flip
            size = 4,
            fontface = "bold") +
  
  scale_fill_manual(values = c("2024" = oxford_light,
                               "2025" = oxford_mid),
                    name = "Year") +
  
  scale_y_continuous(breaks = seq(0, 40, by = 5),
                     limits = c(0, 42),
                     expand = expansion(mult = c(0, 0))) +
  
  labs(title = "Antibiotic prescription per year", 
       x = "Antibiotic",                             
       y = "Number of patients prescribed antibiotic") +
  
  theme_poster() +
  theme(panel.grid.major.y = element_blank(), 
        panel.grid.major.x = element_line()) +
  
  coord_flip(clip = "off")


### Stats
antibiotic_test_data <- enrol %>%
  clean_names() %>%
  mutate(
    doen_date = parse_mixed_excel_date(doen),
    year = year(doen_date),
    patient_id = paste0("MOW", str_pad(as.integer(patient), 3, "left", "0"))
  ) %>%
  filter(year %in% c(2024, 2025)) %>%
  filter(
    (year == 2024 & doen_date >= cutoff_2024) |
      (year == 2025 & doen_date >= cutoff_2025)
  ) %>%
  select(year, patient_id, antibiotics_clean) %>%
  separate_rows(antibiotics_clean, sep = "\\s*\\+\\s*") %>%
  filter(!is.na(antibiotics_clean)) %>%
  distinct(year, patient_id, antibiotics_clean)

antibiotic_matrix <- table(
  antibiotic_test_data$year,
  antibiotic_test_data$antibiotics_clean)

fisher.test(antibiotic_matrix, simulate.p.value = TRUE)


abx_count <- antibiotic_test_data %>%
  group_by(year, patient_id) %>%
  summarise(n_abx = n(), .groups = "drop")
wilcox.test(n_abx ~ year, data = abx_count)


################################################################################################### METAGENOMICS #####################################
###########################################################################

metagenomics_file   <- "metagenomic_data.xlsx"
metagenomics <- read_excel(metagenomics_file) %>%
  clean_names()

mow021 <- read_excel("metagenomic_data.xlsx", sheet = "MOW021")
mow021_long <- mow021 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow230 <- read_excel("metagenomic_data.xlsx", sheet = "MOW230")
mow230_long <- mow230 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow212 <- read_excel("metagenomic_data.xlsx", sheet = "MOW212")
mow212_long <- mow212 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow225 <- read_excel("metagenomic_data.xlsx", sheet = "MOW225")
mow225_long <- mow225 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow248 <- read_excel("metagenomic_data.xlsx", sheet = "MOW248")
mow248_long <- mow248 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow047 <- read_excel("metagenomic_data.xlsx", sheet = "MOW047")
mow047_long <- mow047 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow051 <- read_excel("metagenomic_data.xlsx", sheet = "MOW051")
mow051_long <- mow051 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

mow061 <- read_excel("metagenomic_data.xlsx", sheet = "MOW061")
mow061_long <- mow061 %>%
  pivot_longer(
    cols = -Species,
    names_to = "swab",
    values_to = "abundance"
  )

####################################################################
###################.     Clean Graphs.     ########################

### Clean colour scheme
### creating a colour scheme
library(Polychrome)


mow021_clean <- mow021_clean %>%
  mutate(Species = as.character(Species))
mow230_clean <- mow230_clean %>%
  mutate(Species = as.character(Species))
mow047_clean <- mow047_clean %>%
  mutate(Species = as.character(Species))
mow212_clean <- mow212_clean %>%
  mutate(Species = as.character(Species))
mow051_clean <- mow051_clean %>%
  mutate(Species = as.character(Species))
mow225_clean <- mow225_clean %>%
  mutate(Species = as.character(Species))
mow061_clean <- mow061_clean %>%
  mutate(Species = as.character(Species))
mow248_clean <- mow248_clean %>%
  mutate(Species = as.character(Species))

all_species <- unique(c(
  mow230_clean$Species,
  mow021_clean$Species,
  mow047_clean$Species,
  mow212_clean$Species,
  mow051_clean$Species,
  mow225_clean$Species,
  mow061_clean$Species,
  mow248_clean$Species
))

all_species <- unique(all_species)
all_species <- setdiff(all_species, "Other")

cols <- createPalette(length(all_species), seedcolors = c("#000000"))
names(cols) <- all_species

cols["Other"] <- "grey70"

### MOW230

mow230_clean <- mow230_long %>%
  filter(swab %in% c("230A", "230B", "230D", "230E", "230F", "230I", "230L")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()


mow230_clean <- mow230_clean %>%
  mutate(
    swab_time = case_when(
      swab == "230A" ~ "Day 1",
      swab == "230B" ~ "Day 2–14",
      swab == "230D" ~ "Day 15–28",
      swab == "230E" ~ "Day 29–42",
      swab == "230F" ~ "Day 43–56",
      swab == "230I" ~ "Day 57–70",
      swab == "230L" ~ "Day 71-84",
      TRUE ~ swab   # fallback if something not mapped
    )
  )

mow230_clean <- mow230_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 1", "Day 2–14", "Day 15–28", "Day 29–42", "Day 43–56",
                 "Day 57–70", "Day 71-84")
    )
  )


MOW230_plot <- ggplot(mow230_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW230 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols) +
  theme_poster() +
  theme(
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)) +
  coord_flip()

### MOW021

mow021_clean <- mow021_long %>%
  filter(swab %in% c("021C", "021D", "021E", "021F", "021H", "021J", "021K", "021N")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow021_clean <- mow021_clean %>%
  mutate(
    swab_time = case_when(
      swab == "021C" ~ "Day 1",
      swab == "021D" ~ "Day 2–14",
      swab == "021E" ~ "Day 15–28",
      swab == "021F" ~ "Day 43–56",
      swab == "021H" ~ "Day 57-84",
      swab == "021J" ~ "Day 85-98",
      swab == "021K" ~ "Day 99-112",
      swab == "021N" ~ "Day 113-126",
      TRUE ~ swab))

mow021_clean <- mow021_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 1", "Day 2–14", "Day 15–28", "Day 43–56", "Day 57-84", 
                 "Day 85-98", "Day 99-112", "Day 113-126")))


MOW021_plot <- ggplot(mow021_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW021 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols, name = "Species") +
  theme_poster() +
  theme(
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14, face = "bold")) +
  coord_flip()


### MOW248

mow248_clean <- mow248_long %>%
  filter(swab %in% c("248A", "248B", "248D", "248F", "248H")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow248_clean <- mow248_clean %>%
  mutate(
    swab_time = case_when(
      swab == "248A" ~ "Day 1",
      swab == "248B" ~ "Day 2–14",
      swab == "248D" ~ "Day 15–28",
      swab == "248F" ~ "Day 29–42",
      swab == "248H" ~ "Day 43–56",
      TRUE ~ swab   # fallback if something not mapped
    )
  )

mow248_clean <- mow248_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 1", "Day 2–14", "Day 15–28", "Day 29–42", "Day 43–56")
    )
  )

MOW248_plot <- ggplot(mow248_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW248 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols, name = "Species") +
  theme_poster() +
  theme(
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14, face = "bold")) +
  coord_flip()

### MOW047

mow047_clean <- mow047_long %>%
  filter(swab %in% c("047B", "047C", "047E", "047F", "047H", "047J", "047K", "047M")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow047_clean <- mow047_clean %>%
  mutate(
    swab_time = case_when(
      swab == "047B" ~ "Day 2–14",
      swab == "047C" ~ "Day 29-42",
      swab == "047E" ~ "Day 43–56",
      swab == "047F" ~ "Day 57–70",
      swab == "047H" ~ "Day 71-84",
      swab == "047J" ~ "Day 85-98",
      swab == "047K" ~ "Day 99-112",
      swab == "047M" ~ "Day 113-126",
      TRUE ~ swab   # fallback if something not mapped
    )
  )

mow047_clean <- mow047_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 2–14", "Day 29-42", "Day 43–56",
                 "Day 57–70", "Day 71-84", "Day 85-98", "Day 99-112", "Day 113-126")
    )
  )


MOW047_plot <- ggplot(mow047_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW047 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols, name = "Species") +
  theme_poster() +
  theme(
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14, face = "bold")) +
  coord_flip()



### MOW212

mow212_clean <- mow212_long %>%
  filter(swab %in% c("212A", "212B", "212D", "212F")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow212_clean <- mow212_clean %>%
  mutate(
    swab_time = case_when(
      swab == "212A" ~ "Day 1",
      swab == "212B" ~ "Day 15-28",
      swab == "212D" ~ "Day 29-42",
      swab == "212F" ~ "Day 43–56",
      TRUE ~ swab   # fallback if something not mapped
    )
  )

mow212_clean <- mow212_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 1", "Day 15-28", "Day 29-42", "Day 43–56")
    )
  )

MOW212_plot <- ggplot(mow212_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW212 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols, name = "Species") +
  theme_poster() +
  theme(
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14, face = "bold")) +
  coord_flip()

### MOW051

mow051_clean <- mow051_long %>%
  filter(swab %in% c("051B", "051C", "051D", "051F", "051H")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow051_clean <- mow051_clean %>%
  mutate(
    swab_time = case_when(
      swab == "051B" ~ "Day 2–14",
      swab == "051C" ~ "Day 43-56",
      swab == "051D" ~ "Day 85-98",
      swab == "051F" ~ "Day 99-112",
      swab == "051H" ~ "Day 113-126",
      TRUE ~ swab))

mow051_clean <- mow051_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 2–14", "Day 43-56", "Day 85-98", "Day 99-112", 
                 "Day 113-126")
    )
  )

MOW051_plot <- ggplot(mow051_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW051 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols) +
  theme_poster() +
  theme(
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)) +
  coord_flip()



### MOW225
mow225_clean <- mow225_long %>%
  filter(swab %in% c("225C", "225D", "225F", "225H")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow225_clean <- mow225_clean %>%
  mutate(
    swab_time = case_when(
      swab == "225C" ~ "Day 2-14",
      swab == "225D" ~ "Day 15-28",
      swab == "225F" ~ "Day 29-42",
      swab == "225H" ~ "Day 43–56",
      TRUE ~ swab))

mow225_clean <- mow225_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 2-14", "Day 15-28", "Day 29-42", "Day 43–56")
    )
  )

MOW225_plot <- ggplot(mow225_clean,
                      aes(x = swab_time,
                          y = proportion,
                          fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW225 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols) +
  theme_poster() +
  theme(
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)) +
  coord_flip()



### MOW061
mow061_clean <- mow061_long %>%
  filter(swab %in% c("061A", "061B", "061C", "061E", "061F")) %>%
  group_by(swab) %>%
  mutate(
    proportion = abundance / sum(abundance),
    species_plot = if_else(proportion < 0.01, "Other", Species)
  ) %>%
  ungroup()

mow061_clean <- mow061_clean %>%
  mutate(
    swab_time = case_when(
      swab == "061A" ~ "Day 1",
      swab == "061B" ~ "Day 2-14",
      swab == "061C" ~ "Day 15-28",
      swab == "061E" ~ "Day 29-42",
      swab == "061F" ~ "Day 43–56",
      TRUE ~ swab))

mow061_clean <- mow061_clean %>%
  mutate(
    swab_time = factor(
      swab_time,
      levels = c("Day 1", "Day 2-14", "Day 15-28", "Day 29-42", "Day 43–56")
    )
  )

MOW061_plot <- 
  ggplot(mow061_clean,
         aes(x = swab_time,
             y = proportion,
             fill = species_plot)) +
  geom_col() +
  labs(title="Patient MOW061 Metagenomics",
       x="Swab number",
       y="Proportion of read counts") +
  scale_fill_manual(values = cols) +
  theme_poster() +
  theme(
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 10)) +
  coord_flip()






ggsave("species_plot_proper.pdf", plot = p_species_distribution_counts, width = 16, height = 12)
ggsave("species distribution stacked.pdf", plot = p_species_stacked, width = 16, height = 10)


#############################  ARG Heatmap ################################
###########################################################################


library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(grid)

df <- read_excel("updated_MOW_ARGs.xlsx", sheet = "de-duplicate_USE")

df <- df %>%
  mutate(
    swab_label = sub(".*MOW\\d+([A-Z]+)_ARGs\\.tsv", "\\1", Swab),
    swab_full  = paste0(Patient, "_", swab_label)
  )

# Reclassify ARGs by gene symbol
df <- df %>%
  rename(gene_symbol = Gene) %>%
  mutate(
    antibiotic_class = case_when(
      # Beta-lactamases
      str_detect(gene_symbol, regex("GES|OXA|PAO|CARB|TEM|CTX|VEB|PER|SHV|ADC", ignore_case = TRUE)) ~ "Beta-lactam",
      # Carbapenemases
      str_detect(gene_symbol, regex("NDM|VIM|IMP|KPC|DIM|BIC", ignore_case = TRUE)) ~ "Carbapenem",
      # Aminoglycosides
      str_detect(gene_symbol, regex("APH|AAC|ANT|AAD", ignore_case = TRUE)) ~ "Aminoglycoside",
      # Fluoroquinolones
      str_detect(gene_symbol, regex("CRP|QNR|AAC\\(6'\\)-Ib-cr|Gyr|Par", ignore_case = TRUE)) ~ "Fluoroquinolone",
      # Phenicols
      str_detect(gene_symbol, regex("CAT|CHL|CMR|CML", ignore_case = TRUE)) ~ "Phenicol",
      # Fosfomycin
      str_detect(gene_symbol, regex("FOSA", ignore_case = TRUE)) ~ "Fosfomycin",
      # Sulfonamides
      str_detect(gene_symbol, regex("SUL", ignore_case = TRUE)) ~ "Sulfonamide",
      # Tetracyclines
      str_detect(gene_symbol, regex("TET", ignore_case = TRUE)) ~ "Tetracycline",
      # Everything else — exclude from plot
      TRUE ~ NA_character_
    )
  ) %>%
  select(-Class)

# Build swab order and metadata from FULL df (before filtering)
swab_order <- df %>%
  select(swab_full, Patient, Year, swab_label) %>%
  distinct() %>%
  arrange(desc(Year), Patient, swab_label) %>%
  pull(swab_full)

swab_meta <- df %>%
  select(swab_full, Patient, Year) %>%
  distinct() %>%
  mutate(swab_full = factor(swab_full, levels = swab_order)) %>%
  arrange(swab_full)

# Filter to 8 classes, count, then expand to all swab x class combos
counts_raw <- df %>%
  filter(!is.na(antibiotic_class)) %>%
  group_by(swab_full, Patient, Year, antibiotic_class) %>%
  summarise(n_genes = n(), .groups = "drop") %>%
  rename(Class = antibiotic_class)

all_classes <- unique(counts_raw$Class)

counts <- swab_meta %>%
  select(swab_full, Patient, Year) %>%
  expand(nesting(swab_full, Patient, Year), Class = all_classes) %>%
  left_join(counts_raw, by = c("swab_full", "Patient", "Year", "Class")) %>%
  mutate(
    swab_full = factor(swab_full, levels = swab_order),
    n_genes   = ifelse(is.na(n_genes) | n_genes == 0, NA, n_genes)
  )

counts_raw %>%
  filter(Patient == "MOW051") %>%
  group_by(Year, Class) %>%
  summarise(total_hits = sum(n_genes), .groups = "drop") %>%
  arrange(Class)

counts_raw %>%
  group_by(Year, Class) %>%
  summarise(total_hits = sum(n_genes), .groups = "drop") %>%
  arrange(Year, Class)


last_2024_idx <- which(levels(factor(swab_meta$swab_full, levels = swab_order)) == "MOW021_A")

patient_mids <- swab_meta %>%
  mutate(idx = as.integer(swab_full)) %>%
  group_by(Patient) %>%
  summarise(mid = mean(idx), year = first(Year), .groups = "drop")

# Plot
n_classes <- length(unique(counts$Class))




p <- ggplot(counts, aes(x = Class, y = swab_full, fill = n_genes)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  
  scale_fill_gradientn(
    colours  = RColorBrewer::brewer.pal(9, "PuBu"),
    name     = "ARG hits",
    na.value = "grey70"
  ) +
  
  geom_hline(
    yintercept = last_2024_idx - 0.5,
    colour = "black", linewidth = 1.2
  ) +
  
  scale_y_discrete(limits = swab_order, position = "left") +
  
  labs(
    x     = "ARG Class",
    y     = "Swab"
  ) +
  
  theme_minimal(base_size = 10) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, size = 11, face = 'bold'),
    axis.text.y  = element_text(size = 9, face = 'bold'),
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14),  
    panel.grid   = element_blank(),
    plot.title   = element_text(face = "bold", size = 13, hjust = 0.5),
    legend.position = "right",
    legend.text  = element_text(size = 12),
    legend.title = element_text(size = 13, face = "bold"),
    legend.key.size = unit(1.4, "cm"),
    plot.margin = margin(10, 200, 10, 40)
  )

year_labels <- data.frame(
  x     = c(n_classes + 2.2, n_classes + 2.2),
  y     = c(last_2024_idx + 2, last_2024_idx - 2),
  label = c("2024", "2025"),
  colour = c("#2166ac", "#d6604d")
)



p <- p +
  coord_cartesian(clip = "off") +
  annotation_custom(
    textGrob("2025", gp = gpar(fontface = "bold", fontsize = 20, col = "#2166ac")),
    xmin = n_classes + 1.5, xmax = n_classes + 1.5,
    ymin = last_2024_idx / 2, ymax = last_2024_idx / 2
  ) +
  annotation_custom(
    textGrob("2024", gp = gpar(fontface = "bold", fontsize = 20, col = "#d6604d")),
    xmin = n_classes + 1.5, xmax = n_classes + 1.5,
    ymin = last_2024_idx + (nrow(swab_meta) - last_2024_idx) / 2,
    ymax = last_2024_idx + (nrow(swab_meta) - last_2024_idx) / 2
  )


counts_raw %>%
  group_by(Year, Class) %>%
  summarise(total_hits = sum(n_genes), .groups = "drop") %>%
  arrange(Year, Class)


# Save
ggsave(
  "ARG_heatmap_.png",
  plot   = p,
  width  = 18,
  height = 14,
  dpi    = 150,
  bg     = "white"
)

message("Saved: ARG_heatmap_.png")






