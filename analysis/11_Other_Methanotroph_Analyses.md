---
title: "Other_Methanotroph_Analyses" 
author: "Augustus Pendleton"
date: "30 June, 2026"
knitr: 
  opts_chunk: 
    fig.path: ../figures/11_Other_Methanotroph_Analyses/
editor_options: 
  chunk_output_type: console
---



# Goals of this document

# Load Data and Packages


::: {.cell layout-align="center"}

```{.r .cell-code}
pacman::p_load(phyloseq,vegan, readxl, patchwork, tidyverse)

source("code/R/plotting_aesthetics.R")

methanotrophs <- read_csv("data/09_Functional_Prediction/all_methanotrophs.csv")
```
:::


Some stats on frequency and amounts


::: {.cell layout-align="center"}

```{.r .cell-code}
methanotrophs %>%
  filter(OTU == "ASV_61") %>%
  filter (OTU == "ASV_61", Depth == "Bottom") %>%
  select(Abundance, Station_ID, Depth, Date, treatment) %>%
  count(Abundance > 0, treatment) %>%
  mutate(n / 30)
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 6 × 4
  `Abundance > 0` treatment      n `n/30`
  <lgl>           <chr>      <int>  <dbl>
1 FALSE           Circulator    25  0.833
2 FALSE           Control       14  0.467
3 FALSE           Windscreen     9  0.3  
4 TRUE            Circulator     5  0.167
5 TRUE            Control       16  0.533
6 TRUE            Windscreen    21  0.7  
```
:::

```{.r .cell-code}
methanotrophs %>%
  filter (OTU == "ASV_61", Depth == "Bottom") %>%
  select(Abundance, Station_ID, Depth, Date, treatment) %>%
  arrange(treatment, Date) %>% 
  group_by(Station_ID, treatment) %>%
  summarize(max(Abundance)) %>%
  ungroup() %>%
  group_by(treatment) %>%
  summarize(mean(`max(Abundance)`))
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 3 × 2
  treatment  `mean(\`max(Abundance)\`)`
  <chr>                           <dbl>
1 Circulator                     23899.
2 Control                       204070.
3 Windscreen                    297030.
```
:::

```{.r .cell-code}
p1 <- methanotrophs %>%
  filter (OTU == "ASV_61", Depth == "Bottom") %>%
  ggplot(aes(x = Date, y = Abundance, group = Station_ID, color = treatment, linetype = treatment)) + 
  geom_line() + 
  scale_y_log10(labels = scales::unit_format(unit = "K", scale = 1e-3), limits = c(10, 6e5), breaks = c(1e2, 1e3, 1e4, 1e5, 5e5)) + 
  labs(x = "Date", y = expression(ASV_61~mL^{-1})) +
            scale_linetype_manual(values = c(
              "Control" = "solid",
              "Windscreen" = "dashed",
              "Circulator" = "dotted")) +
            scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            scale_fill_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            theme_classic(base_size = 16) +
            geom_vline(xintercept = as.POSIXct(c("2023-06-20", "2023-08-17"), tz = "UTC"),
                       linetype = "dotted", color = "grey20", linewidth = 0.8) +
            theme(
              legend.position = "none",
              axis.text.x = element_text(angle = 0, hjust = 1, size = 18),
              axis.text.y = element_text(size = 18))

p2<- methanotrophs %>%
  filter (OTU != "ASV_61", Depth == "Bottom", Family == "Methylococcaceae") %>%
  group_by(Sample_ID, Station_ID, treatment, Date) %>%
  summarize(Abundance = sum(Abundance)) %>%
  ggplot(aes(x = Date, y = Abundance, group = Station_ID, color = treatment, linetype = treatment)) + 
  geom_line() + 
  scale_y_log10(labels = scales::unit_format(unit = "K", scale = 1e-3), limits = c(10, 6e5), breaks = c(1e2, 1e3, 1e4, 1e5, 5e5)) + 
  labs(x = "Date", y = expression(Other~Methylococcaceae~mL^{-1})) +
            scale_linetype_manual(values = c(
              "Control" = "solid",
              "Windscreen" = "dashed",
              "Circulator" = "dotted")) +
            scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            scale_fill_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            theme_classic(base_size = 16) +
            geom_vline(xintercept = as.POSIXct(c("2023-06-20", "2023-08-17"), tz = "UTC"),
                       linetype = "dotted", color = "grey20", linewidth = 0.8) +
            theme(
              legend.position = "none",
              axis.text.x = element_text(angle = 0, hjust = 1, size = 18),
              axis.text.y = element_text(size = 18))

p3 <- methanotrophs %>%
  filter (OTU != "ASV_61", Depth == "Bottom", Family == "Methylomonadaceae") %>%
  group_by(Sample_ID, Station_ID, treatment, Date) %>%
  summarize(Abundance = sum(Abundance)) %>%
  ggplot(aes(x = Date, y = Abundance, group = Station_ID, color = treatment, linetype = treatment)) + 
  geom_line() + 
  scale_y_log10(labels = scales::unit_format(unit = "K", scale = 1e-3), limits = c(10, 6e5), breaks = c(1e2, 1e3, 1e4, 1e5, 5e5)) + 
  labs(x = "Date", y = expression(Methylomonadaceae~mL^{-1})) +
            scale_linetype_manual(values = c(
              "Control" = "solid",
              "Windscreen" = "dashed",
              "Circulator" = "dotted")) +
            scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            scale_fill_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            theme_classic(base_size = 16) +
            geom_vline(xintercept = as.POSIXct(c("2023-06-20", "2023-08-17"), tz = "UTC"),
                       linetype = "dotted", color = "grey20", linewidth = 0.8) +
            theme(
              legend.position = "none",
              axis.text.x = element_text(angle = 0, hjust = 1, size = 18),
              axis.text.y = element_text(size = 18))

p1 + p2 + p3 +
  plot_layout(nrow = 1)
```

::: {.cell-output-display}
![](../figures/11_Other_Methanotroph_Analyses/Methanotroph_Supp_A-1.png){fig-align='center' width=4800}
:::
:::


# Reading in data


::: {.cell layout-align="center"}

```{.r .cell-code}
## Load & Format Data ####
raw_gas <- read_excel("data/11_Other_Methanotroph_Analyses/gas_data/r_ready_gases.xlsx")

clean_gas <- raw_gas %>%
  mutate(Date = as.Date(date),
         Depth = str_to_title(depth),
         ch4 = ifelse(ch4 < 0, 0, ch4),
         co2 = ifelse(co2 < 0, 0, co2),
         n2o = ifelse(n2o < 0, 0, n2o)) %>%
  select(Station_ID = pond, Depth, Date, ch4:pn2o)
```
:::


# Attaching gas data to methanotroph data


::: {.cell layout-align="center"}

```{.r .cell-code}
microbe_dates <- methanotrophs %>%
  select(Station_ID, Date) %>%
  unique()

gas_dates <- clean_gas %>%
  select(Station_ID, Date) %>%
  unique()

close_join_less <- microbe_dates %>%
  left_join(gas_dates,
            by = join_by(Station_ID, closest(Date <= Date))) %>%
  rename(Mic_Date = Date.x, Gas_less = Date.y)

close_join_greater <- microbe_dates %>%
  left_join(gas_dates,
            by = join_by(Station_ID, closest(Date >= Date)))%>%
  rename(Mic_Date = Date.x, Gas_more = Date.y)

all_join <- inner_join(close_join_less, close_join_greater)

eq_dates <- all_join %>%
  filter(Mic_Date == Gas_less | Mic_Date == Gas_more) %>%
  select(Mic_Date, Closest_Gas_Date = Gas_less) %>%
  unique()

decisions <- all_join %>%
  filter(!(Mic_Date == Gas_less | Mic_Date == Gas_more)) %>%
  mutate(ld = abs(Gas_less - Mic_Date),
         gd = abs(Gas_more - Mic_Date),
         Choice = case_when(ld == gd ~ "TIE",
                            ld < gd  ~ "Gas_less",
                            ld > gd ~ "Gas_more",
                            TRUE ~ "TEST"))

decisions %>%
  filter(Choice == "TEST")
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 0 × 7
# ℹ 7 variables: Station_ID <dbl>, Mic_Date <date>, Gas_less <date>,
#   Gas_more <date>, ld <drtn>, gd <drtn>, Choice <chr>
```
:::

```{.r .cell-code}
# Okay good

decisions %>%
  filter(Choice == "TIE")
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 0 × 7
# ℹ 7 variables: Station_ID <dbl>, Mic_Date <date>, Gas_less <date>,
#   Gas_more <date>, ld <drtn>, gd <drtn>, Choice <chr>
```
:::

```{.r .cell-code}
# Also simplifies things

decisions %>%
  mutate(Closest_Gas_Date = case_when(Choice == "Gas_less" ~ Gas_less, 
                                      TRUE ~Gas_more)) %>%
  select(Station_ID, Mic_Date, Closest_Gas_Date) %>%
  count(Mic_Date, Closest_Gas_Date)
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 8 × 3
  Mic_Date   Closest_Gas_Date     n
  <date>     <date>           <int>
1 2023-05-11 2023-05-12           9
2 2023-06-09 2023-06-13           9
3 2023-06-27 2023-06-28           9
4 2023-07-10 2023-07-11           9
5 2023-08-23 2023-08-21           9
6 2023-09-06 2023-09-05           9
7 2023-09-19 2023-09-18           9
8 2023-10-04 2023-10-02           9
```
:::

```{.r .cell-code}
# Okay, and the closest date isn't pond specific

gas_indices <- 
  decisions %>%
  mutate(Closest_Gas_Date = case_when(Choice == "Gas_less" ~ Gas_less, 
                                      TRUE ~Gas_more)) %>%
  select(Station_ID, Mic_Date, Closest_Gas_Date) %>%
  count(Mic_Date, Closest_Gas_Date) %>%
  select(-n) %>%
  rbind(eq_dates) %>%
  arrange(Mic_Date) %>%
  mutate(date_index = seq(1:n()))
  
gas_indexed <- clean_gas %>%
  left_join(gas_indices, by = c("Date" = "Closest_Gas_Date")) %>% 
  select(-Mic_Date, -Date) %>%
  filter(!is.na(date_index)) %>%
  group_by(Station_ID, Depth, date_index) %>%
  summarize(across(ch4:pn2o, .fns = mean))


methanotrophs %>%
  group_by(Station_ID, Date, Depth, treatment, avg_cells_per_ml) %>%
  summarize(sum_abund = sum(Abundance)) %>%
  mutate(perc = sum_abund / avg_cells_per_ml) %>% arrange(desc(perc))
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 180 × 7
# Groups:   Station_ID, Date, Depth, treatment [180]
   Station_ID Date       Depth   treatment  avg_cells_per_ml sum_abund   perc
        <dbl> <date>     <chr>   <chr>                 <dbl>     <dbl>  <dbl>
 1        210 2023-09-19 Bottom  Windscreen         6631372.    606799 0.0915
 2        215 2023-09-19 Surface Control            6542496.    528439 0.0808
 3        206 2023-09-19 Surface Windscreen         5799606.    463064 0.0798
 4        215 2023-09-19 Bottom  Control            6315231.    424152 0.0672
 5        210 2023-09-19 Surface Windscreen         6726706.    421361 0.0626
 6        206 2023-09-19 Bottom  Windscreen         5955318.    367342 0.0617
 7        215 2023-08-10 Bottom  Control           10339364.    603005 0.0583
 8        213 2023-09-19 Surface Control            6025640.    229636 0.0381
 9        215 2023-08-10 Surface Control           10228345.    362940 0.0355
10        213 2023-09-19 Bottom  Control            6236196.    221186 0.0355
# ℹ 170 more rows
```
:::

```{.r .cell-code}
meth_gas <- methanotrophs %>%
  group_by(Station_ID, Date, Depth, treatment) %>%
  summarize(sum_abund = sum(Abundance)) %>%
  ungroup() %>%
  left_join(gas_indices,
            by = c("Date" = "Mic_Date")) %>%
  left_join(gas_indexed)




meth_for_join <- meth_gas %>%
  select(Station_ID, Date, Depth, Methanotrophs = sum_abund)
```
:::


# Bringing in Sonde oxygen


::: {.cell layout-align="center"}

```{.r .cell-code}
sonde_raw <- read_csv("data/06_Organize_Metadata/NSF_mixing2023_Eureka_Compiled - Sheet1.csv")

sonde_raw %>%
  pull(date) %>% unique()
```

::: {.cell-output .cell-output-stdout}
```
 [1] "4/10/2023"  "4/21/2023"  "4/24/2023"  "5/1/2023"   "5/17/2023" 
 [6] "5/23/2023"  "5/30/2023"  "6/6/2023"   "6/13/2023"  "6/22/2023" 
[11] "6/29/2023"  "7/5/2023"   "2023-07-13" "2023-07-19" "2023-07-26"
[16] "2023-08-02" "8/10/2023"  "2023-08-16" "08/23/23"   "08/30/23"  
[21] "09/05/23"   "9/11/2023"  "09/27/23"  
```
:::

```{.r .cell-code}
check_dates <- sonde_raw %>%
  mutate(date_format = case_when(str_starts(date, "2023") ~ "ymd",
                                 str_ends(date, "2023") ~ "mdy",
                                 str_ends(date, "/23") ~ "mdy",
                                 TRUE ~ "ERROR")) %>%
  separate_wider_delim(time, delim = ":", names = c("Hour","Minute", "Second")) %>%
    mutate(Hour = case_when(`am/pm` == "PM"& as.numeric(Hour<=11) ~ as.character(as.numeric(Hour) + 12),
                            TRUE ~ Hour))

check_dates %>%
  filter(date_format == "ERROR")
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 0 × 20
# ℹ 20 variables: date <chr>, Hour <chr>, Minute <chr>, Second <chr>,
#   am/pm <chr>, temp_c <dbl>, do_perc <dbl>, do_mgl <dbl>, ph <dbl>,
#   cond <dbl>, orp <dbl>, turb <dbl>, chla <dbl>, nh4 <dbl>, no3 <dbl>,
#   par <dbl>, pond <dbl>, depth <chr>, notes <chr>, date_format <chr>
```
:::

```{.r .cell-code}
sonde_good_dates <- check_dates %>%
  mutate(Date = case_when(date_format == "ymd" ~ ymd(date),
                          date_format == "mdy" ~ mdy(date)),
         datetime_str = paste0(Date, " ", Hour,":",Minute,":",Second),
         datetime = parse_date_time(datetime_str, format("%Y-%m-%d %H:%M:%S")))



sonde_good_dates$date %>% unique() %>% length()
```

::: {.cell-output .cell-output-stdout}
```
[1] 23
```
:::

```{.r .cell-code}
sonde_good_dates$Date %>% unique() %>% length()
```

::: {.cell-output .cell-output-stdout}
```
[1] 23
```
:::

```{.r .cell-code}
sonde_good_dates %>% filter(is.na(datetime))
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 0 × 23
# ℹ 23 variables: date <chr>, Hour <chr>, Minute <chr>, Second <chr>,
#   am/pm <chr>, temp_c <dbl>, do_perc <dbl>, do_mgl <dbl>, ph <dbl>,
#   cond <dbl>, orp <dbl>, turb <dbl>, chla <dbl>, nh4 <dbl>, no3 <dbl>,
#   par <dbl>, pond <dbl>, depth <chr>, notes <chr>, date_format <chr>,
#   Date <date>, datetime_str <chr>, datetime <dttm>
```
:::

```{.r .cell-code}
sonde_good_dates %>%
  select(temp_c, do_perc, ph, pond, depth, Date, datetime) %>%
  filter(!is.na(depth)) %>%
  mutate(new_depth = as.numeric(depth)) %>% filter(is.na(new_depth))
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 1 × 8
  temp_c do_perc    ph  pond depth Date       datetime            new_depth
   <dbl>   <dbl> <dbl> <dbl> <chr> <date>     <dttm>                  <dbl>
1   23.3    23.4  7.14   213 1 .75 2023-07-13 2023-07-13 12:49:17        NA
```
:::

```{.r .cell-code}
sonde_good_depth <- sonde_good_dates %>%
  filter(!is.na(depth)) %>%
  mutate(depth = as.numeric(str_remove(depth, " ")),
         year_date = yday(Date)) %>%
  select(temp_c:depth, Date, datetime, year_date)

sonde_good_depth$Date %>% unique()
```

::: {.cell-output .cell-output-stdout}
```
 [1] "2023-04-10" "2023-04-21" "2023-04-24" "2023-05-01" "2023-05-17"
 [6] "2023-05-23" "2023-05-30" "2023-06-06" "2023-06-13" "2023-06-22"
[11] "2023-06-29" "2023-07-05" "2023-07-13" "2023-07-19" "2023-07-26"
[16] "2023-08-02" "2023-08-10" "2023-08-16" "2023-08-23" "2023-08-30"
[21] "2023-09-05" "2023-09-11" "2023-09-27"
```
:::

```{.r .cell-code}
deeps <- sonde_good_depth %>%
  group_by(pond, Date, year_date) %>%
  slice_max(n =3, order_by =  depth) %>%
  summarize(across(c(temp_c, do_mgl, ph, cond), .fns = ~mean(.x, na.rm = TRUE))) %>%
  ungroup() %>%
  mutate(Depth = "Bottom")


shallows <- sonde_good_depth %>%
  group_by(pond, Date, year_date) %>%
  slice_min(n =3, order_by =  depth) %>%
  summarize(across(c(temp_c, do_mgl, ph, cond), .fns = ~mean(.x, na.rm = TRUE))) %>%
  ungroup() %>%
  mutate(Depth = "Surface")

all_data <- rbind(deeps, shallows)

outs <- c(99:271)

inter_oxy_raw <- all_data %>%
  ungroup() %>%
  nest_by(pond, Depth) %>%
  mutate(interpolates_oxy = list(approx(data$year_date, y = data$do_mgl, xout = outs, method = "linear")),
         interpolates_temp = list(approx(data$year_date, y = data$temp_c, xout = outs, method = "linear")),
         interpolates_ph = list(approx(data$year_date, y = data$ph, xout = outs, method = "linear")),
         interpolates_cond = list(approx(data$year_date, y = data$cond, xout = outs, method = "linear")),
         ydays = list(interpolates_oxy$x),
         inter_oxy = list(interpolates_oxy$y),
         inter_temp = list(interpolates_temp$y),
         inter_ph = list(interpolates_ph$y),
         inter_cond = list(interpolates_cond$y)
         ) 

full_interoxy <- data.frame(Yday = unlist(inter_oxy_raw$ydays),
           Oxy = unlist(inter_oxy_raw$inter_oxy),
           Temp = unlist(inter_oxy_raw$inter_temp),
           PH = unlist(inter_oxy_raw$inter_ph),
           Cond = unlist(inter_oxy_raw$inter_cond),
           Station_ID = as.character(rep(inter_oxy_raw$pond, each = 173)),
           Depth = as.character(rep(inter_oxy_raw$Depth, each = 173)))






oxy_for_join <- full_interoxy %>%
  mutate(Date = strptime(paste("2023", Yday), format="%Y %j"),
         Date = as_date(Date),
         Station_ID = as.numeric(Station_ID)) %>%
  select(-Yday)
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
library(ggside)

meth_gas %>%
  left_join(oxy_for_join) %>%
  ggplot(aes(x = Oxy, y = ch4 )) + 
  geom_point(aes(color = sum_abund, size = sum_abund, shape = Depth)) + 
  scale_y_log10() + 
  guides(size = "none") + 
  scale_color_distiller(palette = "Spectral", labels = scales::unit_format(unit = "K", scale = 1e-3), breaks = c(1e5, 3e5,5e5)) +
  labs(color = "Methanotrophs", y = "Methane (uM)", x = "Dissolved Oxygen (mg/L)", fill = "Treatment") + 
  geom_xsidedensity(aes(fill = treatment), color = NA, alpha = 0.5, show.legend = FALSE) + 
  geom_ysidedensity(aes(fill = treatment), color = NA, alpha = 0.5, show.legend = TRUE) + 
  scale_fill_manual(values = mix_colors) +
  theme(ggside.axis.text = element_blank(),
        aspect.ratio = 1)
```

::: {.cell-output-display}
![](../figures/11_Other_Methanotroph_Analyses/Methanotroph_Supp_D-1.png){fig-align='center' width=1800}
:::
:::


# PERMANOVA

## Load Data


::: {.cell layout-align="center"}

```{.r .cell-code}
load("data/08_Count_Normalization/abs_physeq.RData")
```
:::



## Subset Methanotrophs

::: {.cell layout-align="center"}

```{.r .cell-code}
# Subset just methanotrophs
methanotroph_physeq <- 
  abs_physeq %>%
  subset_taxa(Family %in% c("Methylomonadaceae", "Methylococcaceae") | Genus == "Methylocystis") 

# inspect
methanotroph_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 183 taxa and 180 samples ]
sample_data() Sample Data:       [ 180 samples by 37 sample variables ]
tax_table()   Taxonomy Table:    [ 183 taxa by 9 taxonomic ranks ]
phy_tree()    Phylogenetic Tree: [ 183 tips and 182 internal nodes ]
```
:::
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
# Bray-Curtis Dissimiliarty
bc_dist <- phyloseq::distance(methanotroph_physeq, method = "bray", binary = FALSE)

adonis2(bc_dist ~ Date_Collected * treatment * Station_ID * Depth, 
        data = data.frame(sample_data(methanotroph_physeq)), 
        by = "terms")
```

::: {.cell-output .cell-output-stdout}
```
Permutation test for adonis under reduced model
Terms added sequentially (first to last)
Permutation: free
Number of permutations: 999

adonis2(formula = bc_dist ~ Date_Collected * treatment * Station_ID * Depth, data = data.frame(sample_data(methanotroph_physeq)), by = "terms")
                                 Df SumOfSqs      R2       F Pr(>F)    
Date_Collected                    1    4.797 0.07465 17.1295  0.001 ***
treatment                         2    5.038 0.07840  8.9950  0.001 ***
Station_ID                        6    5.206 0.08100  3.0978  0.001 ***
Depth                             1    0.791 0.01231  2.8249  0.002 ** 
Date_Collected:treatment          2    2.735 0.04257  4.8835  0.001 ***
Date_Collected:Station_ID         6    2.427 0.03776  1.4442  0.006 ** 
Date_Collected:Depth              1    0.456 0.00710  1.6285  0.049 *  
treatment:Depth                   2    0.343 0.00533  0.6117  0.980    
Station_ID:Depth                  6    0.820 0.01276  0.4881  1.000    
Date_Collected:treatment:Depth    2    0.367 0.00572  0.6560  0.956    
Date_Collected:Station_ID:Depth   6    0.952 0.01482  0.5667  1.000    
Residual                        144   40.329 0.62757                   
Total                           179   64.262 1.00000                   
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
:::
:::
