---
title: "Organize Metadata" 
author: "Augustus Pendleton"
date: "30 June, 2026"
knitr: 
  opts_chunk: 
    fig.path: ../figures/06_Organize_Metadata/
editor_options: 
  chunk_output_type: console
---


::: {.cell layout-align="center"}

```{.r .cell-code}
pacman::p_load(fun.gus, phyloseq, openxlsx, rLakeAnalyzer, tidyverse, install = FALSE)
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
load("data/05_Build_Tree/trim_tree_physeq.RData")

source("code/R/plotting_aesthetics.R")
```
:::


# Load and Join Data Sheet


::: {.cell layout-align="center"}

```{.r .cell-code}
compiled_schmidt_metadata <- read_csv("data/06_Organize_Metadata/compiled_schmidt_metadata.csv")

Freezer_Log <- read_csv("data/06_Organize_Metadata/Freezer_Log.csv")
```
:::


# Bring in flow


::: {.cell layout-align="center"}

```{.r .cell-code}
clean_flow_res <- read_csv("data/01_Flow_Cytometry/clean_attune_cellcounts.csv") %>%
  left_join(Freezer_Log) %>%
  select(avg_cells_per_ml, Deployment_ID) 
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
joined_metadata <- compiled_schmidt_metadata %>%
  mutate(Station_ID = as.character(Station_ID)) %>%
  left_join(clean_flow_res)

track_df <- trim_tree_physeq %>%
  sample_data() %>%
  data.frame() 


good_metadata <- track_df %>%
  left_join(joined_metadata, by = "DNA_ID")

good_metadata %>% 
  filter(is.na(Deployment_Time)) %>% 
  arrange(Date)
```

::: {.cell-output .cell-output-stdout}
```
 [1] DNA_ID              input               filtered           
 [4] denoisedF           denoisedR           merged             
 [7] nochim              perc_reads_retained Sample_ID          
[10] Date_Collected      Station_ID          Deployment_Time    
[13] Deployment_ID       treatment           Depth              
[16] Date                Time                DateTime           
[19] avg_cells_per_ml   
<0 rows> (or 0-length row.names)
```
:::

```{.r .cell-code}
rownames(good_metadata) <- good_metadata$DNA_ID
```
:::


Check read levels between treatments and depths


::: {.cell layout-align="center"}

```{.r .cell-code}
good_metadata %>%
  ggplot(aes(x = Depth, y = nochim)) + 
  geom_boxplot() +
  geom_jitter() + 
  scale_y_continuous(labels = scales::label_comma())
```

::: {.cell-output-display}
![](../figures/06_Organize_Metadata/reads-vs-sampletype-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
good_metadata %>%
  ggplot(aes(x = treatment, y = nochim)) + 
  geom_boxplot() + 
  geom_jitter() + 
  scale_y_continuous(labels = scales::label_comma())
```

::: {.cell-output-display}
![](../figures/06_Organize_Metadata/reads-vs-sampletype-2.png){fig-align='center' width=2100}
:::
:::


Interesting... windscreen ponds do seem like they have greater read depth, but are also quite a bit variable (have some of the lowest sequencing depths)

# Bringing in Holgersen data!


::: {.cell layout-align="center"}

```{.r .cell-code}
ponds <- data.frame(Station_ID = c("203","206","210",
                             "205","207","214",
                             "208","213","215"),
                    treatment = c("Windscreen","Windscreen","Windscreen",
                                  "Circulator","Circulator","Circulator",
                                  "Control","Control","Control"))

raw_temp <- read.xlsx("data/06_Organize_Metadata/all_tempdata_2023.xlsx")

long_temp <- raw_temp %>%
  pivot_longer(wtr_0.1:wtr_1.9, names_to = "Depth", values_to = "Temp") %>%
  mutate(Depth = as.numeric(str_remove(Depth, "wtr_")),
         datetime = as_datetime(datetime, format = "%m/%d/%Y %H:%S"),
         Hour = hour(datetime)) %>%
  rename(Station_ID = pond) %>%
  left_join(ponds)
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
small_meta <- good_metadata %>% 
  select(Sample_ID, Station_ID, DateTime, Depth)

small_temp <- long_temp %>%
  filter(Depth %in% c(0.1, 1.9)) %>%
  filter(!is.na(Temp)) %>%
  mutate(Depth = ifelse(Depth == .1, "Surface","Bottom")) %>%
  select(Station_ID, datetime, Depth, Temp)


close_joined <- left_join(small_meta,
          small_temp,
          by = join_by(Station_ID, Depth, closest(DateTime <= datetime)))


close_joined %>%
  mutate(time_diff = difftime(DateTime, datetime, units = "hours")) %>%
  arrange(time_diff) %>% 
  head()
```

::: {.cell-output .cell-output-stdout}
```
                    Sample_ID Station_ID            DateTime   Depth
1 AAI_EXP_20230823_205_FP_BW1        205 2023-08-23 09:03:00  Bottom
2 AAI_EXP_20230725_207_FP_SW1        207 2023-07-25 10:18:00 Surface
3 AAI_EXP_20230906_205_FP_BW1        205 2023-09-06 10:08:00  Bottom
4 AAI_EXP_20230511_208_FP_BW1        208 2023-05-11 09:58:00  Bottom
5 AAI_EXP_20230627_208_FP_SW1        208 2023-06-27 08:46:00 Surface
6 AAI_EXP_20230627_208_FP_BW1        208 2023-06-27 08:56:00  Bottom
             datetime   Temp         time_diff
1 2023-09-11 15:00:00 23.196 -461.950000 hours
2 2023-08-02 13:00:00 25.416 -194.700000 hours
3 2023-09-11 15:00:00 23.196 -124.866667 hours
4 2023-05-12 12:00:50 17.855  -26.047222 hours
5 2023-06-27 14:00:00 26.879   -5.233333 hours
6 2023-06-27 14:00:00 22.908   -5.066667 hours
```
:::

```{.r .cell-code}
close_joined <- left_join(small_meta,
          small_temp,
          by = join_by(Station_ID, Depth, closest(DateTime >= datetime)))


close_joined %>%
  mutate(time_diff = difftime(DateTime, datetime, units = "hours")) %>%
  arrange(desc(time_diff)) %>% 
  head()
```

::: {.cell-output .cell-output-stdout}
```
                    Sample_ID Station_ID            DateTime   Depth
1 AAI_EXP_20230906_205_FP_BW1        205 2023-09-06 10:08:00  Bottom
2 AAI_EXP_20230725_207_FP_SW1        207 2023-07-25 10:18:00 Surface
3 AAI_EXP_20230823_205_FP_BW1        205 2023-08-23 09:03:00  Bottom
4 AAI_EXP_20231004_203_FP_BW1        203 2023-10-04 10:41:00  Bottom
5 AAI_EXP_20231004_203_FP_SW1        203 2023-10-04 10:40:00 Surface
6 AAI_EXP_20231004_205_FP_SW1        205 2023-10-04 10:33:00 Surface
             datetime   Temp        time_diff
1 2023-08-21 07:00:50 22.429 387.119444 hours
2 2023-07-18 14:00:10 33.430 164.297222 hours
3 2023-08-21 07:00:50 22.429  50.036111 hours
4 2023-10-04 07:00:30 17.950   3.675000 hours
5 2023-10-04 07:00:30 19.472   3.658333 hours
6 2023-10-04 07:00:30 19.187   3.541667 hours
```
:::

```{.r .cell-code}
# Mostly good, with the exception of those three samples. We'll set a limit for those.
# Same problem, regardless of upper or lower closest

good_temp_for_join <- close_joined %>%
  mutate(time_diff = difftime(DateTime, datetime, units = "hours")) %>%
  mutate(temperature = case_when(time_diff > 50 ~ NA,
                          TRUE ~ Temp)) %>%
  select(Sample_ID, temperature)

good_metadata_temp <- left_join(good_metadata, good_temp_for_join)
```
:::


## Calculate density gradient


::: {.cell layout-align="center"}

```{.r .cell-code}
hourly_temp <- long_temp %>%
  mutate(Date = date(datetime)) %>%
  group_by(Station_ID, Depth, Date, treatment, Hour) %>%
  summarize(Avg_Time = mean(datetime),
            Avg_Temp = mean(Temp)) %>% 
  ungroup()

surfaces <- hourly_temp %>%
  group_by(Station_ID, Avg_Time) %>%
  slice_min(Depth) %>%
  select(Station_ID, treatment, Avg_Time, surface_temp = Avg_Temp)


bottoms <- hourly_temp %>%
  group_by(Station_ID, Avg_Time) %>%
  slice_max(Depth) %>%
  select(Station_ID, treatment, Avg_Time, bottom_temp = Avg_Temp)

dens_grads <- 
  inner_join(surfaces, bottoms) %>%
  mutate(density_gradient = (water.density(bottom_temp) -  water.density(surface_temp)) / 1.8) %>%
  ungroup()

daily_dens <- dens_grads %>% 
  mutate(Date = date(Avg_Time)) %>%
  group_by(Station_ID, Date) %>%
  summarize(avg_density_grad = mean(density_gradient, na.rm = TRUE),
            mixed = avg_density_grad < 0.287) %>%
  ungroup()

good_metadata_temp_dens <- good_metadata_temp %>%
  left_join(daily_dens)

write_csv(daily_dens, file = "data/15_Gas_Correlation/daily_dens.csv")
```
:::



## Working with oxygen data


::: {.cell layout-align="center"}

```{.r .cell-code}
raw_oxy <- read_csv("data/06_Organize_Metadata/holgerson_do.csv")

clean_oxy <- 
  raw_oxy %>% 
  mutate(Date = ymd_hms(datetime)) %>% 
  select(-datetime) %>%
  filter(pond != 211)

write_csv(clean_oxy, file = "data/15_Gas_Correlation/clean_oxy.csv")
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
small_oxy <- 
  clean_oxy %>%
  mutate(perc_oxy = do_perc,
         Station_ID = as.character(pond), 
         Depth = ifelse(depth == "s", "Surface", "Bottom")) %>%
  filter(!is.na(perc_oxy),
         !is.na(Date)) %>%
  select(Station_ID, Depth, perc_oxy, Date)

close_joined_oxy <- left_join(small_meta,
          small_oxy,
          by = join_by(Station_ID, Depth, closest(DateTime >= Date))) %>%
  left_join(small_oxy,
          by = join_by(Station_ID, Depth, closest(DateTime <= Date))) %>%
  mutate(diff_greater = abs(difftime(DateTime, Date.x, units = "hours")),
         diff_minus = abs(difftime(DateTime, Date.y, units = "hours")),
         diff_greater = ifelse(is.na(diff_greater), Inf, diff_greater),
         diff_minus = ifelse(is.na(diff_minus), Inf, diff_minus),
         pref_greater = !is.na(perc_oxy.x) & (diff_greater < diff_minus),
         pref_minus = !is.na(perc_oxy.y) & (diff_greater > diff_minus),
         perc_oxy = case_when(pref_greater ~ perc_oxy.x,
                              pref_minus ~ perc_oxy.y,
                              TRUE ~ NA))
  

close_joined_oxy %>%
  arrange(desc(diff_greater)) %>% 
  head(20)
```

::: {.cell-output .cell-output-stdout}
```
                     Sample_ID Station_ID            DateTime   Depth
1  AAI_EXP_20230511_213_FP_BW1        213 2023-05-11 10:09:00  Bottom
2  AAI_EXP_20230511_214_FP_BW1        214 2023-05-11 10:23:00  Bottom
3  AAI_EXP_20230511_207_FP_BW1        207 2023-05-11 10:16:00  Bottom
4  AAI_EXP_20230511_215_FP_BW1        215 2023-05-11 10:32:00  Bottom
5  AAI_EXP_20230511_208_FP_BW1        208 2023-05-11 09:58:00  Bottom
6  AAI_EXP_20230511_203_FP_BW1        203 2023-05-11 11:03:00  Bottom
7  AAI_EXP_20230511_206_FP_BW1        206 2023-05-11 10:43:00  Bottom
8  AAI_EXP_20230511_210_FP_BW1        210 2023-05-11 09:49:00  Bottom
9  AAI_EXP_20231004_205_FP_SW1        205 2023-10-04 10:33:00 Surface
10 AAI_EXP_20230919_205_FP_SW1        205 2023-09-19 10:36:00 Surface
11 AAI_EXP_20230906_205_FP_SW1        205 2023-09-06 10:07:00 Surface
12 AAI_EXP_20230823_205_FP_SW1        205 2023-08-23 09:06:00 Surface
13 AAI_EXP_20230810_205_FP_SW1        205 2023-08-10 12:03:00 Surface
14 AAI_EXP_20230725_205_FP_SW1        205 2023-07-25 10:29:00 Surface
15 AAI_EXP_20230710_205_FP_SW1        205 2023-07-10 11:12:00 Surface
16 AAI_EXP_20230627_205_FP_SW1        205 2023-06-27 10:05:00 Surface
17 AAI_EXP_20230609_205_FP_BW1        205 2023-06-09 13:15:00  Bottom
18 AAI_EXP_20230511_203_FP_SW1        203 2023-05-11 10:58:00 Surface
19 AAI_EXP_20230511_205_FP_BW1        205 2023-05-11 10:51:00  Bottom
20 AAI_EXP_20230511_205_FP_SW1        205 2023-05-11 10:49:00 Surface
   perc_oxy.x              Date.x perc_oxy.y              Date.y diff_greater
1          NA                <NA>   0.953956 2023-05-11 16:07:00          Inf
2          NA                <NA> 108.291944 2023-05-11 16:03:00          Inf
3          NA                <NA>   6.134807 2023-05-11 16:10:00          Inf
4          NA                <NA>  15.048919 2023-05-11 16:07:00          Inf
5          NA                <NA>  61.560082 2023-05-11 16:02:00          Inf
6          NA                <NA>  54.344184 2023-05-11 16:06:00          Inf
7          NA                <NA> 109.954682 2023-05-11 16:07:00          Inf
8          NA                <NA> 138.149932 2023-05-11 16:07:00          Inf
9    117.4410 2023-06-14 03:57:00         NA                <NA>  2694.600000
10   117.4410 2023-06-14 03:57:00         NA                <NA>  2334.650000
11   117.4410 2023-06-14 03:57:00         NA                <NA>  2022.166667
12   117.4410 2023-06-14 03:57:00         NA                <NA>  1685.150000
13   117.4410 2023-06-14 03:57:00         NA                <NA>  1376.100000
14   117.4410 2023-06-14 03:57:00         NA                <NA>   990.533333
15   117.4410 2023-06-14 03:57:00         NA                <NA>   631.250000
16   117.4410 2023-06-14 03:57:00         NA                <NA>   318.133333
17   135.3991 2023-05-29 03:53:00 112.628132 2023-06-14 16:04:00   273.366667
18   118.0339 2023-05-11 03:56:00 131.466311 2023-05-11 16:02:00     7.033333
19   121.9065 2023-05-11 03:57:00 127.467580 2023-05-11 16:03:00     6.900000
20   121.9065 2023-05-11 03:57:00 127.467580 2023-05-11 16:03:00     6.866667
   diff_minus pref_greater pref_minus   perc_oxy
1    5.966667        FALSE       TRUE   0.953956
2    5.666667        FALSE       TRUE 108.291944
3    5.900000        FALSE       TRUE   6.134807
4    5.583333        FALSE       TRUE  15.048919
5    6.066667        FALSE       TRUE  61.560082
6    5.050000        FALSE       TRUE  54.344184
7    5.400000        FALSE       TRUE 109.954682
8    6.300000        FALSE       TRUE 138.149932
9         Inf         TRUE      FALSE 117.441010
10        Inf         TRUE      FALSE 117.441010
11        Inf         TRUE      FALSE 117.441010
12        Inf         TRUE      FALSE 117.441010
13        Inf         TRUE      FALSE 117.441010
14        Inf         TRUE      FALSE 117.441010
15        Inf         TRUE      FALSE 117.441010
16        Inf         TRUE      FALSE 117.441010
17 122.816667        FALSE       TRUE 112.628132
18   5.066667        FALSE       TRUE 131.466311
19   5.200000        FALSE       TRUE 127.467580
20   5.233333        FALSE       TRUE 127.467580
```
:::

```{.r .cell-code}
close_joined_oxy %>%
  arrange(desc(diff_minus)) %>% 
  head(20)
```

::: {.cell-output .cell-output-stdout}
```
                     Sample_ID Station_ID            DateTime   Depth
1  AAI_EXP_20230627_205_FP_SW1        205 2023-06-27 10:05:00 Surface
2  AAI_EXP_20230725_205_FP_SW1        205 2023-07-25 10:29:00 Surface
3  AAI_EXP_20230823_205_FP_SW1        205 2023-08-23 09:06:00 Surface
4  AAI_EXP_20230710_205_FP_SW1        205 2023-07-10 11:12:00 Surface
5  AAI_EXP_20230810_205_FP_SW1        205 2023-08-10 12:03:00 Surface
6  AAI_EXP_20230906_205_FP_SW1        205 2023-09-06 10:07:00 Surface
7  AAI_EXP_20231004_205_FP_SW1        205 2023-10-04 10:33:00 Surface
8  AAI_EXP_20230919_205_FP_SW1        205 2023-09-19 10:36:00 Surface
9  AAI_EXP_20230609_205_FP_BW1        205 2023-06-09 13:15:00  Bottom
10 AAI_EXP_20230627_210_FP_SW1        210 2023-06-27 08:33:00 Surface
11 AAI_EXP_20230627_210_FP_BW1        210 2023-06-27 08:36:00  Bottom
12 AAI_EXP_20230627_208_FP_SW1        208 2023-06-27 08:46:00 Surface
13 AAI_EXP_20230627_208_FP_BW1        208 2023-06-27 08:56:00  Bottom
14 AAI_EXP_20230627_213_FP_BW1        213 2023-06-27 09:12:00  Bottom
15 AAI_EXP_20230627_213_FP_SW1        213 2023-06-27 09:13:00 Surface
16 AAI_EXP_20230627_215_FP_BW1        215 2023-06-27 09:20:00  Bottom
17 AAI_EXP_20230627_214_FP_BW1        214 2023-06-27 09:20:00  Bottom
18 AAI_EXP_20230627_215_FP_SW1        215 2023-06-27 09:23:00 Surface
19 AAI_EXP_20230627_214_FP_SW1        214 2023-06-27 09:23:00 Surface
20 AAI_EXP_20230627_207_FP_BW1        207 2023-06-27 09:48:00  Bottom
   perc_oxy.x              Date.x perc_oxy.y              Date.y diff_greater
1  117.441010 2023-06-14 03:57:00         NA                <NA>   318.133333
2  117.441010 2023-06-14 03:57:00         NA                <NA>   990.533333
3  117.441010 2023-06-14 03:57:00         NA                <NA>  1685.150000
4  117.441010 2023-06-14 03:57:00         NA                <NA>   631.250000
5  117.441010 2023-06-14 03:57:00         NA                <NA>  1376.100000
6  117.441010 2023-06-14 03:57:00         NA                <NA>  2022.166667
7  117.441010 2023-06-14 03:57:00         NA                <NA>  2694.600000
8  117.441010 2023-06-14 03:57:00         NA                <NA>  2334.650000
9  135.399132 2023-05-29 03:53:00 112.628132 2023-06-14 16:04:00   273.366667
10  99.581327 2023-06-27 03:51:00 101.091392 2023-06-27 19:02:00     4.700000
11   1.028592 2023-06-27 03:52:00   1.479234 2023-06-27 19:01:00     4.733333
12 116.845187 2023-06-27 03:52:00 103.915470 2023-06-27 19:03:00     4.900000
13   0.366686 2023-06-27 03:51:00   2.638859 2023-06-27 19:09:00     5.083333
14   0.021238 2023-06-27 03:59:00   0.074309 2023-06-27 19:06:00     5.216667
15 117.436338 2023-06-27 03:58:00 123.583453 2023-06-27 19:01:00     5.250000
16   0.393546 2023-06-27 03:50:00   0.992744 2023-06-27 19:07:00     5.500000
17   0.000000 2023-06-27 03:59:00   0.437291 2023-06-27 19:07:00     5.350000
18  99.496072 2023-06-27 03:50:00 113.900974 2023-06-27 19:08:00     5.550000
19 105.426452 2023-06-27 03:58:00 102.006709 2023-06-27 19:07:00     5.416667
20   0.572096 2023-06-27 03:52:00   0.582409 2023-06-27 19:06:00     5.933333
   diff_minus pref_greater pref_minus   perc_oxy
1         Inf         TRUE      FALSE 117.441010
2         Inf         TRUE      FALSE 117.441010
3         Inf         TRUE      FALSE 117.441010
4         Inf         TRUE      FALSE 117.441010
5         Inf         TRUE      FALSE 117.441010
6         Inf         TRUE      FALSE 117.441010
7         Inf         TRUE      FALSE 117.441010
8         Inf         TRUE      FALSE 117.441010
9  122.816667        FALSE       TRUE 112.628132
10  10.483333         TRUE      FALSE  99.581327
11  10.416667         TRUE      FALSE   1.028592
12  10.283333         TRUE      FALSE 116.845187
13  10.216667         TRUE      FALSE   0.366686
14   9.900000         TRUE      FALSE   0.021238
15   9.800000         TRUE      FALSE 117.436338
16   9.783333         TRUE      FALSE   0.393546
17   9.783333         TRUE      FALSE   0.000000
18   9.750000         TRUE      FALSE  99.496072
19   9.733333         TRUE      FALSE 105.426452
20   9.300000         TRUE      FALSE   0.572096
```
:::

```{.r .cell-code}
# Okay that is pretty good. Let's make sure we don't ahve over 100 hour differences.

good_oxy_for_join <- close_joined_oxy %>%
  filter(diff_greater < 100 & diff_minus < 100) %>%
  select(Sample_ID, perc_oxy)


nrow(good_oxy_for_join) # We do lose some data
```

::: {.cell-output .cell-output-stdout}
```
[1] 163
```
:::

```{.r .cell-code}
good_metadata_temp_oxy <- left_join(good_metadata_temp_dens, good_oxy_for_join)
```
:::



## Now working with sonde data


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
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
sonde_good_depth %>% pull(depth) %>% unique()
```

::: {.cell-output .cell-output-stdout}
```
 [1] 0.25 0.50 0.75 1.00 1.25 1.50 1.75 2.00 2.25 2.20 2.10 1.90 1.60 1.70 1.77
[16] 1.80 0.00 0.10 1.85 1.65 1.30 1.28 1.52 1.95
```
:::

```{.r .cell-code}
bottoms <- sonde_good_depth %>%
  group_by(pond, Date) %>%
  slice_max(depth) %>% 
  ungroup() %>%
  mutate(Depth = "Bottom")

count(bottoms, depth)
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 14 × 2
   depth     n
   <dbl> <int>
 1  1.5      7
 2  1.6     18
 3  1.65     7
 4  1.7     14
 5  1.75   121
 6  1.77     1
 7  1.8      7
 8  1.85    13
 9  1.9      8
10  1.95     1
11  2       27
12  2.1      2
13  2.2      2
14  2.25     3
```
:::

```{.r .cell-code}
tops <- sonde_good_depth %>%
  group_by(pond, Date) %>%
  slice_min(depth) %>% 
  ungroup() %>%
  mutate(Depth = "Surface")

count(tops, depth)
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 3 × 2
  depth     n
  <dbl> <int>
1  0        9
2  0.25   221
3  0.5      3
```
:::

```{.r .cell-code}
small_sonde <- rbind(tops, bottoms) %>%
  rename(sonde_temp = temp_c, 
         sonde_perc_oxy = do_perc) %>%
  mutate(Station_ID = as.character(pond)) %>%
  select(sonde_temp:Station_ID, datetime, Depth)


close_joined_sonde <- left_join(small_meta,
          small_sonde,
          by = join_by(Station_ID, Depth, closest(DateTime >= datetime))) %>%
  left_join(small_sonde,
          by = join_by(Station_ID, Depth, closest(DateTime <= datetime))) %>%
  mutate(diff_greater = abs(difftime(DateTime, datetime.x, units = "days")),
         diff_minus = abs(difftime(DateTime, datetime.y, units = "days")),
         diff_greater = ifelse(is.na(diff_greater), Inf, diff_greater),
         diff_minus = ifelse(is.na(diff_minus), Inf, diff_minus),
         pref = case_when(is.na(orp.x) & is.na(orp.y) & (diff_greater < diff_minus) ~ "lose_lose_greater",
                          is.na(orp.x) & is.na(orp.y) & (diff_greater > diff_minus) ~ "lose_lose_minus",
                          !is.na(orp.x) & (diff_greater < diff_minus) ~ "greater",
                          !is.na(orp.y) & (diff_greater > diff_minus) ~ "minus",
                          is.na(orp.x) ~ "minus_replace",
                          is.na(orp.y) ~ "greater_replace"))
close_joined_sonde %>%
  ggplot(aes(x = diff_greater, y = diff_minus)) + 
  geom_point() + 
  facet_wrap(~pref)
```

::: {.cell-output-display}
![](../figures/06_Organize_Metadata/joining-sonde-to-metadata-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
# I don't think we should keep stuff that's more than six days
# (so that the sonde measurement is for sure closer to that sample than to another sample)


clean_sonde_for_join <- 
  close_joined_sonde %>%
  mutate(keep = case_when(pref %in% c("greater","greater_replace", "lose_lose_greater") ~ "\\.x",
                          pref %in% c("minus","minus_replace","lose_lose_minus") ~ "\\.y")) %>%
  rename(diff.x = diff_greater,
         diff.y = diff_minus) %>%
  pivot_longer(cols = c(ends_with(".x"), ends_with(".y")), names_to = "Variable", values_to = "Measurement",
               values_transform = as.character) %>%
  filter(str_detect(Variable, keep)) %>%
  mutate(Variable = str_remove(Variable, "\\.y|\\.x")) %>% 
  pivot_wider(names_from = Variable, values_from = Measurement) %>%
  select(Sample_ID, sonde_temp:par, diff) %>%
  mutate(across(sonde_temp:diff, as.numeric)) %>%
  filter(diff <= 6) %>%
  select(-diff)


nrow(clean_sonde_for_join)
```

::: {.cell-output .cell-output-stdout}
```
[1] 126
```
:::

```{.r .cell-code}
clean_sonde_for_join %>%
  summarize(across(sonde_temp:par, \(x)sum(is.na(x))))
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 1 × 11
  sonde_temp sonde_perc_oxy do_mgl    ph  cond   orp  turb  chla   nh4   no3
       <int>          <int>  <int> <int> <int> <int> <int> <int> <int> <int>
1          0              0     36     0     0    36    36    36    36    36
# ℹ 1 more variable: par <int>
```
:::

```{.r .cell-code}
good_metadata_temp_oxy_sonde <- left_join(good_metadata_temp_oxy, clean_sonde_for_join)

rownames(good_metadata_temp_oxy_sonde) <- good_metadata_temp_oxy_sonde$DNA_ID
```
:::


Okay, we did pretty good! We have sonde measurements within six days of 126 of our samples. 36 of those days we lack some of the water chemistry. Still, it's a start. 


# Bring metadata back into phyloseq



::: {.cell layout-align="center"}

```{.r .cell-code}
meta_physeq <- trim_tree_physeq

sample_data(meta_physeq) <- good_metadata_temp_oxy_sonde

save(meta_physeq, file =  "data/06_Organize_Metadata/meta_physeq.RData")
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
devtools::session_info()
```

::: {.cell-output .cell-output-stdout}
```
─ Session info ───────────────────────────────────────────────────────────────
 setting  value
 version  R version 4.3.3 (2024-02-29)
 os       Rocky Linux 9.5 (Blue Onyx)
 system   x86_64, linux-gnu
 ui       X11
 language (EN)
 collate  en_US.UTF-8
 ctype    en_US.UTF-8
 tz       America/New_York
 date     2026-06-30
 pandoc   3.1.1 @ /usr/lib/rstudio-server/bin/quarto/bin/tools/ (via rmarkdown)

─ Packages ───────────────────────────────────────────────────────────────────
 ! package          * version    date (UTC) lib source
 P abind              1.4-8      2024-09-12 [?] CRAN (R 4.3.2)
 P ade4               1.7-22     2023-02-06 [?] CRAN (R 4.3.2)
   ape                5.8-1      2024-12-16 [1] CRAN (R 4.3.2)
 P Biobase            2.62.0     2023-10-24 [?] Bioconductor
   BiocGenerics       0.48.1     2023-11-01 [1] Bioconductor
 P BiocManager        1.30.25    2024-08-28 [?] CRAN (R 4.3.2)
 P biomformat         1.30.0     2023-10-24 [?] Bioconductor
 P Biostrings         2.70.3     2024-03-13 [?] Bioconduc~
 P bit                4.5.0.1    2024-12-03 [?] CRAN (R 4.3.2)
 P bit64              4.6.0-1    2025-01-16 [?] CRAN (R 4.3.2)
   bitops             1.0-9      2024-10-03 [1] CRAN (R 4.3.2)
 P cachem             1.1.0      2024-05-16 [?] CRAN (R 4.3.2)
 P cli                3.6.3      2024-06-21 [?] CRAN (R 4.3.2)
 P cluster            2.1.6      2023-12-01 [?] CRAN (R 4.3.3)
 P codetools          0.2-19     2023-02-01 [?] CRAN (R 4.3.3)
   colorspace         2.1-1      2024-07-26 [1] CRAN (R 4.3.2)
   crayon             1.5.3      2024-06-20 [1] CRAN (R 4.3.2)
   data.table         1.16.4     2024-12-06 [1] CRAN (R 4.3.2)
 P devtools           2.4.5      2022-10-11 [?] CRAN (R 4.3.2)
   digest             0.6.37     2024-08-19 [1] CRAN (R 4.3.2)
 P dplyr            * 1.1.4      2023-11-17 [?] CRAN (R 4.3.2)
 P ellipsis           0.3.2      2021-04-29 [?] CRAN (R 4.3.2)
   evaluate           1.0.3      2025-01-10 [1] CRAN (R 4.3.2)
 P extraDistr         1.10.0     2023-11-30 [?] CRAN (R 4.3.2)
   farver             2.1.2      2024-05-13 [1] CRAN (R 4.3.2)
   fastmap            1.2.0      2024-05-15 [1] CRAN (R 4.3.2)
 P forcats          * 1.0.0      2023-01-29 [?] CRAN (R 4.3.2)
 P foreach            1.5.2      2022-02-02 [?] CRAN (R 4.3.2)
   fs                 1.6.5      2024-10-30 [1] CRAN (R 4.3.2)
 P fun.gus          * 0.5.1      2025-05-16 [?] Github (MarschmiLab/fun.gus@ad8bd98)
 P furrr              0.3.1      2022-08-15 [?] CRAN (R 4.3.2)
   future             1.69.0     2026-01-16 [1] CRAN (R 4.3.3)
   generics           0.1.3      2022-07-05 [1] CRAN (R 4.3.2)
 P GenomeInfoDb       1.38.8     2024-03-15 [?] Bioconduc~
   GenomeInfoDbData   1.2.11     2025-01-21 [1] Bioconductor
 P ggplot2          * 4.0.2      2026-02-03 [?] CRAN (R 4.3.3)
   globals            0.19.0     2026-02-02 [1] CRAN (R 4.3.3)
   glue               1.8.0      2024-09-30 [1] CRAN (R 4.3.2)
 P gtable             0.3.6      2024-10-25 [?] CRAN (R 4.3.2)
 P hillR              0.5.2      2023-08-19 [?] CRAN (R 4.3.2)
 P hms                1.1.3      2023-03-21 [?] CRAN (R 4.3.2)
 P htmltools          0.5.8.1    2024-04-04 [?] CRAN (R 4.3.2)
 P htmlwidgets        1.6.4      2023-12-06 [?] CRAN (R 4.3.2)
 P httpuv             1.6.15     2024-03-26 [?] CRAN (R 4.3.2)
 P igraph             2.1.3      2025-01-07 [?] CRAN (R 4.3.2)
 P IRanges            2.36.0     2023-10-24 [?] Bioconductor
   iterators          1.0.14     2022-02-05 [1] CRAN (R 4.3.2)
   jsonlite           1.8.9      2024-09-20 [1] CRAN (R 4.3.2)
 P knitr              1.49       2024-11-08 [?] CRAN (R 4.3.2)
   labeling           0.4.3      2023-08-29 [1] CRAN (R 4.3.2)
 P later              1.4.1      2024-11-27 [?] CRAN (R 4.3.2)
 P lattice            0.22-5     2023-10-24 [?] CRAN (R 4.3.3)
 P lifecycle          1.0.4      2023-11-07 [?] CRAN (R 4.3.2)
 P listenv            0.9.1      2024-01-29 [?] CRAN (R 4.3.2)
 P lubridate        * 1.9.4      2024-12-08 [?] CRAN (R 4.3.2)
   magrittr           2.0.3      2022-03-30 [1] CRAN (R 4.3.2)
 P MASS               7.3-60.0.1 2024-01-13 [?] CRAN (R 4.3.3)
 P Matrix             1.6-5      2024-01-11 [?] CRAN (R 4.3.3)
 P memoise            2.0.1      2021-11-26 [?] CRAN (R 4.3.2)
 P mgcv               1.9-1      2023-12-21 [?] CRAN (R 4.3.3)
   mime               0.12       2021-09-28 [1] CRAN (R 4.3.2)
 P miniUI             0.1.1.1    2018-05-18 [?] CRAN (R 4.3.2)
 P multtest           2.58.0     2023-10-24 [?] Bioconductor
 P NatParksPalettes * 0.2.0      2022-10-09 [?] CRAN (R 4.3.2)
 P nlme               3.1-164    2023-11-27 [?] CRAN (R 4.3.3)
 P openxlsx         * 4.2.7.1    2024-09-20 [?] CRAN (R 4.3.2)
 P pacman             0.5.1      2019-03-11 [?] CRAN (R 4.3.2)
   parallelly         1.46.1     2026-01-08 [1] CRAN (R 4.3.3)
   permute            0.9-7      2022-01-27 [1] CRAN (R 4.3.2)
   phyloseq         * 1.46.0     2023-10-24 [1] Bioconductor
 P pillar             1.10.1     2025-01-07 [?] CRAN (R 4.3.2)
 P pkgbuild           1.4.6      2025-01-16 [?] CRAN (R 4.3.2)
   pkgconfig          2.0.3      2019-09-22 [1] CRAN (R 4.3.2)
 P pkgload            1.4.0      2024-06-28 [?] CRAN (R 4.3.2)
 P plyr               1.8.9      2023-10-02 [?] CRAN (R 4.3.2)
 P profvis            0.4.0      2024-09-20 [?] CRAN (R 4.3.2)
 P promises           1.3.2      2024-11-28 [?] CRAN (R 4.3.2)
 P purrr            * 1.2.1      2026-01-09 [?] CRAN (R 4.3.3)
   R6                 2.5.1      2021-08-19 [1] CRAN (R 4.3.2)
   RColorBrewer       1.1-3      2022-04-03 [1] CRAN (R 4.3.2)
 P Rcpp               1.0.13-1   2024-11-02 [?] RSPM (R 4.3.3)
   RCurl              1.98-1.16  2024-07-11 [1] CRAN (R 4.3.2)
 P readr            * 2.1.5      2024-01-10 [?] CRAN (R 4.3.2)
 P remotes            2.5.0      2024-03-17 [?] CRAN (R 4.3.2)
   renv               1.0.5      2024-02-29 [1] CRAN (R 4.3.2)
 P reshape2           1.4.4      2020-04-09 [?] CRAN (R 4.3.2)
 P rhdf5              2.46.1     2023-11-29 [?] Bioconduc~
   rhdf5filters       1.14.1     2023-11-06 [1] Bioconductor
   Rhdf5lib           1.24.2     2024-02-07 [1] Bioconductor 3.18 (R 4.3.2)
 P rLakeAnalyzer    * 1.11.4.1   2019-06-09 [?] CRAN (R 4.3.3)
 P rlang              1.1.7      2026-01-09 [?] CRAN (R 4.3.3)
 P rmarkdown          2.29       2024-11-04 [?] CRAN (R 4.3.2)
 P rstudioapi         0.17.1     2024-10-22 [?] CRAN (R 4.3.2)
   S4Vectors          0.40.2     2023-11-23 [1] Bioconductor 3.18 (R 4.3.2)
   S7                 0.2.1      2025-11-14 [1] CRAN (R 4.3.3)
 P scales             1.4.0      2025-04-24 [?] RSPM (R 4.3.3)
 P sessioninfo        1.2.2      2021-12-06 [?] CRAN (R 4.3.2)
 P shiny              1.10.0     2024-12-14 [?] CRAN (R 4.3.2)
   stringi            1.8.4      2024-05-06 [1] CRAN (R 4.3.2)
 P stringr          * 1.5.1      2023-11-14 [?] CRAN (R 4.3.2)
 P survival           3.5-8      2024-02-14 [?] CRAN (R 4.3.3)
 P tibble           * 3.2.1      2023-03-20 [?] CRAN (R 4.3.2)
 P tidyr            * 1.3.1      2024-01-24 [?] CRAN (R 4.3.2)
 P tidyselect         1.2.1      2024-03-11 [?] CRAN (R 4.3.2)
 P tidyverse        * 2.0.0      2023-02-22 [?] CRAN (R 4.3.2)
 P timechange         0.3.0      2024-01-18 [?] CRAN (R 4.3.2)
 P tzdb               0.5.0      2025-03-15 [?] CRAN (R 4.3.3)
 P urlchecker         1.0.1      2021-11-30 [?] CRAN (R 4.3.2)
 P usethis            3.1.0      2024-11-26 [?] CRAN (R 4.3.2)
   utf8               1.2.4      2023-10-22 [1] CRAN (R 4.3.2)
 P vctrs              0.6.5      2023-12-01 [?] CRAN (R 4.3.2)
 P vegan              2.6-8      2024-08-28 [?] CRAN (R 4.3.2)
 P vroom              1.6.5      2023-12-05 [?] CRAN (R 4.3.2)
 P wacolors         * 0.3.1      2022-03-01 [?] CRAN (R 4.3.2)
   withr              3.0.2      2024-10-28 [1] CRAN (R 4.3.2)
   xfun               0.50       2025-01-07 [1] CRAN (R 4.3.2)
   xtable             1.8-4      2019-04-21 [1] CRAN (R 4.3.2)
 P XVector            0.42.0     2023-10-24 [?] Bioconductor
 P yaml               2.3.10     2024-07-26 [?] CRAN (R 4.3.2)
 P zip                2.3.1      2024-01-27 [?] CRAN (R 4.3.2)
   zlibbioc           1.48.2     2024-03-13 [1] Bioconductor 3.18 (R 4.3.2)

 [1] /local/workdir/arp277/Pendleton_2026_PondStratification_Methane/renv/library/R-4.3/x86_64-pc-linux-gnu
 [2] /home/arp277/.cache/R/renv/sandbox/R-4.3/x86_64-pc-linux-gnu/fd835031

 P ── Loaded and on-disk path mismatch.

──────────────────────────────────────────────────────────────────────────────
```
:::
:::
