---
title: "Flow Cytometry"
date: "30 June, 2026"
author: "Augustus Pendleton"
knitr: 
  opts_chunk: 
    
    fig.path: ../figures/01_Flow_Cytometry/
editor_options: 
  chunk_output_type: console
---



# Calculating cell counts using flow cytometry

The purpose of this document is to calculate cell counts using flow cytometry.


::: {.cell layout-align="center"}

```{.r .cell-code}
# Installing flow.gus can be a pain!!! Here is what worked for me:
# remotes::install_github('RGLab/cytoinstaller', force=TRUE)
# devtools::install_github("RGLab/RProtoBufLib")
# devtools::install_github("RGLab/cytolib")
# devtools::install_github("RGLab/flowCore")
# renv::install("MarschmiLab/flow.gus")
# Efficiently load packages 


pacman::p_load(flow.gus, patchwork, flowCore, ggcyto, fun.gus,  ggpubr, tidyverse,  install = FALSE)

source("code/R/plotting_aesthetics.R")
```
:::




# Find fcs files


::: {.cell layout-align="center"}

```{.r .cell-code}
# These are csv files which list which sample is in which well of each plate
wellmap_files <- list.files("data/01_Flow_Cytometry/wellmaps/", full.names = TRUE)

wellmaps <- map(wellmap_files, read_csv)

# These are symlinked from identically named dirs in lab_data/flow_cytometry
# They contain raw .fcs files for pigment and cell count wells
flow_dirs <- c("data/01_Flow_Cytometry/2023_AAI_EXP/20260114_AAI_EXP_Plate1",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260115_AAI_EXP_Plate2",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260115_AAI_EXP_Plate3",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260116_AAI_EXP_Plate4",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260120_AAI_EXP_Plate5",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260121_AAI_EXP_Plate6",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260127_AAI_EXP_Plate7",
               "data/01_Flow_Cytometry/2023_AAI_EXP/20260127_AAI_EXP_Plate8"
               )

names(flow_dirs) <- basename(flow_dirs)

flow_files <- map(flow_dirs, list.files, pattern = ".fcs", full.names = TRUE)
```
:::


Now, let's split into two lists, one for pigment analysis, and the other for cell counts

# Analyzing cell counts


::: {.cell layout-align="center"}

```{.r .cell-code}
cell_sets <- map(flow_files, read.flowSet)
```
:::


## Defining a SYBR-gate


::: {.cell layout-align="center"}

```{.r .cell-code}
sybr_gate <- rectangleGate(filterId = "cell_gate", "BL1-H" = c(3000, 1.5e6), "SSC-H" = c(1, 1.5e6))
```
:::



## Calculating Cell Counts


::: {.cell layout-align="center"}

```{.r .cell-code}
glut_dilution <- 1005/1000

sybr_dilution <- 153/150

manual_dilution <- 10

volume_sampled <- 50
```
:::


Note: count_gated_events comes from flow.gus. 


::: {.cell layout-align="center"}

```{.r .cell-code}
cell_counts_inclusive <- map(cell_sets, count_gated_events, sybr_gate)

# This function helps remove extra info from the filename
# Will likely need to edit depending on how your files are named!
# It also joins in the well assignments using our wellmaps. 
# Some messing about with whether wells are A01 vs. A1 is done too for that joining

cleaning_counts <- function(count_df, wm){
  count_df %>%
  mutate(Well = str_extract(sample, "....fcs|...fcs"),
         Well = str_remove(Well, ".fcs"),
         Well = str_remove(Well, "_"),
         Well = ifelse(nchar(Well) == 2, paste0(substr(Well, 1, 1), "0", substr(Well, 2, 2)), Well)
         ) %>%
  left_join(wm)
}

cell_counts_full <- 
  map2(cell_counts_inclusive, wellmaps, cleaning_counts) %>%
  bind_rows() %>%
  mutate(cells_per_ml = (gated / volume_sampled) * sybr_dilution * glut_dilution * manual_dilution * 1000)
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
cell_counts_clean <- 
  cell_counts_full  %>%
  separate_wider_delim(Sample_ID, delim = "_", names = c("Proj","Loc","Date","Pond","Type","Depth"), cols_remove = FALSE) %>%
  mutate(Mix = case_when(Pond %in% c("208", "213", "215") ~ "Control",
                         Pond %in%  c("205","207","214") ~ "Circulator",
                         Pond %in% c("203","206","210") ~ "Windscreen"),
         Depth = factor(Depth, levels = c("S1","B1"), labels = c("Surface","Bottom")),
         Plate = str_extract(sample, "Plate.")) %>%
  arrange(Plate, Sample_ID) %>%
  group_by(Sample_ID) %>%
  mutate(Rep = row_number(),
         Keep = case_when(Mix == "Windscreen" & Rep %in% c(3,4) ~ TRUE,
                         Mix != "Windscreen" & Rep %in% c(1,2) ~ TRUE,
                         TRUE ~ FALSE)) %>%
  filter(Keep) %>%
  select(Date, Pond, Depth, Sample_ID, cells_per_ml, Mix)
```
:::




# Writing out our data


::: {.cell layout-align="center"}

```{.r .cell-code}
cell_counts_clean %>%
  group_by(Sample_ID) %>%
  summarize(avg_cells_per_ml = mean(cells_per_ml)) %>%
  ungroup() %>%
  write_csv("data/01_Flow_Cytometry/clean_attune_cellcounts.csv")
```
:::
