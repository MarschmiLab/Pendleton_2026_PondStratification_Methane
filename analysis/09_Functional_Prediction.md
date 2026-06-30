---
title: "Predicting Metabolic Functions" 
author: "Augustus Pendleton"
date: "30 June, 2026"
knitr: 
  opts_chunk: 
    fig.path: ../figures/09_Functional_Prediction/
editor_options: 
  chunk_output_type: console
---



# Goals of this document

# Load Data and Packages


::: {.cell layout-align="center"}

```{.r .cell-code}
pacman::p_load(phyloseq, patchwork, fun.gus, tidyverse)

source("code/R/plotting_aesthetics.R")

load("data/08_Count_Normalization/abs_physeq.RData")

abs_melt <- 
  abs_physeq %>%
  psmelt()
```
:::


# FAPROTAX


::: {.cell layout-align="center" engine.opts='l'}

```{.bash .cell-code}
mkdir -p data/09_Functional_Prediction/faprotax

cd data/09_Functional_Prediction/faprotax

wget https://pages.uoregon.edu/slouca/LoucaLab/archive/FAPROTAX/SECTION_Download/MODULE_Downloads/CLASS_Latest%20release/UNIT_FAPROTAX_1.2.10/FAPROTAX_1.2.10.zip

unzip FAPROTAX_1.2.10.zip

rm FAPROTAX_1.2.10.zip
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
# pull taxonomy for each ASV
tax_names <- abs_physeq %>%
  tax_table() %>%
  data.frame() %>%
  mutate(taxonomy = paste(Kingdom, Phylum, Class, Order, Family, Genus, Species, sep = "; ")) %>%
  select(ASV, taxonomy)

abs_physeq %>%
  otu_table() %>%
  psmelt() %>%
  pivot_wider(names_from = Sample, values_from = Abundance) %>%
  dplyr::rename(ASV = OTU) %>%
  left_join(tax_names) %>% # add taxa
  write_tsv(file = "data/09_Functional_Prediction/faprotax/input_table.tsv")
```
:::

::: {.cell layout-align="center" engine.opts='l'}

```{.bash .cell-code}

mkdir -p faprotax_output

# Need to load older version of python due to numpy NaN error that I'm not python-savvy enough to solve
module load python/3.12.7

FAPROTAX_1.2.10/collapse_table.py -i input_table.tsv -g FAPROTAX_1.2.10/FAPROTAX.txt -r faprotax_output/report.txt --out_groups2records_table faprotax_output/asv_fun.tsv -d taxonomy --omit_columns 0 --group_leftovers_as "other" -f -o faprotax_output/func_table.tsv


cd ../../
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
fapro_raw <- read_tsv("data/09_Functional_Prediction/faprotax/faprotax_output/func_table.tsv")

head(fapro_raw)
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 6 × 181
  group  AP_D185 AP_D184 SR_D141 AP_D222 SR_D179 SR_D142 SR_D150 AP_D229 AP_D223
  <chr>    <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>   <dbl>
1 metha…    3024    1632   13890   12289  189738    9609  175969   69849   23987
2 aceto…       0       0       0       0       0       0       0       0       0
3 metha…       0       0       0       0       0       0       0       0       0
4 metha…       0       0       0       0       0       0     277       0       0
5 metha…       0     374     976     443       0       0    3451    1056       0
6 metha…       0       0     230       0       0     164     353       0      59
# ℹ 171 more variables: SR_D185 <dbl>, AP_D228 <dbl>, SR_D173 <dbl>,
#   AP_D236 <dbl>, AP_D237 <dbl>, SR_D151 <dbl>, SR_D182 <dbl>, AP_D224 <dbl>,
#   AP_D225 <dbl>, SR_D181 <dbl>, SR_D136 <dbl>, AP_D231 <dbl>, SR_D178 <dbl>,
#   SR_D161 <dbl>, SR_D129 <dbl>, SR_D170 <dbl>, SR_D169 <dbl>, AP_D216 <dbl>,
#   SR_D183 <dbl>, AP_D200 <dbl>, AP_D230 <dbl>, SR_D189 <dbl>, SR_D149 <dbl>,
#   SR_D163 <dbl>, SR_D145 <dbl>, SR_D130 <dbl>, SR_D126 <dbl>, SR_D135 <dbl>,
#   SR_D154 <dbl>, SR_D177 <dbl>, SR_D190 <dbl>, AP_D211 <dbl>, …
```
:::

```{.r .cell-code}
clean_fapro <- fapro_raw %>%
  pivot_longer(cols = 2:181, names_to = "DNA_ID", values_to = "Count") %>%
  group_by(group) %>% # Group by functional annotation
  filter(any(Count!=0)) %>% # Get rid of any groups that are all zero
  ungroup() %>%
  mutate(group = str_replace_all(group, "_", " "), # remove underscores from metabolic names
         group = str_to_title(group)) %>% # add capitalization %>%
  left_join(data.frame(sample_data(abs_physeq)))
```
:::



# What ASVs are predicted for methanotrophy?


::: {.cell layout-align="center"}

```{.r .cell-code}
asv_funs <- read_tsv("data/09_Functional_Prediction/faprotax/faprotax_output/asv_fun.tsv", comment = "#") %>%
  select(where(~ any(. != 0)))

asv_funs %>%
  filter(methanotrophy == 1) %>%
  pull(record)
```

::: {.cell-output .cell-output-stdout}
```
  [1] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
  [2] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
  [3] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
  [4] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylocaldum; NA"          
  [5] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
  [6] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
  [7] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylocaldum; NA"          
  [8] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
  [9] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloterricola; NA"       
 [10] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
 [11] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [12] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
 [13] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [14] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
 [15] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
 [16] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; koyamae"     
 [17] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
 [18] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [19] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylocaldum; NA"          
 [20] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylobacter; NA"         
 [21] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [22] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
 [23] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [24] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [25] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [26] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [27] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [28] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [29] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [30] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [31] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [32] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylocaldum; NA"          
 [33] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
 [34] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [35] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylocaldum; NA"          
 [36] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
 [37] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [38] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
 [39] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
 [40] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [41] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [42] "Bacteria; Proteobacteria; Alphaproteobacteria; Rhizobiales; Beijerinckiaceae; Methylocystis; NA"              
 [43] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [44] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [45] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
 [46] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [47] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
 [48] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
 [49] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
 [50] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [51] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [52] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
 [53] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [54] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [55] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [56] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
 [57] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [58] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [59] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; ishizawai"   
 [60] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
 [61] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [62] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
 [63] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloterricola; NA"       
 [64] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [65] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
 [66] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [67] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; NA; NA; NA"                                   
 [68] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [69] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [70] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
 [71] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [72] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
 [73] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [74] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [75] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
 [76] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; NA; NA; NA"                                   
 [77] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [78] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [79] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; NA; NA; NA"                                   
 [80] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
 [81] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
 [82] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [83] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [84] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
 [85] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [86] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [87] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [88] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [89] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [90] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [91] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [92] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
 [93] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [94] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [95] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
 [96] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloparacoccus; NA"      
 [97] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
 [98] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
 [99] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[100] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[101] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[102] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[103] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[104] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[105] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[106] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[107] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloterricola; NA"       
[108] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[109] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
[110] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
[111] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[112] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[113] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[114] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[115] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[116] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[117] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[118] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[119] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[120] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[121] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[122] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[123] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[124] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[125] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[126] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
[127] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[128] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[129] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[130] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; NA; NA; NA"                                   
[131] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
[132] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
[133] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylogaea; NA"            
[134] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[135] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
[136] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[137] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[138] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
[139] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylocaldum; NA"          
[140] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[141] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
[142] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[143] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[144] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[145] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[146] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[147] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[148] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[149] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[150] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[151] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[152] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[153] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloterricola; NA"       
[154] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[155] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[156] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
[157] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[158] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; NA; NA; NA"                                   
[159] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[160] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
[161] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[162] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylovulum; NA"          
[163] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[164] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Candidatus Methylospira; NA"
[165] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[166] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[167] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[168] "Bacteria; Proteobacteria; Alphaproteobacteria; Rhizobiales; Beijerinckiaceae; Methylocystis; NA"              
[169] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[170] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[171] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methyloterricola; NA"       
[172] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[173] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylomonas; NA"          
[174] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[175] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[176] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[177] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[178] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[179] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; NA; NA"                     
[180] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[181] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methylosarcina; NA"        
[182] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; NA; NA"                    
[183] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[184] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
[185] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Crenothrix; NA"            
[186] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylococcaceae; Methylomagnum; NA"          
[187] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; pLW-20; NA"                
[188] "Bacteria; Proteobacteria; Gammaproteobacteria; Methylococcales; Methylomonadaceae; Methyloglobulus; NA"       
```
:::
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
methylocystis <- abs_melt %>%
  filter(Genus == "Methylocystis")

methanotrophs <- abs_melt %>%
  filter(Family %in% c("Methylomonadaceae", "Methylococcaceae")) %>%
  rbind(methylocystis)
```
:::


We'll disregard the Alphas for the summarized methanotrophs, given their extremely small proportion


::: {.cell layout-align="center"}

```{.r .cell-code}
methanotrophs %>%
  filter(Family != "Beijerinckiaceae") %>%
  group_by(DateTime, treatment, Station_ID, Depth, Family, Sample_ID) %>%
  summarize(Sum_Abund = sum(Abundance)) %>%
  ungroup() %>%
  write_csv(file = "data/09_Functional_Prediction/summarized_methanotrophs.csv")

write_csv(methanotrophs, file = "data/09_Functional_Prediction/all_methanotrophs.csv")
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
methanotrophs %>%
  mutate(Filler = case_when(ASV == "ASV_61" ~ "ASV_61\n(Methylococcaceae)",
                            Family == "Methylococcaceae" ~ "Other\nMethylococcaceae",
                            Family == "Methylomonadaceae" ~ "Methylomonadaceae",
                            TRUE ~ "Beijerinkiaceae"),
         Filler = factor(Filler, levels = rev(c("ASV_61\n(Methylococcaceae)","Other\nMethylococcaceae", "Methylomonadaceae", "Beijerinkiaceae")))) %>%
  group_by(Filler) %>%
  summarize(Total_Abund = sum(Abundance)) %>%
  ungroup() %>%
  mutate(Perc_Abund = Total_Abund / sum(Total_Abund)) 
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 4 × 3
  Filler                       Total_Abund Perc_Abund
  <fct>                              <int>      <dbl>
1 "Beijerinkiaceae"                  27656    0.00281
2 "Methylomonadaceae"              2307996    0.235  
3 "Other\nMethylococcaceae"        2511498    0.255  
4 "ASV_61\n(Methylococcaceae)"     4992110    0.507  
```
:::

```{.r .cell-code}
methanotrophs %>%
  mutate(Filler = case_when(ASV == "ASV_61" ~ "ASV_61\n(Methylococcaceae)",
                            Family == "Methylococcaceae" ~ "Other\nMethylococcaceae",
                            Family == "Methylomonadaceae" ~ "Methylomonadaceae",
                            TRUE ~ "Beijerinkiaceae"),
         Filler = factor(Filler, levels = rev(c("ASV_61\n(Methylococcaceae)","Other\nMethylococcaceae", "Methylomonadaceae", "Beijerinkiaceae")))) %>%
  group_by(Filler) %>%
  summarize(Total_Abund = sum(Abundance)) %>%
  ungroup() %>%
  mutate(Perc_Abund = Total_Abund / sum(Total_Abund)) %>%
    filter(Filler != "Beijerinkiaceae") %>%
  ggplot(aes(x = 1, y = Perc_Abund, fill = Filler)) + 
  geom_col() + 
  geom_text(aes(label = round(Perc_Abund, 2)), position = position_stack(vjust = 0.4), color = "white") + 
  geom_text(aes(label = Filler), position = position_stack(vjust = 0.7), color = "white") + 
  scale_fill_manual(values = rev(c("#759C44", "#29483A", "#DF3383"))) + 
  labs(y = "% Total Cells") +
  theme(axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "none"
        ) + 
  scale_y_continuous(expand = expansion(c(0,0.01)))
```

::: {.cell-output-display}
![](../figures/09_Functional_Prediction/Methanotroph_FigA-1.png){fig-align='center' width=900}
:::
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
wilcox_test <- methanotrophs %>%
  group_by(Depth, Station_ID, Date, treatment) %>%
  summarize(Sum_Abund = sum(Abundance)) %>%
  ungroup() %>%
  pivot_wider(names_from = Depth, values_from = Sum_Abund) %>%
  nest_by(treatment) %>%
  mutate(wt_res = list(broom::tidy(wilcox.test(data$Surface, data$Bottom, paired = TRUE)))) %>%
  unnest(wt_res) %>%
  rstatix::add_significance() %>%
  select(treatment, p.value.signif) %>%
  mutate(treatment = factor(treatment, levels = c("Control","Windscreen","Circulator")))

methanotrophs %>%
  group_by(Depth, Station_ID, Date, treatment) %>%
  summarize(Sum_Abund = sum(Abundance)) %>%
  ungroup() %>%
  mutate(treatment = factor(treatment, levels = c("Control","Windscreen","Circulator"))) %>%
  ggplot(aes(x = Depth, y = Sum_Abund, color = treatment, group = paste0(Station_ID, Date))) + 
    geom_boxplot(aes(group = Depth), outlier.alpha = 0) + 
  geom_point(alpha = 0.3) + 
  geom_line(alpha = 0.3) + 
  scale_y_log10(labels = scales::label_log()) + 
  facet_wrap(~treatment) + 
  scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) + 
  labs(y = "Methanotrophs (cell/ml)") + 
  theme(legend.position = "none",
        axis.title.x = element_blank()) +
  annotate(geom = "segment", x = 1, xend = 2, y = 8e5, yend = 8e5) +
  geom_text(data = wilcox_test, aes(x = 1.5, y = 1e6, label = p.value.signif, group = 1, color = "black"))
```

::: {.cell-output-display}
![](../figures/09_Functional_Prediction/Methanotroph_Supp_B-1.png){fig-align='center' width=1800}
:::
:::




# Session Info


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
   backports          1.5.0      2024-05-23 [1] CRAN (R 4.3.2)
 P Biobase            2.62.0     2023-10-24 [?] Bioconductor
   BiocGenerics       0.48.1     2023-11-01 [1] Bioconductor
 P BiocManager        1.30.25    2024-08-28 [?] CRAN (R 4.3.2)
 P biomformat         1.30.0     2023-10-24 [?] Bioconductor
 P Biostrings         2.70.3     2024-03-13 [?] Bioconduc~
 P bit                4.5.0.1    2024-12-03 [?] CRAN (R 4.3.2)
 P bit64              4.6.0-1    2025-01-16 [?] CRAN (R 4.3.2)
   bitops             1.0-9      2024-10-03 [1] CRAN (R 4.3.2)
 P broom              1.0.12     2026-01-27 [?] CRAN (R 4.3.3)
 P cachem             1.1.0      2024-05-16 [?] CRAN (R 4.3.2)
 P car                3.1-3      2024-09-27 [?] CRAN (R 4.3.2)
 P carData            3.0-5      2022-01-06 [?] CRAN (R 4.3.2)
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
 P Formula            1.2-5      2023-02-24 [?] CRAN (R 4.3.2)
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
 P pacman             0.5.1      2019-03-11 [?] CRAN (R 4.3.2)
   parallelly         1.46.1     2026-01-08 [1] CRAN (R 4.3.3)
   patchwork        * 1.3.2.9000 2026-06-08 [1] Github (thomasp85/patchwork@6b1d88c)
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
 P rlang              1.1.7      2026-01-09 [?] CRAN (R 4.3.3)
 P rmarkdown          2.29       2024-11-04 [?] CRAN (R 4.3.2)
 P rstatix            0.7.2      2023-02-01 [?] CRAN (R 4.3.2)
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
   zlibbioc           1.48.2     2024-03-13 [1] Bioconductor 3.18 (R 4.3.2)

 [1] /local/workdir/arp277/Pendleton_2026_PondStratification_Methane/renv/library/R-4.3/x86_64-pc-linux-gnu
 [2] /home/arp277/.cache/R/renv/sandbox/R-4.3/x86_64-pc-linux-gnu/fd835031

 P ── Loaded and on-disk path mismatch.

──────────────────────────────────────────────────────────────────────────────
```
:::
:::
