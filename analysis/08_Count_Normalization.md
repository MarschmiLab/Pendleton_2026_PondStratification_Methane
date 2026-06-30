---
title: "Comparing Samples with Beta Diversity" 
author: "Augustus Pendleton"
date: "09 February, 2026"
knitr: 
  opts_chunk: 
    fig.path: ../figures/08_Count_Normalization/
editor_options: 
  chunk_output_type: console
---



# Goals of this document

We'll first normalize each OTU's relative abundance by copy number predictions via PICRUST, and then normalize by cell counts (absolute abundance). 

# Load Data and Packages


::: {.cell layout-align="center"}

```{.r .cell-code}
pacman::p_load(phyloseq, biomformat, tidyverse)

knitr::write_bib(file = "data/08_Count_Normalization/packages.bib")

source("code/R/plotting_aesthetics.R")

load("data/07_Alpha_Diversity/diversity_physeq.RData")
```
:::




## Exporting data for picrust format


::: {.cell layout-align="center"}

```{.r .cell-code}
# Export feature/OTU table

# As a biom file
taxa_are_rows(diversity_physeq)
```

::: {.cell-output .cell-output-stdout}
```
[1] TRUE
```
:::

```{.r .cell-code}
otu<-as(otu_table(diversity_physeq),"matrix") # 't' to transform if taxa_are_rows=FALSE

otu_biom <- make_biom(data=otu)

write_biom(otu_biom,"data/08_Count_Normalization/otu_biom.biom")

fasta_export_prep <- data.frame(tax_table(diversity_physeq)) %>%
  mutate(ASV_Fasta = paste0(">", ASV))

seq_fasta <- c(rbind(fasta_export_prep$ASV_Fasta, fasta_export_prep$ASVseqs))

write(x = seq_fasta, file = "data/08_Count_Normalization/seqs.fasta")
```
:::

::: {.cell layout-align="center" engine.opts='-l'}

```{.bash .cell-code}
cd data/08_Count_Normalization

wget https://github.com/picrust/picrust2/archive/v2.6.0.tar.gz
tar xvzf  v2.6.0.tar.gz
cd picrust2-2.6.0/

# MANUALLY EDITED YAML TO CHANGE ENV NAME
conda env create -f picrust2-env.yaml


conda activate picrust2-AAI
pip install --editable .

cd ..

picrust2_pipeline.py -s seqs.fasta -i otu_biom.biom -o output -p 15 --verbose --no_pathways --skip_minpath --remove_intermediate

conda deactivate

# 209 of 11122 ASVs were above the max NSTI cut-off of 2.0 and were removed from the downstream analyses.
```
:::


We removed 209 ASVs as they didn't have any close relatives.

# Reading in picrust results


::: {.cell layout-align="center"}

```{.r .cell-code}
picrust_raw <- read_tsv("data/08_Count_Normalization/output/EC_metagenome_out/seqtab_norm.tsv.gz") %>%
  column_to_rownames("normalized") %>%
  as.matrix() %>%
  round()

read_tsv("data/08_Count_Normalization/output/combined_marker_predicted_and_nsti.tsv.gz") %>%
  select(ASV = sequence, copies_16S = `16S_rRNA_Count`) %>%
  write_csv("data/08_Count_Normalization/pred_16S_count.csv")

dropped_asvs <- row.names(otu)[!row.names(otu) %in% row.names(picrust_raw)]
length(dropped_asvs)
```

::: {.cell-output .cell-output-stdout}
```
[1] 209
```
:::

```{.r .cell-code}
dropped_asvs %>%
  str_remove("ASV_") %>%
  as.numeric() %>%
  sort()
```

::: {.cell-output .cell-output-stdout}
```
  [1]  1475  1616  1710  1904  2559  2581  2671  2842  2855  2956  3300  3331
 [13]  3352  3479  3589  3628  3637  3644  3753  3877  3921  3960  4043  4052
 [25]  4096  4131  4204  4244  4416  4440  4604  4639  4801  4875  4954  4961
 [37]  5280  5380  5393  5404  5437  5548  5904  5910  5951  6041  6143  6180
 [49]  6237  6314  6408  6470  6482  6539  6793  6881  7059  7062  7070  7072
 [61]  7081  7108  7111  7151  7162  7259  7358  7393  7473  7623  7669  7714
 [73]  7741  7756  7771  7848  7921  7955  8075  8126  8159  8169  8195  8207
 [85]  8244  8329  8337  8377  8498  8522  8698  8756  8764  8848  8989  8991
 [97]  9023  9152  9360  9385  9492  9600  9643  9689  9702  9753  9763  9917
[109]  9987  9992 10004 10036 10070 10101 10114 10120 10177 10196 10216 10236
[121] 10262 10455 10591 10649 10654 10711 10713 10851 10930 10939 10961 10986
[133] 11014 11017 11141 11172 11243 11245 11252 11286 11288 11316 11366 11367
[145] 11397 11468 11495 11527 11609 11649 11657 11664 11693 11816 11839 11879
[157] 11929 11962 11970 12014 12037 12285 12291 12438 12486 12566 12619 12663
[169] 12686 12966 13027 13050 13155 13433 13475 13509 13595 13649 13664 13797
[181] 13831 13866 13877 13890 14096 14153 14288 14406 14450 14691 14697 14728
[193] 14756 14822 14899 15101 15112 15205 15268 15360 15361 15700 15763 15792
[205] 15911 16111 16347 16526 16858
```
:::

```{.r .cell-code}
# None of our top 1000 most abundant ASVs were kept, which makes me feel okay, they are gonna fall pretty low on the abundance distribution

all(colnames(picrust_raw) == colnames(otu))
```

::: {.cell-output .cell-output-stdout}
```
[1] TRUE
```
:::
:::


# Absolute Abundance Normalization


::: {.cell layout-align="center"}

```{.r .cell-code}
picrust_rel <- t(t(picrust_raw) / colSums(picrust_raw))
colSums(picrust_rel)
```

::: {.cell-output .cell-output-stdout}
```
SR_D104 SR_D112 SR_D120 SR_D127 SR_D135 SR_D143 SR_D151 SR_D158 SR_D166 SR_D174 
      1       1       1       1       1       1       1       1       1       1 
SR_D182 SR_D097 SR_D105 SR_D113 SR_D121 SR_D128 SR_D136 SR_D144 SR_D152 SR_D159 
      1       1       1       1       1       1       1       1       1       1 
SR_D167 SR_D175 SR_D183 SR_D098 SR_D106 SR_D114 SR_D122 SR_D129 SR_D137 SR_D145 
      1       1       1       1       1       1       1       1       1       1 
SR_D153 SR_D160 SR_D168 SR_D176 SR_D184 SR_D099 SR_D107 SR_D115 SR_D123 SR_D130 
      1       1       1       1       1       1       1       1       1       1 
SR_D138 SR_D146 SR_D154 SR_D161 SR_D169 SR_D177 SR_D185 SR_D100 SR_D108 SR_D116 
      1       1       1       1       1       1       1       1       1       1 
SR_D124 SR_D131 SR_D139 SR_D147 SR_D155 SR_D162 SR_D170 SR_D178 SR_D186 SR_D101 
      1       1       1       1       1       1       1       1       1       1 
SR_D109 SR_D117 SR_D125 SR_D132 SR_D140 SR_D148 SR_D156 SR_D163 SR_D171 SR_D179 
      1       1       1       1       1       1       1       1       1       1 
SR_D187 SR_D102 SR_D110 SR_D118 SR_D126 SR_D133 SR_D141 SR_D149 SR_D157 SR_D164 
      1       1       1       1       1       1       1       1       1       1 
SR_D172 SR_D180 SR_D188 SR_D103 SR_D111 SR_D119 SR_D134 SR_D142 SR_D150 SR_D165 
      1       1       1       1       1       1       1       1       1       1 
SR_D173 SR_D181 AP_D180 AP_D188 AP_D196 AP_D204 AP_D211 AP_D219 AP_D227 AP_D235 
      1       1       1       1       1       1       1       1       1       1 
SR_D189 SR_D197 SR_D205 SR_D213 AP_D181 AP_D189 AP_D197 AP_D205 AP_D212 AP_D220 
      1       1       1       1       1       1       1       1       1       1 
AP_D228 AP_D236 SR_D190 SR_D198 SR_D206 SR_D214 AP_D182 AP_D190 AP_D198 AP_D206 
      1       1       1       1       1       1       1       1       1       1 
AP_D213 AP_D221 AP_D229 AP_D237 SR_D191 SR_D199 SR_D207 SR_D215 AP_D183 AP_D191 
      1       1       1       1       1       1       1       1       1       1 
AP_D199 AP_D207 AP_D214 AP_D222 AP_D230 AP_D238 SR_D192 SR_D200 SR_D208 SR_D216 
      1       1       1       1       1       1       1       1       1       1 
AP_D184 AP_D192 AP_D200 AP_D208 AP_D215 AP_D223 AP_D231 AP_D239 SR_D193 SR_D201 
      1       1       1       1       1       1       1       1       1       1 
SR_D209 AP_D185 AP_D193 AP_D201 AP_D209 AP_D216 AP_D224 AP_D232 SR_D194 SR_D202 
      1       1       1       1       1       1       1       1       1       1 
SR_D210 AP_D186 AP_D194 AP_D202 AP_D210 AP_D217 AP_D225 AP_D233 SR_D195 SR_D203 
      1       1       1       1       1       1       1       1       1       1 
SR_D211 AP_D187 AP_D195 AP_D203 AP_D218 AP_D226 AP_D234 SR_D196 SR_D204 SR_D212 
      1       1       1       1       1       1       1       1       1       1 
```
:::

```{.r .cell-code}
cell_counts <- diversity_physeq %>%
  sample_data() %>%
  data.frame() %>%
  select(DNA_ID, avg_cells_per_ml)

all(cell_counts$DNA_ID == colnames(picrust_rel))
```

::: {.cell-output .cell-output-stdout}
```
[1] TRUE
```
:::

```{.r .cell-code}
cell_vector <- cell_counts$avg_cells_per_ml

picrust_abs <- t(t(picrust_rel) * cell_vector)

all(colSums(picrust_abs) == cell_counts$avg_cells_per_ml)
```

::: {.cell-output .cell-output-stdout}
```
[1] TRUE
```
:::

```{.r .cell-code}
abs_round <- round(picrust_abs)

mode(abs_round) <- "integer"


colSums(abs_round) - as.integer(cell_counts$avg_cells_per_ml)
```

::: {.cell-output .cell-output-stdout}
```
SR_D104 SR_D112 SR_D120 SR_D127 SR_D135 SR_D143 SR_D151 SR_D158 SR_D166 SR_D174 
     23      64     -29      13      24       4      29     -36      65     -41 
SR_D182 SR_D097 SR_D105 SR_D113 SR_D121 SR_D128 SR_D136 SR_D144 SR_D152 SR_D159 
     21     -39       5     -11       6      19     125     -98      29      -6 
SR_D167 SR_D175 SR_D183 SR_D098 SR_D106 SR_D114 SR_D122 SR_D129 SR_D137 SR_D145 
    -57     -79     -25      17       3      90      28      -4      10     127 
SR_D153 SR_D160 SR_D168 SR_D176 SR_D184 SR_D099 SR_D107 SR_D115 SR_D123 SR_D130 
    -82      71      12     -35      -3      37      21      28       4     -17 
SR_D138 SR_D146 SR_D154 SR_D161 SR_D169 SR_D177 SR_D185 SR_D100 SR_D108 SR_D116 
      0     152    -112     -64      41      47      19      93     -33     -70 
SR_D124 SR_D131 SR_D139 SR_D147 SR_D155 SR_D162 SR_D170 SR_D178 SR_D186 SR_D101 
    -51     -40      56      85      -5      41       3    -206     -56      23 
SR_D109 SR_D117 SR_D125 SR_D132 SR_D140 SR_D148 SR_D156 SR_D163 SR_D171 SR_D179 
     -9     -12     -13      -7      -1    -104      -5      21     -66     -51 
SR_D187 SR_D102 SR_D110 SR_D118 SR_D126 SR_D133 SR_D141 SR_D149 SR_D157 SR_D164 
     -7       9     -58     -76      11     -37      23      16      77      96 
SR_D172 SR_D180 SR_D188 SR_D103 SR_D111 SR_D119 SR_D134 SR_D142 SR_D150 SR_D165 
     55      27     -27      13      44      74      63       8     -15      56 
SR_D173 SR_D181 AP_D180 AP_D188 AP_D196 AP_D204 AP_D211 AP_D219 AP_D227 AP_D235 
     12     -58      15     -18      46     -55     -41      23      33    -352 
SR_D189 SR_D197 SR_D205 SR_D213 AP_D181 AP_D189 AP_D197 AP_D205 AP_D212 AP_D220 
      7      64      62       1     -78      18     -58    -198      46     -32 
AP_D228 AP_D236 SR_D190 SR_D198 SR_D206 SR_D214 AP_D182 AP_D190 AP_D198 AP_D206 
     72      24      24      12      45    -191     -32      23     -37     -24 
AP_D213 AP_D221 AP_D229 AP_D237 SR_D191 SR_D199 SR_D207 SR_D215 AP_D183 AP_D191 
     52    -117     -98     -56     -32     -26     141     -14      50      19 
AP_D199 AP_D207 AP_D214 AP_D222 AP_D230 AP_D238 SR_D192 SR_D200 SR_D208 SR_D216 
     92     -31       4      14      -8     -14      99     -81    -118      63 
AP_D184 AP_D192 AP_D200 AP_D208 AP_D215 AP_D223 AP_D231 AP_D239 SR_D193 SR_D201 
     81       2     -66       7      58     111     104      21     -36     -15 
SR_D209 AP_D185 AP_D193 AP_D201 AP_D209 AP_D216 AP_D224 AP_D232 SR_D194 SR_D202 
     76      39     157     -35      42       1     -40     -12      23      27 
SR_D210 AP_D186 AP_D194 AP_D202 AP_D210 AP_D217 AP_D225 AP_D233 SR_D195 SR_D203 
     19     -91     -74     -31      52     -54      11       5      13      79 
SR_D211 AP_D187 AP_D195 AP_D203 AP_D218 AP_D226 AP_D234 SR_D196 SR_D204 SR_D212 
    104      48     -63     102      39      41     -38     130       6      60 
```
:::
:::


I'm okay with that amount of count changes, considering we're well into the millions!


::: {.cell layout-align="center"}

```{.r .cell-code}
dropped_physeq <- diversity_physeq %>%
  subset_taxa(!ASV %in% dropped_asvs)

abs_physeq <- phyloseq(otu_table(abs_round, taxa_are_rows = TRUE),
         phy_tree(dropped_physeq),
         tax_table(dropped_physeq),
         sample_data(dropped_physeq))

save(abs_physeq, file = "data/08_Count_Normalization/abs_physeq.RData")
```
:::