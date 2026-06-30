---
title: "Generating ASVs for AAI Pond Stratification Project"
date: "02 January, 2025"
author: "Augustus Pendleton"
knitr: 
  opts_chunk: 
    fig.path: ../figures/02_Generate_ASVs/
editor_options: 
  chunk_output_type: console
---



# Loading packages 

::: {.cell layout-align="center"}

```{.r .cell-code}
# Efficient loading of the packages 

pacman::p_load(patchwork, dada2, phyloseq, Biostrings, tidyverse, install = FALSE)

knitr::write_bib(file = "data/02_Generate_ASVs/packages.bib")

# Load in the colors and shapes
source("code/R/plotting_aesthetics.R")

# Handy function to get slack message when jobs are done

source("code/R/notify_me.R")
```
:::


# Goals of this document

In this document, I read in raw reads from three NextSeq sequencing runs for Orders #10476351 and #10478562. We have 180 samples from the pond stratification project we conducted with the Holgerson lab, as well as 8 blanks and mocks.

# Set the path to the seq files 


::: {.cell layout-align="center"}

```{.r .cell-code}
# Set path to the gzipped files 
path = "data/00_Sequencing/raw_fastq_symlinks/"
# What files do we have?
files <- list.files(path)

length(files) 
```

::: {.cell-output .cell-output-stdout}
```
[1] 376
```
:::

```{.r .cell-code}
head(files)
```

::: {.cell-output .cell-output-stdout}
```
[1] "Plate01_A01_SR_D096_10476351_AAGCNNJM5_R1.fastq.gz"
[2] "Plate01_A01_SR_D096_10476351_AAGCNNJM5_R2.fastq.gz"
[3] "Plate01_A02_SR_D104_10476351_AAGCNNJM5_R1.fastq.gz"
[4] "Plate01_A02_SR_D104_10476351_AAGCNNJM5_R2.fastq.gz"
[5] "Plate01_A03_SR_D112_10476351_AAGCNNJM5_R1.fastq.gz"
[6] "Plate01_A03_SR_D112_10476351_AAGCNNJM5_R2.fastq.gz"
```
:::
:::


We have 376 files, which begin with the DNA_IDs you can find in the Schmidt Lab Data Log. There are also Mock communities, PCR negative controls, and indexing controls. 

Next, I count how many reads are empty G strings, which is a sequencing issue we're dealing with for these data. Remember, all bash commands (and R commands, for that matter) are run from the project ROOT!



::: {.cell layout-align="center" engine.opts='-l'}

```{.bash .cell-code}
bash code/bash/count_empties.sh data/00_Sequencing/raw_fastq_symlinks > data/00_Sequencing/aai_empties.tsv
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
empties <- read_delim("data/00_Sequencing/aai_empties.tsv")


empties %>%
  filter(str_detect(File, "SR_D096|SR_D217|PCR|Blank|AP_D154"))
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 7 × 3
  File                                                 Total_Reads Percent_Empty
  <chr>                                                      <dbl>         <dbl>
1 Plate01_A01_SR_D096_10476351_AAGCNNJM5_R1.fastq.gz          3673          0.99
2 Plate01_H04_PCR_Blanks_10476351_AAGCNNJM5_R1.fastq.…        3339          0.99
3 Plate01_H08_Blank01_10476351_AAGCNNJM5_R1.fastq.gz             1          0   
4 Plate02_E12_SR_D217_10476351_AAGCNNJM5_R1.fastq.gz          5017          0.99
5 Plate02_F08_Blank04_10476351_AAGCNNJM5_R1.fastq.gz             1          0   
6 Plate02_F12_AP_D154_10476351_AAGCNNJM5_R1.fastq.gz          7064          0.99
7 Plate02_H04_PCR_Blank_Wind_10476351_AAGCNNJM5_R1.fa…        1176          0.96
```
:::

```{.r .cell-code}
# These are our blanks

ggplot(empties, aes(x = Total_Reads, y = Percent_Empty,
                    color = str_detect(File, "SR_D096|SR_D217|PCR|Blank|AP_D154"))) + 
  geom_point() + 
  labs(x = "Total Reads in Sample", y = "Percent Empty Reads") + 
  scale_y_log10(limits = c(0.001,1)) + 
  scale_x_log10() + 
  labs(color = "Is a blank?")
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/count_empties-1.png){fig-align='center' width=1800}
:::
:::


# Load in Forward and Reverse reads and assess the quality


::: {.cell layout-align="center"}

```{.r .cell-code}
# Create variable for the forward and the reverse reads

# 1. Forward read variable 
forward_reads <- 
  list.files(path,
           pattern = "R1.fastq.gz",
           full.names = TRUE)

reverse_reads <- 
  list.files(path,
           pattern = "R2.fastq.gz",
           full.names = TRUE)

sample_names <- 
  data.frame(
            bname = basename(forward_reads)
            ) %>%
           separate_wider_delim(bname, delim = "_", names_sep = "_", too_few = "align_start") %>%
           transmute(sample_name = paste(bname_3, bname_4, sep = "_")) %>%
           pull()

# Create a variable holding file names for the Forward and Reverse filtered reads 

filtered_filepaths_forward <- 
  file.path("data", "02_Generate_ASVs", "filtered", paste0(sample_names, "_R1_filtered.fastq.gz"))

filtered_filepaths_reverse <- 
  file.path("data", "02_Generate_ASVs", "filtered", paste0(sample_names, "_R2_filtered.fastq.gz"))

# Show the quality of each base on the reads
set.seed(031491)
random_plots <- sample(1:188, size = 6)


# forward_qual_plots <-
#       plotQualityProfile(forward_reads[random_plots])
# 
# reverse_qual_plots <-
#       plotQualityProfile(reverse_reads[random_plots])
# 
# 
# write_rds(forward_qual_plots,
#           file = "data/02_Generate_ASVs/forward_qual_plots.rds",
#           compress = "gz")
# 
# write_rds(reverse_qual_plots,
#           file = "data/02_Generate_ASVs/reverse_qual_plots.rds",
#           compress = "gz")

forward_qual_plots <- read_rds("data/02_Generate_ASVs/forward_qual_plots.rds")
reverse_qual_plots <- read_rds("data/02_Generate_ASVs/reverse_qual_plots.rds")

forward_qual_plots
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/read-and-quality-1.png){fig-align='center' width=2400}
:::

```{.r .cell-code}
reverse_qual_plots
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/read-and-quality-2.png){fig-align='center' width=2400}
:::
:::




# Filter and Trim

::: {.cell layout-align="center"}

```{.r .cell-code}
set.seed(031491)
# 
# filtered_outs <-
#   filterAndTrim(forward_reads,
#               filtered_filepaths_forward,
#               reverse_reads,
#               filtered_filepaths_reverse,
#                             truncLen = c(271,272),
#                             trimLeft = c(19,20),
#                             maxN = 0,
#                             maxEE = c(2,2),
#                             truncQ = 2,
#                             rm.phix = TRUE,
#                             compress = TRUE,
#                             multithread = 60,
#                             orient.fwd = "GTG"
#                             )
# 
# 
# write_rds(filtered_outs,
#           file = "data/02_Generate_ASVs/filtered_outs.rds",
#           compress = "gz")

filtered_outs <- read_rds("data/02_Generate_ASVs/filtered_outs.rds")


# filt_forward_qual_plots <-
#       plotQualityProfile(filtered_filepaths_forward[random_plots])
# 
# filt_reverse_qual_plots <-
#       plotQualityProfile(filtered_filepaths_reverse[random_plots])
# 
# 
# write_rds(filt_forward_qual_plots,
#           file = "data/02_Generate_ASVs/filt_forward_qual_plots.rds",
#           compress = "gz")
# 
# write_rds(filt_reverse_qual_plots,
#           file = "data/02_Generate_ASVs/filt_reverse_qual_plots.rds",
#           compress = "gz")

filt_forward_qual_plots <- read_rds("data/02_Generate_ASVs/filt_forward_qual_plots.rds")
filt_reverse_qual_plots <- read_rds("data/02_Generate_ASVs/filt_reverse_qual_plots.rds")

filt_forward_qual_plots
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/filter-trim-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
filt_reverse_qual_plots
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/filter-trim-2.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
filtered_outs %>%
  as.data.frame() %>%
  summarize(Median_Reads_In = median(reads.in),
            Median_Reads_Out = median(reads.out),
            Median_Reads_Removed = Median_Reads_In - Median_Reads_Out,
            Percent_Removed = Median_Reads_Removed / Median_Reads_In)
```

::: {.cell-output .cell-output-stdout}
```
  Median_Reads_In Median_Reads_Out Median_Reads_Removed Percent_Removed
1          488336         287094.5             201241.5       0.4120964
```
:::
:::


We drop a lot of reads from each sequencing run - almost 40%! That surprises me I guess.

Did we lose any samples?


::: {.cell layout-align="center"}

```{.r .cell-code}
filtered_outs %>%
  as.data.frame() %>%
  filter(reads.out == 0) %>%
  rownames() %>%
  str_remove("R1.fastq.gz")
```

::: {.cell-output .cell-output-stdout}
```
[1] "Plate01_H08_Blank01_10476351_AAGCNNJM5_"
[2] "Plate02_F08_Blank04_10476351_AAGCNNJM5_"
```
:::

```{.r .cell-code}
new_filtered_filepaths_forward <- 
  filtered_filepaths_forward[!str_detect(filtered_filepaths_forward, pattern = "Blank01_10476351|Blank04_10476351")]

new_filtered_filepaths_reverse <- 
  filtered_filepaths_reverse[!str_detect(filtered_filepaths_reverse, pattern = "Blank01_10476351|Blank04_10476351")]
```
:::


# Generate an error model 

::: {.cell layout-align="center"}

```{.r .cell-code}
# Learn errors

source("code/R/loess_error.R")
# This function is from here: worth reading in its entirety
# https://github.com/benjjneb/dada2/issues/1307


# There has been active discussion the past few months that binned quality scores need to use many more bases than continuous quality scores to prevent spurious ASVs. 
# https://github.com/benjjneb/dada2/issues/1307
# As such, I'm bumping up my nbases all the way to 1e10, which seems crazy but hopefully only need to run once. I also remove all blanks from the error model.

# error_models_forward <-
#         learnErrors(filtered_filepaths_forward[!str_detect(filtered_filepaths_forward, "SR_D096|SR_D217|PCR|Blank|AP_D154")],
#                     multithread = 60,
#                     verbose = FALSE,
#                     errorEstimationFunction = loessErrfun_mod4,
#                     nbases = 1e10
#                     )
# notify_me(exists("error_models_forward"), "forward_finished")
# error_models_reverse <-
#         learnErrors(filtered_filepaths_reverse[!str_detect(filtered_filepaths_reverse, "SR_D096|SR_D217|PCR|Blank|AP_D154")],
#                     multithread = 60,
#                     verbose = FALSE,
#                     errorEstimationFunction = loessErrfun_mod4,
#                     nbases = 1e10
#                     )
# notify_me(exists("error_models_reverse"), "reverse_finished")
# write_rds(error_models_forward, file = "data/02_Generate_ASVs/error_models_forward.rds")
# write_rds(error_models_reverse, file = "data/02_Generate_ASVs/error_models_reverse.rds")

error_models_forward <- read_rds("data/02_Generate_ASVs/error_models_forward.rds")
error_models_reverse <- read_rds("data/02_Generate_ASVs/error_models_reverse.rds")
# Plot the errors
# the estimated error rates (black line) are a good fit to the observed rates (points), and the error rates drop with increased quality as expected
plotErrors(error_models_forward,
           nominalQ = TRUE)
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/learn-errors-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
plotErrors(error_models_reverse,
           nominalQ = TRUE)
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/learn-errors-2.png){fig-align='center' width=2100}
:::
:::


Predicted error hews fairly close to observed error, which is good.

# Inferring ASVs on the forward and reverse sequences 


::: {.cell layout-align="center"}

```{.r .cell-code}
# dada_forwards <-
#   dada(new_filtered_filepaths_forward,
#        err = error_models_forward,
#        multithread = 60)
# 
# notify_me(exists("dada_forwards"), message = "Forward done")
# 
# dada_reverses <-
#   dada(new_filtered_filepaths_reverse,
#        err = error_models_reverse,
#        multithread = 60)
# 
# notify_me(exists("dada_reverses"), message = "Reverse done")
# 
# write_rds(dada_forwards,
#           file = "data/02_Generate_ASVs/dada_forwards.rds",
#           compress = "gz")
# 
# write_rds(dada_reverses,
#           file = "data/02_Generate_ASVs/dada_reverses.rds",
#           compress = "gz")

dada_forwards <- read_rds("data/02_Generate_ASVs/dada_forwards.rds")
dada_reverses <- read_rds("data/02_Generate_ASVs/dada_reverses.rds")
```
:::



# Merge forward and reverse ASVs 

::: {.cell layout-align="center"}

```{.r .cell-code}
# merged_amplicons <-
#     mergePairs(dada_forwards,
#                new_filtered_filepaths_forward,
#                dada_reverses,
#                new_filtered_filepaths_reverse,
#                verbose = FALSE)
# notify_me(exists("merged_amplicons"), "We merged")
# write_rds(merged_amplicons,
#           file = "data/02_Generate_ASVs/merged_amplicons.rds",
#           compress = "gz")

merged_amplicons <- read_rds("data/02_Generate_ASVs/merged_amplicons.rds")
```
:::



# Generate a count table! 


::: {.cell layout-align="center"}

```{.r .cell-code}
seqtabs <- makeSequenceTable(merged_amplicons)


# Let's look at the sequence distributions for each run to confirm they're similar
seqtabs %>%
        getSequences %>%
        nchar %>%
        table %>%
        sort
```

::: {.cell-output .cell-output-stdout}
```
.
  479   482   490   492   471   472   484   491   474   481   475   477   485 
    2     2     2     2     3     3     3     3     4     4     5     5     5 
  459   468   473   483   487   476   488   440   461   480   486   489   465 
    6     6     6     6     6     7     7     8     8     8     8     8     9 
  467   470   458   450   464   469   454   463   466   444   448   442   456 
    9     9    10    11    11    11    12    12    12    14    14    15    15 
  478   432   447   462   443   434   449   455   435   453   441   452   457 
   15    16    16    16    17    18    18    18    19    19    20    20    20 
  445   460   438   446   427   433   384   437   374   451   385   386   431 
   21    21    25    25    26    28    29    29    30    30    31    31    31 
  439   422   426   362   388   389   368   383   391   436   376   365   390 
   31    32    32    33    33    33    35    35    36    36    37    38    38 
  404   392   397   407   370   387   429   341   356   393   371   424   361 
   38    39    39    39    40    40    40    41    41    41    42    42    43 
  344   359   380   398   406   409   423   351   420   353   367   381   399 
   44    44    44    44    44    44    44    46    46    47    47    48    48 
  369   400   428   343   373   401   350   382   366   357   360   402   410 
   49    49    49    50    50    50    51    51    52    53    53    53    54 
  412   417   340   364   332   405   336   354   372   395   348   414   352 
   54    54    55    57    58    58    59    59    59    59    60    60    62 
  377   379   413   375   339   355   408   349   378   396   333   338   346 
   62    62    62    63    64    66    66    67    67    68    69    69    69 
  416   419   335   363   394   418   430   334   342   403   345   411   421 
   69    69    70    70    71    71    72    75    75    75    77    77    80 
  347   331   329   330   337   415   324   358   323   326   314   318   295 
   83    86    88    88    89    93   104   113   129   134   136   140   152 
  325   327   292   317   319   298   322   297   315   310   286   309   311 
  155   156   157   159   160   162   162   164   164   170   171   175   175 
  316   328   308   320   293   279   302   425   296   271   280   321   273 
  179   179   180   180   181   182   182   182   188   189   194   194   195 
  294   268   289   303   305   299   263   275   266   300   262   285   304 
  195   198   199   203   207   211   212   215   217   217   220   220   221 
  307   287   265   281   269   306   276   270   259   260   277   284   272 
  224   226   228   228   229   229   231   235   236   240   240   245   248 
  312   261   283   301   264   291   278   288   258   313   282   267   290 
  250   256   259   267   268   272   276   279   281   287   294   296   310 
  274   257   256   255   252   254   253 
  326   351   484  1110  1498  6405 39780 
```
:::
:::


Okay so it looks like a majority of ASVs are length 253 and 254. 

# Check & Remove for Chimeras (Bimeras)


::: {.cell layout-align="center"}

```{.r .cell-code}
# Identify and remove chimeras
# seqtab_nochim <- removeBimeraDenovo(seqtabs,
#                                     multithread = 60)
# 
# write_rds(seqtab_nochim, file = "data/02_Generate_ASVs/seqtab_nochim.rds")

seqtab_nochim <- read_rds("data/02_Generate_ASVs/seqtab_nochim.rds")


asvs <- dim(seqtab_nochim)[2]

# What proportion of counts were removed? 
chim_check <- sum(seqtab_nochim)/sum(seqtabs)
frac_removed <- (1-chim_check)*100
```
:::


We removed 2.4758474% of reads when filtering for chimaeras. 


# Size Selection

I also want to get rid of ASVs that are too big.


::: {.cell layout-align="center"}

```{.r .cell-code}
asv_keeps <- nchar(getSequences(seqtab_nochim)) %in% c(253,254) 


seqtab_nc_len <- seqtab_nochim[,asv_keeps]
```
:::


We removed all ASVs that weren't size 252 or 253.

# Track the sequences through the pipeline 



::: {.cell layout-align="center"}

```{.r .cell-code}
# create a little function to identify number seqs 
getN <- function(x) sum(getUniques(x))


dada_forward_reads <- 
  map_dbl(dada_forwards, getN) 

dada_reverse_reads <- 
    map_dbl(dada_reverses, getN) 

merged_reads <- 
    map_dbl(merged_amplicons, getN) 

sum_filter_df <- 
  filtered_outs %>%
  as.data.frame() %>%
  rownames_to_column(var = "sample_name") %>%
  separate_wider_delim(sample_name, delim = "_", names = c("A","B", "C", "D"), too_many = "drop") %>%
  mutate(sample_name = paste(C,D, sep = "_")) %>%
  group_by(sample_name) %>%
  summarize(input = sum(reads.in),
            filtered = sum(reads.out)) %>%
  filter(filtered > 0)

# Make the table to track the seqs 

new_sample_names <- new_filtered_filepaths_forward %>%
  basename %>%
  str_remove("_R1_filtered.fastq.gz")

stopifnot(new_sample_names == new_filtered_filepaths_reverse %>%
  basename %>%
  str_remove("_R2_filtered.fastq.gz"))

track_df <- data.frame(sample_name = new_sample_names) %>%
  left_join(sum_filter_df) %>%
  cbind(dada_forward_reads,
        dada_reverse_reads,
        merged_reads,
        rowSums(seqtab_nc_len))


head(track_df)
```

::: {.cell-output .cell-output-stdout}
```
                             sample_name  input filtered dada_forward_reads
SR_D096_R1_filtered.fastq.gz     SR_D096   3673     2067               2055
SR_D104_R1_filtered.fastq.gz     SR_D104 566697   330009             318908
SR_D112_R1_filtered.fastq.gz     SR_D112 588600   354264             342734
SR_D120_R1_filtered.fastq.gz     SR_D120 582095   363770             347658
SR_D127_R1_filtered.fastq.gz     SR_D127 486697   300767             287544
SR_D135_R1_filtered.fastq.gz     SR_D135 436446   259431             246484
                             dada_reverse_reads merged_reads
SR_D096_R1_filtered.fastq.gz               2049            2
SR_D104_R1_filtered.fastq.gz             320593       285525
SR_D112_R1_filtered.fastq.gz             342939       286148
SR_D120_R1_filtered.fastq.gz             348423       300154
SR_D127_R1_filtered.fastq.gz             288180       251177
SR_D135_R1_filtered.fastq.gz             246783       199774
                             rowSums(seqtab_nc_len)
SR_D096_R1_filtered.fastq.gz                      2
SR_D104_R1_filtered.fastq.gz                 266934
SR_D112_R1_filtered.fastq.gz                 269281
SR_D120_R1_filtered.fastq.gz                 279349
SR_D127_R1_filtered.fastq.gz                 234882
SR_D135_R1_filtered.fastq.gz                 188732
```
:::

```{.r .cell-code}
# Change column names 
colnames(track_df) <- c("DNA_ID" , "input", "filtered", "denoisedF", "denoisedR", "merged", "nochim")
rownames(track_df) <- track_df$DNA_ID

# Generate a plot to track the reads through our DADA2 pipeline
track_df %>%
  pivot_longer(input:nochim, names_to = "read_type", values_to = "num_reads") %>%
  #left_join(metadata, by = "sample_name") %>% 
  mutate(read_type = fct_relevel(read_type, 
                                 "input", "filtered", "denoisedF", "denoisedR", "merged", "nochim")) %>%
  ggplot(aes(x = read_type, y = num_reads, fill = read_type)) + 
  #facet_grid(~strata) + 
  geom_line(aes(group = DNA_ID)) + 
  geom_point(shape = 21, size = 3, alpha = 0.8, color = "grey") + 
  scale_fill_brewer(palette = "Spectral") + 
  theme_bw() + 
  labs(x = "Filtering Step", y = "Number of Sequences") +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/track-seqs-loess-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
# make track dataframe and edit names to match metadata
track_df_final <- track_df %>%
  mutate(perc_reads_retained = 100 * nochim / input)


hist(track_df_final$perc_reads_retained, breaks = 50)
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/track-seqs-loess-2.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
hist(track_df_final$nochim, breaks = 50)
```

::: {.cell-output-display}
![](../figures/02_Generate_ASVs/track-seqs-loess-3.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
med_read_retained <- median(track_df_final$nochim)
med_perc_retained <- median(track_df_final$perc_reads_retained)

num_asvs <- ncol(seqtab_nc_len)
```
:::


Overall using the updated error model, we retained 2.34517\times 10^{5} reads and 48.2713599 % of reads. We inferred 36599 ASVs.


# Prepare the data for export! 
## 1. ASV Table 


::: {.cell layout-align="center"}

```{.r .cell-code}
############## Modify the ASV names and then save a fasta file! 
# Give headers more manageable names
# First pull the ASV sequences
asv_seqs <- colnames(seqtab_nc_len)

# make headers for our ASV seq fasta file, which will be our asv names
asv_headers <- vector(dim(seqtab_nc_len)[2], mode = "character")

# loop through vector and fill it in with ASV names 

for (i in 1:dim(seqtab_nc_len)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep = "_")
}

# intitution check
head(asv_headers, 20)
```

::: {.cell-output .cell-output-stdout}
```
 [1] ">ASV_1"  ">ASV_2"  ">ASV_3"  ">ASV_4"  ">ASV_5"  ">ASV_6"  ">ASV_7" 
 [8] ">ASV_8"  ">ASV_9"  ">ASV_10" ">ASV_11" ">ASV_12" ">ASV_13" ">ASV_14"
[15] ">ASV_15" ">ASV_16" ">ASV_17" ">ASV_18" ">ASV_19" ">ASV_20"
```
:::

```{.r .cell-code}
##### Rename ASVs in table then write out our ASV fasta file! 

asv_tab <- t(seqtab_nc_len)

## Rename our asvs! 
row.names(asv_tab) <- sub(">", "", asv_headers)
#View(asv_tab)

# Write the count table to a file! 
write.table(asv_tab, "data/02_Generate_ASVs/ASV_counts.tsv", sep = "\t", quote = FALSE, col.names = NA)

# Write out the fasta file for reference later on for what seq matches what ASV
asv_fasta <- c(rbind(asv_headers, asv_seqs))

# Save to a file!
write(asv_fasta, "data/02_Generate_ASVs/ASVs.fasta")

# And save our seqtab_nc_len R Object for taxonomic assignment
row.names(seqtab_nc_len) <- new_sample_names

save(seqtab_nc_len, file = "data/02_Generate_ASVs/seqtab_nc_len.RData")
# And save our meta_track R object
save(track_df_final, file = "data/02_Generate_ASVs/track_df_final.RData")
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
 version  R version 4.2.1 (2022-06-23)
 os       Rocky Linux 9.4 (Blue Onyx)
 system   x86_64, linux-gnu
 ui       X11
 language (EN)
 collate  en_US.UTF-8
 ctype    en_US.UTF-8
 tz       America/New_York
 date     2025-01-02
 pandoc   3.1.1 @ /usr/lib/rstudio-server/bin/quarto/bin/tools/ (via rmarkdown)

─ Packages ───────────────────────────────────────────────────────────────────
 ! package              * version    date (UTC) lib source
 P ade4                   1.7-22     2023-02-06 [?] CRAN (R 4.2.1)
 P ape                    5.8        2024-04-11 [?] CRAN (R 4.2.1)
   Biobase                2.58.0     2022-11-01 [1] Bioconductor
   BiocGenerics         * 0.44.0     2022-11-01 [1] Bioconductor
 P BiocManager            1.30.25    2024-08-28 [?] CRAN (R 4.2.1)
   BiocParallel           1.32.6     2023-03-17 [1] Bioconductor
 P biomformat             1.26.0     2022-11-01 [?] Bioconductor
 P Biostrings           * 2.70.3     2024-03-13 [?] Bioconductor 3.18 (R 4.2.1)
 P bit                    4.5.0.1    2024-12-03 [?] CRAN (R 4.2.1)
 P bit64                  4.5.2      2024-09-22 [?] CRAN (R 4.2.1)
   bitops                 1.0-9      2024-10-03 [1] CRAN (R 4.2.1)
 P cachem                 1.1.0      2024-05-16 [?] CRAN (R 4.2.1)
 P cli                    3.6.3      2024-06-21 [?] CRAN (R 4.2.1)
 P cluster                2.1.3      2022-03-28 [?] CRAN (R 4.2.1)
 P codetools              0.2-18     2020-11-04 [?] CRAN (R 4.2.1)
   colorspace             2.1-1      2024-07-26 [1] CRAN (R 4.2.1)
 P crayon                 1.5.3      2024-06-20 [?] CRAN (R 4.2.1)
   dada2                * 1.26.0     2022-11-01 [1] Bioconductor
 P data.table             1.16.4     2024-12-06 [?] CRAN (R 4.2.1)
   DelayedArray           0.24.0     2022-11-01 [1] Bioconductor
   deldir                 2.0-4      2024-02-28 [1] CRAN (R 4.2.1)
 P devtools               2.4.5      2022-10-11 [?] CRAN (R 4.2.1)
 P digest                 0.6.37     2024-08-19 [?] CRAN (R 4.2.1)
 P dplyr                * 1.1.4      2023-11-17 [?] CRAN (R 4.2.1)
 P ellipsis               0.3.2      2021-04-29 [?] CRAN (R 4.2.1)
 P evaluate               1.0.1      2024-10-10 [?] CRAN (R 4.2.1)
 P fansi                  1.0.6      2023-12-08 [?] CRAN (R 4.2.1)
   farver                 2.1.2      2024-05-13 [1] CRAN (R 4.2.1)
 P fastmap                1.2.0      2024-05-15 [?] CRAN (R 4.2.1)
 P forcats              * 1.0.0      2023-01-29 [?] CRAN (R 4.2.1)
 P foreach                1.5.2      2022-02-02 [?] CRAN (R 4.2.1)
 P fs                     1.6.5      2024-10-30 [?] CRAN (R 4.2.1)
 P generics               0.1.3      2022-07-05 [?] CRAN (R 4.2.1)
   GenomeInfoDb         * 1.34.9     2023-02-02 [1] Bioconductor
   GenomeInfoDbData       1.2.9      2024-12-14 [1] Bioconductor
   GenomicAlignments      1.34.1     2023-03-09 [1] Bioconductor
   GenomicRanges          1.50.2     2022-12-16 [1] Bioconductor
   ggplot2              * 3.5.1      2024-04-23 [1] CRAN (R 4.2.1)
 P glue                   1.8.0      2024-09-30 [?] CRAN (R 4.2.1)
   gtable                 0.3.6      2024-10-25 [1] CRAN (R 4.2.1)
 P hms                    1.1.3      2023-03-21 [?] CRAN (R 4.2.1)
 P htmltools              0.5.8.1    2024-04-04 [?] CRAN (R 4.2.1)
 P htmlwidgets            1.6.4      2023-12-06 [?] CRAN (R 4.2.1)
 P httpuv                 1.6.15     2024-03-26 [?] CRAN (R 4.2.1)
   hwriter                1.3.2.1    2022-04-08 [1] CRAN (R 4.2.1)
 P igraph                 2.1.2      2024-12-07 [?] CRAN (R 4.2.1)
   interp                 1.1-6      2024-01-26 [1] CRAN (R 4.2.1)
   IRanges              * 2.32.0     2022-11-01 [1] Bioconductor
 P iterators              1.0.14     2022-02-05 [?] CRAN (R 4.2.1)
   jpeg                   0.1-10     2022-11-29 [1] CRAN (R 4.2.1)
 P jsonlite               1.8.9      2024-09-20 [?] CRAN (R 4.2.1)
 P knitr                  1.49       2024-11-08 [?] CRAN (R 4.2.1)
   labeling               0.4.3      2023-08-29 [1] CRAN (R 4.2.1)
 P later                  1.4.1      2024-11-27 [?] CRAN (R 4.2.1)
 P lattice                0.20-45    2021-09-22 [?] CRAN (R 4.2.1)
   latticeExtra           0.6-30     2022-07-04 [1] CRAN (R 4.2.1)
 P lifecycle              1.0.4      2023-11-07 [?] CRAN (R 4.2.1)
 P lubridate            * 1.9.4      2024-12-08 [?] CRAN (R 4.2.1)
 P magrittr               2.0.3      2022-03-30 [?] CRAN (R 4.2.1)
 P MASS                   7.3-57     2022-04-22 [?] CRAN (R 4.2.1)
 P Matrix                 1.6-5      2024-01-11 [?] CRAN (R 4.2.1)
   MatrixGenerics         1.10.0     2022-11-01 [1] Bioconductor
   matrixStats            1.4.1      2024-09-08 [1] CRAN (R 4.2.1)
 P memoise                2.0.1      2021-11-26 [?] CRAN (R 4.2.1)
 P mgcv                   1.8-40     2022-03-29 [?] CRAN (R 4.2.1)
 P mime                   0.12       2021-09-28 [?] CRAN (R 4.2.1)
 P miniUI                 0.1.1.1    2018-05-18 [?] CRAN (R 4.2.1)
 P multtest               2.54.0     2022-11-01 [?] Bioconductor
   munsell                0.5.1      2024-04-01 [1] CRAN (R 4.2.1)
 P NatParksPalettes     * 0.2.0      2022-10-09 [?] CRAN (R 4.2.1)
 P nlme                   3.1-157    2022-03-25 [?] CRAN (R 4.2.1)
 P pacman                 0.5.1      2019-03-11 [?] CRAN (R 4.2.1)
   patchwork            * 1.3.0.9000 2024-12-14 [1] Github (thomasp85/patchwork@2695a9f)
 P permute                0.9-7      2022-01-27 [?] CRAN (R 4.2.1)
 P phyloseq             * 1.46.0     2023-10-24 [?] Bioconductor
 P pillar                 1.9.0      2023-03-22 [?] CRAN (R 4.2.1)
 P pkgbuild               1.4.5      2024-10-28 [?] CRAN (R 4.2.1)
 P pkgconfig              2.0.3      2019-09-22 [?] CRAN (R 4.2.1)
 P pkgload                1.4.0      2024-06-28 [?] CRAN (R 4.2.1)
   plyr                   1.8.9      2023-10-02 [1] CRAN (R 4.2.1)
   png                    0.1-8      2022-11-29 [1] CRAN (R 4.2.1)
 P profvis                0.4.0      2024-09-20 [?] CRAN (R 4.2.1)
 P promises               1.3.2      2024-11-28 [?] CRAN (R 4.2.1)
 P purrr                * 1.0.2      2023-08-10 [?] CRAN (R 4.2.1)
 P R6                     2.5.1      2021-08-19 [?] CRAN (R 4.2.1)
   RColorBrewer           1.1-3      2022-04-03 [1] CRAN (R 4.2.1)
 P Rcpp                 * 1.0.13-1   2024-11-02 [?] CRAN (R 4.2.1)
   RcppParallel           5.1.9      2024-08-19 [1] CRAN (R 4.2.1)
   RCurl                  1.98-1.16  2024-07-11 [1] CRAN (R 4.2.1)
 P readr                * 2.1.5      2024-01-10 [?] CRAN (R 4.2.1)
 P remotes                2.5.0      2024-03-17 [?] CRAN (R 4.2.1)
   renv                   1.0.3      2023-09-19 [1] CRAN (R 4.2.1)
   reshape2               1.4.4      2020-04-09 [1] CRAN (R 4.2.1)
 P rhdf5                  2.42.1     2023-04-07 [?] Bioconductor
 P rhdf5filters           1.10.1     2023-03-24 [?] Bioconductor
 P Rhdf5lib               1.20.0     2022-11-01 [?] Bioconductor
 P rlang                  1.1.4      2024-06-04 [?] CRAN (R 4.2.1)
 P rmarkdown              2.29       2024-11-04 [?] CRAN (R 4.2.1)
   Rsamtools              2.14.0     2022-11-01 [1] Bioconductor
 P rstudioapi             0.17.1     2024-10-22 [?] CRAN (R 4.2.1)
   S4Vectors            * 0.36.2     2023-02-26 [1] Bioconductor
   scales                 1.3.0      2023-11-28 [1] CRAN (R 4.2.1)
 P sessioninfo            1.2.2      2021-12-06 [?] CRAN (R 4.2.1)
 P shiny                  1.10.0     2024-12-14 [?] CRAN (R 4.2.1)
   ShortRead              1.56.1     2022-11-18 [1] Bioconductor
 P stringi                1.8.4      2024-05-06 [?] CRAN (R 4.2.1)
 P stringr              * 1.5.1      2023-11-14 [?] CRAN (R 4.2.1)
   SummarizedExperiment   1.28.0     2022-11-01 [1] Bioconductor
 P survival               3.3-1      2022-03-03 [?] CRAN (R 4.2.1)
 P tibble               * 3.2.1      2023-03-20 [?] CRAN (R 4.2.1)
 P tidyr                * 1.3.1      2024-01-24 [?] CRAN (R 4.2.1)
 P tidyselect             1.2.1      2024-03-11 [?] CRAN (R 4.2.1)
 P tidyverse            * 2.0.0      2023-02-22 [?] CRAN (R 4.2.1)
 P timechange             0.3.0      2024-01-18 [?] CRAN (R 4.2.1)
 P tzdb                   0.4.0      2023-05-12 [?] CRAN (R 4.2.1)
 P urlchecker             1.0.1      2021-11-30 [?] CRAN (R 4.2.1)
 P usethis                3.1.0      2024-11-26 [?] CRAN (R 4.2.1)
 P utf8                   1.2.4      2023-10-22 [?] CRAN (R 4.2.1)
 P vctrs                  0.6.5      2023-12-01 [?] CRAN (R 4.2.1)
 P vegan                  2.6-8      2024-08-28 [?] CRAN (R 4.2.1)
 P vroom                  1.6.5      2023-12-05 [?] CRAN (R 4.2.1)
 P wacolors             * 0.3.1      2022-03-01 [?] CRAN (R 4.2.1)
 P withr                  3.0.2      2024-10-28 [?] CRAN (R 4.2.1)
 P xfun                   0.49       2024-10-31 [?] CRAN (R 4.2.1)
 P xtable                 1.8-4      2019-04-21 [?] CRAN (R 4.2.1)
   XVector              * 0.38.0     2022-11-01 [1] Bioconductor
 P yaml                   2.3.10     2024-07-26 [?] CRAN (R 4.2.1)
   zlibbioc               1.44.0     2022-11-01 [1] Bioconductor

 [1] /local/workdir/arp277/AAI_PondStratification_2023/renv/library/R-4.2/x86_64-pc-linux-gnu
 [2] /home/arp277/.cache/R/renv/sandbox/R-4.2/x86_64-pc-linux-gnu/55a30a3c

 P ── Loaded and on-disk path mismatch.

──────────────────────────────────────────────────────────────────────────────
```
:::
:::