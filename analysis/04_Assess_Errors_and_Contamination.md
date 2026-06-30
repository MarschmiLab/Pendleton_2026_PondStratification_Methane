---
title: "Assess Errors and Contamination" 
author: "Augustus Pendleton"
date: "03 January, 2025"
knitr: 
  opts_chunk: 
    fig.path: ../figures/04_Assess_Errors_and_Contamination/
editor_options: 
  chunk_output_type: console
---




# Goals of our Pre-Processing File

We will work here in this document to remove any unncessary ASVs or samples, such as: 

1. Mitochondria ASVs. 
2. Chloroplast ASVs.  
3. Deal with the controls:  
    a. ASVs found in the controls.  
    b. Control samples themselves.  
4. Mock ASVs/Mock Community.  
5. Samples that have too few reads for reasonable ecological analysis.


## Load Packages and Functions


::: {.cell layout-align="center"}

```{.r .cell-code}
# Load Packages
pacman::p_load(phyloseq, Biostrings, dada2, microViz, tidyverse, install = FALSE)

knitr::write_bib(file = "data/04_Assess_Errors_and_Contamination/packages.bib")

source("code/R/plotting_aesthetics.R")
```
:::


## Load the data!


::: {.cell layout-align="center"}

```{.r .cell-code}
# Load in the raw_phyloseq data from DADA2_workflow.Rmd
load("data/03_Assign_Taxonomy/raw_physeq.RData")

raw_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 36599 taxa and 186 samples ]
tax_table()   Taxonomy Table:    [ 36599 taxa by 9 taxonomic ranks ]
```
:::

```{.r .cell-code}
load("data/02_Generate_ASVs/track_df_final.RData")
```
:::


# Add metadata to physeq


::: {.cell layout-align="center"}

```{.r .cell-code}
sample_data(raw_physeq) <- track_df_final
```
:::


# Remove unnecessary taxa

We will need to remove the ASVs that are mitochondria or chloroplast


::: {.cell layout-align="center"}

```{.r .cell-code}
# Make a new phyloseq object without the mitochondria, chloroplast or mock community

noMitoChloroCJMock_physeq <- 
  raw_physeq %>%
  # Remove the mitochondria ASVs.  #NOTE THERE WAS A TYPO HERE IN CLASS! 
  subset_taxa(Family != "Mitochondria" | is.na(Family)) %>%
  # Remove the chloroplast ASVs 
  subset_taxa( Order !="Chloroplast" | is.na(Order)) %>%
  # # remove the mock community and its ASVs 
  # prune_samples(!sample_names(.) %in% c("Zymo_Mock"), .) %>%
  # Now we will remove any ASVs of count 0
  prune_taxa(taxa_sums(.) > 0, .)

# Let's take a look 
noMitoChloroCJMock_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 34064 taxa and 186 samples ]
sample_data() Sample Data:       [ 186 samples by 8 sample variables ]
tax_table()   Taxonomy Table:    [ 34064 taxa by 9 taxonomic ranks ]
```
:::

```{.r .cell-code}
# How many taxa have we removed so far? 
num_ASVs_rm <- ntaxa(raw_physeq) - ntaxa(noMitoChloroCJMock_physeq)
cat("We removed ", num_ASVs_rm, " ASVs")
```

::: {.cell-output .cell-output-stdout}
```
We removed  2535  ASVs
```
:::

```{.r .cell-code}
# Proportion of original data maintained
prop_ASV_rm <- 100* ntaxa(noMitoChloroCJMock_physeq)/ntaxa(raw_physeq)
cat("We retained ", prop_ASV_rm, "% of taxa")
```

::: {.cell-output .cell-output-stdout}
```
We retained  93.07358 % of taxa
```
:::
:::



## Remove Control samples 

Next, we will need to remove ASVs that seem to be contamination based on our controls


::: {.cell layout-align="center"}

```{.r .cell-code}
#3. Control samples.  
# Create a vector with the control samples 

control_samples <- c("PCR_Blanks", "SR_D096", "SR_D217", "AP_D154", "PCR_Blank")

# Which taxa are in the control samples? 
control_physeq <- 
  noMitoChloroCJMock_physeq %>%
  # Identify control samples
  subset_samples(., (DNA_ID %in% control_samples)) %>%
  # make sure to remove the ASVs that were not in the controls 
  prune_taxa(taxa_sums(.) > 0, .)

# Check out the phyloseq object 
control_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 7 taxa and 5 samples ]
sample_data() Sample Data:       [ 5 samples by 8 sample variables ]
tax_table()   Taxonomy Table:    [ 7 taxa by 9 taxonomic ranks ]
```
:::

```{.r .cell-code}
# vector of control ASVs
control_ASVs <- 
  data.frame(control_physeq@tax_table)$ASV

# Plot the abundance of control ASVs across the 4 samples 
control_physeq %>%
  plot_bar(., "ASV", fill = "ASV")
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/rm-controls-1.png){fig-align='center' width=100%}
:::

```{.r .cell-code}
# Plot the abundance of control ASVs across the 4 samples 
control_physeq %>%
  plot_bar(., "ASV", fill = "DNA_ID")
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/rm-controls-2.png){fig-align='center' width=100%}
:::

```{.r .cell-code}
 # Make a phyloseq object with only the control ASVs in it 
 controlASVs_physeq <- 
   noMitoChloroCJMock_physeq %>%
   subset_taxa(., ASV %in% control_ASVs)
 
 # Check it out
 controlASVs_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 7 taxa and 186 samples ]
sample_data() Sample Data:       [ 186 samples by 8 sample variables ]
tax_table()   Taxonomy Table:    [ 7 taxa by 9 taxonomic ranks ]
```
:::

```{.r .cell-code}
 # Let's take a look at the plot 
  controlASVs_physeq %>%
   ps_mutate(Sample_or_Control = ifelse(DNA_ID%in%control_samples, "Control","Sample")) %>%
   plot_bar(., "Sample_or_Control", fill="Sample_or_Control")+ 
  facet_wrap(~ASV, scales = "free") + 
   labs(title = "All Control ASV Abundance in Samples vs Controls") 
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/rm-controls-3.png){fig-align='center' width=100%}
:::

```{.r .cell-code}
# Hmm - these are ASVs that are quite abundant in our samples!
  
# I think we should remove these three ASVs:
  
asvs_to_remove <- c("ASV_29502", "ASV_35838", "ASV_8480")
  
noMitoChloroCJMock_physeq@tax_table %>%
  data.frame() %>%
  filter(ASV %in% asvs_to_remove)
```

::: {.cell-output .cell-output-stdout}
```
                ASV  Kingdom           Phylum               Class
ASV_8480   ASV_8480 Bacteria Actinobacteriota      Actinobacteria
ASV_29502 ASV_29502 Bacteria   Fusobacteriota       Fusobacteriia
ASV_35838 ASV_35838 Bacteria   Proteobacteria Gammaproteobacteria
                        Order               Family         Genus  Species
ASV_8480  Propionibacteriales Propionibacteriaceae Cutibacterium     <NA>
ASV_29502     Fusobacteriales     Leptotrichiaceae  Leptotrichia buccalis
ASV_35838     Pseudomonadales    Marinobacteraceae  Marinobacter     <NA>
                                                                                                                                                                                                                                                                ASVseqs
ASV_8480  TACGTAGGGTGCGAGCGTTGTCCGGATTTATTGGGCGTAAAGGGCTCGTAGGTGGTTGATCGCGTCGGAAGTGTAATCTTGGGGCTTAACCCTGAGCGTGCTTTCGATACGGGTTGACTTGAGGAAGGTAGGGGAGAATGGAATTCCTGGTGGAGCGGTGGAATGCGCAGATATCAGGAGGAACACCAGTGGCGAAGGCGGTTCTCTGGGCCTTTCCTGACGCTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
ASV_29502 TACGTATGTCGCAAGCGTTATCCGGAATTATTGGGCATAAAGGGCATCTAGGCGGCCAGACAAGTCTGGGGTGAAAACTTGCGGCTCAACCGCAAGCCTGCCCTGGAAACTGTTTGGCTAGAGTGCTGGAGAGGTGGACGGAACTGCACGAGTAGAGGTGAAATTCGTAGATATGTGCAGGAATGCCGATGATGAAGATAGTTCACTGGACGGTAACTGACGCTGAAGTGCGAAAGCTGGGGGAGCGAACAGG
ASV_35838 TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCGCGTAGGTGGTTAGGTAAGCGAGATGTGAAAGCCCCGGGCTTAACCTGGGAACGGCATTTCGAACTGTCTGACTAGAGTGTGGTAGAGGGTAGTGGAATTTCCTGTGTAGCGGTGAAATGCGTAGATATAGGAAGGAACACCAGTGGCGAAGGCGGCTACCTGGACCAACACTGACACTGAGGTGCGAAAGCGTGGGGAGCAAACAGG
```
:::

```{.r .cell-code}
noCONTROLSMitoChloroCJMock_physeq <- 
  noMitoChloroCJMock_physeq %>%
  subset_taxa(., !(ASV %in% asvs_to_remove))%>%
  # Now remove control samples
  subset_samples(., (!DNA_ID %in% control_samples)) %>%
  # Remove ASVs with 0 counts. 
  prune_taxa(taxa_sums(.) > 0, .) 

# Check out the phyloseq object 
noCONTROLSMitoChloroCJMock_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 34061 taxa and 181 samples ]
sample_data() Sample Data:       [ 181 samples by 8 sample variables ]
tax_table()   Taxonomy Table:    [ 34061 taxa by 9 taxonomic ranks ]
```
:::

```{.r .cell-code}
# After filtering we have removed a total of how many ASVs? 
total_ASVs_rm <- ntaxa(raw_physeq) - ntaxa(noCONTROLSMitoChloroCJMock_physeq)
total_ASVs_rm
```

::: {.cell-output .cell-output-stdout}
```
[1] 2538
```
:::
:::



**Removing ASVs!**  

- There were 36599 ASVs in our raw physeq

- A total of 2538 were removed in our filtering steps.

- Now, we have a total of 34061

# Evaluating reverse complements


::: {.cell layout-align="center"}

```{.r .cell-code}
# Pull out Taxa Table
tax_table <- tax_table(noCONTROLSMitoChloroCJMock_physeq) %>% as.data.frame()

# Grab ASV Sequences and Names
asv_names <- tax_table$ASV
asv_seqs <- tax_table$ASVseqs

asv_rev_comp <- matrix(nrow=length(asv_seqs), ncol = length(asv_seqs)) # Create empty comparison matrix

rownames(asv_rev_comp) <- asv_names
colnames(asv_rev_comp) <- asv_names

asv_dna <- DNAStringSet(asv_seqs) # Convert sequences to Biostrings

asv_rev_dna <- reverseComplement(asv_dna) # Construct reverse complement

for(i in 1:length(asv_seqs)){ # For each asv sequence...
  match_vec <- asv_dna[i] == asv_rev_dna # Compare it to the reverse complement of every other sequence...
  asv_rev_comp[,i] <- match_vec # Write that logical vector as a new column 
}


cat("For",sum(asv_rev_comp) / 2,"ASVs, the reverse complement will need to be removed") # Find how many TRUEs (matches) we have, divide by 2 because each pair occurs twice
```

::: {.cell-output .cell-output-stdout}
```
For 0 ASVs, the reverse complement will need to be removed
```
:::
:::


Awesome, no reverse complements in our data!

# Evaluate the Sequencing Depth 

::: {.cell layout-align="center"}

```{.r .cell-code}
# Calcuate the sum of the seqs in each sample
seqSums_df <- 
  noCONTROLSMitoChloroCJMock_physeq %>%
  otu_table() %>%
  # Take the sum of each column of the ASV matrix 
  colSums() %>%
  data.frame() %>%
  rownames_to_column(var = "DNA_ID")
  
# Fix column name in 2nd column 
colnames(seqSums_df)[2] <- "TotalSeqs"

seqSums_df_meta <- seqSums_df %>%
  left_join(track_df_final)

# Plot it 
# histogram plot 
seqSums_df_meta %>%
  ggplot(aes(x = TotalSeqs)) + 
  geom_histogram(bins = 50) + 
  labs(title = "Histogram of Raw Sequence Counts per sample")
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/unnamed-chunk-2-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
min <- min(seqSums_df$TotalSeqs)

total_reads <- sum(seqSums_df$TotalSeqs)

min_sample <- seqSums_df$DNA_ID[seqSums_df$TotalSeqs==min]
```
:::


The minimum sequencing depth is 4.2822\times 10^{4}reads in sample SR_D195

# Evaluating Accuracy

I compare which ASVs I observe in our mock sequencing compared to which ASVs should be present


::: {.cell layout-align="center"}

```{.r .cell-code}
# Check the mock commmunity 
mock_physeq <- noCONTROLSMitoChloroCJMock_physeq %>%
  subset_samples(.,(DNA_ID=="Zymo_Mock")) %>%
  prune_taxa(taxa_sums(.) > 0, .)

tax_table(mock_physeq)[,1:8] # Look at what taxa are there
```

::: {.cell-output .cell-output-stdout}
```
Taxonomy Table:     [17 taxa by 8 taxonomic ranks]:
          ASV         Kingdom    Phylum           Class                
ASV_83    "ASV_83"    "Bacteria" "Firmicutes"     "Bacilli"            
ASV_132   "ASV_132"   "Bacteria" "Firmicutes"     "Bacilli"            
ASV_167   "ASV_167"   "Bacteria" "Proteobacteria" "Gammaproteobacteria"
ASV_173   "ASV_173"   "Bacteria" "Firmicutes"     "Bacilli"            
ASV_178   "ASV_178"   "Bacteria" "Firmicutes"     "Bacilli"            
ASV_189   "ASV_189"   "Bacteria" "Proteobacteria" "Gammaproteobacteria"
ASV_194   "ASV_194"   "Bacteria" "Firmicutes"     "Bacilli"            
ASV_223   "ASV_223"   "Bacteria" "Proteobacteria" "Gammaproteobacteria"
ASV_605   "ASV_605"   "Bacteria" "Proteobacteria" "Gammaproteobacteria"
ASV_7637  "ASV_7637"  "Bacteria" NA               NA                   
ASV_10550 "ASV_10550" "Bacteria" NA               NA                   
ASV_15474 "ASV_15474" "Bacteria" NA               NA                   
ASV_22444 "ASV_22444" NA         NA               NA                   
ASV_25243 "ASV_25243" "Bacteria" NA               NA                   
ASV_29287 "ASV_29287" "Bacteria" NA               NA                   
ASV_29288 "ASV_29288" "Bacteria" NA               NA                   
ASV_29289 "ASV_29289" "Bacteria" NA               NA                   
          Order              Family               Genus                 
ASV_83    "Lactobacillales"  "Lactobacillaceae"   "Limosilactobacillus" 
ASV_132   "Lactobacillales"  "Listeriaceae"       "Listeria"            
ASV_167   "Enterobacterales" "Enterobacteriaceae" "Escherichia-Shigella"
ASV_173   "Staphylococcales" "Staphylococcaceae"  "Staphylococcus"      
ASV_178   "Bacillales"       "Bacillaceae"        "Bacillus"            
ASV_189   "Enterobacterales" "Enterobacteriaceae" "Salmonella"          
ASV_194   "Lactobacillales"  "Enterococcaceae"    "Enterococcus"        
ASV_223   "Pseudomonadales"  "Pseudomonadaceae"   "Pseudomonas"         
ASV_605   "Enterobacterales" "Enterobacteriaceae" "Salmonella"          
ASV_7637  NA                 NA                   NA                    
ASV_10550 NA                 NA                   NA                    
ASV_15474 NA                 NA                   NA                    
ASV_22444 NA                 NA                   NA                    
ASV_25243 NA                 NA                   NA                    
ASV_29287 NA                 NA                   NA                    
ASV_29288 NA                 NA                   NA                    
ASV_29289 NA                 NA                   NA                    
          Species   
ASV_83    NA        
ASV_132   NA        
ASV_167   NA        
ASV_173   NA        
ASV_178   NA        
ASV_189   NA        
ASV_194   NA        
ASV_223   NA        
ASV_605   "enterica"
ASV_7637  NA        
ASV_10550 NA        
ASV_15474 NA        
ASV_22444 NA        
ASV_25243 NA        
ASV_29287 NA        
ASV_29288 NA        
ASV_29289 NA        
```
:::

```{.r .cell-code}
otu_matrix <- otu_table(mock_physeq) %>% as.matrix() # Will use this matrix later

cat("DADA2 inferred", ntaxa(mock_physeq), "ASVs present in the Mock Community.")
```

::: {.cell-output .cell-output-stdout}
```
DADA2 inferred 17 ASVs present in the Mock Community.
```
:::

```{.r .cell-code}
#Who are they in the mock community? 

mock_seqs <- tax_table(mock_physeq) %>%
  as.data.frame() %>%
  select(ASV, ASVseqs)


#### Compare our ASVs from the mock community to the reference fasta!
mock_reference <- getSequences("data/04_Assess_Errors_and_Contamination/mock_amplicons.fasta")

matches <- mock_seqs %>%
  rowwise() %>%
  mutate(Match = any(grepl(ASVseqs, mock_reference))) # Check each asv to the mock references

match_asv <- matches %>%
  filter(Match) %>%
  pull(ASV) # Pull out asvs that did match reference

nonmatch_asv <- matches %>%
  filter(!Match) %>%
  pull(ASV) # Pull out asvs that didn't match reference

total_mock_reads <- sum(otu_matrix)
matched_reads <- sum(otu_matrix[match_asv])
err_reads <- sum(otu_matrix[nonmatch_asv])

top_err_reads <- max(otu_matrix[nonmatch_asv])


cat("DADA2 inferred ", length(nonmatch_asv), "erroneous ASVs out of the mock community")
```

::: {.cell-output .cell-output-stdout}
```
DADA2 inferred  8 erroneous ASVs out of the mock community
```
:::

```{.r .cell-code}
err_rate <- err_reads/total_mock_reads

cat("Erroneous matches represented ", 100* err_rate, "% of total reads in the mock")
```

::: {.cell-output .cell-output-stdout}
```
Erroneous matches represented  0.03426914 % of total reads in the mock
```
:::

```{.r .cell-code}
max_nonmatch <- top_err_reads / total_mock_reads

otu_matrix[match_asv]
```

::: {.cell-output .cell-output-stdout}
```
OTU Table:          [9 taxa and 1 samples]
                     taxa are rows
        Zymo_Mock
ASV_83      74875
ASV_132     42737
ASV_167     34113
ASV_173     33399
ASV_178     32773
ASV_189     28604
ASV_194     27993
ASV_223     21237
ASV_605      4728
```
:::

```{.r .cell-code}
otu_matrix[nonmatch_asv]
```

::: {.cell-output .cell-output-stdout}
```
OTU Table:          [8 taxa and 1 samples]
                     taxa are rows
          Zymo_Mock
ASV_7637         49
ASV_10550        25
ASV_15474        11
ASV_22444         5
ASV_25243         4
ASV_29287         3
ASV_29288         3
ASV_29289         3
```
:::
:::


There were 8 erroneous ASVs inferred, with no taxonomy assigned below Bacteria. They also don't look anything like the other mock sequences. Our error rate was pretty good at 0.0342691%. The largest number of reads for an erroneous ASV was 49 reads, which corresponded to a relative abundance of 0.0163028%. This makes me a little uneasy that some rare ASVs shouldn't be trusted. Other MiSeq data from these ponds showed less diversity, ~10,000 ASVs, so some of these erroneous ASVs could be from our deeper sequencing depth and binned quality scores. That said, deeper sequencing depth should allow us to find more ASVs overall, so it's reasonable that we will have more ASVs in this dataset. Overall, we're going to enter into a grey area in terms of how many ASVs we want to maintain. 

So we're gonna test some combinations of prevalence and abundance that will give us a little more confidence if we do want to work with some rare taxa.

# Remove ASVs too rare to be trustworthy


::: {.cell layout-align="center"}

```{.r .cell-code}
max_abund <- noCONTROLSMitoChloroCJMock_physeq %>%
  otu_table() %>%
  as.matrix() %>%
  apply(1,max) 

ggplot(data.frame(reads = max_abund), aes(x = reads)) + 
  geom_histogram() + 
  scale_x_log10()
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/check-max-abundance-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
ggplot(data.frame(reads = max_abund), aes(x = reads)) + 
  geom_histogram() + 
  scale_x_log10(limits = c(1,10))
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/check-max-abundance-2.png){fig-align='center' width=2100}
:::
:::


Most taxa are very rare - this makes sense! The question is what prevalence cut-off do we want to use?



::: {.cell layout-align="center"}

```{.r .cell-code}
otu_matrix <- otu_table(noCONTROLSMitoChloroCJMock_physeq) %>%
  as.matrix()

rowSums( otu_matrix > 0) %>%
  data.frame(samples_observed = .) %>%
  ggplot(aes(x = samples_observed)) + 
  geom_histogram()
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/check-prevalence-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
prev_vector <- rowSums( otu_matrix > 0)

prev_vector %>%
  data.frame(samples_observed = .) %>%
  ggplot(aes(x = samples_observed)) + 
  geom_histogram() + 
  scale_x_continuous(limits = c(0,10))
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/check-prevalence-2.png){fig-align='center' width=2100}
:::
:::


WOW - half of our ASVs are only observed in a single sample!


::: {.cell layout-align="center"}

```{.r .cell-code}
stopifnot(all(names(max_abund) == names(prev_vector)))

expand.grid(c(2:10), c(1:10)) %>%
  rename(Min_Abund = Var1, Min_Samples = Var2) %>%
  rowwise()%>%
  mutate(ASVs = sum(max_abund >= Min_Abund & prev_vector >= Min_Samples)) %>%
  ggplot(aes(x = Min_Abund, y = Min_Samples,
             label = ASVs, fill = ASVs)) + 
  geom_tile() + 
  geom_text(size = 3, aes(color = ASVs > 13000), show.legend = FALSE)  +
  scale_fill_viridis_c(option = "inferno") + 
  scale_color_manual(values = c("white","black")) + 
  theme(legend.position = "none")
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/prevalence-vs-abundance-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
stopifnot(all(names(taxa_sums(noCONTROLSMitoChloroCJMock_physeq))==names(max_abund)))

expand.grid(c(2:10), c(1:10)) %>%
  rename(Min_Abund = Var1, Min_Samples = Var2) %>%
  rowwise()%>%
  mutate(ASVs = sum(taxa_sums(noCONTROLSMitoChloroCJMock_physeq)[max_abund >= Min_Abund & prev_vector >= Min_Samples])/sum(taxa_sums(noCONTROLSMitoChloroCJMock_physeq)),
         ASVs = round(ASVs, 4)) %>%
  ggplot(aes(x = Min_Abund, y = Min_Samples,
             label = ASVs, fill = ASVs)) + 
  geom_tile() + 
  geom_text(size = 3, aes(color = ASVs > .99), show.legend = FALSE)  +
  scale_fill_viridis_c(option = "inferno") + 
  scale_color_manual(values = c("white","black")) + 
  theme(legend.position = "none")
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/prevalence-vs-abundance-2.png){fig-align='center' width=2100}
:::
:::


So this is hard - where do we draw the line? Recognizing that this is ultimately arbitrary, I'm going to go with a minimum prevalence of 3 or more samples, and a minimum observed abundance of 5 reads. That way, we'll retain 99.01% of total reads in the dataset, and 11,185 ASVs.


::: {.cell layout-align="center"}

```{.r .cell-code}
nonrare_taxa <- taxa_names(noCONTROLSMitoChloroCJMock_physeq)[max_abund >= 5 & prev_vector >= 3]

preprocessed_physeq <- noCONTROLSMitoChloroCJMock_physeq %>%
  subset_taxa(ASV %in% nonrare_taxa) %>%
  subset_taxa(!(ASV %in% nonmatch_asv)) %>%
  subset_samples(.,(DNA_ID!="Zymo_Mock")) %>%
  prune_taxa(taxa_sums(.) > 0, .) 

preprocessed_physeq %>%
  otu_table() %>%
  as.matrix() %>%
  apply(1,max) %>%
  data.frame(reads = .) %>%
  ggplot(aes(x = reads)) + 
  geom_histogram() + 
  scale_x_log10()
```

::: {.cell-output-display}
![](../figures/04_Assess_Errors_and_Contamination/remove-rare-asvs-1.png){fig-align='center' width=2100}
:::
:::



# Save preprocessed phyloseq!

::: {.cell layout-align="center"}

```{.r .cell-code}
save(preprocessed_physeq, file = "data/04_Assess_Errors_and_Contamination/preprocessed_physeq.RData")
```
:::



# Session Information 

::: {.cell layout-align="center"}

```{.r .cell-code}
# Reproducibility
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
 date     2025-01-03
 pandoc   3.1.1 @ /usr/lib/rstudio-server/bin/quarto/bin/tools/ (via rmarkdown)

─ Packages ───────────────────────────────────────────────────────────────────
 ! package              * version   date (UTC) lib source
 P ade4                   1.7-22    2023-02-06 [?] CRAN (R 4.2.1)
 P ape                    5.8       2024-04-11 [?] CRAN (R 4.2.1)
   Biobase                2.58.0    2022-11-01 [1] Bioconductor
   BiocGenerics         * 0.44.0    2022-11-01 [1] Bioconductor
 P BiocManager            1.30.25   2024-08-28 [?] CRAN (R 4.2.1)
   BiocParallel           1.32.6    2023-03-17 [1] Bioconductor
 P biomformat             1.26.0    2022-11-01 [?] Bioconductor
 P Biostrings           * 2.70.3    2024-03-13 [?] Bioconductor 3.18 (R 4.2.1)
   bitops                 1.0-9     2024-10-03 [1] CRAN (R 4.2.1)
 P cachem                 1.1.0     2024-05-16 [?] CRAN (R 4.2.1)
 P cli                    3.6.2     2023-12-11 [?] CRAN (R 4.2.1)
 P cluster                2.1.3     2022-03-28 [?] CRAN (R 4.2.1)
 P codetools              0.2-18    2020-11-04 [?] CRAN (R 4.2.1)
   colorspace             2.1-1     2024-07-26 [1] CRAN (R 4.2.1)
 P crayon                 1.5.3     2024-06-20 [?] CRAN (R 4.2.1)
   dada2                * 1.26.0    2022-11-01 [1] Bioconductor
 P data.table             1.16.4    2024-12-06 [?] CRAN (R 4.2.1)
   DelayedArray           0.24.0    2022-11-01 [1] Bioconductor
   deldir                 2.0-4     2024-02-28 [1] CRAN (R 4.2.1)
 P devtools               2.4.5     2022-10-11 [?] CRAN (R 4.2.1)
 P digest                 0.6.37    2024-08-19 [?] CRAN (R 4.2.1)
 P dplyr                * 1.1.4     2023-11-17 [?] CRAN (R 4.2.1)
 P ellipsis               0.3.2     2021-04-29 [?] CRAN (R 4.2.1)
 P evaluate               1.0.1     2024-10-10 [?] CRAN (R 4.2.1)
 P fansi                  1.0.6     2023-12-08 [?] CRAN (R 4.2.1)
   farver                 2.1.2     2024-05-13 [1] CRAN (R 4.2.1)
 P fastmap                1.2.0     2024-05-15 [?] CRAN (R 4.2.1)
 P forcats              * 1.0.0     2023-01-29 [?] CRAN (R 4.2.1)
 P foreach                1.5.2     2022-02-02 [?] CRAN (R 4.2.1)
 P fs                     1.6.5     2024-10-30 [?] CRAN (R 4.2.1)
 P generics               0.1.3     2022-07-05 [?] CRAN (R 4.2.1)
   GenomeInfoDb         * 1.34.9    2023-02-02 [1] Bioconductor
   GenomeInfoDbData       1.2.9     2024-12-14 [1] Bioconductor
   GenomicAlignments      1.34.1    2023-03-09 [1] Bioconductor
   GenomicRanges          1.50.2    2022-12-16 [1] Bioconductor
   ggplot2              * 3.5.1     2024-04-23 [1] CRAN (R 4.2.1)
 P glue                   1.8.0     2024-09-30 [?] CRAN (R 4.2.1)
   gtable                 0.3.6     2024-10-25 [1] CRAN (R 4.2.1)
 P hms                    1.1.3     2023-03-21 [?] CRAN (R 4.2.1)
 P htmltools              0.5.8.1   2024-04-04 [?] CRAN (R 4.2.1)
 P htmlwidgets            1.6.4     2023-12-06 [?] CRAN (R 4.2.1)
 P httpuv                 1.6.15    2024-03-26 [?] CRAN (R 4.2.1)
   hwriter                1.3.2.1   2022-04-08 [1] CRAN (R 4.2.1)
 P igraph                 2.1.2     2024-12-07 [?] CRAN (R 4.2.1)
   interp                 1.1-6     2024-01-26 [1] CRAN (R 4.2.1)
   IRanges              * 2.32.0    2022-11-01 [1] Bioconductor
 P iterators              1.0.14    2022-02-05 [?] CRAN (R 4.2.1)
   jpeg                   0.1-10    2022-11-29 [1] CRAN (R 4.2.1)
 P jsonlite               1.8.9     2024-09-20 [?] CRAN (R 4.2.1)
 P knitr                  1.49      2024-11-08 [?] CRAN (R 4.2.1)
   labeling               0.4.3     2023-08-29 [1] CRAN (R 4.2.1)
 P later                  1.4.1     2024-11-27 [?] CRAN (R 4.2.1)
 P lattice                0.20-45   2021-09-22 [?] CRAN (R 4.2.1)
   latticeExtra           0.6-30    2022-07-04 [1] CRAN (R 4.2.1)
 P lifecycle              1.0.4     2023-11-07 [?] CRAN (R 4.2.1)
 P lubridate            * 1.9.4     2024-12-08 [?] CRAN (R 4.2.1)
 P magrittr               2.0.3     2022-03-30 [?] CRAN (R 4.2.1)
 P MASS                   7.3-57    2022-04-22 [?] CRAN (R 4.2.1)
 P Matrix                 1.6-5     2024-01-11 [?] CRAN (R 4.2.1)
   MatrixGenerics         1.10.0    2022-11-01 [1] Bioconductor
   matrixStats            1.4.1     2024-09-08 [1] CRAN (R 4.2.1)
 P memoise                2.0.1     2021-11-26 [?] CRAN (R 4.2.1)
 P mgcv                   1.8-40    2022-03-29 [?] CRAN (R 4.2.1)
   microViz             * 0.12.6    2025-01-02 [1] https://david-barnett.r-universe.dev (R 4.2.1)
 P mime                   0.12      2021-09-28 [?] CRAN (R 4.2.1)
 P miniUI                 0.1.1.1   2018-05-18 [?] CRAN (R 4.2.1)
 P multtest               2.54.0    2022-11-01 [?] Bioconductor
   munsell                0.5.1     2024-04-01 [1] CRAN (R 4.2.1)
 P NatParksPalettes     * 0.2.0     2022-10-09 [?] CRAN (R 4.2.1)
 P nlme                   3.1-157   2022-03-25 [?] CRAN (R 4.2.1)
 P pacman                 0.5.1     2019-03-11 [?] CRAN (R 4.2.1)
 P permute                0.9-7     2022-01-27 [?] CRAN (R 4.2.1)
 P phyloseq             * 1.46.0    2023-10-24 [?] Bioconductor
 P pillar                 1.9.0     2023-03-22 [?] CRAN (R 4.2.1)
 P pkgbuild               1.4.5     2024-10-28 [?] CRAN (R 4.2.1)
 P pkgconfig              2.0.3     2019-09-22 [?] CRAN (R 4.2.1)
 P pkgload                1.4.0     2024-06-28 [?] CRAN (R 4.2.1)
   plyr                   1.8.9     2023-10-02 [1] CRAN (R 4.2.1)
   png                    0.1-8     2022-11-29 [1] CRAN (R 4.2.1)
 P profvis                0.4.0     2024-09-20 [?] CRAN (R 4.2.1)
 P promises               1.3.2     2024-11-28 [?] CRAN (R 4.2.1)
 P purrr                * 1.0.2     2023-08-10 [?] CRAN (R 4.2.1)
 P R6                     2.5.1     2021-08-19 [?] CRAN (R 4.2.1)
   RColorBrewer           1.1-3     2022-04-03 [1] CRAN (R 4.2.1)
 P Rcpp                 * 1.0.13-1  2024-11-02 [?] CRAN (R 4.2.1)
   RcppParallel           5.1.9     2024-08-19 [1] CRAN (R 4.2.1)
   RCurl                  1.98-1.16 2024-07-11 [1] CRAN (R 4.2.1)
 P readr                * 2.1.5     2024-01-10 [?] CRAN (R 4.2.1)
 P remotes                2.5.0     2024-03-17 [?] CRAN (R 4.2.1)
   renv                   1.0.3     2023-09-19 [1] CRAN (R 4.2.1)
   reshape2               1.4.4     2020-04-09 [1] CRAN (R 4.2.1)
 P rhdf5                  2.42.1    2023-04-07 [?] Bioconductor
 P rhdf5filters           1.10.1    2023-03-24 [?] Bioconductor
 P Rhdf5lib               1.20.0    2022-11-01 [?] Bioconductor
 P rlang                  1.1.4     2024-06-04 [?] CRAN (R 4.2.1)
 P rmarkdown              2.29      2024-11-04 [?] CRAN (R 4.2.1)
   Rsamtools              2.14.0    2022-11-01 [1] Bioconductor
 P rstudioapi             0.17.1    2024-10-22 [?] CRAN (R 4.2.1)
   S4Vectors            * 0.36.2    2023-02-26 [1] Bioconductor
   scales                 1.3.0     2023-11-28 [1] CRAN (R 4.2.1)
 P sessioninfo            1.2.2     2021-12-06 [?] CRAN (R 4.2.1)
 P shiny                  1.10.0    2024-12-14 [?] CRAN (R 4.2.1)
   ShortRead              1.56.1    2022-11-18 [1] Bioconductor
 P stringi                1.8.4     2024-05-06 [?] CRAN (R 4.2.1)
 P stringr              * 1.5.1     2023-11-14 [?] CRAN (R 4.2.1)
   SummarizedExperiment   1.28.0    2022-11-01 [1] Bioconductor
 P survival               3.3-1     2022-03-03 [?] CRAN (R 4.2.1)
 P tibble               * 3.2.1     2023-03-20 [?] CRAN (R 4.2.1)
 P tidyr                * 1.3.1     2024-01-24 [?] CRAN (R 4.2.1)
 P tidyselect             1.2.1     2024-03-11 [?] CRAN (R 4.2.1)
 P tidyverse            * 2.0.0     2023-02-22 [?] CRAN (R 4.2.1)
 P timechange             0.3.0     2024-01-18 [?] CRAN (R 4.2.1)
 P tzdb                   0.4.0     2023-05-12 [?] CRAN (R 4.2.1)
 P urlchecker             1.0.1     2021-11-30 [?] CRAN (R 4.2.1)
 P usethis                3.1.0     2024-11-26 [?] CRAN (R 4.2.1)
 P utf8                   1.2.4     2023-10-22 [?] CRAN (R 4.2.1)
 P vctrs                  0.6.5     2023-12-01 [?] CRAN (R 4.2.1)
 P vegan                  2.6-8     2024-08-28 [?] CRAN (R 4.2.1)
   viridisLite            0.4.2     2023-05-02 [1] CRAN (R 4.2.1)
 P wacolors             * 0.3.1     2022-03-01 [?] CRAN (R 4.2.1)
 P withr                  3.0.2     2024-10-28 [?] CRAN (R 4.2.1)
 P xfun                   0.49      2024-10-31 [?] CRAN (R 4.2.1)
 P xtable                 1.8-4     2019-04-21 [?] CRAN (R 4.2.1)
   XVector              * 0.38.0    2022-11-01 [1] Bioconductor
 P yaml                   2.3.10    2024-07-26 [?] CRAN (R 4.2.1)
   zlibbioc               1.44.0    2022-11-01 [1] Bioconductor

 [1] /local/workdir/arp277/AAI_PondStratification_2023/renv/library/R-4.2/x86_64-pc-linux-gnu
 [2] /home/arp277/.cache/R/renv/sandbox/R-4.2/x86_64-pc-linux-gnu/55a30a3c

 P ── Loaded and on-disk path mismatch.

──────────────────────────────────────────────────────────────────────────────
```
:::
:::
