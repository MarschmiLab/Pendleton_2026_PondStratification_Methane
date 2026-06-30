---
title: "Build a Phylogenetic Tree" 
author: "Augustus Pendleton"
date: "03 January, 2025"
knitr: 
  opts_chunk: 
    fig.path: ../figures/05_Build_Tree/
editor_options: 
  chunk_output_type: console
---



# Purpose of this document

Here, I build a phylogenetic tree, for later use in phylogenetically weighted richness and distance measures. 

The goal of this document is to create a phylogenetic tree from the processed data and add it to the phyloseq object.

Calculating the root heights takes awhile - it typically takes ~ 1.25 hrs to render this doc.

# Load Packages and Functions

::: {.cell layout-align="center"}

```{.r .cell-code}
# Load Packages
pacman::p_load(phyloseq, ggtree, patchwork, tidytree, phytools, tidyverse, install = FALSE)

knitr::write_bib(file = "data/05_Build_Tree/packages.bib")

# load colors and shapes
source("code/R/plotting_aesthetics.R")
```
:::



# Load data


::: {.cell layout-align="center"}

```{.r .cell-code}
# Load in the raw_phyloseq data from DADA2_workflow.Rmd
load("data/04_Assess_Errors_and_Contamination/preprocessed_physeq.RData")

preprocessed_physeq
```

::: {.cell-output .cell-output-stdout}
```
phyloseq-class experiment-level object
otu_table()   OTU Table:         [ 11185 taxa and 180 samples ]
sample_data() Sample Data:       [ 180 samples by 8 sample variables ]
tax_table()   Taxonomy Table:    [ 11185 taxa by 9 taxonomic ranks ]
```
:::
:::



# Write ASV Fasta file

::: {.cell layout-align="center"}

```{.r .cell-code}
# first pull taxonomic table from phyloseq object
# contains ASV and sequences
tax_table <- preprocessed_physeq@tax_table %>% as.data.frame() %>% 
  select(ASV, ASVseqs)

# add > symbol to ASV names for file formatting
tax_table$ASV <- paste0(">",tax_table$ASV)

# bind ASVs and sequences together in one long character
seqs_fasta <- c(rbind(tax_table$ASV, tax_table$ASVseqs))

# write seqs_fasta out as a fasta file
write(seqs_fasta, file = "data/05_Build_Tree/preprocessed_asvs.fasta")
```
:::



# MAFFT for Alignment

This step aligns the ASV fasta from phyloseq_preprocessing and outputs an aligned fasta file. Note that you should be running this from the project's home directory!


::: {.cell layout-align="center" engine.opts='-l'}

```{.bash .cell-code}

# Run MAFFT on file
# I am using auto options for now (instead of specifying arguments)
# MAFFT automatically recognizes that it is a nucleotide alignment

# Set seed (not sure if relevant but not taking chances)
RANDOM=31491

/programs/mafft/bin/mafft --auto --quiet data/05_Build_Tree/preprocessed_asvs.fasta > data/05_Build_Tree/aligned_asvs.fasta 

```
:::



# FastTree

This section of code takes the aligned fasta file and runs it through Fast Tree to output an unrooted tree. It also takes awhile. The end of the logfile will tell you relevant information on who the tree was built. 


::: {.cell layout-align="center" engine.opts='-l'}

```{.bash .cell-code}
#add to path
export PATH=/programs/FastTree-2.1.11:$PATH

# run command
# -nt indicates it is a nucleotide alignment 
# -gtr sets the model to a generalized time-reversible model 
# -fastest speeds up the process and reduces memory usage (recommended for >50,000 sequences) - check if gtr is neighbor-joining
# takes aligned_seqs fasta file as input and outputs unrooted.tree
# saves log file as fasttree.log (includes intermediate trees, settings, and model details)
# Again, setting seed, not sure that it's necessary
RANDOM=31491
FastTree -gtr -nt -fastest -quiet -log data/05_Build_Tree/fasttree.log data/05_Build_Tree/aligned_asvs.fasta  > data/05_Build_Tree/unrooted.tree

```
:::


# Plot with ggtree

First load tree and add to phyloseq object


::: {.cell layout-align="center" fig.dim='[12,6]'}

```{.r .cell-code}
# read tree file
tree <- read.tree("data/05_Build_Tree/unrooted.tree") 
```
:::




# Rooting our tree


::: {.cell layout-align="center"}

```{.r .cell-code}
# Find ASVs that are Archaea
arch_asvs <- tax_table(preprocessed_physeq) %>%
  as.data.frame() %>%
  filter(Kingdom == "Archaea") %>%
  pull(ASV)

# Find the node that encompasses all Archaea
arch_node <- findMRCA(tree, tips = arch_asvs, type = "node")

# Root the tree at that node
arch_root_tree <- ape::root(tree, node = arch_node, resolve.root = TRUE)
is.rooted(arch_root_tree)
```

::: {.cell-output .cell-output-stdout}
```
[1] TRUE
```
:::

```{.r .cell-code}
# Merge with our physeq
arch_root_physeq <- merge_phyloseq(preprocessed_physeq, arch_root_tree)

# Plot
ggtree(arch_root_physeq) + 
  geom_tippoint(aes(color = Kingdom))
```

::: {.cell-output-display}
![](../figures/05_Build_Tree/first-tree-view-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
ggtree(arch_root_physeq) +
  geom_tippoint(aes(color = Phylum))
```

::: {.cell-output-display}
![](../figures/05_Build_Tree/first-tree-view-2.png){fig-align='center' width=2100}
:::
:::


Okay, our tree looks pretty good. However, we see some very long bacterial outgroups that I am suspicious of. There seem to be three main outgroups, which are rarely annotated at even the Phylum level

# Looking at their branch lengths


::: {.cell layout-align="center"}

```{.r .cell-code}
# We can trim our trim by limiting how far branches are allow to be from the root
rootedTree <- phy_tree(arch_root_physeq)


# Here, we find the node number of each tip
nodes <- purrr::map_dbl(rootedTree$tip.label, function(x,y)which(y==x),y=rootedTree$tip.label)

# We'll name it, just to stay consistent
names(nodes) <- rootedTree$tip.label

# Then, we'll calculate the height from the root for each tip (node)
heights <- purrr::map_dbl(nodes, nodeheight, tree = rootedTree, .progress = TRUE)

range(heights)
```

::: {.cell-output .cell-output-stdout}
```
[1]  0.18853 18.50773
```
:::

```{.r .cell-code}
ggplot(data.frame(height = heights),
       aes(x = height)) + 
  geom_histogram() + 
  scale_y_log10() 
```

::: {.cell-output-display}
![](../figures/05_Build_Tree/visualizing-root-heights-1.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
head(sort(heights, decreasing = TRUE), 40)
```

::: {.cell-output .cell-output-stdout}
```
ASV_13488 ASV_12972  ASV_9411  ASV_9471  ASV_7133 ASV_11539  ASV_8504 ASV_13905 
 18.50773  17.05447  15.71548  15.23981  14.86964  14.51216  14.48531  14.05812 
 ASV_4973  ASV_6394  ASV_3931 ASV_12918 ASV_12549 ASV_14147  ASV_9918  ASV_5207 
 13.05853  12.58915  12.57896  12.51854  10.57552  10.28047  10.08300   9.36017 
ASV_11114  ASV_8905 ASV_11419  ASV_9981  ASV_7873 ASV_14214  ASV_7014  ASV_4542 
  9.35175   9.32223   8.23169   8.16752   8.16558   7.81130   7.74260   7.73840 
ASV_10219  ASV_5084  ASV_8260  ASV_5299 ASV_14300  ASV_9382  ASV_9713 ASV_15003 
  7.73684   7.72339   7.71016   7.70978   7.59724   7.46114   7.27233   6.22192 
ASV_15838 ASV_13731  ASV_9863 ASV_10218  ASV_1104 ASV_10132  ASV_3304  ASV_1204 
  6.20544   5.45903   4.98025   4.93444   3.43555   3.13680   3.07972   3.07963 
```
:::

```{.r .cell-code}
# We define some arbitrary heights to filter our tree by
cutoffs <- c(1.5, 1.75, 1.85, 2, 3.5, Inf)

# Find which ASVs would be disqualifed based on these heights
cut_asvs <- purrr::map(cutoffs, \(x)names(heights)[heights>x])

names(cut_asvs) <- paste0("RootHeight_", cutoffs)

# Now, produce multiple physeq objects which have had those long tips removed
subset_physeqs <- list()
for(cut_i in 1:length(cut_asvs)){
  subset_physeqs[[cut_i]] <- subset_taxa(arch_root_physeq, !ASV %in% cut_asvs[[cut_i]])
}

names(subset_physeqs) <- paste0("RootHeight_", cutoffs)

# Plot each tree
plots <- purrr::map(subset_physeqs, function(x)x%>%
               ggtree()+
               geom_tippoint(aes(color=Kingdom), size=1.5)+
                 xlim(c(0,12)))

# Visualize - which cutoff seems reasonable?
wrap_plots(plotlist = plots, ncol = 1)
```

::: {.cell-output-display}
![](../figures/05_Build_Tree/visualizing-root-heights-2.png){fig-align='center' width=2100}
:::
:::


To me, it looks like limiting distance from the root somewhere between 1.5 and 1.75 would be best. I want to look at some of those long outgroups. For the ASVs that we're dropping, what are their counts? There is still that kinda weird outgroup though - can we zoom in there?


::: {.cell layout-align="center"}

```{.r .cell-code}
ggtree(subset_physeqs$RootHeight_1.75) + 
  geom_tiplab()
```

::: {.cell-output-display}
![](../figures/05_Build_Tree/looking-at-weird-outgrup-1.png){fig-align='center' width=3600}
:::
:::


ASV_5089 is quite nan outlier. Let's see who they are


::: {.cell layout-align="center"}

```{.r .cell-code}
subset_physeqs$RootHeight_1.85 %>%
  tax_table %>%
  data.frame %>%
  filter(ASV %in% c("ASV_5089", "ASV_7984"))
```

::: {.cell-output .cell-output-stdout}
```
              ASV  Kingdom         Phylum        Class          Order
ASV_7984 ASV_7984 Bacteria Proteobacteria         <NA>           <NA>
ASV_5089 ASV_5089 Bacteria    Chloroflexi Chloroflexia Chloroflexales
                 Family Genus Species
ASV_7984           <NA>  <NA>    <NA>
ASV_5089 Roseiflexaceae  <NA>    <NA>
                                                                                                                                                                                                                                                               ASVseqs
ASV_7984 TACGGGAGGGGCAAGTGTTGTTCGGTTTGATTGGGCGTAAAGGGAGTGTAGGTGGACTTTTAGGTTGTTTTTGAAAGGCTTGTGTTTATCAGAAGCAATAAAAACAAAACCGATAGTCTTGGGTCATAAAGAGGGAAGTAGAATTATTGGTGGAGCAGTCACACGCTTTGATCTCAATAGGAATACCAAAGCTGAAGAGAGCTTCCTGGTTATGTACCGACACTGAGTCTCGAAAGCATGGATAGTCAAGGGG
ASV_5089 GACAGAGGGGGCAAGCGTTGTCCGGAGTTACTGGGCGTAAAGCGCACGCAGGCGGCACGGCAAGTGGGGTGTGAAAGCGGGCGGCTTAACCGCCCGAGGCCATCTCAGACTGCCGCGCTCGAGCCGTTCAGAGGTCCCTCGAATTGCCGGTGTAGTGGTGAAATGCGTAGAGATCGGCAGGAAGACCCACGGGGAAGCCAGGGGACTGGGAACGTGCTGACGCTCAGGTGCGAGAGCGTGGGGAGCGAACCGG
```
:::
:::


Okay, it's a chloroflexi. This is bore out by a BLAST search too - that makes me feel like our tree is if fairly good company. Are we being too harsh? 


::: {.cell layout-align="center"}

```{.r .cell-code}
long_tips <- sort(heights[heights < 2], decreasing = TRUE) %>% head(10) %>% names()

subset_physeqs$RootHeight_2 %>%
  tax_table %>%
  data.frame %>%
  filter(ASV %in% long_tips)
```

::: {.cell-output .cell-output-stdout}
```
                ASV  Kingdom         Phylum               Class
ASV_10255 ASV_10255 Bacteria           <NA>                <NA>
ASV_1251   ASV_1251 Bacteria Proteobacteria Alphaproteobacteria
ASV_7984   ASV_7984 Bacteria Proteobacteria                <NA>
ASV_3472   ASV_3472 Bacteria           <NA>                <NA>
ASV_12486 ASV_12486 Bacteria           <NA>                <NA>
ASV_6938   ASV_6938 Bacteria           <NA>                <NA>
ASV_14141 ASV_14141 Bacteria Proteobacteria                <NA>
ASV_9187   ASV_9187 Bacteria Proteobacteria                <NA>
ASV_3411   ASV_3411 Bacteria   Bacteroidota         Bacteroidia
ASV_5089   ASV_5089 Bacteria    Chloroflexi        Chloroflexia
                       Order         Family Genus Species
ASV_10255               <NA>           <NA>  <NA>    <NA>
ASV_1251       Rickettsiales           <NA>  <NA>    <NA>
ASV_7984                <NA>           <NA>  <NA>    <NA>
ASV_3472                <NA>           <NA>  <NA>    <NA>
ASV_12486               <NA>           <NA>  <NA>    <NA>
ASV_6938                <NA>           <NA>  <NA>    <NA>
ASV_14141               <NA>           <NA>  <NA>    <NA>
ASV_9187                <NA>           <NA>  <NA>    <NA>
ASV_3411  Sphingobacteriales     env.OPS 17  <NA>    <NA>
ASV_5089      Chloroflexales Roseiflexaceae  <NA>    <NA>
                                                                                                                                                                                                                                                                 ASVseqs
ASV_10255 TACGGGGGGAGCAAGCGTTATTCATACGGACTGGGCGTAAAGCGTCTTTAGGTGGTTTTTGGAAGGTTAACGTCAAAAACTCAGAGGGTGACTTTGGAATGTACGTTAAGACCAAATTTCTAGAGTTTATTAGGGGTTGGTAGTATTCCTTCAGGAGGGTTAAAATTCTTAGATAGAAGGAAGAGAGTCATGGGTGAAGACAACCAACTAGGATAAACTGACACCAAAGGACTAAAGCATGGGGAGCGATCGGG
ASV_1251   TACGAGGGGAGCAAGCGTTATACGGTTAAACTGGGCGTAAAGGGTTCTTCGGTGAAAAAATGTATGAAAGTGGCAAAATTTTAAGTGGTAACCTTAAACGTTCACTTTTACTATTTTTTTAGAGTCTAATAAGGGTTAGCGTTATTCCATCAAGAGAGTTAAAATGCGTAGACTGATGGACGAGGGCCTTGGGCGAAGGCAGCTAACAATATTAGACTGACACTTAGGGACGAAAGCATGGGGAGCGATCGGG
ASV_7984   TACGGGAGGGGCAAGTGTTGTTCGGTTTGATTGGGCGTAAAGGGAGTGTAGGTGGACTTTTAGGTTGTTTTTGAAAGGCTTGTGTTTATCAGAAGCAATAAAAACAAAACCGATAGTCTTGGGTCATAAAGAGGGAAGTAGAATTATTGGTGGAGCAGTCACACGCTTTGATCTCAATAGGAATACCAAAGCTGAAGAGAGCTTCCTGGTTATGTACCGACACTGAGTCTCGAAAGCATGGATAGTCAAGGGG
ASV_3472  AACGGGGGGGACGAGTGTTACTCAACTTGACTGGGCGTAAAGGGCAATTAGACGGCCTCTCCGGTGGTCGGTCAAAGATCGAAGCCCAACTTCGATTGGGCCGACCATACCGAGAGGCTAGAGTTTGGTAGGGGGCAGCAGTACCCCCAGTGTAGAGGTAAAATTCGGTGATATTGGGGGGACTACCGCCGAGCGAAGGCCGCTGCCTGGTCCGAAACTGACGTTGAAAGGCGAAAGCGTGGGGAGCAAACAGG
ASV_12486 AAAACGGGGGGGGCAGGTGTTACTCGACATGACTGGGCGTAAAGGGCAACTAGGCGGCTTCGCCGGTAAGAGGTTAAAGGCCGGTTTTACCGGTTTGGCCTTTTAGACGGCTGAGCTTGAGTTCGGTAGGGGGTGGTGGTACCTTCGGTGTAGAGGTAAAATTCGGTGATACCGGAGGGACCAACGGCCGGCGAAGGCAACCATCTGGTCCGTAACTGACGCTGAAAGGCAAAAGCATGGGGAGCAAACAGGAT
ASV_6938  AACGGATGGTGCAAGTCTTTAATCTCGTGACTAGGTGTAAAAGGCCACAGAGGGGGTTGTTTGCCGTGCTAGTTCAAAGACGAGGCTCGTAGCCTTGGACCTCCTAGCAAACGATTCAACTGGAATAATCTAGAGGTTCAGGATACCTTTAATGTAAAGGTGAAATTTGTAGAAATTAAAGGGATGGCCGGTGGCGAAAGCGCTGAACCATAGACTATTGACCCTGAAGTGCTAAAGCGTGGGGAGCAAATGGG
ASV_14141  ATACGGGAGGAATAAGCATTATTCATAGTGACTTGGCGTTTAGGGTATTCCGGTGGTATATGCTATATTATTTGAAATACTTGCGGACAACGGGAGAATGATGTTTTATAAAATTATACTAGAGTTGATAGAGGTTACGGGTATGGTAAGATGAGCAATGAAATGCAGATATACTTATCAGAACACCAGAGGCGAAGGCTCGTTTCTTGGTACAACTGACACTTGCGTACTAAAGCTTGGGGATCAAACGGGA
ASV_9187  TACGGGAGGAACAAGCGTTATTCATAGTGACTTGGCGTTTAGGGTATTCTGGTGGCTAATTATCACTTAATTTGAAATACTTGCGGGCAACGGAAGAATGTTGTTTTGTAAGATAATTAGCTCGAGTTGATAAGGGTTATGGGTATGGTAAGAGGAACAATGAAATGTTATGAGACTTACTGGAACACCAAAGGCGGAGGCACGTTTCTTGGTACAACTGACACTCGCGTACTAAAGCTTGGGGATCAAACGGG
ASV_3411   GACGAAGGATGCAAGCGTTATCCGGATTCATTGGGTTTAAAGGGAGCGTAGGTGGATTGATAAGTCAGTGGTGAAAGCCCTCAGCTTAACTGAGGAACTGCCATTGATACTGTTGATCTTGAGTATGGTTGCTGTGGGCGGAATATGACATGTAGAGGTGAAATTCATAGAGATGTCATAGAACACCGATTGCGAAGGCAGCTCACAAAGCCATTACTGACACTGAGGCTCGAAAGTGCGGGGATCAAACAGG
ASV_5089   GACAGAGGGGGCAAGCGTTGTCCGGAGTTACTGGGCGTAAAGCGCACGCAGGCGGCACGGCAAGTGGGGTGTGAAAGCGGGCGGCTTAACCGCCCGAGGCCATCTCAGACTGCCGCGCTCGAGCCGTTCAGAGGTCCCTCGAATTGCCGGTGTAGTGGTGAAATGCGTAGAGATCGGCAGGAAGACCCACGGGGAAGCCAGGGGACTGGGAACGTGCTGACGCTCAGGTGCGAGAGCGTGGGGAGCGAACCGG
```
:::
:::


Hmm, we start to pick up some classification at ASV_3411. And I blasted those top eight. Getting a whole lot of nothing, sometimes unculturued bacteria, and a few mitochondria/chloroplast hits. Also, weirdly, some urease hits. I feel good about our 1.75 cut-off then. 

# Looking at feature counts


::: {.cell layout-align="center"}

```{.r .cell-code}
arch_root_physeq %>%
  transform_sample_counts(function(x) {x/sum(x)}) %>%
  subset_taxa(., ASV %in% cut_asvs[["RootHeight_1.75"]]) %>%
  otu_table() %>%
  rowSums() %>% 
  sort
```

::: {.cell-output .cell-output-stdout}
```
   ASV_14300    ASV_13488    ASV_14141    ASV_11419    ASV_12918    ASV_14147 
4.091717e-05 5.304863e-05 6.117260e-05 6.181821e-05 6.236183e-05 6.273188e-05 
   ASV_15838    ASV_14214    ASV_13731    ASV_15003    ASV_12972    ASV_11539 
6.527394e-05 6.581098e-05 6.632851e-05 7.238713e-05 7.503862e-05 7.897622e-05 
   ASV_13905    ASV_12549     ASV_9713    ASV_12190    ASV_10218    ASV_11114 
7.934139e-05 9.183299e-05 1.015755e-04 1.069462e-04 1.117190e-04 1.211471e-04 
   ASV_10219     ASV_9863     ASV_9981     ASV_9918     ASV_9685     ASV_9382 
1.239370e-04 1.262279e-04 1.303467e-04 1.315912e-04 1.389367e-04 1.432337e-04 
   ASV_10462     ASV_9471     ASV_8905     ASV_7984    ASV_10132     ASV_8504 
1.443157e-04 1.498568e-04 1.710909e-04 1.746487e-04 1.763721e-04 1.792324e-04 
   ASV_10255     ASV_9187     ASV_7873     ASV_9411     ASV_7110     ASV_8260 
1.840804e-04 1.845164e-04 1.952816e-04 2.139964e-04 2.361592e-04 2.382614e-04 
    ASV_6639     ASV_7133     ASV_7014     ASV_6394     ASV_5696     ASV_5207 
2.488508e-04 2.846617e-04 3.264848e-04 3.338124e-04 3.722194e-04 4.108432e-04 
    ASV_4974     ASV_6938     ASV_5148     ASV_5084     ASV_5299     ASV_4973 
4.177046e-04 4.243224e-04 4.637401e-04 4.723319e-04 4.893674e-04 4.987981e-04 
    ASV_4619     ASV_4542     ASV_3931     ASV_3849     ASV_3304     ASV_2434 
6.234678e-04 6.330390e-04 8.724577e-04 8.927055e-04 1.244557e-03 2.182069e-03 
    ASV_1891     ASV_1333     ASV_1408     ASV_1204     ASV_1251     ASV_1104 
3.349059e-03 4.849995e-03 4.984887e-03 6.579321e-03 6.600434e-03 9.228068e-03 
     ASV_632      ASV_590      ASV_430 
2.117603e-02 2.391677e-02 3.651348e-02 
```
:::
:::


Okay, some of these taxa are not totally rare. Let's look at ASV632, ASV590, and ASV430


::: {.cell layout-align="center"}

```{.r .cell-code}
arch_root_physeq %>%
  tax_table %>%
  data.frame %>%
  filter(ASV %in% c("ASV_632", "ASV_590", "ASV_430"))
```

::: {.cell-output .cell-output-stdout}
```
            ASV  Kingdom Phylum Class Order Family Genus Species
ASV_430 ASV_430 Bacteria   <NA>  <NA>  <NA>   <NA>  <NA>    <NA>
ASV_632 ASV_632 Bacteria   <NA>  <NA>  <NA>   <NA>  <NA>    <NA>
ASV_590 ASV_590 Bacteria   <NA>  <NA>  <NA>   <NA>  <NA>    <NA>
                                                                                                                                                                                                                                                              ASVseqs
ASV_430 ATACGAGGGGAGCAAGTGTTATACGGTCAAACTGGGCGTACAGCGTTCTTTGATTGAGGATGGGAGCACACCAGAATAGTGGGGTAGAAAACTCCGACCGTGCTGTGAACCCTTCTTCTTGTGTTAAATCGGCGTGGGTGGTACTTTTAGTAAAGCGTTGCTATGCTATGACTCTAAAGGGACGGCCATAGGGGAAGCCCACCCACGAGGTTTGACAGACGTCGAGGAACGAAAGCGTGGGGCGCAAACGGGA
ASV_632 TACGAGGGGAGCGAGTGTTATACGGTCAAACTGGGCGTTAAGCATTCTAAAGCTGCCTTGTGGAGAGTCTGTAGGTACGCCGAGGCTGAAACCCTCGCTCTTTACAGAGACCGCAGGGCTTGCGTCAAGTAGGAGTTGGCGGTACACCCTGATTAGCGTTGCAATGCGATGACACAAGGTGGACCTCCCTGGGAGCAGTCAGCCAACTAGACTTGACGGACGCCGATGAATGAAAGCGTGGGGAGCGAACGGG
ASV_590 TACGAGGGGAGCAAGTGTTCTACGGTCAAACTGGGCGTAAAGGGTTCTCCGGCGGAAGTGGGCGTGTAGGATGAGAGCATTCCGCCTGTTAAGCGGGATCGTCTCCTAAACTCCATTTCATGAGTTGGAGCGGCGAGGGCGGAAGTCCAGGACGAGCGTTAGCATGCTTAGACGCCTGGAGGACGGCCACGGGCGCAGGCCTCCCTCGAGCTCCGACTGACGCTTCGGAACGAAAGCGTGGGGAGCGATCGGG
```
:::
:::


Hmmm, still not classified down to the Bacterial level, pretty much nothing on blast, and they had long tip lengths. I feel good about removing them. 

# Final tree


::: {.cell layout-align="center"}

```{.r .cell-code}
trim_tree_physeq <- subset_physeqs[["RootHeight_1.75"]]



# Can we re-root?
trim_tree <- phy_tree(trim_tree_physeq)

new_arch_asvs <- trim_tree_physeq %>%
  tax_table() %>%
  data.frame() %>%
  filter(Kingdom == "Archaea") %>%
  pull(ASV)


new_arch_node <- findMRCA(trim_tree, tips =  new_arch_asvs, type = "node")

# Root the tree at that node
new_arch_root_tree <- ape::root(trim_tree, node = new_arch_node, resolve.root = TRUE)

is.rooted(new_arch_root_tree)
```

::: {.cell-output .cell-output-stdout}
```
[1] TRUE
```
:::

```{.r .cell-code}
# Merge with our physeq

trim_tree_physeq@phy_tree <- NULL

new_arch_root_physeq <- merge_phyloseq(trim_tree_physeq, new_arch_root_tree)

ggtree(new_arch_root_physeq) + 
  geom_tippoint(aes(color = Phylum))
```

::: {.cell-output-display}
![](../figures/05_Build_Tree/trimmed-tree-1.png){fig-align='center' width=2100}
:::
:::


Looks great! I am satisfied

# Saving our final trimmed-up tree


::: {.cell layout-align="center"}

```{.r .cell-code}
trim_tree_physeq <- new_arch_root_physeq

save(trim_tree_physeq, file = "data/05_Build_Tree/trim_tree_physeq.RData")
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
 ! package           * version    date (UTC) lib source
 P ade4                1.7-22     2023-02-06 [?] CRAN (R 4.2.1)
 P ape               * 5.8        2024-04-11 [?] CRAN (R 4.2.1)
 P aplot               0.2.4      2024-12-17 [?] CRAN (R 4.2.1)
   Biobase             2.58.0     2022-11-01 [1] Bioconductor
   BiocGenerics        0.44.0     2022-11-01 [1] Bioconductor
 P BiocManager         1.30.25    2024-08-28 [?] CRAN (R 4.2.1)
 P biomformat          1.26.0     2022-11-01 [?] Bioconductor
 P Biostrings          2.70.3     2024-03-13 [?] Bioconductor 3.18 (R 4.2.1)
   bitops              1.0-9      2024-10-03 [1] CRAN (R 4.2.1)
 P cachem              1.1.0      2024-05-16 [?] CRAN (R 4.2.1)
 P cli                 3.6.2      2023-12-11 [?] CRAN (R 4.2.1)
 P cluster             2.1.3      2022-03-28 [?] CRAN (R 4.2.1)
 P clusterGeneration   1.3.8      2023-08-16 [?] CRAN (R 4.2.1)
 P coda                0.19-4.1   2024-01-31 [?] CRAN (R 4.2.1)
 P codetools           0.2-18     2020-11-04 [?] CRAN (R 4.2.1)
   colorspace          2.1-1      2024-07-26 [1] CRAN (R 4.2.1)
 P combinat            0.0-8      2012-10-29 [?] CRAN (R 4.2.1)
 P crayon              1.5.3      2024-06-20 [?] CRAN (R 4.2.1)
 P data.table          1.16.4     2024-12-06 [?] CRAN (R 4.2.1)
 P DEoptim             2.2-8      2022-11-11 [?] CRAN (R 4.2.1)
 P devtools            2.4.5      2022-10-11 [?] CRAN (R 4.2.1)
 P digest              0.6.37     2024-08-19 [?] CRAN (R 4.2.1)
   doParallel          1.0.17     2022-02-07 [1] CRAN (R 4.2.1)
 P dplyr             * 1.1.4      2023-11-17 [?] CRAN (R 4.2.1)
 P ellipsis            0.3.2      2021-04-29 [?] CRAN (R 4.2.1)
 P evaluate            1.0.1      2024-10-10 [?] CRAN (R 4.2.1)
 P expm                1.0-0      2024-08-19 [?] CRAN (R 4.2.1)
 P fansi               1.0.6      2023-12-08 [?] CRAN (R 4.2.1)
   farver              2.1.2      2024-05-13 [1] CRAN (R 4.2.1)
 P fastmap             1.2.0      2024-05-15 [?] CRAN (R 4.2.1)
 P fastmatch           1.1-6      2024-12-23 [?] CRAN (R 4.2.1)
 P forcats           * 1.0.0      2023-01-29 [?] CRAN (R 4.2.1)
 P foreach             1.5.2      2022-02-02 [?] CRAN (R 4.2.1)
 P fs                  1.6.5      2024-10-30 [?] CRAN (R 4.2.1)
 P generics            0.1.3      2022-07-05 [?] CRAN (R 4.2.1)
   GenomeInfoDb        1.34.9     2023-02-02 [1] Bioconductor
   GenomeInfoDbData    1.2.9      2024-12-14 [1] Bioconductor
 P ggfun               0.1.8      2024-12-03 [?] CRAN (R 4.2.1)
   ggplot2           * 3.5.1      2024-04-23 [1] CRAN (R 4.2.1)
 P ggplotify           0.1.2      2023-08-09 [?] CRAN (R 4.2.1)
 P ggtree            * 3.10.1     2024-02-25 [?] Bioconductor 3.18 (R 4.2.1)
 P glue                1.8.0      2024-09-30 [?] CRAN (R 4.2.1)
 P gridGraphics        0.5-1      2020-12-13 [?] CRAN (R 4.2.1)
   gtable              0.3.6      2024-10-25 [1] CRAN (R 4.2.1)
 P hms                 1.1.3      2023-03-21 [?] CRAN (R 4.2.1)
 P htmltools           0.5.8.1    2024-04-04 [?] CRAN (R 4.2.1)
 P htmlwidgets         1.6.4      2023-12-06 [?] CRAN (R 4.2.1)
 P httpuv              1.6.15     2024-03-26 [?] CRAN (R 4.2.1)
 P igraph              2.1.2      2024-12-07 [?] CRAN (R 4.2.1)
   IRanges             2.32.0     2022-11-01 [1] Bioconductor
 P iterators           1.0.14     2022-02-05 [?] CRAN (R 4.2.1)
 P jsonlite            1.8.9      2024-09-20 [?] CRAN (R 4.2.1)
 P knitr               1.49       2024-11-08 [?] CRAN (R 4.2.1)
   labeling            0.4.3      2023-08-29 [1] CRAN (R 4.2.1)
 P later               1.4.1      2024-11-27 [?] CRAN (R 4.2.1)
 P lattice             0.20-45    2021-09-22 [?] CRAN (R 4.2.1)
 P lazyeval            0.2.2      2019-03-15 [?] CRAN (R 4.2.1)
 P lifecycle           1.0.4      2023-11-07 [?] CRAN (R 4.2.1)
 P lubridate         * 1.9.4      2024-12-08 [?] CRAN (R 4.2.1)
 P magrittr            2.0.3      2022-03-30 [?] CRAN (R 4.2.1)
 P maps              * 3.4.2.1    2024-11-10 [?] CRAN (R 4.2.1)
 P MASS                7.3-57     2022-04-22 [?] CRAN (R 4.2.1)
 P Matrix              1.6-5      2024-01-11 [?] CRAN (R 4.2.1)
 P memoise             2.0.1      2021-11-26 [?] CRAN (R 4.2.1)
 P mgcv                1.8-40     2022-03-29 [?] CRAN (R 4.2.1)
 P mime                0.12       2021-09-28 [?] CRAN (R 4.2.1)
 P miniUI              0.1.1.1    2018-05-18 [?] CRAN (R 4.2.1)
 P mnormt              2.1.1      2022-09-26 [?] CRAN (R 4.2.1)
 P multtest            2.54.0     2022-11-01 [?] Bioconductor
   munsell             0.5.1      2024-04-01 [1] CRAN (R 4.2.1)
 P NatParksPalettes  * 0.2.0      2022-10-09 [?] CRAN (R 4.2.1)
 P nlme                3.1-157    2022-03-25 [?] CRAN (R 4.2.1)
 P numDeriv            2016.8-1.1 2019-06-06 [?] CRAN (R 4.2.1)
 P optimParallel       1.0-2      2021-02-11 [?] CRAN (R 4.2.1)
 P pacman              0.5.1      2019-03-11 [?] CRAN (R 4.2.1)
   patchwork         * 1.3.0.9000 2024-12-14 [1] Github (thomasp85/patchwork@2695a9f)
 P permute             0.9-7      2022-01-27 [?] CRAN (R 4.2.1)
 P phangorn            2.12.1     2024-09-17 [?] CRAN (R 4.2.1)
 P phyloseq          * 1.46.0     2023-10-24 [?] Bioconductor
 P phytools          * 2.3-0      2024-06-13 [?] CRAN (R 4.2.1)
 P pillar              1.9.0      2023-03-22 [?] CRAN (R 4.2.1)
 P pkgbuild            1.4.5      2024-10-28 [?] CRAN (R 4.2.1)
 P pkgconfig           2.0.3      2019-09-22 [?] CRAN (R 4.2.1)
 P pkgload             1.4.0      2024-06-28 [?] CRAN (R 4.2.1)
   plyr                1.8.9      2023-10-02 [1] CRAN (R 4.2.1)
 P profvis             0.4.0      2024-09-20 [?] CRAN (R 4.2.1)
 P promises            1.3.2      2024-11-28 [?] CRAN (R 4.2.1)
 P purrr             * 1.0.2      2023-08-10 [?] CRAN (R 4.2.1)
 P quadprog            1.5-8      2019-11-20 [?] CRAN (R 4.2.1)
 P R6                  2.5.1      2021-08-19 [?] CRAN (R 4.2.1)
 P Rcpp                1.0.13-1   2024-11-02 [?] CRAN (R 4.2.1)
   RCurl               1.98-1.16  2024-07-11 [1] CRAN (R 4.2.1)
 P readr             * 2.1.5      2024-01-10 [?] CRAN (R 4.2.1)
 P remotes             2.5.0      2024-03-17 [?] CRAN (R 4.2.1)
   renv                1.0.3      2023-09-19 [1] CRAN (R 4.2.1)
   reshape2            1.4.4      2020-04-09 [1] CRAN (R 4.2.1)
 P rhdf5               2.42.1     2023-04-07 [?] Bioconductor
 P rhdf5filters        1.10.1     2023-03-24 [?] Bioconductor
 P Rhdf5lib            1.20.0     2022-11-01 [?] Bioconductor
 P rlang               1.1.4      2024-06-04 [?] CRAN (R 4.2.1)
 P rmarkdown           2.29       2024-11-04 [?] CRAN (R 4.2.1)
 P rstudioapi          0.17.1     2024-10-22 [?] CRAN (R 4.2.1)
   S4Vectors           0.36.2     2023-02-26 [1] Bioconductor
   scales              1.3.0      2023-11-28 [1] CRAN (R 4.2.1)
 P scatterplot3d       0.3-44     2023-05-05 [?] CRAN (R 4.2.1)
 P sessioninfo         1.2.2      2021-12-06 [?] CRAN (R 4.2.1)
 P shiny               1.10.0     2024-12-14 [?] CRAN (R 4.2.1)
 P stringi             1.8.4      2024-05-06 [?] CRAN (R 4.2.1)
 P stringr           * 1.5.1      2023-11-14 [?] CRAN (R 4.2.1)
 P survival            3.3-1      2022-03-03 [?] CRAN (R 4.2.1)
 P tibble            * 3.2.1      2023-03-20 [?] CRAN (R 4.2.1)
 P tidyr             * 1.3.1      2024-01-24 [?] CRAN (R 4.2.1)
 P tidyselect          1.2.1      2024-03-11 [?] CRAN (R 4.2.1)
 P tidytree          * 0.4.6      2023-12-12 [?] CRAN (R 4.2.1)
 P tidyverse         * 2.0.0      2023-02-22 [?] CRAN (R 4.2.1)
 P timechange          0.3.0      2024-01-18 [?] CRAN (R 4.2.1)
 P treeio              1.31.0     2025-01-02 [?] Github (GuangchuangYu/treeio@3f53eec)
 P tzdb                0.4.0      2023-05-12 [?] CRAN (R 4.2.1)
 P urlchecker          1.0.1      2021-11-30 [?] CRAN (R 4.2.1)
 P usethis             3.1.0      2024-11-26 [?] CRAN (R 4.2.1)
 P utf8                1.2.4      2023-10-22 [?] CRAN (R 4.2.1)
 P vctrs               0.6.5      2023-12-01 [?] CRAN (R 4.2.1)
 P vegan               2.6-8      2024-08-28 [?] CRAN (R 4.2.1)
 P wacolors          * 0.3.1      2022-03-01 [?] CRAN (R 4.2.1)
 P withr               3.0.2      2024-10-28 [?] CRAN (R 4.2.1)
 P xfun                0.49       2024-10-31 [?] CRAN (R 4.2.1)
 P xtable              1.8-4      2019-04-21 [?] CRAN (R 4.2.1)
   XVector             0.38.0     2022-11-01 [1] Bioconductor
 P yaml                2.3.10     2024-07-26 [?] CRAN (R 4.2.1)
 P yulab.utils         0.1.8      2024-11-07 [?] CRAN (R 4.2.1)
   zlibbioc            1.44.0     2022-11-01 [1] Bioconductor

 [1] /local/workdir/arp277/AAI_PondStratification_2023/renv/library/R-4.2/x86_64-pc-linux-gnu
 [2] /home/arp277/.cache/R/renv/sandbox/R-4.2/x86_64-pc-linux-gnu/55a30a3c

 P ── Loaded and on-disk path mismatch.

──────────────────────────────────────────────────────────────────────────────
```
:::
:::
