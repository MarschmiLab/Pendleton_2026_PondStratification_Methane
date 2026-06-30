---
title: "Taxonomic Assignment" 
author: "Augustus Pendleton"
date: "02 January, 2025"
knitr: 
  opts_chunk: 
    fig.path: ../figures/03_Assign_Taxonomy/
editor_options: 
  chunk_output_type: console
---



# Purpose

The purpose of this document is to take the feature count (otu) table we generated with dada2 and assign taxonomy to our ASVs. 


# Load packages, source files, and R objects from 02_Generate_ASVs

We're going to move forward with the loess results.


::: {.cell layout-align="center"}

```{.r .cell-code}
pacman::p_load(tidyverse, phyloseq, Biostrings, dada2, install = FALSE)

knitr::write_bib(file = "data/03_Assign_Taxonomy/packages.bib")

# Load in the colors and shapes
source("code/R/plotting_aesthetics.R")

source("code/R/notify_me.R")

# Load in our feature count table
load("data/02_Generate_ASVs/seqtab_nc_len.RData")

# And load our meta_data
load("data/02_Generate_ASVs/track_df_final.RData")
```
:::


# Assign Taxonomy with TaxAss


::: {.cell layout-align="center" engine.opts='-l'}

```{.bash .cell-code}

mkdir -p data/03_Assign_Taxonomy/TaxAss_analysis

# First, clone Taxass into Taxass folder

# Grab ASVs from 02_Generate_ASVs

cp data/02_Generate_ASVs/ASVs.fasta data/03_Assign_Taxonomy/TaxAss_analysis/

cd data/03_Assign_Taxonomy/TaxAss_analysis # Move into Taxass data folder

git clone git@github.com:McMahonLab/TaxAss.git # Clone Taxass Github Repo

cd TaxAss # Move into git repo

cd FreshTrain-files # Move to database zip folders

unzip FreshTrain15Jun2020silva138.zip # Unzip newest version

cd FreshTrain15Jun2020silva138 # Move into it

# Move files into TaxAss_analysis directory
mv -f silva_nr_v138_taxass.fasta ../../../

mv -f silva_nr_v138_taxass.taxonomy ../../../

mv -f FreshTrain15Jun2020silva138.fasta ../../../

mv -f FreshTrain15Jun2020silva138.taxonomy ../../../

# Move back to root of TaxAss git repo
cd ../../

# Move into tax-scripts
cd tax-scripts

# Move everyting into TaxAss_analysis directory
mv -f * ../../

# Move to TaxAss_analysis directory
cd ../../

# Remove TaxAss git repo
rm -r -f TaxAss


# Put dependencies in path
export PATH=/programs/mothur:$PATH
export PATH=/programs/ncbi-blast-2.16.0+/bin:$PATH

cat $PATH

# Run taxass with 50 threads
./RunSteps_quickie.sh ASVs FreshTrain15Jun2020silva138 silva_nr_v138_taxass 98 80 80 50

# Make directory for taxonomy exports if it doesn't exist yet


# Move our final result file there
mv -f ASVs.98.80.80.taxonomy ..
mv -f FreshTrain15Jun2020silva138.taxonomy ..


# Remove everything else besides our ASVs.fasta file (so repo looks exactly like it did when we started)
ls | grep -xv "ASVs.fasta" | xargs rm

# Move back to project root
cd ../../../
```


::: {.cell-output .cell-output-stdout}
```
Cloning into 'TaxAss'...
Archive:  FreshTrain15Jun2020silva138.zip
   creating: FreshTrain15Jun2020silva138/
  inflating: __MACOSX/._FreshTrain15Jun2020silva138  
  inflating: FreshTrain15Jun2020silva138/Compare_FreshTrain_and_Silva138_Names.xlsx  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._Compare_FreshTrain_and_Silva138_Names.xlsx  
  inflating: FreshTrain15Jun2020silva138/.DS_Store  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._.DS_Store  
  inflating: FreshTrain15Jun2020silva138/README-138.html  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._README-138.html  
  inflating: FreshTrain15Jun2020silva138/silva_nr_v138_taxass.taxonomy  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._silva_nr_v138_taxass.taxonomy  
  inflating: FreshTrain15Jun2020silva138/README-138_cyano_edits.html  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._README-138_cyano_edits.html  
  inflating: FreshTrain15Jun2020silva138/FreshTrain15Jun2020silva138.taxonomy  
  inflating: FreshTrain15Jun2020silva138/Compare_Edited_Cyano_and_Silva138_Names.xlsx  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._Compare_Edited_Cyano_and_Silva138_Names.xlsx  
  inflating: FreshTrain15Jun2020silva138/silva_nr_v138_taxass.fasta  
  inflating: FreshTrain15Jun2020silva138/silva_nr_v138_taxass_cyano_edits.taxonomy  
  inflating: __MACOSX/FreshTrain15Jun2020silva138/._silva_nr_v138_taxass_cyano_edits.taxonomy  
  inflating: FreshTrain15Jun2020silva138/FreshTrain15Jun2020silva138.fasta  
cat: '/programs/ncbi-blast-2.16.0+/bin:/programs/mothur:/workdir/arp277/2022_Muskegon_GrowthRate/miniconda3/condabin:/home/arp277/.local/bin:/home/arp277/bin:/usr/share/Modules/bin:/programs/docker/bin:/programs/R-4.2.1-r9/opt/bin:/programs/geos-3.11.0/bin:/programs/gdal-3.5.2/bin:/programs/R-4.2.1-r9/opt/bin:/programs/geos-3.11.0/bin:/programs/gdal-3.5.2/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/usr/lib/rstudio-server/bin/quarto/bin:/usr/lib/rstudio-server/bin/postback:/programs/bin:/programs/bin/mummer:/programs/bin/util:/programs/bin/bowtie:/programs/bin/bwa:/programs/bin/cufflinks:/programs/bin/tophat:/programs/bin/fastx:/programs/bin/blast:/programs/bin/blat:/programs/bin/perlscripts:/programs/bin/labutils:/programs/bin/gnuplot:/programs/bin/seqclean:/programs/bin/blast+:/programs/bin/sra:/programs/bin/bedtools/bin:/programs/bin/plink:/programs/bin/fastqc:/programs/bin/bowtie2:/programs/bin/clustalw:/programs/bin/rsem:/programs/bin/vcftools:/programs/RepeatMasker:/programs/bin/exonerate/bin:/programs/augustus/bin:/programs/bin/structure:/programs/bin/irods:/programs/bin/bedops:/programs/iv/x86_64/bin:/usr/lib64/openmpi/bin:/programs/texlive/bin/x86_64-linux:/programs/R-4.0.5-r9/bin:/programs/samtools-1.20/bin:/programs/bcftools-1.20/bin:/programs/htslib-1.20/bin:/usr/Arcconf': No such file or directory
Running TaxAss as quickly as possible- just generate the final taxonomy table!

otu filename: ASVs.fasta
custom database filenames: FreshTrain15Jun2020silva138.fasta and FreshTrain15Jun2020silva138.taxonomy
general database filenames: silva_nr_v138_taxass.fasta and silva_nr_v138_taxass.taxonomy

Creating the final taxonomy table with pident: 98

Classification bootstrap confidence cutoffs are 80 % for the custom classification and 80 % for the general classification.
Using 50 processors.


Building a new DB, current time: 01/02/2025 11:12:16
New DB name:   /local/workdir/arp277/AAI_PondStratification_2023/data/03_Assign_Taxonomy/TaxAss_analysis/FreshTrain15Jun2020silva138.db
New DB title:  FreshTrain15Jun2020silva138.fasta
Sequence type: Nucleotide
Keep MBits: T
Maximum file size: 3000000000B
Adding sequences from FASTA; added 1275 sequences in 0.126858 seconds.


WARNING: ignoring environment value of R_HOME

From March 1979
   by Tomas Tranströmer
   translated to english by Robin Fulton

Weary of all who come with words, words but no language
I make my way to the snow-covered island.
The untamed has no words.
The unwritten pages spread out on every side!
I come upon the tracks of deer in the snow.
Language but no words.

WARNING: ignoring environment value of R_HOME

Added 699 sequences matching the custom database with >=  98 % sequence identity to ids.above.98 
Assign taxonomy to these sequences using the Small Custom database

WARNING: ignoring environment value of R_HOME

Added 21903 sequences matching the custom database with <  98 % sequence identity to ids.below.98 
Assign taxonomy to these sequences using the Large General database

Linux version

Using Boost,HDF5,GSL
mothur v.1.48.0
Last updated: 5/20/22
by
Patrick D. Schloss

Department of Microbiology & Immunology

University of Michigan
http://www.mothur.org

When using, please cite:
Schloss, P.D., et al., Introducing mothur: Open-source, platform-independent, community-supported software for describing and comparing microbial communities. Appl Environ Microbiol, 2009. 75(23):7537-41.

Distributed under the GNU General Public License

Type 'help()' for information on the commands that are available

For questions and analysis support, please visit our forum at https://forum.mothur.org

Type 'quit()' to exit program

[NOTE]: Setting random seed to 19760620.

Script Mode



mothur > classify.seqs(fasta=ASVs.above.98.fasta, template=FreshTrain15Jun2020silva138.fasta,  taxonomy=FreshTrain15Jun2020silva138.taxonomy, method=wang, probs=T, processors=50, cutoff=0)

Using 50 processors.
Generating search database...    DONE.
It took 0 seconds generate search database.

Reading in the FreshTrain15Jun2020silva138.taxonomy taxonomy...	DONE.
Calculating template taxonomy tree...     DONE.
Calculating template probabilities...     DONE.
It took 1 seconds get probabilities.
Classifying sequences from ASVs.above.98.fasta ...
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
15
14
14
14
14
13
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
14
13
14
14
14
14
14
14

[WARNING]: mothur reversed some your sequences for a better classification.  If you would like to take a closer look, please check ASVs.above.98.FreshTrain15Jun2020silva138.wang.flip.accnos for the list of the sequences.

It took 0 secs to classify 699 sequences.


It took 0 secs to create the summary file for 699 sequences.


Output File Names: 
ASVs.above.98.FreshTrain15Jun2020silva138.wang.taxonomy
ASVs.above.98.FreshTrain15Jun2020silva138.wang.tax.summary
ASVs.above.98.FreshTrain15Jun2020silva138.wang.flip.accnos


mothur > quit()


It took 1 seconds to run 2 commands from your script.

Logfile : mothur.1735834387.logfile



<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
Detected 1 [WARNING] messages, please review.
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
Linux version

Using Boost,HDF5,GSL
mothur v.1.48.0
Last updated: 5/20/22
by
Patrick D. Schloss

Department of Microbiology & Immunology

University of Michigan
http://www.mothur.org

When using, please cite:
Schloss, P.D., et al., Introducing mothur: Open-source, platform-independent, community-supported software for describing and comparing microbial communities. Appl Environ Microbiol, 2009. 75(23):7537-41.

Distributed under the GNU General Public License

Type 'help()' for information on the commands that are available

For questions and analysis support, please visit our forum at https://forum.mothur.org

Type 'quit()' to exit program

[NOTE]: Setting random seed to 19760620.

Script Mode



mothur > classify.seqs(fasta=ASVs.below.98.fasta, template=silva_nr_v138_taxass.fasta, taxonomy=silva_nr_v138_taxass.taxonomy, method=wang, probs=T, processors=50, cutoff=0)

Using 50 processors.
Generating search database...    DONE.
It took 46 seconds generate search database.

Reading in the silva_nr_v138_taxass.taxonomy taxonomy...	DONE.
Calculating template taxonomy tree...     DONE.
Calculating template probabilities...     DONE.
It took 121 seconds get probabilities.
Classifying sequences from ASVs.below.98.fasta ...
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
100
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
200
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
300
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
400
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
500
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
600
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
700
717
718
720
718
717
700
719
718
700
717
717
721
700
716
717
700
720
718
719
717
718
700
717
717
718
718
717
700
720
720
700
720
717
717
717
718
717
717
717
717
723
716
720
720
718
718
717
717
717
717
721
717
720
719
717
716
716

[WARNING]: mothur reversed some your sequences for a better classification.  If you would like to take a closer look, please check ASVs.below.98.silva_nr_v138_taxass.wang.flip.accnos for the list of the sequences.

It took 16 secs to classify 35900 sequences.


It took 0 secs to create the summary file for 35900 sequences.


Output File Names: 
ASVs.below.98.silva_nr_v138_taxass.wang.taxonomy
ASVs.below.98.silva_nr_v138_taxass.wang.tax.summary
ASVs.below.98.silva_nr_v138_taxass.wang.flip.accnos


mothur > quit()


It took 137 seconds to run 2 commands from your script.

Logfile : mothur.1735834388.logfile



<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
Detected 1 [WARNING] messages, please review.
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<^>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
WARNING: ignoring environment value of R_HOME

And the Days Are Not Full Enough
by Ezra Pound

And the days are not full enough
And the nights are not full enough
And life slips by like a field mouse
	Not shaking the grass.

Made file:  ASVs.98.80.80.taxonomy 
All done. If this finished without errors, RunStep_16.sh to delete intermediate files and organize the rest into convenient folders. 
 
```
:::
:::


# Assign taxonomy using Dada/Silva

Here, we will use the silva database version 138!

::: {.cell layout-align="center"}

```{.r .cell-code}
# This takes awhile
# taxa <- assignTaxonomy(seqtab_nc_len, "/workdir/in_class_data/taxonomy/silva_nr99_v138.1_train_set.fa.gz",
#                        multithread=60,
#                        tryRC = TRUE)
# 
# notify_me(exists("taxa"), "Finished first pass")
# 
# taxa <- addSpecies(taxa, "/workdir/in_class_data/taxonomy/silva_species_assignment_v138.1.fa.gz",
#                    tryRC = TRUE)
# 
# notify_me(exists("taxa"), "Added species")
# 
# write_rds(taxa, "data/03_Assign_Taxonomy/taxa.rds")

taxa <- read_rds("data/03_Assign_Taxonomy/taxa.rds")

# Inspect the taxonomy 
taxa_print <- taxa # Removing sequence rownames for display only
rownames(taxa_print) <- NULL
head(taxa_print, 20)
```

::: {.cell-output .cell-output-stdout}
```
      Kingdom    Phylum              Class                 Order               
 [1,] "Bacteria" "Proteobacteria"    "Alphaproteobacteria" "SAR11 clade"       
 [2,] "Bacteria" "Proteobacteria"    "Gammaproteobacteria" "Burkholderiales"   
 [3,] "Bacteria" "Actinobacteriota"  "Actinobacteria"      "Frankiales"        
 [4,] "Bacteria" "Verrucomicrobiota" "Verrucomicrobiae"    NA                  
 [5,] "Bacteria" "Actinobacteriota"  "Actinobacteria"      "Frankiales"        
 [6,] "Bacteria" "Actinobacteriota"  "Actinobacteria"      "Frankiales"        
 [7,] "Bacteria" "Bacteroidota"      "Bacteroidia"         "Cytophagales"      
 [8,] "Bacteria" "Proteobacteria"    "Gammaproteobacteria" "Burkholderiales"   
 [9,] "Bacteria" "Actinobacteriota"  "Actinobacteria"      "Frankiales"        
[10,] "Bacteria" "Proteobacteria"    "Gammaproteobacteria" "Burkholderiales"   
[11,] "Bacteria" "Proteobacteria"    "Gammaproteobacteria" "Burkholderiales"   
[12,] "Bacteria" "Proteobacteria"    "Gammaproteobacteria" "Burkholderiales"   
[13,] "Bacteria" "Bacteroidota"      "Bacteroidia"         "Sphingobacteriales"
[14,] "Bacteria" "Cyanobacteria"     "Cyanobacteriia"      "Chloroplast"       
[15,] "Bacteria" "Armatimonadota"    "Armatimonadia"       "Armatimonadales"   
[16,] "Bacteria" "Verrucomicrobiota" "Verrucomicrobiae"    NA                  
[17,] "Bacteria" "Bacteroidota"      "Bacteroidia"         "Chitinophagales"   
[18,] "Bacteria" "Actinobacteriota"  "Actinobacteria"      "Frankiales"        
[19,] "Bacteria" "Verrucomicrobiota" "Verrucomicrobiae"    "Chthoniobacterales"
[20,] "Bacteria" "Proteobacteria"    "Gammaproteobacteria" "Burkholderiales"   
      Family                 Genus                       Species      
 [1,] "Clade III"            NA                          NA           
 [2,] "Burkholderiaceae"     "Polynucleobacter"          "acidiphobus"
 [3,] "Sporichthyaceae"      NA                          NA           
 [4,] NA                     NA                          NA           
 [5,] "Sporichthyaceae"      "Candidatus Planktophila"   NA           
 [6,] "Sporichthyaceae"      "hgcI clade"                NA           
 [7,] "Spirosomaceae"        "Pseudarcicella"            NA           
 [8,] "Burkholderiaceae"     "Polynucleobacter"          "difficilis" 
 [9,] "Sporichthyaceae"      "Candidatus Planktophila"   NA           
[10,] "Methylophilaceae"     "Candidatus Methylopumilus" NA           
[11,] "Comamonadaceae"       NA                          NA           
[12,] "Comamonadaceae"       "Limnohabitans"             NA           
[13,] "NS11-12 marine group" NA                          NA           
[14,] NA                     NA                          NA           
[15,] "Armatimonadaceae"     "Armatimonas"               NA           
[16,] NA                     NA                          NA           
[17,] "Chitinophagaceae"     "Dinghuibacter"             NA           
[18,] "Sporichthyaceae"      "hgcI clade"                NA           
[19,] "Chthoniobacteraceae"  "Chthoniobacter"            NA           
[20,] "Burkholderiaceae"     "Polynucleobacter"          NA           
```
:::
:::


# Taxonomy Table 


::: {.cell layout-align="center"}

```{.r .cell-code}
##### Prepare tax table 
# Add the ASV sequences from the rownames to a column 
new_tax_tab <- taxa %>%
  as.data.frame() %>%
  rownames_to_column(var = "ASVseqs") 
head(new_tax_tab)
```

::: {.cell-output .cell-output-stdout}
```
                                                                                                                                                                                                                                                        ASVseqs
1 TACGAAGGGACCTAGCGTAGTTCGGAATTACTGGGCGTAAAGCGCGCGTAGGCCGTTGAGTTAGTTAATTGTGAAATCCCAAAGCTTAACTTTGGAACTGCAATTAAAACTGCTCGACTAGAGTTTGATAGAGGAAAGCGGAATACATAGTGTAGAGGTGAAATTCGTAGATATTATGTAGAACACCAGTTGCGAAGGCGGCTTTCTGGATCAACACTGACGCTGAGGCGCGAAAGTATGGGTAGCAAAGAGG
2 TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTATACAAGACAGGCGTGAAATCCCCGGGCTTAACCTGGGAATGGCGTCTGTGACTGTATAGCTAGAGTGTGTCAGAGGGGGGTGGAATTCCACGTGTAGCAGTGAAATGCGTAGATATGTGGAGGAACACCAATGGCGAAGGCAGCCCCCTGGGATAACACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
3 TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTGGTTCGTCACGTCGGATGTGAAACTCTGGGGCTTAACCCCAGACCTGCATTCGATACGGGCGAGCTTGAGTATGGTAGGGGAGTCTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCAATGGCGAAGGCAGGACTCTGGGCCATTACTGACACTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
4 TACAGAGACTGCAAGCGTTACTCGGATTCACTGGGCGTAAAGGGAGCGCAGGCGGACTCGTGTGTCGGACGTGAAATACCGGGGCTTAACCCCGGTGCTGCGTTCGAAACTACGAGTCTAGAGACTTGGAGGGGTAAGCGGAATTCTTGGTGGAGCAGTGAAATGCGTAGATATCAAGAGGAACACCAACGGCGAAGGCAGCTTACTGGACAAGATCTGACGCTCAGGCTCGAAAGCGTGGGGAGCAAAAGGG
5 TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTGGTTCGATACGTCGGATGTGAAAATCAGGGGCTCAACCCCTGACCTGCATCCGATACGGTCGAGCTAGAGTTTGGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTCTCTGGGCCAATACTGACACTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
6 TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTCGTTTGTTACGTCGGATGTGAAAACCTGAGGCTCAACCTCAGGCCTGCATTCGATACGGGCAAACTAGAGTTTGGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCAATGGCGAAGGCAGGTCTCTGGGCCAATACTGACACTGAGGAGCGAAAGTCTGGGGAGCGAACAGG
   Kingdom            Phylum               Class           Order
1 Bacteria    Proteobacteria Alphaproteobacteria     SAR11 clade
2 Bacteria    Proteobacteria Gammaproteobacteria Burkholderiales
3 Bacteria  Actinobacteriota      Actinobacteria      Frankiales
4 Bacteria Verrucomicrobiota    Verrucomicrobiae            <NA>
5 Bacteria  Actinobacteriota      Actinobacteria      Frankiales
6 Bacteria  Actinobacteriota      Actinobacteria      Frankiales
            Family                   Genus     Species
1        Clade III                    <NA>        <NA>
2 Burkholderiaceae        Polynucleobacter acidiphobus
3  Sporichthyaceae                    <NA>        <NA>
4             <NA>                    <NA>        <NA>
5  Sporichthyaceae Candidatus Planktophila        <NA>
6  Sporichthyaceae              hgcI clade        <NA>
```
:::

```{.r .cell-code}
# intution check 
stopifnot(new_tax_tab$ASVseqs == colnames(seqtab_nc_len))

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
#View(seqtab_nochim)
asv_tab <- t(seqtab_nc_len)
#View(asv_tab)

## Rename our asvs! 
row.names(asv_tab) <- sub(">", "", asv_headers)

# Now let's add the ASV names 
rownames(new_tax_tab) <- rownames(asv_tab)
#View(new_tax_tab)

### Final prep of tax table. Add new column with ASV names 
asv_tax <- 
  new_tax_tab %>%
  # add rownames from count table for phyloseq handoff
  mutate(ASV = rownames(asv_tab)) %>%
  # Resort the columns with select
  dplyr::select(Kingdom, Phylum, Class, Order, Family, Genus, Species, ASV, ASVseqs)

# Intution check
stopifnot(asv_tax$ASV == rownames(asv_tax), rownames(asv_tax) == rownames(asv_tab))
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
taxass_taxa <- read_csv("data/03_Assign_Taxonomy/ASVs.98.80.80.taxonomy") %>%
  mutate(across(everything(), ~ifelse(str_detect(.x, "unclassified."), NA, .x)), # Convert unclassified to NAs
         across(everything(), ~str_remove_all(.x, "\\(\\d+\\)"))) %>% # Remove the boostrap values after names
  rename_with(.cols = everything(), ~paste0(.x, "_taxass")) # Change column names

cat("Using newest silva, we failed to classify",sum(is.na(asv_tax)), "slots")
```

::: {.cell-output .cell-output-stdout}
```
Using newest silva, we failed to classify 91176 slots
```
:::

```{.r .cell-code}
cat("Using taxass, we failed to classify",sum(is.na(taxass_taxa)), "slots")
```

::: {.cell-output .cell-output-stdout}
```
Using taxass, we failed to classify 119131 slots
```
:::

```{.r .cell-code}
# Here, we figure out which ASVs were assigned from within Taxass
taxass_lineages <- read_tsv("data/03_Assign_Taxonomy/FreshTrain15Jun2020silva138.taxonomy", col_names = FALSE) %>% # Read in the tax file from the TaxAss custom database
  separate(X2, sep = ";", into = c("kingdom_taxass","phylum_taxass","class_taxass","order_taxass","lineage_taxass","clade_taxass","tribe_taxass","x")) %>% #Do some name cleaning
  mutate(across(everything(), ~ifelse(str_detect(.x, "unnamed."), NA, .x))) %>% # Instead of unclassified, convert to NA (to match our later output)
  inner_join(taxass_taxa) %>% # Innerjoin with our taxonomy file - only ASVs that were classified with the Taxass custom database (assumed to be well curated) stay
  pull(seqID_taxass) # Find those ASV ids.

taxa_joined <- inner_join(asv_tax, taxass_taxa, by = c("ASV" = "seqID_taxass")) %>%
  mutate(from_taxass = ASV %in% taxass_lineages)
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
taxa_decided <- taxa_joined %>%
  transmute(ASV = ASV,
            Kingdom = ifelse(from_taxass, kingdom_taxass, Kingdom),
            Phylum = ifelse(from_taxass, phylum_taxass, Phylum),
            Class = ifelse(from_taxass, class_taxass, Class),
            Order = ifelse(from_taxass, order_taxass, Order),
            Family = ifelse(from_taxass, lineage_taxass, Family),
            Genus = ifelse(from_taxass, clade_taxass, Genus),
            Species = ifelse(from_taxass, tribe_taxass, Species),
            ASVseqs = ASVseqs)

cat("Prioritizing TaxAss and then the newest silva, we failed to classify",sum(is.na(taxa_decided)), "slots")
```

::: {.cell-output .cell-output-stdout}
```
Prioritizing TaxAss and then the newest silva, we failed to classify 90979 slots
```
:::

```{.r .cell-code}
rownames(taxa_decided) <- taxa_decided$ASV

head(taxa_decided, 20)
```

::: {.cell-output .cell-output-stdout}
```
          ASV  Kingdom            Phylum               Class              Order
ASV_1   ASV_1 Bacteria    Proteobacteria Alphaproteobacteria        SAR11_clade
ASV_2   ASV_2 Bacteria    Proteobacteria Gammaproteobacteria    Burkholderiales
ASV_3   ASV_3 Bacteria  Actinobacteriota      Actinobacteria         Frankiales
ASV_4   ASV_4 Bacteria Verrucomicrobiota    Verrucomicrobiae               <NA>
ASV_5   ASV_5 Bacteria  Actinobacteriota      Actinobacteria         Frankiales
ASV_6   ASV_6 Bacteria  Actinobacteriota      Actinobacteria         Frankiales
ASV_7   ASV_7 Bacteria      Bacteroidota         Bacteroidia       Cytophagales
ASV_8   ASV_8 Bacteria    Proteobacteria Gammaproteobacteria    Burkholderiales
ASV_9   ASV_9 Bacteria  Actinobacteriota      Actinobacteria         Frankiales
ASV_10 ASV_10 Bacteria    Proteobacteria Gammaproteobacteria    Burkholderiales
ASV_11 ASV_11 Bacteria    Proteobacteria Gammaproteobacteria    Burkholderiales
ASV_12 ASV_12 Bacteria    Proteobacteria Gammaproteobacteria    Burkholderiales
ASV_13 ASV_13 Bacteria      Bacteroidota         Bacteroidia Sphingobacteriales
ASV_14 ASV_14 Bacteria     Cyanobacteria      Cyanobacteriia        Chloroplast
ASV_15 ASV_15 Bacteria    Armatimonadota       Armatimonadia    Armatimonadales
ASV_16 ASV_16 Bacteria Verrucomicrobiota    Verrucomicrobiae               <NA>
ASV_17 ASV_17 Bacteria      Bacteroidota         Bacteroidia    Chitinophagales
ASV_18 ASV_18 Bacteria  Actinobacteriota      Actinobacteria         Frankiales
ASV_19 ASV_19 Bacteria Verrucomicrobiota    Verrucomicrobiae Chthoniobacterales
ASV_20 ASV_20 Bacteria    Proteobacteria Gammaproteobacteria    Burkholderiales
                    Family          Genus Species
ASV_1                 alfV         alfV-A    LD12
ASV_2                betII           Pnec   PnecB
ASV_3                  acI          acI-A  acI-A6
ASV_4                 <NA>           <NA>    <NA>
ASV_5                  acI          acI-A  acI-A1
ASV_6                  acI          acI-B  acI-B1
ASV_7               bacIII       bacIII-A    <NA>
ASV_8                betII           Pnec    <NA>
ASV_9                  acI          acI-A   Phila
ASV_10               betIV        betIV-A    LD28
ASV_11                betI         betI-A    <NA>
ASV_12                betI         betI-A Lhab-A1
ASV_13               bacVI           <NA>    <NA>
ASV_14                <NA>           <NA>    <NA>
ASV_15    Armatimonadaceae    Armatimonas    <NA>
ASV_16                <NA>           <NA>    <NA>
ASV_17                bacI           <NA>    <NA>
ASV_18                 acI          acI-A  acI-A4
ASV_19 Chthoniobacteraceae Chthoniobacter    <NA>
ASV_20               betII           Pnec   PnecD
                                                                                                                                                                                                                                                              ASVseqs
ASV_1   TACGAAGGGACCTAGCGTAGTTCGGAATTACTGGGCGTAAAGCGCGCGTAGGCCGTTGAGTTAGTTAATTGTGAAATCCCAAAGCTTAACTTTGGAACTGCAATTAAAACTGCTCGACTAGAGTTTGATAGAGGAAAGCGGAATACATAGTGTAGAGGTGAAATTCGTAGATATTATGTAGAACACCAGTTGCGAAGGCGGCTTTCTGGATCAACACTGACGCTGAGGCGCGAAAGTATGGGTAGCAAAGAGG
ASV_2   TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTATACAAGACAGGCGTGAAATCCCCGGGCTTAACCTGGGAATGGCGTCTGTGACTGTATAGCTAGAGTGTGTCAGAGGGGGGTGGAATTCCACGTGTAGCAGTGAAATGCGTAGATATGTGGAGGAACACCAATGGCGAAGGCAGCCCCCTGGGATAACACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV_3   TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTGGTTCGTCACGTCGGATGTGAAACTCTGGGGCTTAACCCCAGACCTGCATTCGATACGGGCGAGCTTGAGTATGGTAGGGGAGTCTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCAATGGCGAAGGCAGGACTCTGGGCCATTACTGACACTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
ASV_4   TACAGAGACTGCAAGCGTTACTCGGATTCACTGGGCGTAAAGGGAGCGCAGGCGGACTCGTGTGTCGGACGTGAAATACCGGGGCTTAACCCCGGTGCTGCGTTCGAAACTACGAGTCTAGAGACTTGGAGGGGTAAGCGGAATTCTTGGTGGAGCAGTGAAATGCGTAGATATCAAGAGGAACACCAACGGCGAAGGCAGCTTACTGGACAAGATCTGACGCTCAGGCTCGAAAGCGTGGGGAGCAAAAGGG
ASV_5   TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTGGTTCGATACGTCGGATGTGAAAATCAGGGGCTCAACCCCTGACCTGCATCCGATACGGTCGAGCTAGAGTTTGGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTCTCTGGGCCAATACTGACACTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
ASV_6   TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTCGTTTGTTACGTCGGATGTGAAAACCTGAGGCTCAACCTCAGGCCTGCATTCGATACGGGCAAACTAGAGTTTGGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCAATGGCGAAGGCAGGTCTCTGGGCCAATACTGACACTGAGGAGCGAAAGTCTGGGGAGCGAACAGG
ASV_7   TACGGAGGGTGCAAGCGTTGTCCGGATTTATTGGGTTTAAAGGGTGCGCAGGTGGTTTATTAAGTCAGTGGTGAAAGACGGTCGCTCAACGATTGCAGTGCCATTGAAACTGGTAGACTTGAGTAAAGTAGAGGTGGGCGGAATTGATAGTGTAGCGGTGAAATGCATAGATATTATCAAGAACTCCAATTGCGTAGGCAGCTCACTTGGCTTTTACTGACACTCATGCACGAAAGTGTGGGTATCAAACAGG
ASV_8   TACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTATACAAGACAGGCGTGAAATCCCCGGGCTTAACCTGGGAATGGCGTCTGTGACTGTATGACTAGAGTGTGTCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGATATGTGGAGGAATACCAATGGCGAAGGCAGCCCCCTGGGATAACACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV_9   TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTGGTTCGTTACGTCGGATGTGAAAATCTGGGGCTCAACCCCAGACCTGCATCCGATACGGTCGAGCTAGAGTTTGGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCAATGGCGAAGGCAGGTCTCTGGGCCAATACTGACACTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
ASV_10  TACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTTTGTAAGTCGGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCGTTCGAAACTGCAAGGCTAGAGTGTGTCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGAGATGTGGAGGAATACCAATGGCGAAGGCAGCCCCCTGGGATAACACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV_11  TACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTATGTAAGACAGAGGTGAAATCCCCGGGCTCAACCTGGGAACTGCCTTTGTGACTGCATAGCTAGAGTACGGTAGAGGGGGATGGAATTCCGCGTGTAGCAGTGAAATGCGTAGATATGCGGAGGAACACCGATGGCGAAGGCAATCCCCTGGACCTGTACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV_12  TACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTATATAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATTTGAGACTGTATAGCTAGAGTACGGTAGAGGGGGATGGAATTCCGCGTGTAGCAGTGAAATGCGTAGATATGCGGAGGAACACCGATGGCGAAGGCAATCCCCTGGACCTGTACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
ASV_13  GACGAAGGATCCAAGCGTTGTCCGGATTTACTGGGTTTAAAGGGTGCGTAGGCGGAAAATTAAGTCAGTGGTGAAAGCCCGCAGCTCAACTGTGGAACTGCCATTGAAACTGATTTTCTTGAATATAGCTGAGGCAGATGGAATATAACATGTAGCGGTGAAATGCTTAGATATGTTATAGAACACCGATTGCGAAGGCAGTCTGCTAAACTATTATTGACGCTGAGGCACGAAAGCGTGGGGAGCGAACAGG
ASV_14  TACAGAGGATGCAAGCGTTATCCGGAATCACTGGGCATAAAGCGTCTGTAGGTTGCTTGTCAAGTCTGCTGTTAAAGATCAGGGCCTAACCCTGGAAAAGCAGTGGAAACTAATAGGCTTGAGTGTGGTAGAGGTAGAGGGAATTCCTGGTGTAGCGGTGAAATGCGTAGATATTAGGAAGAACACCAATGGCGAAAGCACTCTACTGGGCCATAACTGACACTGAGAGACGACAGCTAGGGGAGCAAATGGG
ASV_15 TACGTAGGGGGCGAGCGTTGTCCGAAGTTACTGGGCGTAAAGCGCGCGTAGGCGGTTATTCAAGTCTGGGGTGAAAGGTTCAGCGCTCAACGTGAACAGTGCCTTGGATACTGGATGACTTGAGTCTGGGAGGGGGAAGGGGAATTCCTGGTGTAGCGGTGAAATGCGTAGATATCAGGAGGAACACCGGTGGCGAAGGCGCCTTCCTGGCCTAAGACTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACGGG
ASV_16  TACAGAGACTGCAAGCGTTACTCGGATTCACTGGGCGTAAAGGGAGCGCAGGCGGATTGGTGTGTCAGGCGTGAAATCCCGGGGCTCAACCCCGGGGCTGCGCCCGAAACTACCAATCTAGAGACTTGGAGGGGTAAGCGGAATTCTTGGTGGAGCAGTGAAATGCGTAGATATCAAGAGGAACACCAACGGCGAAGGCAGCTTACTGGACAAGATCTGACGCTCAGGCTCGAAAGCGTGGGGAGCAAAAGGG
ASV_17  TACGGAGGGTGCGAGCGTTATCCGGATTCACTGGGTTTAAAGGGTGCGTAGGCGGGTTAGTAAGTCAGTGGTGAAATCCCCGAGCTTAACTTGGGAACTGCCGTTGATACTATTAGTCTTGAATATCGTGGAGGTAAGCGGAATATGTCATGTAGCGGTGAAATGCTTAGATATGACATAGAACACCAATTGCGAAGGCAGCTTGCTACACGATTATTGACGCTGAGGCACGAAAGCGTGGGGATCAAACAGG
ASV_18  TACATAGGGTGCAAGCGTTGTCCGGAATTATTGGGCGTAAAGAGCTCGTAGGTGGTTTGTTACGTCGGTTGTGAAATTCAGGGGCTCAACCCCTGACTTGCAGCCGATACGGGCAAGCTAGAGTTTGGTAGGGGAGACTGGAATTCCTGGTGTAGCGGTGGAATGCGCAGATATCAGGAGGAACACCGATGGCGAAGGCAGGTCTCTGGGCCAATACTGACACTGAGGAGCGAAAGCGTGGGGAGCGAACAGG
ASV_19  TACAGAGGTCTCGAGCGTTGTTCGGATTCATTGGGCGTAAAGGGTGCGTAGGCGGTTGGGTAAGTCAGACGTGAAATTCCAGGGCTCAACCCTGAAACTGCGTTTGATACTGCCTGACTAGAGTACTGGAGAGGAGACTGGAATTCACGGTGTAGCAGTGAAATGCGTAGATATCGTGAGGAAGACCAGTGGCGAAGGCGAGTCTCTGGACAGTAACTGACGCTGAGGCACGAAGGCCAGGGGAGCAAACGGG
ASV_20  TACGTAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTATGTAAGACAGGCGTGAAATCCCCGGGCTTAACCTGGGAATTGCGCTTGTGACTGCATAGCTAGAGTATGTCAGAGGGGGGTAGAATTCCACGTGTAGCAGTGAAATGCGTAGAGATGTGGAGGAATACCAATGGCGAAGGCAGCCCCCTGGGATAATACTGACGCTCATGCACGAAAGCGTGGGGAGCAAACAGG
```
:::
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
# Write the table 
write.table(taxa_decided, "data/03_Assign_Taxonomy/ASV_final_taxonomy.tsv", sep = "\t", quote = FALSE, col.names = NA)
```
:::



## Handoff to phyloseq 

::: {.cell layout-align="center"}

```{.r .cell-code}
raw_physeq <- phyloseq(otu_table(asv_tab, taxa_are_rows = TRUE),
                         tax_table(as.matrix(taxa_decided)))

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
save(raw_physeq, file = "data/03_Assign_Taxonomy/raw_physeq.RData")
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
 date     2025-01-02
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
 P bit                    4.5.0.1   2024-12-03 [?] CRAN (R 4.2.1)
 P bit64                  4.5.2     2024-09-22 [?] CRAN (R 4.2.1)
   bitops                 1.0-9     2024-10-03 [1] CRAN (R 4.2.1)
 P cachem                 1.1.0     2024-05-16 [?] CRAN (R 4.2.1)
 P cli                    3.6.3     2024-06-21 [?] CRAN (R 4.2.1)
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
 P vroom                  1.6.5     2023-12-05 [?] CRAN (R 4.2.1)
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