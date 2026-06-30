library(tidyverse)

reads <- read_csv("data/00_Sequencing/read_amounts.csv", col_names = c("File","Reads"))

sum(reads$Reads)
controls <- c("PCR_Blanks", "SR_D096", "SR_D217", "AP_D154", "PCR_Blank", "H08_Blank01", "F08_Blank04", "Blank_Wind")

reads %>% 
  separate_wider_delim(File, delim = "_", names = c("...1","...2","...3","x","y","KH","Stn","z","d", "e"), too_few = "align_end") %>%
  select(KH, Stn, Reads) %>% 
  mutate(ID = paste(KH, Stn, sep = "_")) %>%
  filter(!ID %in% controls) %>% 
  summarize(median(Reads),
            min(Reads),
            max(Reads))

abs_physeq
abs_physeq

sample_sums(floor_physeq) %>% sort()

sample_sums(euk_diversity_physeq) %>% sort()
