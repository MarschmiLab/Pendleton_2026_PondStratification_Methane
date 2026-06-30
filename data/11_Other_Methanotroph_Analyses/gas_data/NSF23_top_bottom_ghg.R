
#NSF23GasConcOverTime

## Load Packages #### 
library(ggplot2)
library(tidyverse)
library(dplyr)
library(RColorBrewer)
library(scales)
library(readxl)
library(writexl)
library(lubridate)

## Load & Format Data ####
raw_gas <- read_excel("data/06_Organize_Metadata/gas_data/r_ready_gases.xlsx")

#Combine date and time columns to make a datetime column
raw_gas$date <- as.Date(raw_gas$date)
raw_gas$time <- format(raw_gas$time, "%H:%M:%S")
raw_gas$datetime <- ymd_hms(paste(raw_gas$date, raw_gas$time))


head(raw_gas)

raw_gas$depth <- as.factor(as.character(raw_gas$depth))

#Plot data distribution to inform outlier limit
hist(raw_gas$ch4)
hist(raw_gas$co2)
hist(raw_gas$n2o)

# Look for oddities in replicate samples ----------------------------------

ch4_SumSD <- raw_gas %>% 
  group_by(date, pond, depth) %>% 
  summarise(mean_ch4 = mean(ch4),
            sd_ch4 = sd(ch4),
            n = n())
hist(ch4_SumSD$sd_ch4)
ch4_SumSD_oddities <- ch4_SumSD %>% 
  filter(sd_ch4 > 50)


co2_SumSD <- raw_gas %>% 
  group_by(date, pond, depth) %>% 
  summarise(mean_co2 = mean(co2),
            sd_co2 = sd(co2),
            n = n())
hist(co2_SumSD$sd_co2)
co2_SumSD_oddities <- co2_SumSD  %>% 
  filter(sd_co2 > 40)


n2o_SumSD <- raw_gas %>% 
  group_by(date, pond, depth) %>% 
  summarise(mean_n2o = mean(n2o),
            sd_n2o = sd(n2o),
            n = n())
hist(n2o_SumSD$sd_n2o)
n2o_SumSD_oddities <- n2o_SumSD  %>%  
  filter(sd_n2o > .008)
##Outlier data points were removed from triplicate samples before plots were made on 5/22/24

#Replace negative values with zeros ---------------------------------------
hist(raw_gas$ch4)
raw_gas$ch4[raw_gas$ch4<0] <- 0
hist(raw_gas$ch4)

hist(raw_gas$co2)
raw_gas$co2[raw_gas$co2<0] <- 0
hist(raw_gas$co2)

hist(raw_gas$n2o)
raw_gas$n2o[raw_gas$n2o<0] <- 0
hist(raw_gas$n2o)

raw_gas <- raw_gas %>% 
  select(datetime, date, pond, depth, temp_c, ch4, co2, n2o) 
# write_xlsx(raw_gas, "Gases/Output Files/Gas_data_2023.xlsx")


#Unaveraged Plots --------------------------------------------------------------------
#Conc over time for each pond before taking the average of triplicate samples
options(scipen=999)

ch4_plot <- raw_gas %>% #filter(ch4 < 300) %>%
  ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) + 
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023 CH4")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet_ch4 <- ch4_plot + facet_wrap(~pond, ncol = 2) 
facet_ch4
#ggsave(filename = "Gases/Output Files/Unaveraged 2023 CH4.png", plot = facet_ch4, width = 8, height =  6, dpi = 300)


ch4_plot <- raw_gas %>% #filter(ch4 < 300) %>%
  ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) + 
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023 CH4 LOG")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_y_continuous(trans = 'log10') +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet_ch4 <- ch4_plot + facet_wrap(~pond, ncol = 2) 
facet_ch4
#ggsave(filename = "Gases/Output Files/Unaveraged 2023 CH4_log.png", plot = facet_ch4, width = 8, height =  6, dpi = 300)


co2_plot <- raw_gas %>% filter(co2 < 300) %>%
  ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) + 
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023 CO2")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet_co2 <- co2_plot + facet_wrap(~pond, ncol = 2)
facet_co2
#ggsave(filename = "Gases/Output Files/Unaveraged 2023 CO2.png", plot = facet_co2, width = 8, height =  6, dpi = 300)

co2_plot <- raw_gas %>% filter(co2 < 300) %>%
  ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) + 
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023 CO2 LOG")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_y_continuous(trans = 'log10') +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet_co2 <- co2_plot + facet_wrap(~pond, ncol = 2)
facet_co2
#ggsave(filename = "Gases/Output Files/Unaveraged 2023 CO2_log.png", plot = facet_co2, width = 8, height =  6, dpi = 300)

n2o_plot <- raw_gas %>% #filter(n2o > 0) %>%
  ggplot(aes(x=datetime, y=n2o, color=as.factor(depth))) + 
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023 N2O")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet_n2o <- n2o_plot + facet_wrap(~pond, ncol = 2)
facet_n2o
#ggsave(filename = "Gases/Output Files/Unaveraged 2023 N2O.png", plot = facet_n2o, width = 8, height = 6, dpi = 300)

n2o_plot <- raw_gas %>% #filter(n2o > 0) %>%
  ggplot(aes(x=datetime, y=n2o, color=as.factor(depth))) + 
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023 N2O LOG")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_y_continuous(trans = 'log10') +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet_n2o <- n2o_plot + facet_wrap(~pond, ncol = 2)
facet_n2o
#ggsave(filename = "Gases/Output Files/Unaveraged 2023 N2O_log.png", plot = facet_n2o, width = 8, height = 4, dpi = 300)

#Find Mean, SD, SE, CI ----------------------------------------------------------
library(plyr)
library(Rmisc)
library(writexl)

ch4raw_gas_summary <- raw_gas %>% #filter(ch4 < 300) %>%
  filter(!is.na(ch4)) %>% 
  summarySE(measurevar="ch4", groupvars=c("pond","datetime","depth"))
ch4raw_gas_summary
#write_xlsx(ch4raw_gas_summary, "Gases/Output Files/CH4_MeanAnalysis.xlsx")


co2raw_gas_summary <- raw_gas %>% #filter(co2 < 300) %>%
  filter(!is.na(co2)) %>% 
  summarySE(measurevar="co2", groupvars=c("pond","datetime","depth"))
co2raw_gas_summary
#write_xlsx(co2raw_gas_summary, "Gases/Output Files/CO2_MeanAnalysis.xlsx")


n2oraw_gas_summary <- raw_gas %>% #filter(n2o > 0) %>%
  filter(!is.na(n2o)) %>% 
  summarySE(measurevar="n2o", groupvars=c("pond","datetime","depth"))
n2oraw_gas_summary
#write_xlsx(n2oraw_gas_summary, "Gases/Output Files/N2O_MeanAnalysis.xlsx")



#Averaged By Pond -------------------------------------------------------------------
#Conc over time for each pond after taking the average of triplicate samples


###CH4####
ch4_plot_means <- ch4raw_gas_summary %>% #filter(ch4 < 100) %>%
  ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
  #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023_CH4_Averaged")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet <- ch4_plot_means + facet_wrap(~pond, ncol = 2)
facet
#ggsave(filename = "Gases/Output Files/Averaged 2023 CH4 outliers removed.png", plot = facet, width = 8, height =  6, dpi = 300)

###ch4 logscale####
ch4_plot_means <- ch4raw_gas_summary %>% #filter(ch4 < 100) %>%
  ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
  #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023_CH4_Averaged_log")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_y_continuous(trans = 'log10') +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet <- ch4_plot_means + facet_wrap(~pond, ncol = 2)
facet
#ggsave(filename = "Gases/Output Files/Averaged 2023 CH4 outliers removed_log.png", plot = facet, width = 8, height =  6, dpi = 300)

###co2####
co2_plot_means <- co2raw_gas_summary %>% #filter(co2 < 300) %>%
  ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
  geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023_CO2_averaged")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet <- co2_plot_means + facet_wrap(~pond, ncol = 2)
facet
#ggsave(filename = "Gases/Output Files/Averaged 2023 CO2 outliers removed.png", plot = facet, width = 8, height =  6, dpi = 300)

###co2 logscale####
co2_plot_means <- co2raw_gas_summary %>% #filter(co2 < 300) %>%
  ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
  #geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023_CO2_averaged LOG")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_y_continuous(trans = 'log10') +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet <- co2_plot_means + facet_wrap(~pond, ncol = 2)
facet
#ggsave(filename = "Gases/Output Files/Averaged 2023 CO2 outliers removed_log.png", plot = facet, width = 8, height =  6, dpi = 300)

###n2o ####
n2o_plot_means <- n2oraw_gas_summary %>% filter(n2o > 0) %>%
  ggplot(aes(x=datetime, y=n2o, color=as.factor(depth))) +
  geom_errorbar(aes(ymin=n2o-se, ymax=n2o+se), width=.1) +
  geom_point(size = 1.1) +
  geom_line()+ 
  theme_bw()+
  ggtitle("2023_N2O_averaged")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m")) +
  scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
facet <- n2o_plot_means + facet_wrap(~pond, ncol = 2)
facet
#ggsave(filename = "Gases/Output Files/Averaged 2023 N2O outliers removed.png", plot = facet, width = 8, height =  6, dpi = 300)



## Adding Treatment ----------------------------------------------------------------------

####Add treatment column to summary files####

ch4raw_gas_summary <- ch4raw_gas_summary %>% 
  mutate(treatment = case_when(
    pond %in% c(203, 206, 210) ~ "windscreen",
    pond %in% c(205, 207, 214) ~ "circulator",
    pond %in% c(208, 213, 215) ~ "control",
    pond %in% c(211) ~ "Aerator",
    TRUE ~ NA_character_))
head(ch4raw_gas_summary)    

co2raw_gas_summary <- co2raw_gas_summary %>% 
  mutate(treatment = case_when(
    pond %in% c(203, 206, 210) ~ "windscreen",
    pond %in% c(205, 207, 214) ~ "circulator",
    pond %in% c(208, 213, 215) ~ "control",
    pond %in% c(211) ~ "Aerator",
    TRUE ~ NA_character_))
head(co2raw_gas_summary)    

n2oraw_gas_summary <- n2oraw_gas_summary %>% 
  mutate(treatment = case_when(
    pond %in% c(203, 206, 210) ~ "windscreen",
    pond %in% c(205, 207, 214) ~ "circulator",
    pond %in% c(208, 213, 215) ~ "control",
    pond %in% c(211) ~ "Aerator",
    TRUE ~ NA_character_))
head(n2oraw_gas_summary)   




##Treatment Ave By Pond ---------------------------------------------------------
# Plotting the average concentration for each pond but grouped by treatment. Spread shows difference between treatment pond averages.

  #### * CH4 #####

        ###### * windscreen #####
        
        ch4_windscreen <- ch4raw_gas_summary %>% filter(treatment == "windscreen", ch4 < 1000) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_windscreen")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_windscreen
        # ggsave(filename = "Gases/Output Files/CH4 windscreen Mixing.png", plot = ch4_windscreen, width = 8, height =  6, dpi = 300)
        
        #logarithmic scale
        ch4_windscreen <- ch4raw_gas_summary %>% filter(treatment == "windscreen", ch4 < 1000) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.2) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_windscreen_log")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_y_continuous(trans = 'log10') +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_windscreen
        
        
        
        ###### * circulator #####
        
        ch4_circulator <- ch4raw_gas_summary %>% filter(treatment == "circulator", ch4 < 1000) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_circulator")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_circulator
        #ggsave(filename = "Gases/Output Files/CH4 circulator Mixing.png", plot = ch4_circulator, width = 8, height =  6, dpi = 300)
        
        #logarithmic scale
        ch4_circulator <- ch4raw_gas_summary %>% filter(treatment == "circulator", ch4 < 1000) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_circulator")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_y_continuous(trans = 'log10') +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_circulator
        
        
        
        
        ###### * control #####
        
        ch4_control <- ch4raw_gas_summary %>% filter(treatment == "control", ch4 < 1000) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_control")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_control
        #ggsave(filename = "Gases/Output Files/CH4 control Mixing.png", plot = ch4_control, width = 8, height =  6, dpi = 300)
        
        #logarithmic scale
        ch4_control <- ch4raw_gas_summary %>% filter(treatment == "control", ch4 < 300) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          #geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_control")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_y_continuous(trans = 'log10') +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_control
          
        
        ###### * Aerator #####
        
        ch4_aerator <- ch4raw_gas_summary %>% filter(treatment == "Aerator", ch4 < 250) %>%
          ggplot(aes(x=datetime, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_Aerator")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue")) +
        ch4_aerator
        #ggsave(filename = "Gases/Output Files/CH4 Aerator Mixing.png", plot = ch4_aerator, width = 8, height =  6, dpi = 300)

  #### * CO2 #####
      
      ###### * windscreen #####
      
      co2_windscreen <- co2raw_gas_summary %>% filter(treatment == "windscreen", co2 < 1000) %>%
        ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        geom_point(size = 1.1) +
        geom_line()+ 
        theme_bw()+
        ggtitle("2023_co2_windscreen")+
        scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         labels = date_format("%m")) +
        scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      co2_windscreen
      #ggsave(filename = "Gases/Output Files/Averaged 2023 co2 outliers removed.png", plot = facet, width = 8, height =  6, dpi = 300)
      
      #logarithmic scale
      #co2_windscreen <- co2raw_gas_summary %>% filter(treatment == "windscreen", co2 < 250) %>%
        #ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        #geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        #geom_point(size = 1.2) +
        #geom_line()+ 
        #theme_bw()+
        #ggtitle("2023_co2_windscreen_log")+
        #scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         #labels = date_format("%m")) +
        #scale_y_continuous(trans = 'log10') +
        #scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      #co2_windscreen
      
      
      
      ###### * circulator #####
      
      co2_circulator <- co2raw_gas_summary %>% filter(treatment == "circulator", co2 < 1000) %>%
        ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        geom_point(size = 1.1) +
        geom_line()+ 
        theme_bw()+
        ggtitle("2023_co2_circulator")+
        scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         labels = date_format("%m")) +
        scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      co2_circulator
      
      #logarithmic scale
      co2_circulator <- co2raw_gas_summary %>% filter(treatment == "circulator", co2 < 300) %>%
        ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        geom_point(size = 1.1) +
        geom_line()+ 
        theme_bw()+
        ggtitle("2023_co2_circulator")+
        scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         labels = date_format("%m")) +
        scale_y_continuous(trans = 'log10') +
        scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      co2_circulator
      
      
      
      
      ###### * control #####
      
      co2_control <- co2raw_gas_summary %>% filter(treatment == "control", co2 < 1000) %>%
        ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        geom_point(size = 1.1) +
        geom_line()+ 
        theme_bw()+
        ggtitle("2023_co2_control")+
        scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         labels = date_format("%m")) +
        scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      co2_control
      
      #logarithmic scale
      co2_control <- co2raw_gas_summary %>% filter(treatment == "control", co2 < 300) %>%
        ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        geom_point(size = 1.1) +
        geom_line()+ 
        theme_bw()+
        ggtitle("2023_co2_control")+
        scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         labels = date_format("%m")) +
        scale_y_continuous(trans = 'log10') +
        scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      co2_control
      
      
      ###### * Aerator #####
      
      co2_aerator <- co2raw_gas_summary %>% filter(treatment == "Aerator", co2 < 1000) %>%
        ggplot(aes(x=datetime, y=co2, color=as.factor(depth))) +
        geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
        geom_point(size = 1.1) +
        geom_line()+ 
        theme_bw()+
        ggtitle("2023_co2_Aerator")+
        scale_x_datetime(breaks = date_breaks (width="1 month"), 
                         labels = date_format("%m")) +
        scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
      co2_aerator
      #ggsave(filename = "Gases/Output Files/CO2 Aerator Mixing.png", plot = co2_aerator, width = 8, height =  6, dpi = 300)

  #### * N2O #####
  
        ###### * windscreen #####
        
        n2o_windscreen <- n2oraw_gas_summary %>% filter(treatment == "windscreen", n2o < 1000) %>%
          ggplot(aes(x=datetime, y=n2o, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=n2o-se, ymax=n2o+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_n2o_windscreen")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        n2o_windscreen
        #ggsave(filename = "Gases/Output Files/Averaged 2023 n2o outliers removed.png", plot = facet, width = 8, height =  6, dpi = 300)
        
        
          
          
          ###### * circulator #####
        
        n2o_circulator <- n2oraw_gas_summary %>% filter(treatment == "circulator", n2o < 1000) %>%
          ggplot(aes(x=datetime, y=n2o, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=n2o-se, ymax=n2o+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_n2o_circulator")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        n2o_circulator
        
        
        
        ###### * control #####
        
        n2o_control <- n2oraw_gas_summary %>% filter(treatment == "control", n2o < 1000) %>%
          ggplot(aes(x=datetime, y=n2o, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=n2o-se, ymax=n2o+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_n2o_control")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        n2o_control
      


## Ave By Treatment---------------------------------------------------------
# Averaging all samples of each treatment type, ignoring pond number.
####Add treatment column to raw_gas file####

raw_gas_treatment <- raw_gas %>% 
  mutate(treatment = case_when(
    pond %in% c(203, 206, 210) ~ "windscreen",
    pond %in% c(205, 207, 214) ~ "circulator",
    pond %in% c(208, 213, 215) ~ "control",
    pond %in% c(211) ~ "Aerator",
    TRUE ~ NA_character_))
head(raw_gas_treatment)    

#### Surf_Bott Separated ####

#Surface: Change "y=___" and "ggtitle" to reflect the gas you want to plot
surface <- raw_gas_treatment %>% filter(depth == "surface") %>%
  ggplot(aes(x=datetime, y=ch4, color=as.factor(pond))) +
  geom_point(size = 1.1) +
  #geom_line()+ 
  theme_bw()+
  ggtitle("2023_CH4_Surface")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m/%d/%y")) +
  scale_y_continuous(trans = 'log10')
  #scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
surface + facet_wrap(~treatment, ncol = 1)


#Bottom: Change "y=___" and "ggtitle" to reflect the gas you want to plot
bottom <- raw_gas_treatment %>% filter(depth == "bottom") %>%
  ggplot(aes(x=datetime, y=n2o, color=as.factor(pond))) +
  geom_point(size = 1.1) +
  #geom_line()+ 
  theme_bw()+
  ggtitle("2023_N2O_Bottom")+
  scale_x_datetime(breaks = date_breaks (width="1 month"), 
                   labels = date_format("%m/%d/%y")) +
  scale_y_continuous(trans = 'log10')
#scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
bottom + facet_wrap(~treatment, ncol = 1)


####Separate dfs for ch4, co2, and n2o, then calculate SD, SE, CI####
ch4treatment_summary <- raw_gas_treatment %>% filter(!is.na(ch4)) %>%
  summarySE(measurevar="ch4", groupvars=c("date","depth", "treatment"))
ch4treatment_summary
#write_xlsx(ch4treatment_summary, "Gases/Output Files/ch4treatment_summary.xlsx")
ch4treatment_summary$date <- as.POSIXct(ch4treatment_summary$date)


co2treatment_summary <- raw_gas_treatment %>% filter(!is.na(co2)) %>%
  summarySE(measurevar="co2", groupvars=c("date","depth", "treatment"))
co2treatment_summary
#write_xlsx(co2treatment_summary, "Gases/Output Files/co2treatment_summary.xlsx")
co2treatment_summary$date <- as.POSIXct(co2treatment_summary$date)


n2otreatment_summary <- raw_gas_treatment %>% filter(!is.na(n2o)) %>%
  summarySE(measurevar="n2o", groupvars=c("date","depth", "treatment"))
n2otreatment_summary
#write_xlsx(n2otreatment_summary, "Gases/Output Files/n2otreatment_summary.xlsx")
n2otreatment_summary$date <- as.POSIXct(n2otreatment_summary$date)


ch4treatment_summary %>%
  filter(ch4 < 1000,
         treatment != "Aerator") %>%
  ggplot(aes(x = date, y = ch4, color = treatment)) + 
  geom_point() + 
  facet_wrap(~depth) + 
  geom_line()

co2treatment_summary %>%
  filter(treatment != "Aerator") %>%
  ggplot(aes(x = date, y = co2, color = treatment)) + 
  geom_point() + 
  facet_wrap(~depth) + 
  geom_line()


n2otreatment_summary %>%
  filter(treatment != "Aerator") %>%
  ggplot(aes(x = date, y = n2o, color = treatment)) + 
  geom_point() + 
  facet_wrap(~depth) + 
  geom_line()

  ### * CH4 ####
  #Average of all samples of a given treatment regardless of pond 
  
        ###### * windscreen #####
        
        ch4_windscreen <- ch4treatment_summary %>% filter(treatment == "windscreen", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_ch4_windscreen")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_windscreen
        #ggsave(filename = "Gases/Output Files/Averaged CH4 windscreen Mixing.png", plot = ch4_windscreen, width = 8, height =  6, dpi = 300)
        
        ch4_windscreen_log <- ch4treatment_summary %>% filter(treatment == "windscreen", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          #ggtitle("2023_ch4_windscreen_log")+
          ggtitle("Average CH4: Windscreen Treatment") +
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_y_continuous(trans = 'log10') +
          xlab("Date") + ylab("CH4 (umol/L)")+
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_windscreen_log
        #ggsave(filename = "Gases/Output Files/Averaged CH4 windscreen Mixing_log.png", plot = ch4_windscreen, width = 8, height =  6, dpi = 300)
        
        ###### * control #####
        ch4_control <- ch4treatment_summary %>% filter(treatment == "control", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_control")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_control
        #ggsave(filename = "Gases/Output Files/Averaged CH4 control Mixing.png", plot = ch4_control, width = 8, height =  6, dpi = 300)
        
        ch4_control_log <- ch4treatment_summary %>% filter(treatment == "control", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_control_log")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_y_continuous(trans = 'log10') +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue")) 
        ch4_control
        #ggsave(filename = "Gases/Output Files/Averaged CH4 control Mixing_log.png", plot = ch4_control, width = 8, height =  6, dpi = 300)
        
        ###### * circulator #####
        ch4_circulator <- ch4treatment_summary %>% filter(treatment == "circulator", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_circulator")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          xlab("Date") + ylab("[CH4]")+
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_circulator
        ggsave(filename = "Gases/Output Files/Averaged CH4 circulator Mixing.png", plot = ch4_circulator, width = 8, height =  6, dpi = 300)
        
        
        ch4_circulator_log <- ch4treatment_summary %>% filter(treatment == "circulator", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          #ggtitle("2023_CH4_circulator_log")+
          ggtitle("Average CH4: Circulator Treatment") +
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_y_continuous(trans = 'log10') +
          xlab("Date") + ylab("CH4 (umol/L)")+
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue")) 
        ch4_circulator_log
        #ggsave(filename = "Gases/Output Files/Averaged CH4 circulator Mixing_log.png", plot = ch4_circulator, width = 8, height =  6, dpi = 300)
        
        
        ###### * Aerator #####
        ch4_aerator <- ch4treatment_summary %>% filter(treatment == "Aerator", ch4 < 1000) %>%
          ggplot(aes(x=date, y=ch4, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=ch4-se, ymax=ch4+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_CH4_Aerator_log")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_y_continuous(trans = 'log10') +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        ch4_aerator
        #ggsave(filename = "Gases/Output Files/Averaged CH4 Aerator Mixing.png", plot = ch4_aerator, width = 8, height =  6, dpi = 300)
        
  ### * CO2 ####
  
        ###### * windscreen #####
        co2_windscreen <- co2treatment_summary %>% filter(treatment == "windscreen", co2 < 1000) %>%
          ggplot(aes(x=date, y=co2, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          #ggtitle("2023_co2_windscreen")+
          ggtitle("Average CO2: Windscreen Treatment") +
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          #scale_y_continuous(trans = 'log10') +
          xlab("Date") + ylab("CO2 (umol/L)")+
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        co2_windscreen
        #ggsave(filename = "Gases/Output Files/Averaged CO2 windscreen Mixing.png", plot = co2_windscreen, width = 8, height =  6, dpi = 300)
        
        
        ###### * control #####
        co2_control <- co2treatment_summary %>% filter(treatment == "control", co2 < 1000) %>%
          ggplot(aes(x=date, y=co2, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          ggtitle("2023_co2_control")+
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        co2_control
        #ggsave(filename = "Gases/Output Files/Averaged co2 control Mixing.png", plot = co2_control, width = 8, height =  6, dpi = 300)
        
        
        ###### * circulator #####
        co2_circulator <- co2treatment_summary %>% filter(treatment == "circulator", co2 < 1000) %>%
          ggplot(aes(x=date, y=co2, color=as.factor(depth))) +
          geom_errorbar(aes(ymin=co2-se, ymax=co2+se), width=.1) +
          geom_point(size = 1.1) +
          geom_line()+ 
          theme_bw()+
          #ggtitle("2023_co2_circulator")+
          ggtitle("Average CO2: Circulator Treatment") +
          scale_x_datetime(breaks = date_breaks (width="1 month"), 
                           labels = date_format("%m/%d/%y")) +
          xlab("Date") + ylab("CO2 (umol/L)")+
          scale_color_manual(values = c("bottom" = "Magenta", "surface" = "Blue"))
        co2_circulator
        #ggsave(filename = "Gases/Output Files/Averaged co2 circulator Mixing.png", plot = co2_circulator, width = 8, height =  6, dpi = 300)
      

#### Left-Join Summary df's ####

    #Give se columns unique names in each df
    ch4treatment_summary <- dplyr::rename(ch4treatment_summary, se_ch4 = se)
    head(ch4treatment_summary)
    
    co2treatment_summary <- dplyr::rename(co2treatment_summary, se_co2 = se)
    head(co2treatment_summary)
    
    n2otreatment_summary <- dplyr::rename(n2otreatment_summary, se_n2o = se)
    head(n2otreatment_summary)
    
    #Left-join datasets (dropping column 'N', 'sd', 'ci')
    merged_treatment_summary <- ch4treatment_summary %>%
      left_join(co2treatment_summary, by = c("date", "depth", "treatment")) %>%
      left_join(n2otreatment_summary, by = c("date", "depth", "treatment"))
    merged_treatment_summary <- merged_treatment_summary %>% 
      select(date, depth, treatment, ch4, se_ch4, co2, se_co2, n2o, se_n2o)
    head(merged_treatment_summary)

#####S or B Treatmets Together####

#CH4
  surface_treatment <- merged_treatment_summary %>% filter(depth == 'surface', treatment != "Aerator") %>%
    ggplot(aes(x=date, y=ch4, color=as.factor(treatment))) +
    geom_errorbar(aes(ymin=ch4-se_ch4, ymax=ch4+se_ch4), width=.1) +
    geom_point(size = 1.1) +
    geom_line()+ 
    theme_bw()+
    ggtitle("Surface CH4 Split by Treatment")+
    #scale_x_datetime(breaks = date_breaks (width="1 month"), 
                     #labels = date_format("%m/%d/%y")) +
      scale_x_datetime(date_labels = "%b", breaks=date_breaks(width="1 month")) +
    scale_y_continuous(trans = 'log10') +
    scale_color_manual(values = c("circulator" = "Salmon", "control" = "Blue", "windscreen" = "Purple"))
  surface_treatment
  
  bottom_treatment <- merged_treatment_summary %>% filter(depth == 'bottom', treatment != "Aerator") %>%
    ggplot(aes(x=date, y=ch4, color=as.factor(treatment))) +
    geom_errorbar(aes(ymin=ch4-se_ch4, ymax=ch4+se_ch4), width=.1) +
    geom_point(size = 2.5) +
    geom_line()+ 
    labs(y = "CH4 (umol/L)", x = "Date", color = "Treatment") +
    ggtitle("Bottom CH4 Split by Treatment")+
    #scale_x_datetime(breaks = date_breaks (width="1 month")) + #,
                     #labels = date_format("%m/%d/%y")) +
    scale_x_datetime(date_labels = "%b", breaks=date_breaks(width="1 month")) +
    #scale_y_continuous(trans = 'log10') +
    scale_color_manual(values = c("circulator" = "Salmon", "control" = "Blue", "windscreen" = "Purple"))  +
    theme_bw()+ theme(text = element_text(size = 18), axis.text.x = element_text(size = 18)) 
  bottom_treatment
  #ggsave(filename = "Gases/Output Files/BOTTOM_CH4_TREATMENT.png", plot = bottom_treatment, width = 8, height =  6, dpi = 300)
  

#CO2
  surface_treatment <- merged_treatment_summary %>% filter(depth == 'surface', treatment != "Aerator") %>%
    ggplot(aes(x=date, y=co2, color=as.factor(treatment))) +
    geom_errorbar(aes(ymin=co2-se_co2, ymax=co2+se_co2), width=.1) +
    geom_point(size = 1.1) +
    geom_line()+ 
    theme_bw()+
    ggtitle("Surface CO2 Split by Treatment")+
    scale_x_datetime(breaks = date_breaks (width="1 month"), 
                     labels = date_format("%m/%d/%y")) +
    #scale_y_continuous(trans = 'log10') +
    labs(y = "[CH4]", x = "Date") +
    scale_color_manual(values = c("circulator" = "Salmon", "control" = "Blue", "windscreen" = "Purple"))
  surface_treatment
  
  
  bottom_treatment <- merged_treatment_summary %>% filter(depth == 'bottom', treatment != "Aerator") %>%
    ggplot(aes(x=date, y=co2, color=as.factor(treatment))) +
    geom_errorbar(aes(ymin=co2-se_co2, ymax=co2+se_co2), width=.1) +
    geom_point(size = 1.1) +
    geom_line()+ 
    theme_bw()+
    ggtitle("Bottom CO2 Split by Treatment")+
    labs(y = "CO2 (umol/L)", x = "Date", element_text(size = 60)) +
    scale_x_datetime(breaks = date_breaks (width="1 month"), 
                     labels = date_format("%m/%d/%y")) +
    #scale_y_continuous(trans = 'log10') +
    scale_color_manual(values = c("circulator" = "Salmon", "control" = "Blue", "windscreen" = "Purple"))
  bottom_treatment
  #ggsave(filename = "Gases/Output Files/BOTTOM_CO2_TREATMENT.png", plot = bottom_treatment, width = 8, height =  6, dpi = 300)

  