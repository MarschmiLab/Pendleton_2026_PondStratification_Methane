## GHG Analysis Code ####
## NR began code; MH modified in May 2023; KJS adapting for NSF23####

#load libraries ####
library(ggplot2)
library(tidyverse)
library(dplyr)
library(scales)
library(lubridate)
library(ggtext)


#load data ####
# bubble_data <- read.csv("data/06_Organize_Metadata/gas_data/", strip.white=T, na.strings="na")
# 
# head(bubble_data)
# str(bubble_data)
# 
# bubbles <- bubble_data[, -which(names(bubble_data) %in% 
#                                   c("Scientist", "SampleID", "GC_ID", "TrapNotes", "GeneralNotes", "X", "X.1"))]
# head(bubbles)

bubbles <- read_csv("data/06_Organize_Metadata/gas_data/NSF23_bubble_calcs.csv")

#Format Data ####
bubbles$Date = as.POSIXct(bubbles$Date, "%m/%d/%Y", tz="America/new_york")
bubbles$Last_Sample_Date = as.POSIXct(bubbles$Last_Sample_Date , "%m/%d/%Y", tz="America/new_york")
head(bubbles)
str(bubbles)

bubbles$datetime <- as.POSIXct(paste(bubbles$Date, bubbles$Time),  # Add hours, minutes & seconds
                               format = "%Y-%m-%d %H:%M")
head(bubbles)

bubbles$Last_datetime_sampled2 <- as.POSIXct(paste(bubbles$Last_Sample_Date, bubbles$Last_Sample_Time),  # Add hours, minutes & seconds
                                            format = "%Y-%m-%d %H:%M")
head(bubbles)

library(hms)
bubbles$Last_Sample_Time_Check <- as.numeric(difftime(bubbles$datetime, bubbles$Last_datetime_sampled2, units="hours"))
head(bubbles)
dim(bubbles) #184,14
tail(bubbles)
str(bubbles)


#Remove any samples where bubble volume not taken
bubbles2 <- bubbles[complete.cases(bubbles$Volume),]
str(bubbles2) 
tail(bubbles2)


# assume all traps on a given sampling event have the same gas concentration

#1. Estimate the mean flux per pond
clean_bubbles = bubbles2 %>%
  group_by(Date, Pond, Last_Sample_Date) %>%
  dplyr::summarize(flux_vol = mean(Volume, na.rm = TRUE),
                   ch4_conc = mean(ch4_ppm/10000, na.rm = TRUE),
                   time_elapsed = mean(Last_Sample_Time_Check))
head(clean_bubbles)
as.data.frame(clean_bubbles)

clean_bubbles %>% 
  group_by(Pond) %>% 
  dplyr::summarise(non_na_count = sum(!is.na(ch4_conc)),
                   na_count = sum(is.na(ch4_conc)))
#207, 208, 215 lowest non_na_count


#Remove samples >100 prior to calculating averages 
clean_bubbles %>% filter(ch4_conc > 100)  

clean_bubbles$ch4_conc <- ifelse(clean_bubbles$ch4_conc > 100, NA, clean_bubbles$ch4_conc)
clean_bubbles

clean_bubbles %>%
  group_by(Pond) %>%
  dplyr::summarise(mean_ch4 = mean(ch4_conc, na.rm=TRUE))



#average of a pond on a date
clean_bubbles2 <- clean_bubbles %>%
  group_by(Pond, Date, Last_Sample_Date) %>%
  dplyr::summarise(mean_ch4 = mean(ch4_conc, na.rm=TRUE),
                   mean_vol = mean(flux_vol, na.rm=TRUE),
                   mean_time_elapsed = mean(time_elapsed, na.rm=TRUE))
head(clean_bubbles2)
as.data.frame(clean_bubbles2)



#Calculate averages and fill in the missing dates
        #KJS skipping on 05/29/24

        clean_bubbles3$mean_ch4_new <-  ifelse(is.na(clean_bubbles3$mean_ch4) & clean_bubbles3$Pond == 'Mudd Pond', 47.3,
                                            ifelse(is.na(clean_bubbles3$mean_ch4) & clean_bubbles3$Pond =="TX Hollow", 58.3,
                                                  clean_bubbles3$mean_ch4))
        
        
        clean_bubbles3 <- clean_bubbles3
        head(clean_bubbles3)
        as.data.frame(clean_bubbles3)


        #Format dummy last date to have the same time elapsed as previous
        clean_bubbles3[29, "mean_time_elapsed"] <- 485.6833
        clean_bubbles3[48, "mean_time_elapsed"] <- 457.73333


#KS added facet wrap
#make a figure of bubble volume
bubble_vol_fig = ggplot()+
  geom_step(data = clean_bubbles2, aes(x = Last_Sample_Date, y = mean_vol/mean_time_elapsed*24), 
            linetype = "solid", linewidth = 1.5)+
  theme_classic()+
  #scale_color_manual("Pond", values = c("#4C8830", "#DCB104", "Blue", "Red", "Purple", "Brown", "Orange", "Pink", "Black"))+  #mud pond is the first value, TX is the second
  geom_hline(yintercept = 0)+
 # theme(axis.text.x = element_text(angle = 90))+
  labs(y= "Bubble Volume Produced <br> (ml m<sup>-2</sup> day<sup>-1</sup>)")+
  #theme(legend.position = "none")+
  theme(axis.text.x =  element_text(size = 8,colour = "black"),
        axis.text.y =  element_text(size = 8,colour = "black"),
        axis.title.x = element_text(size = 8,colour = "black"))
bubble_vol_fig  + facet_wrap(~Pond)

#KS changed mean_ch4_new to mean_ch4 & added facet wrap
bubble_conc_plot = clean_bubbles2 %>%
  ggplot(aes(x = Date, y = mean_ch4))+
  theme_classic()+
  geom_point( size = 3, shape = 16)+
  #geom_point( size = 3, shape = 1)+
  #scale_color_manual("Pond", values = c("#4C8830", "#DCB104", "blue", "red", "purple", "brown", "orange", "pink", "salmon"))+
  theme(axis.text.x =  element_text(size = 8,colour = "black"),
        axis.text.y =  element_text(size = 8,colour = "black"),
        axis.title.x = element_text(size = 8,colour = "black"))+
  #scale_y_continuous(limits = c(0,50), breaks = c(0,10,20,30,40,50))+
  geom_hline(yintercept = 0)+
  theme(legend.position.inside = (c(.2,.2)))+
  #theme(legend.position = "none")+
  labs(y = "Bubble % CH<sub>4</sub>")
bubble_conc_plot + facet_wrap(~Pond)


#plot_grid(mud_tx_bubble_vol_fig, mud_tx_bubble_conc_plot)



clean_bubbles2$Pond <- as.factor(as.character(clean_bubbles2$Pond))
str(clean_bubbles2)

as.data.frame(clean_bubbles) %>% 
  dplyr::group_by(Pond) %>%
  dplyr::summarise(perc_ch4 = mean(ch4_conc, na.rm=TRUE),
            mean_flux_vol = mean(flux_vol/.059/time_elapsed*24, na.rm=TRUE),
            number_visits = n_distinct(Date))
#flux volume is now in ml/m2/day




#need to calculate actual ebullitive flux
  head(clean_bubbles2)
  #Flux volume in ml and needs to be in L, so multiply by 1000
  #Ch4 concentration is in percent
  #clean_bubbles2$flux = ((clean_bubbles$ch4_conc*10000) * 0.96 * clean_bubbles$flux_vol)/
    #(22.4*1000*1000)



#Meredith's attempt at getting flux
# equation: Flux (mmol/m2/hr) = (concentration (ul/L) * volume (L)) / 
#                               (area (m2) * time (hr) * 22.4 L/mol (molar volume gas) / 1000
# area of bubble trap = 0.059 m2


clean_bubbles2$flux_mah <- (clean_bubbles2$mean_ch4*10000) * (clean_bubbles2$mean_vol/1000) /
  (.059 * clean_bubbles2$mean_time_elapsed * 22.4) / 1000 * 24
head(clean_bubbles2) #now flux is in mmol CH4 m-2 day-1


head(clean_bubbles2)

# write.csv(clean_bubbles2, "Gases/Output Files/clean_bubbleflux_data.csv", row.names=FALSE)
#then add bubble round manually and save as "clean_bubbleflux_data2"


#plot figures#### 
  #lims <- as.POSIXct(strptime(c("2022-04-22","2022-11-20"), format = "%Y-%m-%d"))  

eb_flux_fig = ggplot()+
  geom_hline(yintercept=0, linetype="twodash", color="black")+
  geom_step(data = clean_bubbles2, aes(x = Last_Sample_Date, y = flux_mah, color = Pond), 
            linetype = "solid", size = 1.5)+
  theme_bw()+
  theme(axis.text.x = element_text(angle = 90))+
  labs(y= "Ebullitive CH<sub>4</sub> Flux <br> (mmol CH<sub>4</sub> m<sup>-2</sup> day<sup>-1</sup>)")+
  scale_x_datetime(breaks=scales::date_breaks(width="1 month"), 
                   labels=scales::date_format("%b", tz="America/new_york")) + #,
                   #limits=lims)+ 
  theme(legend.position = (c(.8,.85)))+
  theme(text = element_text(size=12), axis.text.x = element_text(angle=-40),
        legend.position = "none") + ylim(0,30)
eb_flux_fig + facet_wrap(~Pond)


# ADD TREATMENT--------------------------------------------------------------------------------

clean_bubbles2 <- clean_bubbles2 %>% 
  mutate(treatment = case_when(
    Pond %in% c(203, 206, 210) ~ "Windscreen",
    Pond %in% c(205, 207, 214) ~ "Circulator",
    Pond %in% c(208, 213, 215) ~ "Control",
    Pond %in% c(211) ~ "Aerator",
    TRUE ~ NA_character_))
head(clean_bubbles2)   



clean_bubbles_filtered <- clean_bubbles2[clean_bubbles2$treatment != "Aerator", ]

write_csv(clean_bubbles_filtered, file = "data/15_Gas_Correlation/gas_data/clean_bubbles_filtered.csv")

#pond_colors <- c("203" = "red", "205" = "orangered", "215" = "salmon", "206" = "purple1", "207" = "blue2", 
                # "213" = "royalblue1", "210" = "darkgoldenrod1", "214" = "gold1", "208" = "yellow")

eb_flux_fig = ggplot()+
  geom_hline(yintercept=0, linetype="twodash", color="black")+
  geom_step(data = clean_bubbles_filtered, aes(x = Last_Sample_Date, y = flux_mah, color = Pond), 
            linetype = "solid", size = 1.0)+
  theme_bw()+
  theme(axis.text.x = element_text(angle = 90))+
  #scale_color_manual(values = pond_colors) +
  labs(y= "Ebullitive CH<sub>4</sub> Flux <br> (mmol CH<sub>4</sub> m<sup>-2</sup> day<sup>-1</sup>)", x = "Date")+
  scale_x_datetime(breaks=scales::date_breaks(width="1 month"), 
                   labels=scales::date_format("%b", tz="America/new_york")) + #,
  #limits=lims)+ 
  theme(legend.position = (c(.8,.85)))+
  theme(text = element_text(size=12), axis.text.x = element_text(angle=-40),
        legend.position = "none") + ylim(0,30) +
  ggtitle("Ebullition by Treatment")
eb_flux_fig + facet_wrap(~treatment, ncol = 1)


# 
# 
# ##IGNORE FOR NOW#############################################################
# #Code that Meredith and Nick used that Kathy has not touched
# 
# ## Adding in estimates for before - predictions
# ##* get bubbleflux from somewhere else?? ####
# bubbleflux <- clean_bubbles2
# 
# head(bubbleflux)
# str(bubbleflux)
# bubbleflux$date2 <- as.POSIXct(bubbleflux$Last_Sample_Date, "%Y-/%m/%d", tz="America/new_york")
# bubbleflux <- bubbleflux %>% dplyr::rename("pond" = "Pond")
# 
# 
# ##* Linear bubble flux ####
# bubble_linear <- read.csv("2_GHGs/GHG_DerivedData/predicted_linearline.csv", strip.white=T, na.strings="na")
# head(bubble_linear)
# str(bubble_linear)
# bubble_linear$pond <- as.factor(as.character(bubble_linear$pond))
# bubble_linear$date2 <- as.POSIXct(bubble_linear$date, "%m/%d/%Y", tz="America/new_york")
# 
# head(bubbleflux)
# 
# mud_tx_eb_flux_fig2 = ggplot()+
#   geom_hline(yintercept=0, linetype="twodash", color="black")+
#   geom_step(data = bubbleflux, aes(x = date2, y = flux_mah, color = pond), 
#             linetype = "solid", size = 1.5)+
#   geom_line(data=bubble_linear, aes(x = date2, y = ch4_flux, color = pond), 
#             linetype = "dashed", size = 1.5)+
#   theme_bw()+
#   scale_color_manual("Pond", values = c("#4C8830", "#E3B505"))+
#   theme(axis.text.x = element_text(angle = 90))+
#   labs(y= "Ebullitive CH<sub>4</sub> Flux <br> (mmol CH<sub>4</sub> m<sup>-2</sup> day<sup>-1</sup>)")+
#   theme(axis.title.y = element_markdown(size = 12))+
#   scale_x_datetime(breaks=date_breaks(width="1 month"), 
#                    labels=date_format("%b", tz="America/new_york"),
#                    limits=lims)+ 
#   theme(legend.position = (c(.8,.85)))+
#   theme(text = element_text(size=12), axis.text.x = element_text(angle=-40),
#         legend.position = "none") + ylim(0,62)
# mud_tx_eb_flux_fig2
# 
# 
# levels(bubbleflux$pond)
# levels(bubble_linear$pond)
# 
# 
# 
# 
# 
# 
# ####*****************************###########################
# 
# #Predicting bubble flux by temperature ####
# 
# bubble_predict <- read.csv("2_GHGs/GHG_DerivedData/predicted_bubbleflux2a.csv", strip.white=T, na.strings="na")
# head(bubble_predict)
# str(bubble_predict)
# bubble_predict$date2 <- as.POSIXct(bubble_predict$date_end, "%m/%d/%Y", tz="America/new_york")
# 
# mud_tx_eb_flux_fig1 = ggplot()+
#   geom_hline(yintercept=0, linetype="twodash", color="black")+
#   geom_step(data = bubbleflux, aes(x = date2, y = flux_mah, color = pond), 
#             linetype = "solid", size = 1.5)+
#   geom_step(data=bubble_predict, aes(x=date2, y=predict_ebullition, color=pond),
#             linetype= "dotted", size=1.5)+
#   theme_bw()+
#   #  scale_color_manual("pond", values = c("#4C8830", "#E3B505"))+
#   theme(axis.text.x = element_text(angle = 90))+
#   labs(y= "Ebullitive CH<sub>4</sub> Flux <br> (mmol CH<sub>4</sub> m<sup>-2</sup> day<sup>-1</sup>)")+
#   theme(axis.title.y = element_markdown(size = 12))+
#   scale_x_datetime(breaks=date_breaks(width="1 month"), 
#                    labels=date_format("%b", tz="America/new_york"),
#                    limits=lims)+ 
#   theme(legend.position = (c(.8,.85)))+
#   theme(text = element_text(size=12), axis.text.x = element_text(angle=-40),
#         legend.position = "none") + ylim(0,60)
# mud_tx_eb_flux_fig1
# 
# 
# 
# ## Adding in estimates for ALL TEMP predictions
# head(bubbleflux)
# str(bubbleflux)
# bubbleflux$date2 <- as.POSIXct(bubbleflux$Last_Sample_Date, "%m/%d/%Y", tz="America/new_york")
# 
# bubble_predict <- read.csv("2_GHGs/GHG_DerivedData/predicted_bubbleflux2.csv", strip.white=T, na.strings="na")
# head(bubble_predict)
# str(bubble_predict)
# bubble_predict$date2 <- as.POSIXct(bubble_predict$date_end, "%m/%d/%Y", tz="America/new_york")
# 
# airtemp_data <- read.csv("3_Temperature/Temp_DerivedData/weather_bothponds_meandailyavg_sampledates.csv", strip.white=T, na.strings="NA")
# head(airtemp_data)
# #would need to match these up with end dates
# 
# 
# mud_tx_eb_flux_fig1 = ggplot()+
#   geom_hline(yintercept=0, linetype="twodash", color="black")+
#   geom_step(data = bubbleflux, aes(x = date2, y = flux_mah, color = pond), 
#             linetype = "solid", size = 1.5)+
#   geom_step(data=bubble_predict, aes(x=date2, y=predict_ebullition, color=pond),
#             linetype= "dotted", size=1.5)+
#   theme_bw()+
#   scale_color_manual("Pond", values = c("#4C8830", "#E3B505"))+
#   theme(axis.text.x = element_text(angle = 90))+
#   labs(y= "Ebullitive CH<sub>4</sub> Flux <br> (mmol CH<sub>4</sub> m<sup>-2</sup> day<sup>-1</sup>)")+
#   theme(axis.title.y = element_markdown(size = 12))+
#   scale_x_datetime(breaks=date_breaks(width="1 month"), 
#                    labels=date_format("%b", tz="America/new_york"),
#                    limits=lims)+ 
#   theme(legend.position = (c(.8,.85)))+
#   theme(text = element_text(size=12), axis.text.x = element_text(angle=-40),
#         legend.position = "none") + ylim(0,60)
# mud_tx_eb_flux_fig1
# 
# 
