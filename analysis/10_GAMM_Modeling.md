---
title: "GAMM Modeling" 
author: "Augustus Pendleton"
date: "30 June, 2026"
knitr: 
  opts_chunk: 
    fig.path: ../figures/10_GAMM_Modeling/
editor_options: 
  chunk_output_type: console
---


::: {.cell layout-align="center"}

```{.r .cell-code}
# Load Packages ------------------------------------------------------------
      library(tidyverse)      
      library(mgcv)
      library(emmeans)
      library(ggplot2)
      library(dplyr)

source("code/R/plotting_aesthetics.R")

sum_meth1 <- read_csv("data/09_Functional_Prediction/summarized_methanotrophs.csv")

sum_meth2 <- 
  sum_meth1 %>%
  group_by(DateTime, treatment, Station_ID, Depth) %>%
  summarize(methanotrophs = sum(Sum_Abund)) %>%
  ungroup()

sum_meth2 %>%
  group_by(treatment, Station_ID) %>%
  summarize(max_troph = max(methanotrophs)) %>%
  arrange(treatment, max_troph)
```

::: {.cell-output .cell-output-stdout}
```
# A tibble: 9 × 3
# Groups:   treatment [3]
  treatment  Station_ID max_troph
  <chr>           <dbl>     <dbl>
1 Circulator        214     15263
2 Circulator        205    119691
3 Circulator        207    119871
4 Control           208    176516
5 Control           213    229636
6 Control           215    603005
7 Windscreen        203     68803
8 Windscreen        206    463064
9 Windscreen        210    606799
```
:::
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
sum_meth2 %>%
  mutate(Date = as.Date(DateTime)) %>%
  select(Station_ID, Date, Depth, methanotrophs) %>%
  pivot_wider(names_from = Depth, values_from = methanotrophs) %>%
  ggplot(aes(x = log10(Bottom), y = log10(Surface))) + 
  geom_point() + 
  labs(x = expression(bold(Bottom~Log[10]*"("*Methanotrophs~mL^{-1}*")")),
       y = expression(bold(Surface~Log[10]*"("*Methanotrophs~mL^{-1}*")"))) + 
  ggpubr::stat_cor(method = "spearman")
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/Methanotroph_Supp_C-1.png){fig-align='center' width=1500}
:::
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
meth1 <- read_csv("data/09_Functional_Prediction/all_methanotrophs.csv")

meth2 <- 
  meth1 %>%
  filter(OTU == "ASV_61") %>%
  group_by(DateTime, treatment, Station_ID, Depth) %>%
  summarize(methanotrophs = sum(Abundance)) %>%
  ungroup()

meth3 <- 
  meth2 %>%
  mutate(Date = as.Date(DateTime),
         time_num = as.numeric(difftime(Date, min(Date), 
                                                             units = "days")),
         treatment = relevel(factor(treatment), ref = "Control"))


meth_bott <- meth3 %>%
  filter(Depth == "Bottom")

gam_df_for_pred <- gam(log10(methanotrophs + 1) ~ 
                treatment +
                s(time_num, by = treatment, k = 10),
              data = meth_bott,
              method = "REML")

gam_df_for_emms <- gam(log10(methanotrophs + 1) ~ 
                treatment +
                s(time_num, by = treatment, k = 10) + 
                  s(Station_ID, bs = "re"),
              data = meth_bott,
              method = "REML")

summary(gam_df_for_pred)
```

::: {.cell-output .cell-output-stdout}
```

Family: gaussian 
Link function: identity 

Formula:
log10(methanotrophs + 1) ~ treatment + s(time_num, by = treatment, 
    k = 10)

Parametric coefficients:
                    Estimate Std. Error t value Pr(>|t|)    
(Intercept)           2.1871     0.2491   8.779 2.30e-13 ***
treatmentCirculator  -1.6539     0.3523  -4.694 1.08e-05 ***
treatmentWindscreen   0.6192     0.3523   1.758   0.0826 .  
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Approximate significance of smooth terms:
                                  edf Ref.df      F  p-value    
s(time_num):treatmentControl    3.391  4.176  9.383 2.77e-06 ***
s(time_num):treatmentCirculator 1.746  2.176  0.586    0.548    
s(time_num):treatmentWindscreen 1.454  1.778 24.361 3.03e-07 ***
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

R-sq.(adj) =  0.578   Deviance explained = 61.9%
-REML = 158.82  Scale est. = 1.8619    n = 90
```
:::

```{.r .cell-code}
anova(gam_df_for_pred)
```

::: {.cell-output .cell-output-stdout}
```

Family: gaussian 
Link function: identity 

Formula:
log10(methanotrophs + 1) ~ treatment + s(time_num, by = treatment, 
    k = 10)

Parametric Terms:
          df     F  p-value
treatment  2 22.25 2.04e-08

Approximate significance of smooth terms:
                                  edf Ref.df      F  p-value
s(time_num):treatmentControl    3.391  4.176  9.383 2.77e-06
s(time_num):treatmentCirculator 1.746  2.176  0.586    0.548
s(time_num):treatmentWindscreen 1.454  1.778 24.361 3.03e-07
```
:::

```{.r .cell-code}
gam.check(gam_df_for_pred) 
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/asv61-1.png){fig-align='center' width=2100}
:::

::: {.cell-output .cell-output-stdout}
```

Method: REML   Optimizer: outer newton
full convergence after 10 iterations.
Gradient range [-3.975682e-05,0.0001397436]
(score 158.8183 & scale 1.861912).
Hessian positive definite, eigenvalue range [0.02532818,42.03903].
Model rank =  30 / 30 

Basis dimension (k) checking results. Low p-value (k-index<1) may
indicate that k is too low, especially if edf is close to k'.

                                  k'  edf k-index p-value   
s(time_num):treatmentControl    9.00 3.39    0.78   0.025 * 
s(time_num):treatmentCirculator 9.00 1.75    0.78   0.005 **
s(time_num):treatmentWindscreen 9.00 1.45    0.78   0.020 * 
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
:::

```{.r .cell-code}
meth_bott$fit <- gam_df_for_pred$fitted.values

ggplot(meth_bott, aes(x = time_num, y = fit, group = Station_ID, color = treatment)) + 
  geom_line()
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/asv61-2.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
time_seq <- seq(min(meth_bott$time_num), max(meth_bott$time_num), by = 1)
          
emms_time <- emmeans(gam_df_for_emms, ~ treatment | time_num,
                               at = list(time_num = time_seq))



pair_time <- contrast(emms_time, method = "pairwise", adjust = "bonferroni") #bonferroni sets a multiple comparison correction (multiplies each p-value by the number of tests)
pair_time_df <- as.data.frame(pair_time)
          
          #Generate prediction curves from the GAMM modified data
pond_treat <- meth_bott %>%
  select(Station_ID, treatment) %>%
  unique()

pred_df <- pond_treat %>%
  mutate(time_num = list(time_seq)) %>%
  unnest(time_num)
          
pred <- predict(gam_df_for_pred,
                          newdata = pred_df,
                          se.fit = TRUE,
                type = "response")   # tells mgcv to drop the RE smooth
pred_df$fit <- pred$fit
pred_df$se  <- pred$se.fit
summary(pred_df)
```

::: {.cell-output .cell-output-stdout}
```
   Station_ID       treatment      time_num        fit         
 Min.   :203   Control   :441   Min.   :  0   Min.   :-0.1994  
 1st Qu.:206   Circulator:441   1st Qu.: 36   1st Qu.: 0.4498  
 Median :208   Windscreen:441   Median : 73   Median : 0.7960  
 Mean   :209                    Mean   : 73   Mean   : 1.6918  
 3rd Qu.:213                    3rd Qu.:110   3rd Qu.: 3.2550  
 Max.   :215                    Max.   :146   Max.   : 5.0015  
       se        
 Min.   :0.3021  
 1st Qu.:0.3353  
 Median :0.4201  
 Mean   :0.4171  
 3rd Qu.:0.4656  
 Max.   :0.7404  
```
:::

```{.r .cell-code}
          #compute pairwise treatment differences
contrast_df <- as.data.frame(contrast(emms_time, method = "pairwise", adjust = "holm"))
          
cc_df <- contrast_df %>% filter(contrast == "Control - Circulator")
          cw_df <- contrast_df %>% filter(contrast == "Control - Windscreen")
          wc_df <- contrast_df %>% filter(contrast %in% c("Windscreen - Circulator",
                                                          "Circulator - Windscreen"))
          
          #Add significance flag
          cc_df <- cc_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          cw_df <- cw_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          wc_df <- wc_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          
          # Convert time_num → POSIXct datetime (00:00:00)
          start_date <- as.POSIXct(min(meth_bott$Date), tz = "UTC")
          
          pred_df$date <- start_date + pred_df$time_num * 86400
          cc_df$date   <- start_date + cc_df$time_num * 86400
          cw_df$date   <- start_date + cw_df$time_num * 86400
          wc_df$date   <- start_date + wc_df$time_num * 86400
          
          
          ##### Plot smooth curves + CI bands + significance bars ##
          ### Significance bar position
          y_min <- min(pred_df$fit - 2*pred_df$se, na.rm = TRUE)
          
          bar_height <- (max(pred_df$fit) - y_min) * -0.02
          gap        <- (max(pred_df$fit) - y_min) * -0.03
          
          half_day <- 86400 / 2
          
          # significance rects
          cc_rects <- cc_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap,  ymax = y_min + gap + bar_height)
          
          cw_rects <- cw_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap*2 + bar_height, ymax = y_min + gap*2 + bar_height*2)
          
          wc_rects <- wc_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap*3 + bar_height*2, ymax = y_min + gap*3 + bar_height*3)
          
          
          ### PLOT GAMM curves + significance bars
          plot_61 <- ggplot(pred_df, aes(x = date, y = 10 ^ fit, color = treatment, fill = treatment, linetype = treatment)) +
            geom_ribbon(aes(ymin = 10^(fit - 2*se), ymax = 10^(fit + 2*se)), alpha = 0.15, color = NA) +
            geom_line(size = 1.3) +
            geom_rect(data = cc_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "#d62728", alpha = 1) +
            geom_rect(data = cw_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "#1f77b4", alpha = 1) +
            geom_rect(data = wc_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "darkorchid", alpha = 1) +
            labs(y = expression(ASV_61~mL^{-1})) +
            scale_y_log10(label = scales::unit_format(unit = "K", scale = 1e-3)) + 
            scale_linetype_manual(values = c(
              "Control" = "solid",
              "Windscreen" = "dashed",
              "Circulator" = "dotted")) +
            scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            scale_fill_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            theme_classic(base_size = 16) +
            geom_vline(xintercept = as.POSIXct(c("2023-06-20", "2023-08-17"), tz = "UTC"),
                       linetype = "dotted", color = "grey20", linewidth = 0.8) +
            theme(
              legend.position = "none",
              axis.title.x = element_blank(),
              axis.text.x = element_text(angle = 0, hjust = 1, size = 18),
              axis.text.y = element_text(size = 14),
              axis.title.y = element_text(size = 18))
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
meth2 <- 
  meth1 %>%
  filter(OTU != "ASV_61") %>%
  group_by(DateTime, treatment, Station_ID, Depth, Family) %>%
  summarize(methanotrophs = sum(Abundance)) %>%
  ungroup()

meth3 <- 
  meth2 %>%
  filter(Family == "Methylococcaceae") %>%
  mutate(Date = as.Date(DateTime),
         time_num = as.numeric(difftime(Date, min(Date), 
                                                             units = "days")),
         treatment = relevel(factor(treatment), ref = "Control"))


meth_bott <- meth3 %>%
  filter(Depth == "Bottom")
# NOTE: Gus you should think about splitting this by depth
gam_df_for_pred <- gam(log10(methanotrophs + 1) ~ 
                treatment +
                s(time_num, by = treatment, k = 10),
              data = meth_bott,
              method = "REML")

gam_df_for_emms <- gam(log10(methanotrophs + 1) ~ 
                treatment +
                s(time_num, by = treatment, k = 10) + 
                  s(Station_ID, bs = "re"),
              data = meth_bott,
              method = "REML")

summary(gam_df_for_pred)
```

::: {.cell-output .cell-output-stdout}
```

Family: gaussian 
Link function: identity 

Formula:
log10(methanotrophs + 1) ~ treatment + s(time_num, by = treatment, 
    k = 10)

Parametric coefficients:
                    Estimate Std. Error t value Pr(>|t|)    
(Intercept)          4.08433    0.06659  61.335   <2e-16 ***
treatmentCirculator -0.18178    0.09417  -1.930   0.0573 .  
treatmentWindscreen -0.16225    0.09417  -1.723   0.0890 .  
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Approximate significance of smooth terms:
                                  edf Ref.df      F  p-value    
s(time_num):treatmentControl    2.814  3.482 21.643  < 2e-16 ***
s(time_num):treatmentCirculator 3.304  4.071  5.634 0.000487 ***
s(time_num):treatmentWindscreen 4.879  5.907  9.544  < 2e-16 ***
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

R-sq.(adj) =  0.635   Deviance explained = 68.9%
-REML = 53.884  Scale est. = 0.13303   n = 90
```
:::

```{.r .cell-code}
anova(gam_df_for_pred)
```

::: {.cell-output .cell-output-stdout}
```

Family: gaussian 
Link function: identity 

Formula:
log10(methanotrophs + 1) ~ treatment + s(time_num, by = treatment, 
    k = 10)

Parametric Terms:
          df     F p-value
treatment  2 2.246   0.113

Approximate significance of smooth terms:
                                  edf Ref.df      F  p-value
s(time_num):treatmentControl    2.814  3.482 21.643  < 2e-16
s(time_num):treatmentCirculator 3.304  4.071  5.634 0.000487
s(time_num):treatmentWindscreen 4.879  5.907  9.544  < 2e-16
```
:::

```{.r .cell-code}
gam.check(gam_df_for_pred) 
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/other_methylococcaceae-1.png){fig-align='center' width=2100}
:::

::: {.cell-output .cell-output-stdout}
```

Method: REML   Optimizer: outer newton
full convergence after 6 iterations.
Gradient range [-1.34014e-07,3.223022e-09]
(score 53.88404 & scale 0.1330295).
Hessian positive definite, eigenvalue range [0.3967693,42.14352].
Model rank =  30 / 30 

Basis dimension (k) checking results. Low p-value (k-index<1) may
indicate that k is too low, especially if edf is close to k'.

                                  k'  edf k-index p-value
s(time_num):treatmentControl    9.00 2.81    0.92    0.23
s(time_num):treatmentCirculator 9.00 3.30    0.92    0.23
s(time_num):treatmentWindscreen 9.00 4.88    0.92    0.21
```
:::

```{.r .cell-code}
meth_bott$fit <- gam_df_for_pred$fitted.values

ggplot(meth_bott, aes(x = time_num, y = fit, group = Station_ID, color = treatment)) + 
  geom_line()
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/other_methylococcaceae-2.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
time_seq <- seq(min(meth_bott$time_num), max(meth_bott$time_num), by = 1)
          
emms_time <- emmeans(gam_df_for_emms, ~ treatment | time_num,
                               at = list(time_num = time_seq))



pair_time <- contrast(emms_time, method = "pairwise", adjust = "bonferroni") #bonferroni sets a multiple comparison correction (multiplies each p-value by the number of tests)
pair_time_df <- as.data.frame(pair_time)
          
          #Generate prediction curves from the GAMM modified data
pond_treat <- meth_bott %>%
  select(Station_ID, treatment) %>%
  unique()

pred_df <- pond_treat %>%
  mutate(time_num = list(time_seq)) %>%
  unnest(time_num)
          
pred <- predict(gam_df_for_pred,
                          newdata = pred_df,
                          se.fit = TRUE,
                type = "response")   # tells mgcv to drop the RE smooth
pred_df$fit <- pred$fit
pred_df$se  <- pred$se.fit
summary(pred_df)
```

::: {.cell-output .cell-output-stdout}
```
   Station_ID       treatment      time_num        fit              se        
 Min.   :203   Control   :441   Min.   :  0   Min.   :2.857   Min.   :0.1078  
 1st Qu.:206   Circulator:441   1st Qu.: 36   1st Qu.:3.499   1st Qu.:0.1175  
 Median :208   Windscreen:441   Median : 73   Median :3.984   Median :0.1333  
 Mean   :209                    Mean   : 73   Mean   :3.916   Mean   :0.1350  
 3rd Qu.:213                    3rd Qu.:110   3rd Qu.:4.257   3rd Qu.:0.1461  
 Max.   :215                    Max.   :146   Max.   :4.605   Max.   :0.2061  
```
:::

```{.r .cell-code}
          #compute pairwise treatment differences
contrast_df <- as.data.frame(contrast(emms_time, method = "pairwise", adjust = "holm"))
          
cc_df <- contrast_df %>% filter(contrast == "Control - Circulator")
          cw_df <- contrast_df %>% filter(contrast == "Control - Windscreen")
          wc_df <- contrast_df %>% filter(contrast %in% c("Windscreen - Circulator",
                                                          "Circulator - Windscreen"))
          
          #Add significance flag
          cc_df <- cc_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          cw_df <- cw_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          wc_df <- wc_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          
          # Convert time_num → POSIXct datetime (00:00:00)
          start_date <- as.POSIXct(min(meth_bott$Date), tz = "UTC")
          
          pred_df$date <- start_date + pred_df$time_num * 86400
          cc_df$date   <- start_date + cc_df$time_num * 86400
          cw_df$date   <- start_date + cw_df$time_num * 86400
          wc_df$date   <- start_date + wc_df$time_num * 86400
          
          
          ##### Plot smooth curves + CI bands + significance bars ##
          ### Significance bar position
          y_min <- min(pred_df$fit - 2*pred_df$se, na.rm = TRUE)
          
          bar_height <- (max(pred_df$fit) - y_min) * -0.02
          gap        <- (max(pred_df$fit) - y_min) * -0.03
          
          half_day <- 86400 / 2
          
          # significance rects
          cc_rects <- cc_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap,  ymax = y_min + gap + bar_height)
          
          cw_rects <- cw_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap*2 + bar_height, ymax = y_min + gap*2 + bar_height*2)
          
          wc_rects <- wc_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap*3 + bar_height*2, ymax = y_min + gap*3 + bar_height*3)
          
          
          ### PLOT GAMM curves + significance bars
          plot_mc <- ggplot(pred_df, aes(x = date, y = 10 ^ fit, color = treatment, fill = treatment, linetype = treatment)) +
            geom_ribbon(aes(ymin = 10^(fit - 2*se), ymax = 10^(fit + 2*se)), alpha = 0.15, color = NA) +
            geom_line(size = 1.3) +
            geom_rect(data = cc_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "#d62728", alpha = 1) +
            geom_rect(data = cw_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "#1f77b4", alpha = 1) +
            geom_rect(data = wc_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "darkorchid", alpha = 1) +
            labs(y = expression(Methylococcaceae~mL^{-1})) +
            scale_y_log10(label = scales::unit_format(unit = "K", scale = 1e-3)) + 
            scale_linetype_manual(values = c(
              "Control" = "solid",
              "Windscreen" = "dashed",
              "Circulator" = "dotted")) +
            scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            scale_fill_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            theme_classic(base_size = 16) +
            geom_vline(xintercept = as.POSIXct(c("2023-06-20", "2023-08-17"), tz = "UTC"),
                       linetype = "dotted", color = "grey20", linewidth = 0.8) +
            theme(
              legend.position = "none",
              axis.title.x = element_blank(),
              axis.text.x = element_text(angle = 0, hjust = 1, size = 18),
              axis.text.y = element_text(size = 14),
              axis.title.y = element_text(size = 18))
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
meth3 <- 
  meth2 %>%
  filter(Family == "Methylomonadaceae") %>%
  mutate(Date = as.Date(DateTime),
         time_num = as.numeric(difftime(Date, min(Date), 
                                                             units = "days")),
         treatment = relevel(factor(treatment), ref = "Control"))


meth_bott <- meth3 %>%
  filter(Depth == "Bottom")
# NOTE: Gus you should think about splitting this by depth
gam_df_for_pred <- gam(log10(methanotrophs + 1) ~ 
                treatment +
                s(time_num, by = treatment, k = 10),
              data = meth_bott,
              method = "REML")

gam_df_for_emms <- gam(log10(methanotrophs + 1) ~ 
                treatment +
                s(time_num, by = treatment, k = 10) + 
                  s(Station_ID, bs = "re"),
              data = meth_bott,
              method = "REML")

summary(gam_df_for_pred)
```

::: {.cell-output .cell-output-stdout}
```

Family: gaussian 
Link function: identity 

Formula:
log10(methanotrophs + 1) ~ treatment + s(time_num, by = treatment, 
    k = 10)

Parametric coefficients:
                    Estimate Std. Error t value Pr(>|t|)    
(Intercept)          3.98144    0.09641  41.298  < 2e-16 ***
treatmentCirculator -0.36704    0.13634  -2.692  0.00864 ** 
treatmentWindscreen -0.09156    0.13634  -0.672  0.50378    
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Approximate significance of smooth terms:
                                  edf Ref.df     F p-value   
s(time_num):treatmentControl    2.213  2.753 3.587 0.02696 * 
s(time_num):treatmentCirculator 2.135  2.658 2.172 0.12623   
s(time_num):treatmentWindscreen 2.400  2.981 5.231 0.00246 **
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

R-sq.(adj) =  0.275   Deviance explained = 34.7%
-REML = 78.781  Scale est. = 0.27883   n = 90
```
:::

```{.r .cell-code}
anova(gam_df_for_pred)
```

::: {.cell-output .cell-output-stdout}
```

Family: gaussian 
Link function: identity 

Formula:
log10(methanotrophs + 1) ~ treatment + s(time_num, by = treatment, 
    k = 10)

Parametric Terms:
          df     F p-value
treatment  2 3.927  0.0236

Approximate significance of smooth terms:
                                  edf Ref.df     F p-value
s(time_num):treatmentControl    2.213  2.753 3.587 0.02696
s(time_num):treatmentCirculator 2.135  2.658 2.172 0.12623
s(time_num):treatmentWindscreen 2.400  2.981 5.231 0.00246
```
:::

```{.r .cell-code}
gam.check(gam_df_for_pred) 
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/methylomonadaceae-1.png){fig-align='center' width=2100}
:::

::: {.cell-output .cell-output-stdout}
```

Method: REML   Optimizer: outer newton
full convergence after 6 iterations.
Gradient range [-1.901229e-07,2.038814e-08]
(score 78.78101 & scale 0.2788345).
Hessian positive definite, eigenvalue range [0.1675815,42.02835].
Model rank =  30 / 30 

Basis dimension (k) checking results. Low p-value (k-index<1) may
indicate that k is too low, especially if edf is close to k'.

                                  k'  edf k-index p-value    
s(time_num):treatmentControl    9.00 2.21    0.72  <2e-16 ***
s(time_num):treatmentCirculator 9.00 2.13    0.72  <2e-16 ***
s(time_num):treatmentWindscreen 9.00 2.40    0.72  <2e-16 ***
---
Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```
:::

```{.r .cell-code}
meth_bott$fit <- gam_df_for_pred$fitted.values

ggplot(meth_bott, aes(x = time_num, y = fit, group = Station_ID, color = treatment)) + 
  geom_line()
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/methylomonadaceae-2.png){fig-align='center' width=2100}
:::

```{.r .cell-code}
time_seq <- seq(min(meth_bott$time_num), max(meth_bott$time_num), by = 1)
          
emms_time <- emmeans(gam_df_for_emms, ~ treatment | time_num,
                               at = list(time_num = time_seq))



pair_time <- contrast(emms_time, method = "pairwise", adjust = "bonferroni") #bonferroni sets a multiple comparison correction (multiplies each p-value by the number of tests)
pair_time_df <- as.data.frame(pair_time)
          
          #Generate prediction curves from the GAMM modified data
pond_treat <- meth_bott %>%
  select(Station_ID, treatment) %>%
  unique()

pred_df <- pond_treat %>%
  mutate(time_num = list(time_seq)) %>%
  unnest(time_num)
          
pred <- predict(gam_df_for_pred,
                          newdata = pred_df,
                          se.fit = TRUE,
                type = "response")   # tells mgcv to drop the RE smooth
pred_df$fit <- pred$fit
pred_df$se  <- pred$se.fit
summary(pred_df)
```

::: {.cell-output .cell-output-stdout}
```
   Station_ID       treatment      time_num        fit              se        
 Min.   :203   Control   :441   Min.   :  0   Min.   :2.956   Min.   :0.1374  
 1st Qu.:206   Circulator:441   1st Qu.: 36   1st Qu.:3.586   1st Qu.:0.1437  
 Median :208   Windscreen:441   Median : 73   Median :3.801   Median :0.1497  
 Mean   :209                    Mean   : 73   Mean   :3.806   Mean   :0.1631  
 3rd Qu.:213                    3rd Qu.:110   3rd Qu.:4.118   3rd Qu.:0.1737  
 Max.   :215                    Max.   :146   Max.   :4.233   Max.   :0.2671  
```
:::

```{.r .cell-code}
          #compute pairwise treatment differences
contrast_df <- as.data.frame(contrast(emms_time, method = "pairwise", adjust = "holm"))
          
cc_df <- contrast_df %>% filter(contrast == "Control - Circulator")
          cw_df <- contrast_df %>% filter(contrast == "Control - Windscreen")
          wc_df <- contrast_df %>% filter(contrast %in% c("Windscreen - Circulator",
                                                          "Circulator - Windscreen"))
          
          #Add significance flag
          cc_df <- cc_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          cw_df <- cw_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          wc_df <- wc_df %>% mutate(sig = ifelse(p.value < 0.05, "sig", "ns"))
          
          # Convert time_num → POSIXct datetime (00:00:00)
          start_date <- as.POSIXct(min(meth_bott$Date), tz = "UTC")
          
          pred_df$date <- start_date + pred_df$time_num * 86400
          cc_df$date   <- start_date + cc_df$time_num * 86400
          cw_df$date   <- start_date + cw_df$time_num * 86400
          wc_df$date   <- start_date + wc_df$time_num * 86400
          
          
          ##### Plot smooth curves + CI bands + significance bars ##
          ### Significance bar position
          y_min <- min(pred_df$fit - 2*pred_df$se, na.rm = TRUE)
          
          bar_height <- (max(pred_df$fit) - y_min) * -0.02
          gap        <- (max(pred_df$fit) - y_min) * -0.03
          
          half_day <- 86400 / 2
          
          # significance rects
          cc_rects <- cc_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap,  ymax = y_min + gap + bar_height)
          
          cw_rects <- cw_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap*2 + bar_height, ymax = y_min + gap*2 + bar_height*2)
          
          wc_rects <- wc_df %>%
            filter(sig == "sig") %>%
            mutate(xmin = date - half_day, xmax = date + half_day,
                   ymin = y_min + gap*3 + bar_height*2, ymax = y_min + gap*3 + bar_height*3)
          
          
          ### PLOT GAMM curves + significance bars
          plot_mm <- ggplot(pred_df, aes(x = date, y = 10 ^ fit, color = treatment, fill = treatment, linetype = treatment)) +
            geom_ribbon(aes(ymin = 10^(fit - 2*se), ymax = 10^(fit + 2*se)), alpha = 0.15, color = NA) +
            geom_line(size = 1.3) +
            geom_rect(data = cc_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "#d62728", alpha = 1) +
            geom_rect(data = cw_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "#1f77b4", alpha = 1) +
            geom_rect(data = wc_rects,
                      aes(xmin = xmin, xmax = xmax, ymin = 10^ymin, ymax = 10^ymax),
                      inherit.aes = FALSE, fill = "darkorchid", alpha = 1) +
            labs(y = expression(Methylomonadaceae~mL^{-1})) +
            scale_y_log10(label = scales::unit_format(unit = "K", scale = 1e-3)) + 
            scale_linetype_manual(values = c(
              "Control" = "solid",
              "Windscreen" = "dashed",
              "Circulator" = "dotted")) +
            scale_color_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            scale_fill_manual(values = c(
              "Control" = "grey20",
              "Circulator" = "#d62728",
              "Windscreen" = "#1f77b4")) +
            theme_classic(base_size = 16) +
            geom_vline(xintercept = as.POSIXct(c("2023-06-20", "2023-08-17"), tz = "UTC"),
                       linetype = "dotted", color = "grey20", linewidth = 0.8) +
            theme(
              legend.position = "none",
              axis.title.x = element_blank(),
              axis.text.x = element_text(angle = 0, hjust = 1, size = 18),
              axis.text.y = element_text(size = 14),
              axis.title.y = element_text(size = 18))
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
library(patchwork)

plot_mm + plot_mc + plot_61 + 
  plot_layout(ncol = 1)
```

::: {.cell-output-display}
![](../figures/10_GAMM_Modeling/Methanotroph_Fig_B-1.png){fig-align='center' width=2700}
:::

```{.r .cell-code}
ggsave("test.png", width = 9, height = 12)
```
:::