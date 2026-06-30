---
title: "Measure Alpha Diversity" 
author: "Augustus Pendleton"
date: "30 June, 2026"
knitr: 
  opts_chunk: 
    fig.path: ../figures/07_Alpha_Diversity/
editor_options: 
  chunk_output_type: console
---



# Load packages 

::: {.cell layout-align="center"}

```{.r .cell-code}
pacman::p_load(phyloseq, tidyverse, ggpubr, microViz, fun.gus, install = FALSE)

source("code/R/plotting_aesthetics.R")

load("data/06_Organize_Metadata/meta_physeq.RData")
```
:::

::: {.cell layout-align="center"}

```{.r .cell-code}
even_rarefaction_results <- 
  rarefaction_alpha_calculations(meta_physeq, 
                               rarefy_depth = min(sample_sums(meta_physeq)),
                               iterations = 100,
                               method = "taxonomic",
                               seed = 314,
                               threads = 10)
```

::: {.cell-output .cell-output-stdout}
```
[1] "Calculating taxonomic diversity approaches on meta_physeq"
```
:::
:::



# Add diversity to our physeq and save


::: {.cell layout-align="center"}

```{.r .cell-code}
alpha_for_join <-
  even_rarefaction_results %>%
  rename(DNA_ID = Sample) %>%
  select(-st.dev) %>%
  pivot_wider(names_from = Measure, values_from = qD) 

diversity_physeq <- 
  meta_physeq %>%
  ps_join(alpha_for_join)

save(diversity_physeq, 
     file = "data/07_Alpha_Diversity/diversity_physeq.RData")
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
 P ggpubr           * 0.6.0      2023-02-10 [?] CRAN (R 4.3.2)
 P ggsignif           0.6.4      2022-10-13 [?] CRAN (R 4.3.2)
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
 P microViz         * 0.12.6     2025-01-21 [?] Github (david-barnett/microViz@1dadd11)
   mime               0.12       2021-09-28 [1] CRAN (R 4.3.2)
 P miniUI             0.1.1.1    2018-05-18 [?] CRAN (R 4.3.2)
 P multtest           2.58.0     2023-10-24 [?] Bioconductor
 P NatParksPalettes * 0.2.0      2022-10-09 [?] CRAN (R 4.3.2)
 P nlme               3.1-164    2023-11-27 [?] CRAN (R 4.3.3)
 P pacman             0.5.1      2019-03-11 [?] CRAN (R 4.3.2)
   parallelly         1.46.1     2026-01-08 [1] CRAN (R 4.3.3)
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
 P vctrs              0.6.5      2023-12-01 [?] CRAN (R 4.3.2)
 P vegan              2.6-8      2024-08-28 [?] CRAN (R 4.3.2)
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