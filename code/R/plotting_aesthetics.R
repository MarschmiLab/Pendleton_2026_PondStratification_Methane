# This file indicates that colors, shapes, and themes across my documents
# let's keep the visualizations consistent! :) 
library(ggplot2)
library(NatParksPalettes)
library(wacolors)

pond_theme <- theme_classic() + 
  theme(axis.text = element_text(size = 10),
        axis.title = element_text(size=12, face = "bold"),
        strip.text = element_text(size = 10),
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 12),
        axis.line = element_line(linewidth = .8),
        strip.background = element_rect(colour = NA, fill = 'transparent'),
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA), #transparent plot bg
        panel.grid.major = element_blank(), #remove major gridlines
        panel.grid.minor = element_blank(), #remove minor gridlines
        legend.background = element_rect(fill='transparent'), #transparent legend bg
        legend.box.background = element_rect(fill='transparent', color = NA) #transparent legend panel
  )


theme_set(pond_theme)

ggpreview <- function(...) {
  fname <- tempfile(fileext = ".png")
  ggsave(filename = fname, ...)
  system2("open", fname)
  invisible(NULL)
}


# Making touching the x-axis step shorter
y_ex <- scale_y_continuous(expand = c(0.0,0))

# Make errorbar function
err_min <- function(x){mean(x) - sd(x)}
err_max <- function(x){mean(x) + sd(x)}

# Defining some colors
acadia <- natparks.pals(name = "Acadia", n = 9)

# From wacolors
rainier <- c("#465177", "#E4C22B", "#965127", "#29483A", "#759C44",
             "#9FB6DA", "#DF3383")

depth_colors <- rainier[c(7,2,5,1)]


pond_colors <- c(
  "203" = acadia[1],
  "206" = acadia[2],
  "210" = acadia[3],
  "205" = acadia[7],
  "207" = acadia[8],
  "214" = acadia[9],
  "208" = natparks.pals(name = "Everglades", n = 6)[1],
  "213" = natparks.pals(name = "Everglades", n = 6)[2],
  "215" = natparks.pals(name = "Everglades", n = 6)[3]
)

mix_colors <- c(
  "Windscreen" = acadia[1],
  "Circulator" = acadia[8],
  "Control" = "#759C44")

s_or_b_shapes <- c(
  "Surface" = 21,
  "Bottom" = 24)

mix_and_sob <- c(
  "Control_Surface" = rainier[2],
  "Control_Bottom" = rainier[1],
  "Mixed_Surface" = rainier[5],
  "Mixed_Bottom" = rainier[6]
)


# Set the phylum colors
phylum_colors <- c(
  Acidobacteriota = "navy", 
  Actinobacteriota = "darkslategray2", 
  Armatimonadota = "deeppink1",
  Alphaproteobacteria = "plum2", 
  Bacteroidota = "gold", 
  Betaproteobacteria = "plum1", 
  Bdellovibrionota = "red1",
  Chloroflexi="black", 
  Crenarchaeota = "yellow",
  Cyanobacteria = "limegreen",
  Deltaproteobacteria = "grey", 
  Desulfobacterota="magenta",
  Firmicutes = "#3E9B96",
  Gammaproteobacteria = "greenyellow",
  Patescibacteria = "yellow",
  Myxococcota = "#B5D6AA",
  Nitrospirota = "palevioletred1",
  Proteobacteria = "royalblue",
  Planctomycetota = "darkorange", 
  "SAR324 clade(Marine group B)" = "olivedrab",
  Gemmatimonadota = "greenyellow",
  Thermoplasmatota = "green",
  Verrucomicrobiota = "darkorchid1",
  Other = "grey")

# Taken from:
# https://stackoverflow.com/questions/9563711/r-color-palettes-for-many-data-classes
c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "black", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray70", "khaki2",
  "maroon", "orchid1", "deeppink1", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown"
)


genus_colors <- c(
  "Rare" = "grey90",
  "OM27 clade" = "gold1",
  "betI-A" = "green4",
  "betI-B" = "green1",
  "betIV-A" = "palegreen2",
  "Candidatus Nitrotoga" = "#FB9A99",
  "acIV-C" = "blue1",
  "acIV-A" = "steelblue4",
  "acI-A" = "dodgerblue2",
  "acI-B" = "skyblue2",
  "hgcI clade" = "darkturquoise",
  "acI-C" = "turquoise1",
  "Cyanobium PCC-6307" = "olivedrab1",
  "bacIII-A" = "#FF7F00",
  "bacIII-B" = "#FDBF6F",
  "Fluviicola" = "khaki2",
  "bacI-A" = "yellow4",
  "bacII-A" = "yellow3",
  "Lacunisphaera" = "#CAB2D6",
  "LD19" = "#6A3D9A",
  "DEV114" = "orchid1",
  "SH3-11" = "deeppink1",
  "Chthoniobacter" = "maroon",
  "CL500-3" = "tan4",
  "Nitrospira" = "black",
  "alfV-A" = "#E31A1C"
)

class_colors <- c("Rare" = "grey80",
                  "Alphaproteobacteria" = "green4",
                  "Gammaproteobacteria"= "gold1",
                  "Bacteroidia" = "#FF7F00",
                  "Kapabacteria"= "#FDBF6F",
                  "Actinobacteria" = "turquoise1",
                  "Verrucomicrobiae" = "orchid1",
                  "Chlamydiae"= "deeppink1",
                  "Cyanobacteriia"     = "olivedrab1",
                  "Chlorobia" = "blue1",
                  "Vicinamibacteria" = "blue4",
                  "Holophagae"=  "steelblue2",
                  "Chloroflexia"        = "black",
                  "SL56 marine group"   = "grey20",
                  "JG30-KF-CM66"= "grey40",
                  "Chloroflexia"= "grey60",
                  "Phycisphaerae" = "tan4",
                  "Planctomycetes"= "tan3",
                  "OM190"= "tan",
                  "Nitrospiria" = "#6A3D9A",
                  "Bdellovibrionia"= "yellow4",
                  "Oligoflexia"=  "steelblue4",
                  "Armatimonadia"= "red",
                  "Gemmatimonadetes"= "cornflowerblue",
                  "Nitrososphaeria"= "maroon",
                  "Polyangia"  = "brown"
)


class_colors_for_ancom <- c("Rare" = "grey80",
                  "Alphaproteobacteria" = "green4",
                  "Gammaproteobacteria"= "gold1",
                  "Bacteroidia" = "#FF7F00",
                  "Kapabacteria"= "#FDBF6F",
                  "Actinobacteria" = "turquoise1",
                  "Verrucomicrobiae" = "orchid1",
                  "Chlamydiae"= "deeppink1",
                  "Cyanobacteriia"     = "olivedrab1",
                  "Chlorobia" = "blue1",
                  "Vicinamibacteria" = "blue4",
                  "Bacilli"=  "steelblue2",
                  "Chloroflexia"        = "black",
                  "SL56 marine group"   = "grey20",
                  "JG30-KF-CM66"= "grey40",
                  "Chloroflexia"= "grey60",
                  "Phycisphaerae" = "tan4",
                  "Planctomycetes"= "tan3",
                  "OM190"= "tan",
                  "Hydrogenedentia" = "#6A3D9A",
                  "Bdellovibrionia"= "yellow4",
                  "Oligoflexia"=  "steelblue4",
                  "Armatimonadia"= "red",
                  "Gemmatimonadetes"= "cornflowerblue",
                  "Fibrobacteria"= "maroon",
                  "Polyangia"  = "brown",
                  "Nanoarchaeia" = "purple"
)
