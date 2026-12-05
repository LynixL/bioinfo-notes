# ==============================================================================
# 01_fig1_map.R -- Figure 1: sampling locations of four seagrass species
# ------------------------------------------------------------------------------
# A schematic of the three sampling regions (Xincun Bay, Sanya Bay, Xisha Islands)
# plotted by longitude / latitude, with each seagrass species shown as a distinct
# colored symbol. No administrative boundary is drawn; only sampling coordinates.
# Input : ../data/metadata.csv  (sample -> longitude/latitude -> species)
# Output: ../output/Fig1_sampling_locations.pdf
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

data_dir <- "data"
out_dir  <- "output"
dir.create(out_dir, showWarnings = FALSE)

meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)

# unique sampling stations (station-level coordinates + dominant species)
stations <- meta %>%
  distinct(Location, Species, Longitude, Latitude) %>%
  filter(!is.na(Longitude))

# location display names
loc_name <- c(XS = "Xisha Islands", XC = "Xincun Bay", SY = "Sanya Bay")
stations$Location_label <- loc_name[stations$Location]

species_short <- c(Thalassia_hemprichii = "T. hemprichii",
                   Halophila_beccarii  = "H. beccarii",
                   Cymodocea_rotundata = "C. rotundata",
                   Enhalus_acoroides   = "E. acoroides")
stations$Species_label <- species_short[stations$Species]

# distinct species per location (for the legend)
sp_col <- c(Thalassia_hemprichii = "#E64B35", Halophila_beccarii = "#4DBBD5",
            Cymodocea_rotundata = "#00A087", Enhalus_acoroides = "#3C5488")

p <- ggplot(stations, aes(x = Longitude, y = Latitude)) +
  geom_point(aes(color = Species), size = 4, alpha = 0.9) +
  geom_text(aes(label = Location_label), hjust = -0.15, vjust = 0.5, size = 3.5,
            fontface = "bold", color = "black") +
  scale_color_manual(values = sp_col,
                     labels = species_short,
                     name = "Seagrass species") +
  labs(x = "Longitude (\u00B0E)", y = "Latitude (\u00B0N)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"),
        legend.position = "right",
        legend.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "Fig1_sampling_locations.pdf"), p,
       width = 7, height = 5, device = cairo_pdf)

cat("Done: Fig1_sampling_locations.pdf\n")
