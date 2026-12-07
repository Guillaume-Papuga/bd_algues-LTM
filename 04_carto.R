#install.packages(c("rnaturalearth", "ggspatial", "ggrepel"))
library(rnaturalearth)
library(ggspatial)
library(ggrepel)
library(giscoR)
library(sf)
library(ggplot2)
library(dplyr)

setwd("data/processed/1_Final")
getwd()


coord <- read.csv("hydro_final.csv")[,c(1:5)]
head(coord)

algue <- read.csv("algues_final.csv")[,-21]
macro <- read.csv("macrophytes_pa_final.csv")[,-2]



# Points en sf (WGS84)
pts <- st_as_sf(coord, coords = c("Lon", "Lat"), crs = 4326)

# Fond : départements Occitanie (FRJ) + PACA (FRL)
fond <- gisco_get_nuts(year = "2021", resolution = "01",
                       nuts_level = 3, country = "FR") |>
  filter(startsWith(NUTS_ID, "FRJ") | startsWith(NUTS_ID, "FRL")) |>
  st_transform(4326)

bb <- st_bbox(pts)
marge <- 0.25
emprise <- st_bbox(c(xmin = bb[["xmin"]] - marge, xmax = bb[["xmax"]] + marge,
                     ymin = bb[["ymin"]] - marge, ymax = bb[["ymax"]] + marge),
                   crs = st_crs(4326))

# Cours d'eau (Natural Earth, téléchargés automatiquement)
rivieres <- ne_download(scale = 10, type = "rivers_lake_centerlines",
                        category = "physical", returnclass = "sf") |>
  suppressWarnings(st_crop(emprise))

# Villes de repère (coordonnées approximatives)
villes <- data.frame(
  nom = c("Perpignan", "Narbonne", "Béziers", "Sète", "Montpellier",
          "Aigues-Mortes", "Arles"),
  Lon = c(2.895, 3.004, 3.216, 3.697, 3.877, 4.191, 4.631),
  Lat = c(42.699, 43.184, 43.344, 43.405, 43.611, 43.566, 43.677)
) |>
  st_as_sf(coords = c("Lon", "Lat"), crs = 4326)

ggplot() +
  geom_sf(data = fond, fill = "grey98", color = "grey55", linewidth = 0.3) +
  geom_sf(data = rivieres, color = "#7fb3d5", linewidth = 0.5) +
  geom_sf(data = villes, shape = 22, fill = "black", size = 1.8) +
  geom_text_repel(data = villes,
                  aes(label = nom, geometry = geometry),
                  stat = "sf_coordinates", size = 3, fontface = "italic",
                  min.segment.length = Inf) +
  geom_sf(data = pts, aes(color = site), size = 2.5) +
  coord_sf(xlim = c(emprise["xmin"], emprise["xmax"]),
           ylim = c(emprise["ymin"], emprise["ymax"]), expand = FALSE) +
  scale_color_brewer(palette = "Set1", name = "Site") +
  annotation_scale(location = "bl", width_hint = 0.25) +
  annotation_north_arrow(location = "tr", style = north_arrow_minimal()) +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "#cfe5f2", color = NA),
        panel.grid = element_line(color = "white", linewidth = 0.3)) +
  labs(x = NULL, y = NULL)
