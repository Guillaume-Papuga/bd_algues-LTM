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



setdiff(algue$code, macro$code)
library(dplyr)

codes <- tibble(code = union(algue$code, macro$code)) |>
  mutate(in_algue = code %in% algue$code,
         in_macro = code %in% macro$code)
# Tous les codes (algue + macro), NA quand l'info manque
tout <- full_join(algue, macro, by = "code")

# Seulement les codes présents dans les deux
commun <- inner_join(algue, macro, by = "code")

# Tous les codes d'algue, avec les infos macro quand elles existent
algue_macro <- left_join(algue, macro, by = "code")


pa <- commun[, -1]
rownames(pa) <- commun$code
meta <- c("code", "site", "num_lagune", "Lon", "Lat")

rich_code <- coord |>
  left_join(commun, by = "code") |>
  mutate(richesse = rowSums(across(-any_of(meta)), na.rm = TRUE))

# 2. Richesse par zone (site)
# a) richesse moyenne par lagune et nombre de lagunes
rich_site_moy <- rich_code |>
  group_by(site) |>
  summarise(n_lagunes = n(),
            richesse_moy = mean(richesse, na.rm = TRUE),
            richesse_min = min(richesse, na.rm = TRUE),
            richesse_max = max(richesse, na.rm = TRUE))

# b) richesse totale de la zone (taxons uniques, toutes lagunes confondues)
rich_site_tot <- rich_code |>
  group_by(site) |>
  summarise(across(-any_of(meta[-2]), ~ as.integer(any(.x == 1, na.rm = TRUE)))) |>
  mutate(richesse_totale = rowSums(across(-site)))

ordre <- rich_code |>
  group_by(site) |>
  summarise(med = median(richesse, na.rm = TRUE)) |>
  arrange(med) |>
  pull(site)

rich_plot <- rich_code |>
  filter(!is.na(richesse)) |>
  add_count(site) |>
  mutate(site_n = paste0(site, " (n = ", n, ")"),
         site_n = reorder(site_n, richesse, FUN = median))

ggplot(rich_plot, aes(x = site_n, y = richesse, fill = site_n)) +
  geom_violin(adjust = 1.5, scale = "width", trim = FALSE,
              color = "grey55", linewidth = 0.5, width = 0.9, alpha = 0.9) +
  geom_boxplot(width = 0.07, outlier.shape = NA, fill = "grey35",
               color = "grey35", linewidth = 0.4) +
  geom_jitter(position = position_jitter(width = 0.1, height = 0, seed = 1),
              shape = 21, size = 2, fill = "grey20", color = "white", stroke = 0.4) +
  stat_summary(fun = median, geom = "point", shape = 23, size = 3,
               fill = "white", color = "grey20", stroke = 0.6) +
  scale_fill_brewer(palette = "Set3") +
  scale_x_discrete(labels = scales::label_wrap(12)) +
  scale_y_continuous(breaks = scales::breaks_pretty()) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(x = NULL, y = "Richesse spécifique (nombre de taxons)",
       caption = "Points : lagunes. Losange : médiane. Barre : quartiles.") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.4),
        plot.caption = element_text(color = "grey40", size = 9, hjust = 0))

rich_site_tot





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



# Villes de repère (réutilise l'objet `villes` s'il existe déjà)
villes <- data.frame(
  nom = c("Perpignan", "Narbonne", "Béziers", "Sète", "Montpellier",
          "Aigues-Mortes", "Arles"),
  Lon = c(2.895, 3.004, 3.216, 3.697, 3.877, 4.191, 4.631),
  Lat = c(42.699, 43.184, 43.344, 43.405, 43.611, 43.566, 43.677)
) |> st_as_sf(coords = c("Lon", "Lat"), crs = 4326)

ggplot() +
  geom_sf(data = fond, fill = "grey95", color = "grey60", linewidth = 0.3) +
  # Cours d'eau (ignoré si l'objet `rivieres` n'existe pas)
  { if (exists("rivieres")) geom_sf(data = rivieres, color = "#7fb3d5", linewidth = 0.5) } +
  # Villes
  geom_sf(data = villes, shape = 15, size = 1.6, color = "grey30") +
  geom_text_repel(data = villes, aes(label = nom, geometry = geometry),
                  stat = "sf_coordinates", size = 2.8, fontface = "italic",
                  color = "grey30", min.segment.length = Inf, seed = 1) +
  # Noms de lieux
  annotate("text", x = 3.95, y = 42.75, label = "Golfe du Lion",
           fontface = "italic", color = "#4a7c9b", size = 4) +
  annotate("text", x = 4.38, y = 43.72, label = "Camargue",
           fontface = "italic", color = "grey35", size = 3.5) +
  # Richesse par site
  geom_sf(data = sites_rich, aes(fill = richesse_moy, size = richesse_moy),
          shape = 21, color = "grey20", stroke = 0.5) +
  geom_text(data = sites_rich,
            aes(label = round(richesse_moy, 1), geometry = geometry),
            stat = "sf_coordinates", size = 3, fontface = "bold") +
  geom_text_repel(data = sites_rich, aes(label = site, geometry = geometry),
                  stat = "sf_coordinates", size = 3.2, fontface = "bold",
                  color = "grey10", nudge_x = 0.2, nudge_y = -0.15,
                  min.segment.length = 0, segment.color = "grey40",
                  segment.size = 0.3, seed = 1) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1,
                       limits = c(0, NA), name = "Richesse\nmoyenne\npar lagune") +
  scale_size_continuous(range = c(6, 13), limits = c(0, NA),
                        name = "Richesse\nmoyenne\npar lagune") +
  guides(fill = guide_legend(), size = guide_legend()) +
  coord_sf(xlim = c(emprise["xmin"], emprise["xmax"]),
           ylim = c(emprise["ymin"], emprise["ymax"]), expand = FALSE) +
  annotation_scale(location = "br", width_hint = 0.2) +
  annotation_north_arrow(location = "tr", style = north_arrow_minimal(),
                         height = unit(1, "cm"), width = unit(1, "cm")) +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "#cfe5f2", color = NA),
        panel.grid = element_line(color = "white", linewidth = 0.3)) +
  labs(x = NULL, y = NULL)
