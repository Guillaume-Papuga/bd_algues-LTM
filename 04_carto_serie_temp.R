# ==============================================================================
# Richesse spécifique des lagunes : violin plot par site et carte
# ==============================================================================

# Packages ---------------------------------------------------------------------
# install.packages(c("giscoR", "rnaturalearth", "ggspatial", "ggrepel", "sf"))
library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)
library(giscoR)
library(rnaturalearth)
library(ggspatial)
library(ggrepel)


# 1. Données -------------------------------------------------------------------
dossier <- "data/processed/1_Final"   # chemin relatif à la racine du projet

coord <- read.csv(file.path(dossier, "hydro_final.csv"))[, 1:5]
algue <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]

algue$Diatoma.ou.algue.beue <- NULL
algue$Algue.épiphyte.de.caillou <- NULL
colnames(macro)
# Codes présents chez les algues mais pas chez les macrophytes (exclus ensuite)
setdiff(algue$code, macro$code)

# Présence-absence des taxons pour les codes communs aux deux jeux
commun <- inner_join(algue, macro, by = "code")
taxa   <- setdiff(names(commun), "code")


# 2. Richesse spécifique -------------------------------------------------------
# Par lagune : NA si le code n'a pas été échantillonné dans les deux jeux
# (sinon rowSums transformerait les NA en 0)
rich_code <- coord |>
  left_join(commun, by = "code") |>
  mutate(richesse = if_else(code %in% commun$code,
                            rowSums(across(all_of(taxa)), na.rm = TRUE),
                            NA_real_))

# Par site : moyenne par lagune, étendue, total de taxons uniques et position
rich_site <- rich_code |>
  filter(!is.na(richesse)) |>
  group_by(site) |>
  summarise(n_lagunes       = n(),
            richesse_moy    = mean(richesse),
            richesse_min    = min(richesse),
            richesse_max    = max(richesse),
            richesse_totale = sum(colSums(pick(all_of(taxa)), na.rm = TRUE) > 0),
            Lon             = mean(Lon),
            Lat             = mean(Lat))

rich_site


# 3. Violin plot de la richesse par site ---------------------------------------
rich_plot <- rich_code |>
  filter(!is.na(richesse)) |>
  add_count(site) |>
  mutate(site_n = paste0(site, " (n = ", n, ")"),
         site_n = reorder(site_n, richesse, FUN = median))

p_violin <- ggplot(rich_plot, aes(x = site_n, y = richesse, fill = site_n)) +
  geom_violin(adjust = 1.5, scale = "width", trim = FALSE,
              color = "grey55", linewidth = 0.5, width = 0.9, alpha = 0.9) +
  geom_boxplot(width = 0.07, outlier.shape = NA,
               fill = "grey35", color = "grey35", linewidth = 0.4) +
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
  theme(legend.position    = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.4),
        plot.caption       = element_text(color = "grey40", size = 9, hjust = 0))

p_violin


# 4. Carte de la richesse par site ---------------------------------------------
# Emprise : étendue des points + marge (en degrés). Plus petit = plus de zoom.
marge <- 0.25
emprise <- st_bbox(c(xmin = min(coord$Lon) - marge, xmax = max(coord$Lon) + marge,
                     ymin = min(coord$Lat) - marge, ymax = max(coord$Lat) + marge),
                   crs = st_crs(4326))

fichier_fond <- "fond_departements.rds"

if (!file.exists(fichier_fond)) {
  fond <- lapply(c("11", "12", "13", "30", "34", "66", "81", "84"), function(dep) {
    url <- sprintf("https://geo.api.gouv.fr/departements/%s/communes?fields=nom,code&format=geojson&geometry=contour", dep)
    f <- tempfile(fileext = ".geojson")
    download.file(url, f, mode = "wb", quiet = TRUE)
    st_read(f, quiet = TRUE)
  }) |>
    bind_rows() |>
    st_transform(4326) |>
    st_make_valid() |>
    mutate(dep = substr(code, 1, 2)) |>
    group_by(dep) |>
    summarise()
  saveRDS(fond, fichier_fond)
}
fond <- readRDS(fichier_fond)

# Cours d'eau (Natural Earth, téléchargés automatiquement)
rivieres <- ne_download(scale = 10, type = "rivers_lake_centerlines",
                        category = "physical", returnclass = "sf")
rivieres <- suppressWarnings(st_crop(rivieres, emprise))

# Villes de repère (coordonnées approximatives)
villes <- data.frame(
  nom = c("Perpignan", "Narbonne", "Béziers", "Sète", "Montpellier",
          "Aigues-Mortes", "Arles"),
  Lon = c(2.895, 3.004, 3.216, 3.697, 3.877, 4.191, 4.631),
  Lat = c(42.699, 43.184, 43.344, 43.405, 43.611, 43.566, 43.677)
) |>
  st_as_sf(coords = c("Lon", "Lat"), crs = 4326)

# Sites en objet sf
sites_rich <- st_as_sf(rich_site, coords = c("Lon", "Lat"), crs = 4326)

p_carte <- ggplot() +
  # Fond de carte
  geom_sf(data = fond, fill = "grey98", color = "grey60", linewidth = 0.3) +
  geom_sf(data = rivieres, color = "#7fb3d5", linewidth = 0.5) +
  # Repères géographiques
  geom_sf(data = villes, shape = 15, size = 1.6, color = "grey30") +
  geom_text_repel(data = villes, aes(label = nom, geometry = geometry),
                  stat = "sf_coordinates", size = 2.8, fontface = "italic",
                  color = "grey30", min.segment.length = Inf, seed = 1) +
  annotate("text", x = 3.95, y = 42.75, label = "Golfe du Lion",
           fontface = "italic", color = "#4a7c9b", size = 4) +
  annotate("text", x = 4.38, y = 43.72, label = "Camargue",
           fontface = "italic", color = "grey35", size = 3.5) +
  # Richesse par site : cercle (taille et couleur), valeur et nom du site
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
  # Échelles et légende (taille et couleur fusionnées)
  scale_fill_distiller(palette = "YlOrRd", direction = 1, limits = c(0, NA),
                       name = "Richesse\nmoyenne\npar lagune") +
  scale_size_continuous(range = c(6, 13), limits = c(0, NA),
                        name = "Richesse\nmoyenne\npar lagune") +
  guides(fill = guide_legend(), size = guide_legend()) +
  # Cadrage, échelle, flèche nord, thème
  coord_sf(xlim = c(emprise["xmin"], emprise["xmax"]),
           ylim = c(emprise["ymin"], emprise["ymax"]), expand = FALSE) +
  annotation_scale(location = "br", width_hint = 0.2) +
  annotation_north_arrow(location = "tr", style = north_arrow_minimal(),
                         height = unit(1, "cm"), width = unit(1, "cm")) +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "#cfe5f2", color = NA),
        panel.grid       = element_line(color = "white", linewidth = 0.3)) +
  labs(x = NULL, y = NULL)

p_carte




# 1. Richesse par lagune dans chaque jeu
rich_algue <- algue |>
  mutate(rich_algue = rowSums(across(where(is.numeric)) > 0, na.rm = TRUE)) |>
  dplyr::select(code, rich_algue)

rich_macro <- macro |>
  mutate(rich_macro = rowSums(across(where(is.numeric)) > 0, na.rm = TRUE)) |>
  dplyr::select(code, rich_macro)

# 2. Tableau final : un code = une lagune, avec son site
rich_ab2 <- inner_join(rich_algue, rich_macro, by = "code") |>
  mutate(site = coord$site[match(code, coord$code)])

names(rich_ab2)          # attendu : code, rich_algue, rich_macro, site
sum(is.na(rich_ab2$site))  # attendu : 0

# 3. Corrélation de Spearman
rho  <- cor.test(rich_ab2$rich_macro, rich_ab2$rich_algue,
                 method = "spearman", exact = FALSE)
etiq <- sprintf("Spearman rho = %.2f, p = %.3f, n = %d",
                rho$estimate, rho$p.value, nrow(rich_ab2))

# 4. Graphique
ggplot(rich_ab2, aes(x = rich_macro, y = rich_algue)) +
  geom_smooth(method = "lm", se = FALSE, color = "grey30", linewidth = 0.8) +
  geom_jitter(aes(fill = site), width = 0.12, height = 0.12,
              shape = 21, size = 3.2, color = "grey20", stroke = 0.4) +
  scale_fill_brewer(palette = "Set3", name = NULL) +
  scale_x_continuous(breaks = 0:5) +
  scale_y_continuous(breaks = scales::breaks_pretty()) +
  annotate("text", x = -Inf, y = Inf, label = etiq,
           hjust = -0.05, vjust = 1.6, size = 3.5) +
  labs(x = "Richesse en macrophytes (nombre de taxons)",
       y = "Richesse en algues (nombre de taxons)",
       caption = "") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.caption = element_text(color = "grey40", size = 9, hjust = 0))



####
sel <- read.csv("./data/processed/data_sel.csv") |>
  filter(!grepl("_co", ID_LAG))

sels <- c("silicates", "nitrites", "phosphates", "nitrates", "ammonium")

sel_long <- sel |>
  mutate(date = as.Date(paste0(date, "-01"))) |>
  pivot_longer(all_of(sels), names_to = "param", values_to = "valeur")

# Limites globales par sel, pour que tous les sites aient la même échelle
limites <- sel_long |>
  filter(!is.na(valeur)) |>
  group_by(param) |>
  summarise(min = min(valeur), max = max(valeur), .groups = "drop") |>
  pivot_longer(c(min, max), values_to = "valeur")

serie_site <- function(nom) {
  d <- filter(sel_long, Site == nom)
  dates_prelev <- sort(unique(d$date))
  
  ggplot(d, aes(x = date, y = valeur, color = ID_LAG, group = ID_LAG)) +
    geom_blank(data = limites, aes(y = valeur), inherit.aes = FALSE) +  # même échelle partout
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    facet_wrap(~ param, scales = "free_y", ncol = 2, axes = "all_x") +
    scale_x_date(breaks = dates_prelev, date_labels = "%m/%y",
                 guide = guide_axis(angle = 45)) +
    scale_color_hue(name = "Lagune") +
    labs(x = NULL, y = "Concentration", title = nom) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold"))
}

sites  <- unique(sel_long$Site)
series <- lapply(sites, serie_site)
names(series) <- sites

series[["Grande Camargue"]]            # un site
for (s in sites) print(series[[s]])    # tous les sites


#### sérié temporelle hydro

hydro <- read.csv("./data/processed/data_hydro_2023_2025.csv")
head(hydro)



# Paramètres à tracer, avec leur nom d'affichage
params <- c(turbidite             = "Turbidité",
            temperature           = "Température",
            hauteur_eau.cm.       = "Hauteur d'eau (cm)",
            salinite.g.L.         = "Salinité (g/L)",
            conductivite.mS.cm.   = "Conductivité (mS/cm)",
            chlorophylleA         = "Chlorophylle a")
params <- params[names(params) %in% names(hydro)]

# Format long, mêmes noms de colonnes que pour sel
hydro_long <- hydro |>
  mutate(date = as.Date(paste0(date_releve, "-01")),
         across(all_of(names(params)), as.numeric)) |>      # salinité lue en texte
  pivot_longer(all_of(names(params)), names_to = "param", values_to = "valeur") |>
  transmute(Site = site, ID_LAG = code, date,
            param = factor(param, levels = names(params), labels = params),
            valeur)

# Fonction générique : une figure par site, même échelle pour tous les sites
serie_site <- function(nom, data) {
  d <- filter(data, Site == nom, !is.na(valeur))
  dates_prelev <- sort(unique(d$date))
  
  limites <- data |>
    filter(!is.na(valeur)) |>
    group_by(param) |>
    summarise(min = min(valeur), max = max(valeur), .groups = "drop") |>
    pivot_longer(c(min, max), values_to = "valeur")
  
  ggplot(d, aes(x = date, y = valeur, color = ID_LAG, group = ID_LAG)) +
    geom_blank(data = limites, aes(y = valeur), inherit.aes = FALSE) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2) +
    facet_wrap(~ param, scales = "free_y", ncol = 2, axes = "all_x") +
    scale_x_date(breaks = dates_prelev, date_labels = "%m/%y",
                 guide = guide_axis(angle = 45)) +
    scale_color_brewer(palette = "Set2", name = "Lagune") +
    labs(x = NULL, y = NULL, title = nom) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold"))
}

sites_h  <- unique(hydro_long$Site)
series_h <- lapply(sites_h, serie_site, data = hydro_long)
names(series_h) <- sites_h

for (s in sites_h) print(series_h[[s]])
###



############################################################
# 8 cartes de richesse spécifique, fond OpenStreetMap en gris clair
############################################################
# install.packages("ggspatial")   # si besoin
library(sf); library(dplyr); library(ggplot2)
library(maptiles); library(tidyterra); library(patchwork); library(ggspatial)

# ---------- 1. Richesse par lagune ----------
dossier <- "data/processed/1_Final"
coord  <- read.csv(file.path(dossier, "hydro_final.csv"))[, 1:5]
algue  <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro  <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]
commun <- inner_join(algue, macro, by = "code")
taxa   <- setdiff(names(commun), "code")
rich_code <- tibble(code = commun$code, richesse = rowSums(commun[, taxa]))

algue$Diatoma.ou.algue.beue <- NULL
algue$Algue.épiphyte.de.caillou <- NULL

# Points : une ligne par lagune
pts <- coord |>
  left_join(rich_code, by = "code") |>
  filter(!is.na(Lon), !is.na(Lat)) |>
  st_as_sf(coords = c("Lon", "Lat"), crs = 4326, remove = FALSE)

lim   <- range(pts$richesse, na.rm = TRUE)   # même échelle de couleur pour les 8 cartes
sites <- sort(unique(pts$site))

# ---------- 2. Une carte par site (zoom et échelle propres à chaque site) ----------
carte_site <- function(s, taille_min = 800) {   # taille minimale de la fenêtre, en mètres
  p  <- filter(pts, site == s) |> st_transform(2154)
  bb <- st_bbox(p)
  cx <- mean(c(bb["xmin"], bb["xmax"]))
  cy <- mean(c(bb["ymin"], bb["ymax"]))
  d  <- max(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"], taille_min) / 2 * 1.5
  xl <- c(cx - d, cx + d)
  yl <- c(cy - d, cy + d)
  
  # niveau de zoom des tuiles adapté à la taille de la fenêtre
  z <- min(15, max(11, round(log2(5e7 / d))))
  
  # tuiles OpenStreetMap sur la fenêtre, passées en gris clair
  zone <- st_as_sfc(st_bbox(c(xmin = xl[1], ymin = yl[1], xmax = xl[2], ymax = yl[2]),
                            crs = st_crs(2154)))
  fond <- get_tiles(zone, provider = "OpenStreetMap", zoom = z, crop = TRUE)
  w    <- 0.6                                   # 0 = tout gris, 1 = couleurs d'origine
  gris <- (terra::app(fond, "mean") + 255) / 2
  fond <- w * fond + (1 - w) * c(gris, gris, gris)
  
  ggplot() +
    geom_spatraster_rgb(data = fond) +
    geom_sf(data = p, aes(fill = richesse), shape = 21, size = 3.5,
            colour = "grey20", stroke = 0.4) +
    scale_fill_distiller(palette = "YlOrRd", direction = 1, limits = lim,
                         name = "Richesse\nspécifique") +
    annotation_scale(location = "bl", width_hint = 0.3, text_cex = 0.7) +
    coord_sf(xlim = xl, ylim = yl, crs = st_crs(2154), expand = FALSE) +
    labs(title = paste(strwrap(s, 16), collapse = "\n")) +
    theme_void() +
    theme(plot.title = element_text(face = "bold", size = 10),
          panel.border = element_rect(colour = "grey70", fill = NA))
}

# ---------- 3. Assemblage ----------
p8 <- wrap_plots(lapply(sites, carte_site), ncol = 4) +
  plot_layout(guides = "collect") +
  plot_annotation(caption = "Fond de carte : © OpenStreetMap contributors")
p8
# PDF (les points, textes et échelles restent vectoriels, le fond reste une image)
ggsave("figures/cartes_8_sites.pdf", p8, width = 14, height = 7.5)





# 5. Salinité et richesse spécifique -------------------------------------------
# install.packages("lme4")
library(lme4)

# 5.1 Données : une ligne par lagune (richesse, site, salinité) ----------------
env <- read.csv(file.path(dossier, "env.csv"))

sal_rich <- data.frame(code     = commun$code,
                       richesse = rowSums(commun[, taxa]))
sal_rich$site     <- factor(coord$site[match(sal_rich$code, coord$code)])
sal_rich$salinite <- env$salinite.g.L.[match(sal_rich$code, env$code)]

# salinité : 1 NA dû à l'off limite -> valeur plus élevée que le max vu, ici 70
sal_rich$imputee <- is.na(sal_rich$salinite)
sal_rich$salinite[sal_rich$imputee] <- 50

anyNA(sal_rich$site)                                  # doit afficher FALSE
table(sal_rich$richesse)                              # lagunes par richesse (0 = lagune vide)
sal_rich$salinite[sal_rich$richesse == 0]             # salinité des lagunes vides
sal_rich$code[sal_rich$imputee]                       # lagune dont la salinité a été imposée

# lagunes non vides (même jeu que l'analyse de l'emboîtement)
sal_non_vide <- droplevels(sal_rich[sal_rich$richesse > 0, ])
nrow(sal_non_vide)

# sites ordonnés par salinité médiane (pour la figure)
sal_rich$site_o <- reorder(sal_rich$site, sal_rich$salinite, FUN = median)


# 5.2 Boxplot de la salinité par site -------------------------------------------
p_sal_box <- ggplot(sal_rich, aes(x = site_o, y = salinite, fill = site_o)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.9, colour = "grey40") +
  geom_jitter(width = 0.1, height = 0, shape = 21, size = 2,
              fill = "grey20", colour = "white", stroke = 0.4) +
  geom_point(data = subset(sal_rich, imputee), shape = 4, size = 3.5,
             stroke = 1, colour = "firebrick") +
  scale_fill_brewer(palette = "Set3") +
  scale_x_discrete(labels = scales::label_wrap(12)) +
  labs(x = NULL, y = "Salinité (g/L)",
       caption = "Points : lagunes. Croix rouge : salinité imposée à 70 g/L (valeur hors limite).") +
  theme_minimal(base_size = 12) +
  theme(legend.position    = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank(),
        plot.caption       = element_text(color = "grey40", size = 9, hjust = 0))
p_sal_box

# part de la variance de la salinité située entre les sites
res_aov <- summary(aov(salinite ~ site, data = sal_rich))
ss <- res_aov[[1]]$"Sum Sq"
ss[1] / sum(ss)


# 5.3 Richesse en fonction de la salinité (lagunes non vides) -------------------
# Poisson, site en effet fixe : effet de la salinité à l'intérieur des sites
m_pois <- glm(richesse ~ site + salinite, family = poisson, data = sal_non_vide)
summary(m_pois)
exp(coef(m_pois)["salinite"])                         # facteur multiplicatif par g/L

# surdispersion : proche de 1 = Poisson adapté, > 1,5 = passer en quasipoisson
sum(residuals(m_pois, type = "pearson")^2) / df.residual(m_pois)

# Poisson, site en effet aléatoire (contrôle)
m_mixte <- glmer(richesse ~ salinite + (1 | site), family = poisson, data = sal_non_vide)
summary(m_mixte)
m0 <- glmer(richesse ~ 1 + (1 | site), family = poisson, data = sal_non_vide)
anova(m0, m_mixte)                                    # test du rapport de vraisemblance


# 5.4 Contrôles de robustesse ----------------------------------------------------
# a) Toutes les lagunes, vides comprises (richesse = 0)
m_tout <- glm(richesse ~ site + salinite, family = poisson, data = sal_rich)
summary(m_tout)
exp(coef(m_tout)["salinite"])

# b) Sans la lagune dont la salinité a été imposée
m_tout2 <- glm(richesse ~ site + salinite, family = poisson,
               data = subset(sal_rich, !imputee))
summary(m_tout2)

# c) En retirant chaque site à tour de rôle (lagunes non vides)
res_sites <- data.frame(site_retire = levels(sal_non_vide$site), coef = NA, p = NA)

for (i in seq_len(nrow(res_sites))) {
  d_i <- droplevels(subset(sal_non_vide, site != res_sites$site_retire[i]))
  m_i <- glm(richesse ~ site + salinite, family = poisson, data = d_i)
  res_sites[i, c("coef", "p")] <- summary(m_i)$coefficients["salinite", c(1, 4)]
}
res_sites


# 5.5 Figure : richesse en fonction de la salinité, une courbe par site ---------
sal_non_vide$pred <- predict(m_pois, type = "response")

p_sal_rich <- ggplot(sal_non_vide, aes(salinite, richesse, colour = site)) +
  geom_point(position = position_jitter(width = 0, height = 0.15, seed = 1),
             size = 2.5, alpha = 0.9) +
  geom_line(aes(y = pred), linewidth = 0.9) +
  scale_colour_brewer(palette = "Dark2") +
  labs(x = "Salinité (g/L)", y = "Richesse spécifique (nombre de taxons)",
       colour = "Site",
       caption = "Courbes : GLM de Poisson (site en effet fixe), même pente pour tous les sites.") +
  theme_classic(base_size = 12) +
  theme(plot.caption = element_text(color = "grey40", size = 9, hjust = 0))
p_sal_rich
