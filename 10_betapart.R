library(ggplot2)
library(dplyr)
library(vegan)
#install.packages("betapart")
library(betapart)

############################################################
# 1. Données
############################################################
dossier <- "data/processed/1_Final"
env   <- read.csv(file.path(dossier, "env.csv"))
algue <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]

# taxons non identifiés retirés
algue$Diatoma.ou.algue.beue <- NULL
algue$Algue.épiphyte.de.caillou <- NULL


############################################################
# 2. Variables environnementales
############################################################
d <- env[, c(7:31)]

# on agrège limon fin et grossier ensemble, avec les argiles leur somme fait 1 (proportion)
d$limon <- d$LimonsFins + d$LimonsGrossiers
d$sable <- d$SablesFins + d$SablesGrossiers

d$LimonsFins <- NULL
d$LimonsGrossiers <- NULL
d$SablesFins <- NULL
d$SablesGrossiers <- NULL

# salinité : 1 NA dû à l'off limite -> valeur plus élevée que le max vu, ici 70
summary(d$salinite.g.L.)
d$salinite.g.L.[is.na(d$salinite.g.L.)] <- 60

# choix des variables :
# on enlève sable car corrélé à argile et limon
d$sable <- NULL
d$conductivite.mS.cm. <- NULL
d$turbidite <- NULL
d$temperature <- NULL

# matière organique corrélée à C et azote
d$C <- NULL
d$Azote <- NULL

rownames(d) <- env$code

############################################################
# 3. Présence-absence, lagunes non vides et site
############################################################
pa <- inner_join(algue, macro, by = "code")
rownames(pa) <- pa$code
pa$code <- NULL

hydro <- read.csv(file.path(dossier, "hydro_final.csv"))
coord <- hydro[!duplicated(hydro$code), 1:5]
site  <- factor(coord$site[match(rownames(pa), coord$code)])

# lagunes sans aucun taxon
vides <- rowSums(pa) == 0
sum(vides)                          # nombre de lagunes vides
rownames(pa)[vides]                 # lesquelles

pa_nv   <- pa[!vides, ]             # lagunes non vides
site_nv <- droplevels(site[!vides])
env_nv  <- d[rownames(pa_nv), ]

dim(pa_nv)                          # lagunes x taxons
table(site_nv)                      # lagunes par site


############################################################
# 4. Turnover et nestedness
############################################################
bp <- beta.pair(pa_nv, 
                index.family = "jaccard")
# bp$beta.jtu = turnover (des taxons en remplacent d'autres)
# bp$beta.jne = nestedness (une lagune a un sous-ensemble des taxons d'une autre)
# bp$beta.jac = dissimilarité totale

mean(bp$beta.jac)
mean(bp$beta.jtu)
mean(bp$beta.jne)
mean(bp$beta.jtu) / mean(bp$beta.jac)     # part moyenne du turnover


############################################################
# 5. Même site ou sites différents
############################################################
m <- outer(as.character(site_nv), 
           as.character(site_nv), 
           "==")
meme_site <- ifelse(m[lower.tri(m)], 
                    "Même site",
                    "Sites différents")

par(mfrow = c(1, 2))
boxplot(as.vector(bp$beta.jtu) ~ meme_site, 
        ylab = "Turnover")
boxplot(as.vector(bp$beta.jne) ~ meme_site,
        ylab = "Nestedness")
par(mfrow = c(1, 1))

tapply(as.vector(bp$beta.jtu), meme_site, mean)
tapply(as.vector(bp$beta.jne), meme_site, mean)



############################################################
# 6. Effet de la salinité sur chaque composante, à l'intérieur des sites
############################################################
sal <- data.frame(salinite = env_nv$salinite.g.L.)

set.seed(666)
adonis2(bp$beta.jtu ~ salinite, 
        data = sal,
        permutations = how(blocks = site_nv,
                           nperm = 9999))

set.seed(666)
adonis2(bp$beta.jne ~ salinite, 
        data = sal,
        permutations = how(blocks = site_nv,
                           nperm = 9999))
set.seed(666)
adonis2(bp$beta.jac ~ salinite,
        data = sal,
        permutations = how(blocks = site_nv, 
                           nperm = 9999))



############################################################
# 7. Les 5 variables de la db-RDA sur chaque composante, à l'intérieur des sites
############################################################
ev <- env_nv[, c("Matière.organique", "Calcaire.Total", "salinite.g.L.",
                 "silicates", "phosphates")]

set.seed(666)
adonis2(bp$beta.jtu ~ ., data = ev,
        permutations = how(blocks = site_nv, nperm = 999), by = "margin")

set.seed(666)
adonis2(bp$beta.jne ~ ., data = ev,
        permutations = how(blocks = site_nv, nperm = 999), by = "margin")


############################################################
# 8. Géographie : turnover et nestedness selon la distance entre lagunes
############################################################
coord_nv <- coord[match(rownames(pa_nv), coord$code), ]

k  <- 111.195                                   # km par degré de latitude
xy <- data.frame(x = coord_nv$Lon * k * cos(mean(coord_nv$Lat) * pi / 180),
                 y = coord_nv$Lat * k)
dG <- dist(xy)                                  # distances entre lagunes (km)

classe <- cut(as.vector(dG), c(0, 6, 30, 60, 100, 180))

par(mfrow = c(1, 2))
boxplot(as.vector(bp$beta.jtu) ~ classe, xlab = "Distance (km)", ylab = "Turnover")
boxplot(as.vector(bp$beta.jne) ~ classe, xlab = "Distance (km)", ylab = "Nestedness")
par(mfrow = c(1, 1))

# test de Mantel pour chaque composante
mantel(bp$beta.jtu, dG, method = "spearman", permutations = 999)
mantel(bp$beta.jne, dG, method = "spearman", permutations = 999)
mantel(bp$beta.jac, dG, method = "spearman", permutations = 999)


############################################################
# 9. Hétérogénéité interne de chaque site (beta.multi)
############################################################
res_site <- data.frame(site = levels(site_nv),
                       n_lagunes = NA, 
                       turnover = NA, 
                       nestedness = NA, 
                       total = NA)

for (i in 1:nlevels(site_nv)) {
  pa_i <- pa_nv[site_nv == levels(site_nv)[i], ]
  b_i  <- beta.multi(pa_i, index.family = "jaccard")
  res_site$n_lagunes[i]  <- nrow(pa_i)
  res_site$turnover[i]   <- b_i$beta.JTU
  res_site$nestedness[i] <- b_i$beta.JNE
  res_site$total[i]      <- b_i$beta.JAC
}

res_site$part_turnover <- res_site$turnover / res_site$total
res_site
# Sortie de res_site : hétérogénéité de composition à l'intérieur de chaque site
# (beta.multi, Jaccard, lagunes non vides). total = turnover + nestedness.
#
#                   site n_lagunes  turnover nestedness     total part_turnover
# 1     Canet St Nazaire         6 0.7719298 0.08828523 0.8602151     0.8973684
# 2 Etang de Pissevaches         6 0.8000000 0.06666667 0.8666667     0.9230769
# 3      Grande Camargue         6 0.8979592 0.02851140 0.9264706     0.9692258
# 4      La Grande Motte         6 0.1904762 0.41417497 0.6046512     0.3150183
# 5      Les Orpellières         5 0.1666667 0.41666667 0.5833333     0.2857143
# 6         Petit Bagnas         9 0.7007299 0.09729963 0.7980296     0.8780752
# 7     Salins du Relais         5 0.5641026 0.22602089 0.7901235     0.7139423
# 8               Sigean         5 0.0000000 0.66666667 0.6666667     0.0000000
#
# Lecture :
# - Canet St Nazaire, Pissevaches, Grande Camargue, Petit Bagnas : dissimilarité
#   totale forte (0,80 à 0,93), faite surtout de turnover (70 à 97 %).
#   Les lagunes d'un même site ont des taxons différents les unes des autres
#   (Grande Camargue : presque aucun taxon partagé, total 0,93).
# - La Grande Motte, Les Orpellières, Sigean : dissimilarité plus



# - Sigean : 2 lagunes vides sur 7 retirées, les 5 restantes sont pauvres.
#   Un taxon commun et quelques lagunes plus riches suffisent à créer un motif emboîté.
# - 5 à 9 lagunes et 1 à 5 taxons par lagune : un taxon de plus ou de moins change beaucoup
#   la valeur d'un site. beta.multi augmente aussi avec le nombre de lagunes.
# - Résultat descriptif, sans test.
#
# Conclusion : l'hétérogénéité interne varie fortement d'un site à l'autre,
# turnover dominant dans 4 sites, nestedness dominante dans 3 (Salins intermédiaire).

graphics.off()

############################################################
# 10. Figure 1 : turnover et nestedness à l'intérieur de chaque site
############################################################
res_long <- data.frame(site = rep(res_site$site, 2),
                       composante = rep(c("Turnover", "Nestedness"), each = nrow(res_site)),
                       valeur = c(res_site$turnover, res_site$nestedness))

# sites classés par dissimilarité totale
res_long$site <- factor(res_long$site, levels = res_site$site[order(res_site$total)])
res_long$composante <- factor(res_long$composante, levels = c("Nestedness", "Turnover"))

ggplot(res_long, aes(x = site, y = valeur, fill = composante)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("Turnover" = "#4c78a8", "Nestedness" = "#e08e45")) +
  labs(x = NULL, y = "Dissimilarité de Jaccard entre lagunes d'un même site", fill = NULL) +
  theme_classic()


############################################################
# 11. Figure 2 : turnover et nestedness selon la distance entre lagunes
############################################################
classe_km <- cut(as.vector(dG), c(0, 6, 30, 60, 100, 180),
                 labels = c("0-6", "6-30", "30-60", "60-100", "100-180"))

dist_df <- data.frame(classe = rep(classe_km, 2),
                      composante = rep(c("Turnover", "Nestedness"), each = length(classe_km)),
                      valeur = c(as.vector(bp$beta.jtu), as.vector(bp$beta.jne)))

dist_df$composante <- factor(dist_df$composante, levels = c("Turnover", "Nestedness"))

ggplot(dist_df, aes(x = classe, y = valeur, fill = composante)) +
  geom_boxplot(show.legend = FALSE) +
  facet_wrap(~ composante) +
  scale_fill_manual(values = c("Turnover" = "#4c78a8", "Nestedness" = "#e08e45")) +
  labs(x = "Distance entre lagunes (km)", y = "Dissimilarité de Jaccard") +
  theme_classic()



############################################################
# 12. Figure 3 : dissimilarité moyenne entre sites
############################################################
m_jac <- as.matrix(bp$beta.jac)
p <- which(lower.tri(m_jac), arr.ind = TRUE)

paires <- data.frame(site1 = site_nv[p[, 1]],
                     site2 = site_nv[p[, 2]],
                     jac   = m_jac[p])

# on duplique les paires dans l'autre sens pour obtenir la matrice complète
paires2 <- rbind(paires,
                 data.frame(site1 = paires$site2, site2 = paires$site1, jac = paires$jac))

moy_sites <- aggregate(jac ~ site1 + site2, data = paires2, FUN = mean)

# moitié inférieure de la matrice (la matrice est symétrique) et diagonale (intrasite)
moy_tri  <- moy_sites[as.integer(moy_sites$site1) <= as.integer(moy_sites$site2), ]
moy_diag <- moy_sites[moy_sites$site1 == moy_sites$site2, ]

ggplot(moy_tri, aes(x = site1, y = site2, fill = jac)) +
  geom_tile(color = "white") +
  geom_tile(data = moy_diag, aes(x = site1, y = site2),
            fill = NA, color = "black", linewidth = 1, inherit.aes = FALSE) +
  geom_text(aes(label = formatC(jac, digits = 2, format = "f", decimal.mark = ",")), size = 3) +
  scale_fill_distiller(palette = "RdYlBu", limits = c(0.25, 1)) +
  scale_y_discrete(limits = rev) +
  labs(x = NULL, y = NULL, fill = "Jaccard moyen",
       caption = "Cadre noir : dissimilarité moyenne entre lagunes d'un même site (intrasite).\nAutres cases : dissimilarité moyenne entre lagunes de deux sites différents.") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.caption = element_text(hjust = 0))

############################################################
# 13. Figure 4 : quels taxons dans quels sites (tous les taxons)
############################################################
# tous les taxons présents dans au moins une lagune, du plus fréquent au moins fréquent
freq <- colSums(pa_nv)
taxons_tous <- names(sort(freq[freq > 0], decreasing = TRUE))
noms_taxons <- gsub(".", " ", taxons_tous, fixed = TRUE)

# taxons fréquents (au moins 5 lagunes), utilisés pour la figure 5
taxons_freq <- names(sort(freq[freq >= 5], decreasing = TRUE))

# proportion de lagunes occupées par taxon et par site
prop <- aggregate(pa_nv[, taxons_tous], by = list(site = site_nv), FUN = mean)

prop_long <- data.frame(site  = rep(prop$site, times = length(taxons_tous)),
                        taxon = rep(noms_taxons, each = nrow(prop)),
                        prop  = unlist(prop[, taxons_tous]))

# le taxon le plus fréquent en haut
prop_long$taxon <- factor(prop_long$taxon, levels = rev(noms_taxons))
# couleur du nom de chaque taxon : macrophyte (orange, gras) ou algue (vert)
# l'axe se lit de bas en haut, donc dans l'ordre inverse de noms_taxons
est_macro   <- rev(taxons_tous %in% names(macro))
couleurs_y  <- ifelse(est_macro, "#d95f02", "#1b9e77")
graisse_y   <- ifelse(est_macro, "bold", "plain")

ggplot(prop_long, aes(x = site, y = taxon, fill = prop * 100)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(prop > 0, round(prop * 100), "")), size = 3) +
  scale_fill_gradient(low = "white", high = "#1b7837", limits = c(0, 100)) +
  labs(x = NULL, y = NULL, fill = "% de lagunes\noccupées",
       caption = "Noms des taxons : vert = algue, orange en gras = macrophyte.") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(color = couleurs_y, face = graisse_y),
        plot.caption = element_text(hjust = 0))


############################################################
# 14. Figure 5 : valeur de chaque variable dans les lagunes occupées par chaque taxon
############################################################
# variables de la db-RDA et variables retenues par le GDM
vars_interet <- c("salinite.g.L.", "Matière.organique", "Calcaire.Total", "silicates",
                  "phosphates", "P2O5.TOTAL", "chlorophylleA", "ammonium",
                  "X.C.N.", "Fer.DTPA")

vars_interet %in% names(env_nv)


for (v in vars_interet) {
  
  df_niche <- NULL
  for (t in taxons_freq) {
    df_niche <- rbind(df_niche,
                      data.frame(taxon  = paste0(gsub(".", " ", t, fixed = TRUE),
                                                 " (", sum(pa_nv[, t]), ")"),
                                 valeur = env_nv[pa_nv[, t] == 1, v]))
  }
  
  # taxons triés par médiane de la variable
  df_niche$taxon <- reorder(df_niche$taxon, df_niche$valeur, FUN = median)
  
  g <- ggplot(df_niche, aes(x = valeur, y = taxon)) +
    geom_boxplot(fill = "grey90", outlier.shape = NA) +
    geom_jitter(height = 0.15, size = 1) +
    geom_vline(xintercept = median(env_nv[, v]), linetype = "dashed", color = "red") +
    labs(x = v, y = NULL,
         caption = "Boîtes : lagunes où le taxon est présent (nombre de lagunes entre parenthèses).\nPointillés rouges : médiane de toutes les lagunes.") +
    theme_classic() +
    theme(plot.caption = element_text(hjust = 0))
  
  print(g)
}

###


vars_interet <- c("salinite.g.L.", "Matière.organique", "Calcaire.Total", "silicates",
                  "phosphates", "P2O5.TOTAL", "chlorophylleA", "ammonium",
                  "X.C.N.", "Fer.DTPA")

vars_interet %in% names(env_nv)

# Toutes les espèces présentes dans au moins une lagune
taxons_tous <- colnames(pa_nv)[colSums(pa_nv) > 0]
length(taxons_tous)

for (v in vars_interet) {
  
  df_niche <- NULL
  for (t in taxons_tous) {
    df_niche <- rbind(df_niche,
                      data.frame(taxon  = paste0(gsub(".", " ", t, fixed = TRUE),
                                                 " (", sum(pa_nv[, t]), ")"),
                                 valeur = env_nv[pa_nv[, t] == 1, v]))
  }
  
  # taxons triés par médiane de la variable
  df_niche$taxon <- reorder(df_niche$taxon, df_niche$valeur, FUN = median, na.rm = TRUE)
  
  g <- ggplot(df_niche, aes(x = valeur, y = taxon)) +
    geom_boxplot(fill = "grey90", outlier.shape = NA) +
    geom_jitter(height = 0.15, size = 1) +
    geom_vline(xintercept = median(env_nv[, v], na.rm = TRUE), linetype = "dashed", color = "red") +
    labs(x = v, y = NULL,
         caption = "Boîtes : lagunes où le taxon est présent (nombre de lagunes entre parenthèses).\nPointillés rouges : médiane de toutes les lagunes.") +
    theme_classic() +
    theme(plot.caption = element_text(hjust = 0))
  
  print(g)
}
