############################################################
# 06_rda.R
# db-RDA : composition des lagunes (Jaccard) ~ variables environnementales
############################################################

############################################################
# 1. Packages et données
############################################################
library(vegan)
library(dplyr)
library(ggplot2)
library(ggrepel)

dossier <- "data/processed/1_Final"
env   <- read.csv(file.path(dossier, "env.csv"))
algue <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]

algue$Diatoma.ou.algue.beue <- NULL
algue$Algue.épiphyte.de.caillou <- NULL
rownames(env) <- env$code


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
d$salinite.g.L.[is.na(d$salinite.g.L.)] <- 70

# choix des variables :
# on enlève sable car corrélé à argile et limon
d$sable <- NULL
d$conductivite.mS.cm. <- NULL
d$turbidite <- NULL
d$temperature <- NULL
# matière organique corrélée à C et azote
d$C <- NULL
d$Azote <- NULL

var_sel <- c("salinite.g.L.", "chlorophylleA", "silicates", "nitrates", "phosphates",
             "X.C.N.", "Matière.organique", "matière.sèche", "Masse.volumique")


############################################################
# 3. Taxa (présence/absence) et site de chaque lagune
############################################################

pa <- inner_join(algue, macro, by = "code")     # lagunes présentes dans les deux tableaux
rownames(pa) <- pa$code
pa$code <- NULL

site <- factor(env$site[match(rownames(pa), env$code)])
anyNA(site)                                      # doit afficher FALSE
cols <- setNames(palette.colors(nlevels(site), "Dark2"), levels(site))


############################################################
# 4. db-RDA avec les variables retenues (var_sel)
############################################################
vars <- as.data.frame(scale(d[rownames(pa), var_sel]))   # mêmes lagunes, variables centrées-réduites

# espèce fictive présente partout : évite les NaN entre deux lagunes vides
dbr <- dbrda(cbind(pa, dummy = 1) ~ ., data = vars,
             distance = "jaccard", binary = TRUE)

dbr
RsquareAdj(dbr)                                          # R2 ajusté
anova(dbr, permutations = 9999)                          # modèle global
anova(dbr, by = "term", permutations = 9999)             # effet de chaque variable
vif.cca(dbr)                                             # colinéarité (> 10 : problème)

plot(dbr, scaling = 2)


############################################################
# 5. db-RDA avec toutes les variables de d, puis sélection pas à pas
############################################################
vars_all <- as.data.frame(scale(d[rownames(pa), ]))
anyNA(vars_all)                                          # doit afficher FALSE
ncol(vars_all)                                           # nombre de variables

dbr_all <- dbrda(cbind(pa, dummy = 1) ~ ., data = vars_all,
                 distance = "jaccard", binary = TRUE)

dbr_all
RsquareAdj(dbr_all)                                      # R2 ajusté du modèle complet
anova(dbr_all, permutations = 999)                       # modèle global
anova(dbr_all, by = "margin", permutations = 999)        # effet de chaque variable
vif.cca(dbr_all)                                         # colinéarité (> 10 : problème)



var_ret <- c("Matière.organique", "Calcaire.Total", "salinite.g.L.", "silicates", "phosphates")

brut <- d[rownames(pa), var_ret]

par(mfrow = c(2, 3))
for (v in var_ret) {
  hist(brut[[v]], main = v, xlab = "", ylab = "Nombre de lagunes",
       col = "grey60", border = "white")
}
par(mfrow = c(1, 1))
# Sélection ascendante sur le R2 ajusté

vars_all$silicates  <- log1p(vars_all$silicates)
vars_all$phosphates <- log1p(vars_all$phosphates)
hist(vars_all$silicates)
hist(vars_all$phosphates)

dbr0 <- dbrda(cbind(pa, dummy = 1) ~ 1, data = vars_all,
              distance = "jaccard", binary = TRUE)       # modèle vide

dbr_sel <- ordiR2step(dbr0, scope = formula(dbr_all),    # variables candidates
                      permutations = 999)

dbr_sel                                                  # modèle retenu
dbr_sel$anova                                            # ordre d'entrée des variables
RsquareAdj(dbr_sel)
anova(dbr_sel, by = "margin", permutations = 999)

var_sel2 <- c("Matière.organique", "Calcaire.Total", "salinite.g.L.",
              "silicates", "phosphates")
setdiff(var_sel2, names(d))        # doit renvoyer character(0)

vars2 <- as.data.frame(scale(d[rownames(pa), var_sel2]))
anyNA(vars2)                       # doit afficher FALSE

dbr_sel2 <- dbrda(cbind(pa, dummy = 1) ~ ., data = vars2,
                  distance = "jaccard", binary = TRUE)

dbr_sel2
RsquareAdj(dbr_sel2)
anova(dbr_sel2, permutations = 9999)
anova(dbr_sel2, by = "margin", permutations = 9999)
vif.cca(dbr_sel2)

mod <- dbr_sel2                    # pour le triplot
############################################################
# 6. Richesses en algues et macrophytes (variables passives)
############################################################
mod <- dbr_sel          # modèle à représenter : dbr, dbr_all ou dbr_sel
# (si dbr_sel a moins de 2 axes, prendre dbr)

taxa_alg   <- setdiff(names(algue), "code")
taxa_macro <- setdiff(names(macro), "code")
rich <- data.frame(rich_alg   = rowSums(pa[, taxa_alg]),
                   rich_macro = rowSums(pa[, taxa_macro]))

# projetées a posteriori sur l'ordination, sans influencer les axes
ef <- envfit(mod, rich, scaling = 2, permutations = 999)
ef                                                       # r2 et p-value de chaque richesse

# version sur les combinaisons linéaires (part expliquée par l'environnement)
ef_lc <- envfit(mod, rich, scaling = 2, display = "lc", permutations = 999)
ef_lc


############################################################
# 7. Triplot : lagunes, taxa, variables, richesses
############################################################
# Lagunes et variables du modèle (axes 1 et 2)
sc_sites <- as.data.frame(scores(mod, display = "sites", choices = 1:2, scaling = 2))
sc_vars  <- as.data.frame(scores(mod, display = "bp",    choices = 1:2, scaling = 2))
names(sc_sites) <- names(sc_vars) <- c("A1", "A2")
sc_sites$site    <- site
sc_vars$variable <- rownames(sc_vars)

# Taxa : moyenne pondérée des positions des lagunes où ils sont présents
sc_taxa <- as.data.frame(wascores(sc_sites[, c("A1", "A2")], pa))
names(sc_taxa) <- c("A1", "A2")
sc_taxa$taxon <- rownames(sc_taxa)
sc_taxa <- na.omit(sc_taxa)                              # taxa absents de toutes les lagunes

# Taxa à étiqueter : ceux qui s'éloignent du centre (les autres restent en petits points)
dist_taxa <- sqrt(sc_taxa$A1^2 + sc_taxa$A2^2)
taxa_lab  <- sc_taxa[dist_taxa > quantile(dist_taxa, 0.4), ]

# Richesses projetées a posteriori
sc_pas <- as.data.frame(scores(ef, display = "vectors"))   # ou ef_lc
names(sc_pas) <- c("A1", "A2")
sc_pas$variable <- c("Richesse algues", "Richesse macrophytes")

# Flèches mises à l'échelle du nuage de lagunes
k <- 0.8 * min(max(abs(sc_sites$A1)) / max(abs(sc_vars$A1)),
               max(abs(sc_sites$A2)) / max(abs(sc_vars$A2)))
sc_vars[, c("A1", "A2")] <- sc_vars[, c("A1", "A2")] * k

k2 <- 0.8 * min(max(abs(sc_sites$A1)) / max(abs(sc_pas$A1)),
                max(abs(sc_sites$A2)) / max(abs(sc_pas$A2)))
sc_pas[, c("A1", "A2")] <- sc_pas[, c("A1", "A2")] * k2

# % de variance totale expliquée par chaque axe contraint
pct <- round(100 * mod$CCA$eig[1:2] / mod$tot.chi, 1)

p_triplot <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  stat_ellipse(data = sc_sites, aes(A1, A2, colour = site, fill = site),
               geom = "polygon", type = "norm", level = 0.6,
               alpha = 0.08, linewidth = 0.5) +
  geom_point(data = sc_taxa, aes(A1, A2), colour = "grey75", size = 1) +
  geom_point(data = sc_sites, aes(A1, A2, colour = site), size = 2.5, alpha = 0.9) +
  geom_text_repel(data = taxa_lab, aes(A1, A2, label = taxon),
                  size = 2.5, colour = "grey45", fontface = "italic",
                  bg.color = "white", bg.r = 0.15, max.overlaps = Inf) +
  geom_segment(data = sc_vars, aes(x = 0, y = 0, xend = A1, yend = A2),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey20") +
  geom_text_repel(data = sc_vars, aes(A1, A2, label = variable),
                  size = 3.8, colour = "grey10", fontface = "bold",
                  bg.color = "white", bg.r = 0.15, max.overlaps = Inf) +
  geom_segment(data = sc_pas, aes(x = 0, y = 0, xend = A1, yend = A2),
               arrow = arrow(length = unit(0.2, "cm")),
               colour = "firebrick", linetype = "dashed") +
  geom_text_repel(data = sc_pas, aes(A1, A2, label = variable),
                  size = 3.8, colour = "firebrick", fontface = "italic",
                  bg.color = "white", bg.r = 0.15, max.overlaps = Inf) +
  scale_colour_manual(values = cols) +
  scale_fill_manual(values = cols, guide = "none") +
  labs(x = paste0("dbRDA1 (", pct[1], " %)"),
       y = paste0("dbRDA2 (", pct[2], " %)"),
       colour = "Site") +
  coord_equal() +
  theme_classic()

p_triplot



# install.packages("plotly")
library(plotly)

mod <- dbr_sel2                     # il faut au moins 3 axes contraints

sc3 <- as.data.frame(scores(mod, display = "sites", choices = 1:3, scaling = 2))
bp3 <- as.data.frame(scores(mod, display = "bp",    choices = 1:3, scaling = 2))
names(sc3) <- names(bp3) <- c("A1", "A2", "A3")
sc3$site <- site
sc3$code <- rownames(sc3)
bp3$variable <- rownames(bp3)

# Flèches mises à l'échelle du nuage de lagunes
k <- 0.8 * min(max(abs(sc3$A1)) / max(abs(bp3$A1)),
               max(abs(sc3$A2)) / max(abs(bp3$A2)),
               max(abs(sc3$A3)) / max(abs(bp3$A3)))
bp3[, c("A1", "A2", "A3")] <- bp3[, c("A1", "A2", "A3")] * k

pct3 <- round(100 * mod$CCA$eig[1:3] / mod$tot.chi, 1)

p3d <- plot_ly() |>
  add_markers(data = sc3, x = ~A1, y = ~A2, z = ~A3,
              color = ~site, colors = cols, text = ~code,
              marker = list(size = 4))

# Une flèche par variable
for (i in seq_len(nrow(bp3))) {
  p3d <- add_trace(p3d, type = "scatter3d", mode = "lines+text",
                   x = c(0, bp3$A1[i]), y = c(0, bp3$A2[i]), z = c(0, bp3$A3[i]),
                   text = c("", bp3$variable[i]),
                   line = list(color = "grey30", width = 4),
                   showlegend = FALSE)
}

p3d <- p3d |> layout(scene = list(
  xaxis = list(title = paste0("dbRDA1 (", pct3[1], " %)")),
  yaxis = list(title = paste0("dbRDA2 (", pct3[2], " %)")),
  zaxis = list(title = paste0("dbRDA3 (", pct3[3], " %)"))))
p3d

###########"

#install.packages("bipartite")
library(bipartite)

taxa_alg   <- setdiff(names(algue), "code")
taxa_macro <- setdiff(names(macro), "code")

# Matrice de co-occurrence : algues (lignes) x macrophytes (colonnes)
cooc <- t(as.matrix(pa[, taxa_alg])) %*% as.matrix(pa[, taxa_macro])
cooc <- cooc[rowSums(cooc) > 0, colSums(cooc) > 0]       # retire les taxons absents partout
dim(cooc)

# 1. Matrice visuelle (plus foncé = plus de lagunes partagées)
visweb(cooc)

# 2. Graphe bipartite
plot(bipartite_web(cooc))

# 3. Indices du réseau
networklevel(cooc, index = c("connectance", "weighted NODF", "H2"))

# 4. Modules : groupes d'algues et de macrophytes qui reviennent ensemble
mod_bip <- computeModules(cooc)
plotModuleWeb(mod_bip)
mod_bip@likelihood                                       # modularité Q





#test de mantel

############################################################
# MANTEL : algues, macrophytes, environnement, géographie
############################################################
library(ade4)
library(vegan)

# Matrices de distances (même ordre de lagunes partout : rownames(pa))
taxa_alg   <- setdiff(names(algue), "code")
taxa_macro <- setdiff(names(macro), "code")

dA <- vegdist(cbind(pa[, taxa_alg],   dummy = 1), method = "jaccard", binary = TRUE)  # algues
dM <- vegdist(cbind(pa[, taxa_macro], dummy = 1), method = "jaccard", binary = TRUE)  # macrophytes

var_ret <- c("Matière.organique", "Calcaire.Total", "salinite.g.L.", "silicates", "phosphates")
dE <- dist(vars_all[, var_ret])          # variables environnementales standardisées, distances euclidiennes


##  1 : relation entre la composition en algues et celle des macrophytes

r1 <- mantel.randtest(dA, dM, nrepet = 9999) 
r1

plot(r1, main = "Mantel's test : algues vs macrophytes")
mantel(dA, dM, method = "spearman", permutations = 9999)   # même test avec Spearman (vegan)http://127.0.0.1:25079/graphics/b5d71ab5-7585-4c4b-b7e3-85d3aab5801d.png
plot(dA, dM, xlab = "Jaccard algues", ylab = "Jaccard macrophytes")


##Calculons la distance geographique des sites

hydro <- read.csv(file.path(dossier, "hydro_final.csv"))
coord <- hydro[!duplicated(hydro$code), 1:5]          
coord <- coord[match(rownames(pa), coord$code), ]
anyNA(coord$Lon)                                       # doit afficher FALSE
all(coord$code == rownames(pa))                        # doit afficher TRUE

# Degrés -> km (1 degré de latitude = 111,195 km ; la longitude est raccourcie par cos(latitude))
k  <- 111.195
xy <- data.frame(x = coord$Lon * k * cos(mean(coord$Lat) * pi / 180),
                 y = coord$Lat * k)

dG <- dist(xy)                                         # distances entre lagunes, en km
summary(as.vector(dG))

xy$site <- coord$site
cen <- aggregate(cbind(x, y) ~ site, data = xy, FUN = mean)

dsite <- as.matrix(dist(cen[, c("x", "y")]))
dimnames(dsite) <- list(cen$site, cen$site)
round(dsite, 1)


## Mantel au niveau des sites : composition (algues + macrophytes) vs distance géographique

# Composition par site : un taxon est présent dans un site s'il est présent dans au moins une lagune
sp <- rowsum(as.matrix(pa), group = site)          # nombre de lagunes occupées, par site et par taxon
sp[sp > 0] <- 1                                    # présence / absence
dim(sp)                                            # 8 sites x nombre de taxons

dJs <- vegdist(sp, method = "jaccard", binary = TRUE)    # Jaccard entre sites
round(as.matrix(dJs), 2)

# Distances géographiques entre sites (km), dans le même ordre que sp
dGs <- as.dist(dsite[rownames(sp), rownames(sp)])

# Test de Mantel
r_site <- mantel.randtest(dJs, dGs, nrepet = 999) 
r_site
plot(r_site, main = "Mantel's test : composition vs distance (sites)")

mantel(dJs, dGs, method = "spearman", permutations = 999)
plot(dGs, dJs, xlab = "Distance géographique (km)", ylab = "Jaccard entre sites", pch = 19)
abline(lm(as.vector(dJs) ~ as.vector(dGs)), col = "red", lwd = 2)


envs <- vars_all[, var_ret]                        # 5 variables retenues, standardisées

spat <- xy[, c("x", "y")]    # coordonnées x, y en km, brutes
rownames(spat) <- rownames(pa)


#Varpart
bju <- vegdist(cbind(pa, dummy = 1), 
               method = "jaccard", 
               binary = TRUE)

vp <- varpart(bju, 
              vars2, 
              spat)
vp
plot(vp, 
     digits = 2, 
     Xnames = c("Variable environnemental",
                "Distance geographique"), 
     bg = c("forestgreen", "steelblue"))



############################################################
# Renouvellement (turnover) et emboîtement (nestedness) de Jaccard
############################################################
#install.packages("betapart")
library(betapart)

# 1. Lagunes sans aucun taxon : la décomposition n'est pas définie, on les écarte
sum(rowSums(pa) == 0)                    # nombre de lagunes vides
ok <- rowSums(pa) > 0

pa_ne   <- pa[ok, ]
site_ne <- droplevels(site[ok])
vars_ne <- vars2[ok, ]
table(site_ne)                           # lagunes restantes par site

# 2. Décomposition de la dissimilarité de Jaccard en trois matrices de distances
bp <- beta.pair(pa_ne, index.family = "jaccard")
names(bp)     # beta.jtu = renouvellement, beta.jne = emboîtement, beta.jac = total

# 3. Part moyenne de chaque composante
mean(bp$beta.jac)
mean(bp$beta.jtu)
mean(bp$beta.jne)
mean(bp$beta.jtu) / mean(bp$beta.jac)    # part du renouvellement dans le total

# 4. Entre lagunes du même site, contre lagunes de sites différents
meme_site <- as.dist(outer(as.character(site_ne), as.character(site_ne), "==") * 1)
tapply(as.vector(bp$beta.jtu), as.vector(meme_site), mean)   # 0 = sites différents, 1 = même site
tapply(as.vector(bp$beta.jne), as.vector(meme_site), mean)

# 5. Partition de variance, environnement contre site, pour chaque composante
vp_tot <- varpart(bp$beta.jac, vars_ne, site_ne)
vp_jtu <- varpart(bp$beta.jtu, vars_ne, site_ne)
vp_jne <- varpart(bp$beta.jne, vars_ne, site_ne)
vp_tot
vp_jtu
vp_jne

par(mfrow = c(1, 3))
plot(vp_tot, digits = 2, Xnames = c("Environnement", "Site"), bg = c("forestgreen", "steelblue"))
title(main = "Total")
plot(vp_jtu, digits = 2, Xnames = c("Environnement", "Site"), bg = c("forestgreen", "steelblue"))
title(main = "Renouvellement")
plot(vp_jne, digits = 2, Xnames = c("Environnement", "Site"), bg = c("forestgreen", "steelblue"))
title(main = "Emboîtement")
par(mfrow = c(1, 1))



dat_ne <- data.frame(vars_ne, site = site_ne)

m_jne <- dbrda(bp$beta.jne ~ Matière.organique + Calcaire.Total + salinite.g.L. +
                 silicates + phosphates + Condition(site), data = dat_ne)
perm_ne <- how(blocks = site_ne, nperm = 999)
set.seed(123)
anova(m_jne, permutations = perm_ne)
anova(m_jne, permutations = perm_ne, by = "margin")
