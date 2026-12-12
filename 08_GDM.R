############################################################
# 08_GDM.R
# GDM sur la dissimilarité de Jaccard (algues + macrophytes)
############################################################
#install.packages("gdm")
library(gdm)
library(ggplot2)
library(dplyr)
library(vegan)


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
d$salinite.g.L.[is.na(d$salinite.g.L.)] <- 50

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
# 3. Présence/absence et variables alignées sur les mêmes lagunes
############################################################
pa <- inner_join(algue, macro, by = "code")     # lagunes présentes dans les deux tableaux
rownames(pa) <- pa$code
pa$code <- NULL

envall <- d[rownames(pa), ]
ncol(envall)                                    # nombre de variables


############################################################
# 4. Coordonnées des lagunes (km)
############################################################
hydro <- read.csv(file.path(dossier, "hydro_final.csv"))
coord <- hydro[!duplicated(hydro$code), 1:5]
coord <- coord[match(rownames(pa), coord$code), ]
anyNA(coord$Lon)# doit afficher FALSE
all(coord$code == rownames(pa))# doit afficher TRUE

k  <- 111.195                                   # km par degré de latitude
xy <- data.frame(x = coord$Lon * k * cos(mean(coord$Lat) * pi / 180),
                 y = coord$Lat * k)


############################################################
# 5. Jaccard et table de paires de sites (identifiants numériques exigés par gdm)
############################################################
# jaccard avec dummy pour les 0
bju <- vegdist(cbind(pa, dummy = 1), method = "jaccard", binary = TRUE)

ids <- seq_len(nrow(pa))
cle <- data.frame(site_id = ids, code = rownames(pa))   # correspondance numéro / code de lagune

bio <- data.frame(site_id = ids, as.matrix(bju))
colnames(bio) <- c("site_id", ids)

pred_all <- data.frame(site_id = ids,
                       x = xy$x,
                       y = xy$y,
                       envall)

sp_all <- formatsitepair(bioData = bio,
                         bioFormat = 3,
                         siteColumn = "site_id",
                         XColumn = "x",
                         YColumn = "y",
                         predData = pred_all)
dim(sp_all)                                     # 1275 paires attendues
table(table(sp_all$s1.xCoord))                  # 1 lagune en s1 avec 50 lignes, 1 avec 49, 1 avec 48...


############################################################
# 6. GDM avec toutes les variables
############################################################
mod_all <- gdm(sp_all, geo = TRUE)
summary(mod_all)
plot(mod_all, plot.layout = c(2, 2))


# 7bis.1 sans geo
mod_all_env <- gdm(sp_all, geo = FALSE)
summary(mod_all_env)
plot(mod_all_env, plot.layout = c(3, 3))



############################################################
# 7. Importance des variables dans le modèle complet (999 permutations, sans élimination)
############################################################
# 7.1 Calcul (à lancer une seule fois)
set.seed(123)
sel_gdm <- gdm.varImp(sp_all, geo = TRUE,
                      predSelect = FALSE,
                      nPerm = 999,
                      pValue = 0.05,
                      parallel = TRUE,
                      cores = 20)
saveRDS(sel_gdm, "output/sel_gdm_999.rds")

# 7.2 Rechargement (fois suivantes)
sel_gdm <- readRDS("output/sel_gdm_999.rds")
names(sel_gdm)
sel_gdm





set.seed(123)
gdm_sans_geo <- gdm.varImp(sp_all, geo = FALSE,
                      predSelect = FALSE,
                      nPerm = 999,
                      pValue = 0.05,
                      parallel = TRUE,
                      cores = 20)
saveRDS(gdm_sans_geo, "output/gdm_sans_geo_999.rds")
gdm_sans_geo <- readRDS("output/gdm_sans_geo_999.rds")

gdm_sans_geo
############################################################
# 8. Sélection des variables avec la géographie (élimination descendante, 500 permutations)
############################################################
# 8.1 Calcul (à lancer une seule fois)
set.seed(123)
var_sel_gdm <- gdm.varImp(sp_all, geo = TRUE,
                          predSelect = TRUE,
                          nPerm = 500,
                          pValue = 0.05,
                          parallel = TRUE,
                          cores = 20)
saveRDS(var_sel_gdm, "output/var_sel_gdm.rds")

# 8.2 Rechargement (fois suivantes)
var_sel_gdm <- readRDS("output/var_sel_gdm.rds")
var_sel_gdm


# 8.3 Déviance expliquée selon le nombre de prédicteurs
ass_geo <- var_sel_gdm[[1]]
imp_geo <- var_sel_gdm[[2]]

n_pred <- colSums(!is.na(imp_geo))              # prédicteurs restants (géographie comprise)
dev    <- as.numeric(ass_geo["Percent deviance explained", ])

courbe <- data.frame(etape = colnames(ass_geo), n_pred = n_pred, dev = dev)
courbe

plot(courbe$n_pred, courbe$dev, type = "b",
     xlab = "Nombre de prédicteurs (géographie comprise)",
     ylab = "Déviance expliquée (%)")


############################################################
# 9. Sélection sur l'environnement seul, sans la géographie (500 permutations)
############################################################
# 9.1 Calcul (à lancer une seule fois)
set.seed(123)
var_sel_gdm_sans_geo <- gdm.varImp(sp_all,
                                   geo = FALSE,
                                   predSelect = TRUE,
                                   nPerm = 999,
                                   pValue = 0.05,
                                   parallel = TRUE,
                                   cores = 20)
saveRDS(var_sel_gdm_sans_geo, "output/var_sel_gdm_sans_geo.rds")

# 9.2 Rechargement (fois suivantes)
var_sel_gdm_sans_geo <- readRDS("output/var_sel_gdm_sans_geo.rds")
var_sel_gdm_sans_geo

# 9.3 Déviance expliquée selon le nombre de prédicteurs
ass_env <- var_sel_gdm_sans_geo[[1]]
imp_env <- var_sel_gdm_sans_geo[[2]]

n_pred <- colSums(!is.na(imp_env))              # prédicteurs restants (environnement seul)
dev    <- as.numeric(ass_env["Percent deviance explained", ])

courbe_env <- data.frame(etape = colnames(ass_env), n_pred = n_pred, dev = dev)
courbe_env

plot(courbe_env$n_pred, courbe_env$dev, type = "b",
     xlab = "Nombre de prédicteurs environnementaux",
     ylab = "Déviance expliquée (%)")


############################################################
# 10. Tables de paires pour chaque jeu de variables
############################################################
# 10.1 Variables de la db-RDA
var_rda <- c("Matière.organique", "Calcaire.Total", "salinite.g.L.",
             "silicates", "phosphates")

pred_rda <- data.frame(site_id = ids, x = xy$x, y = xy$y, envall[, var_rda])
sp_rda <- formatsitepair(bioData = bio, bioFormat = 3, siteColumn = "site_id",
                         XColumn = "x", YColumn = "y", predData = pred_rda)

# 10.2 Variables retenues par la sélection avec géographie
var_gdm <- rownames(imp_geo)[!is.na(imp_geo[, ncol(imp_geo)])]
var_gdm <- setdiff(var_gdm, "Geographic")
var_gdm

pred_sel <- data.frame(site_id = ids, x = xy$x, y = xy$y, envall[, var_gdm])
sp_sel <- formatsitepair(bioData = bio, bioFormat = 3, siteColumn = "site_id",
                         XColumn = "x", YColumn = "y", predData = pred_sel)

# 10.3 Variables retenues par la sélection sans géographie
var_env <- rownames(imp_env)[!is.na(imp_env[, ncol(imp_env)])]
var_env

pred_env <- data.frame(site_id = ids, x = xy$x, y = xy$y, envall[, var_env])
sp_env <- formatsitepair(bioData = bio, bioFormat = 3, siteColumn = "site_id",
                         XColumn = "x", YColumn = "y", predData = pred_env)


############################################################
# 11. GDM réduits
############################################################
# 11.1 Géographie + variables retenues
mod_sel <- gdm(sp_sel, geo = TRUE)
summary(mod_sel)
plot(mod_sel, plot.layout = c(3, 3))

# 11.2 Environnement seul
mod_env <- gdm(sp_env, geo = FALSE)
summary(mod_env)
plot(mod_env, plot.layout = c(3, 3))


############################################################
# 12. Partition de la déviance : environnement, géographie, part commune
############################################################
vars_env <- colnames(envall)

part_all <- gdm.partition.deviance(sp_all, varSets = list(environnement = vars_env),
                                   partSpace = TRUE)
part_rda <- gdm.partition.deviance(sp_rda, varSets = list(environnement = var_rda),
                                   partSpace = TRUE)
part_sel <- gdm.partition.deviance(sp_sel, varSets = list(environnement = var_gdm),
                                   partSpace = TRUE)

part_all     # toutes les variables
part_rda     # 5 variables de la db-RDA
part_sel     # variables retenues par la sélection


############################################################
# 13. Validation croisée : comparaison des trois jeux de variables
############################################################
set.seed(123)
cv_all <- gdm.crossvalidation(sp_all, 
                              train.proportion = 0.8,
                              n.crossvalid.tests = 20, 
                              geo = TRUE)
cv_sel <- gdm.crossvalidation(sp_sel, 
                              train.proportion = 0.8,
                              n.crossvalid.tests = 20, 
                              geo = TRUE)
cv_rda <- gdm.crossvalidation(sp_rda, 
                              train.proportion = 0.8,
                              n.crossvalid.tests = 20, 
                              geo = TRUE)

cv_all$Test.Deviance.Explained
cv_sel$Test.Deviance.Explained
cv_rda$Test.Deviance.Explained

#Modèle geographie only
pred_geo <- data.frame(site_id = ids, x = xy$x, y = xy$y)
sp_geo <- formatsitepair(bioData = bio, bioFormat = 3, siteColumn = "site_id",
                         XColumn = "x", YColumn = "y", predData = pred_geo)

set.seed(123)
cv_geo <- gdm.crossvalidation(sp_geo, train.proportion = 0.8,
                              n.crossvalid.tests = 20, geo = TRUE)
cv_geo$Test.Deviance.Explained


#test avec une autre graine
set.seed(2)
cv_geo2 <- gdm.crossvalidation(sp_geo, train.proportion = 0.8, n.crossvalid.tests = 20, geo = TRUE)
cv_sel2 <- gdm.crossvalidation(sp_sel, train.proportion = 0.8, n.crossvalid.tests = 20, geo = TRUE)
cv_geo2$Test.Deviance.Explained
cv_sel2$Test.Deviance.Explained

############################################################
# 14. Figure : partition de la déviance pour les trois jeux de variables
############################################################

# lignes du tableau : 1 geo, 2 environnement, 3 geo & environnement,
# 4 environnement alone, 5 geo alone, 6 UNEXPLAINED
env_pur <- c(part_all$DEVIANCE[4], part_rda$DEVIANCE[4], part_sel$DEVIANCE[4])
geo_pur <- c(part_all$DEVIANCE[5], part_rda$DEVIANCE[5], part_sel$DEVIANCE[5])
commun  <- c(part_all$DEVIANCE[1] + part_all$DEVIANCE[2] - part_all$DEVIANCE[3],
             part_rda$DEVIANCE[1] + part_rda$DEVIANCE[2] - part_rda$DEVIANCE[3],
             part_sel$DEVIANCE[1] + part_sel$DEVIANCE[2] - part_sel$DEVIANCE[3])
inexpl  <- c(part_all$DEVIANCE[6], part_rda$DEVIANCE[6], part_sel$DEVIANCE[6])

mat <- rbind("Environnement pur" = env_pur,
             "Part commune"      = commun,
             "Géographie pure"   = geo_pur,
             "Inexpliqué"        = inexpl)
colnames(mat) <- c("15 variables", "5 variables (RDA)", "4 variables (GDM)")
round(mat, 1)

barplot(mat,
        col = c("forestgreen", "grey70", "steelblue", "white"),
        ylab = "Déviance (%)",
        xlim = c(0, 6),
        legend.text = TRUE,
        args.legend = list(x = "right", bty = "n"))




spl <- isplineExtract(mod_sel)
spl_df <- data.frame(variable = rep(colnames(spl$x), each = nrow(spl$x)),
                     x = as.vector(spl$x),
                     y = as.vector(spl$y))

ggplot(spl_df, aes(x, y)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ variable, scales = "free_x") +
  labs(x = NULL, y = "Contribution à la distance écologique") +
  theme_classic(base_size = 12)
