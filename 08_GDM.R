#install.packages("gdm")
library(gdm)
library(ggplot2)
library(dplyr)
library(vegan)

dossier <- "data/processed/1_Final"
env   <- read.csv(file.path(dossier, "env.csv"))
algue <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]
############################################################
# 2. Variables environnementales
############################################################
d <- env[, c(7:31)]

#on agrège limon fin et grossier ensemble, avec les argiles leur somme fait 1 (proportion)
d$limon <- d$LimonsFins + d$LimonsGrossiers
d$sable <- d$SablesFins + d$SablesGrossiers

d$LimonsFins <- NULL
d$LimonsGrossiers <- NULL
d$SablesFins <- NULL
d$SablesGrossiers <- NULL
algue$Diatoma.ou.algue.beue <- NULL
algue$Algue.épiphyte.de.caillou <- NULL

# salinité : 1 NA dû à l'off limite -> valeur plus élevée que le max vu, ici 70
summary(d$salinite.g.L.)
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



rownames(d) <- env$code   
pa <- inner_join(algue, macro, by = "code")     # lagunes présentes dans les deux tableaux
rownames(pa) <- pa$code
pa$code <- NULL





############################################################
# 4. Coordonnées des lagunes (km)
############################################################
hydro <- read.csv(file.path(dossier, "hydro_final.csv"))
coord <- hydro[!duplicated(hydro$code), 1:5]
coord <- coord[match(rownames(pa), coord$code), ]
anyNA(coord$Lon)                                       # doit afficher FALSE
all(coord$code == rownames(pa))                        # doit afficher TRUE

k  <- 111.195         # km par degré de latitude
xy <- data.frame(x = coord$Lon * k * cos(mean(coord$Lat) * pi / 180),
                 y = coord$Lat * k)

#


envall <- d[rownames(pa), ]
ncol(envall)# nombre de variables 





#jaccard avec dummy pour les 0
bju <- vegdist(cbind(pa, dummy = 1), method = "jaccard", binary = TRUE)


############################################################
# 6. Table de paires de sites (identifiants numériques exigés par gdm)
############################################################
ids <- seq_len(nrow(pa))
cle <- data.frame(site_id = ids, code = rownames(pa))  # correspondance numéro / code de lagune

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
?formatsitepair
dim(sp_all)       
table(table(sp_all$s1.xCoord))# 1 lagune en s1 avec 50 lignes, 1 avec 49, 1 avec 48...
# 1275 paires attendues

############################################################
# 7. GDM avec toutes les variables
############################################################
mod_all <- gdm(sp_all, geo = TRUE)
summary(mod_all)
plot(mod_all, plot.layout = c(2,2))



############################################################
# 8. Sélection des variables par le GDM (élimination descendante par permutations)
############################################################
set.seed(123)
sel_gdm <- gdm.varImp(sp_all, geo = TRUE,
                      predSelect = FALSE,
                      nPerm = 999,
                      pValue = 0.05,
                      parallel = TRUE,
                      cores = 20)

saveRDS(sel_gdm, "output/sel_gdm_999.rds")

# ---- 8.2 Rechargement (à utiliser les fois suivantes) ----
sel_gdm <- readRDS("output/sel_gdm_999.rds")
names(sel_gdm)
sel_gdm



# ---- 8.1 Calcul (à lancer une seule fois) ----
set.seed(123)
var_sel_gdm  <- gdm.varImp(sp_all, geo = TRUE,
                      predSelect = TRUE,
                      nPerm = 500,
                      pValue = 0.05,
                      parallel = TRUE,
                      cores = 20)

saveRDS(var_sel_gdm , "output/var_sel_gdm.rds")


# ---- 8.2 Rechargement (fois suivantes) ----
var_sel_gdm <- readRDS("output/var_sel_gdm.rds")
var_sel_gdm 


ass <- var_sel_gdm[[1]]
imp <- var_sel_gdm[[2]]

n_pred <- colSums(!is.na(imp))                       # prédicteurs restants (géographie comprise)
dev    <- as.numeric(ass["Percent deviance explained", ])

courbe <- data.frame(etape = colnames(ass), n_pred = n_pred, dev = dev)
courbe

plot(courbe$n_pred, courbe$dev, type = "b",
     xlab = "Nombre de prédicteurs (géographie comprise)",
     ylab = "Déviance expliquée (%)")



# 2. Sélection sur l'environnement seul, sans la géographie
set.seed(123)
var_sel_gdm_sans_geo <- gdm.varImp(sp_all, 
                      geo = FALSE, 
                      predSelect = TRUE, 
                      nPerm = 500,
                      pValue = 0.05,
                      parallel = TRUE, 
                      cores = 20)
saveRDS(var_sel_gdm_sans_geo , "output/var_sel_gdm_sans_geo.rds")

var_sel_gdm <- readRDS("output/var_sel_gdm_sans_geo.rds")
var_sel_gdm_sans_geo 


ass <- var_sel_gdm_sans_geo[[1]]
imp <- var_sel_gdm_sans_geo[[2]]

n_pred <- colSums(!is.na(imp))                       # prédicteurs restants (environnement seul)
dev    <- as.numeric(ass["Percent deviance explained", ])

courbe_env <- data.frame(etape = colnames(ass), n_pred = n_pred, dev = dev)
courbe_env

plot(courbe_env$n_pred, courbe_env$dev, type = "b",
     xlab = "Nombre de prédicteurs environnementaux",
     ylab = "Déviance expliquée (%)")


# 3. Partition de la déviance : environnement, géographie, part commune
vars_env <- colnames(envall)
gdm.partition.deviance(sp_all, varSets = list(environnement = vars_env),
                       partSpace = TRUE)