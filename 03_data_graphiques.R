##############################################################"
#' Biodiv-data
#' Groupe Algues 
#' Bonneaudet ; Fraboulet 
#' 2026-2027
#'Graphiques 
#'données de Valentine Anstett
#' ####################################################"
#' 

macrophytes = read.csv("data/processed/1_Final/macrophytes_pa_final.csv")
algues = read.csv("data/processed/1_Final/algues_final.csv")
hydro = read.csv("data/processed/1_Final/hydro_final.csv")
sediment = read.csv("data/processed/1_Final/sediment_final.csv")
sels = read.csv("data/processed/1_Final/sels_final.csv")

setdiff(algues$code, macrophytes$code)
#On est bon, 0 différences

#### 1. crée 1 tableau de travail pour les graphes 
#' pour bien visu les graphes dans R

env = merge(hydro, sels, by = "code")
env = merge(env, sediment, by = "code")
####Comme ça on a un tableau "env" qui comprend les infos de sédiments, de sels et d'hydro, 
#'qu'on pourra appeler direct pour regarder nos communautés 
#'
env$site = factor(env$site)  # en factor = R sait que c'est un groupe comme ça on peut l'utiliser (8 sites donc 8 grps)

# Richesse = nbr  taxons  dans chaque lagune
#####PB ici ça marche plus 
str(algues)   # pour vérifier quelles colonnes sont des espèces, et qu'elles sont bien numériques pour que je sache à partir de quoi colsum
# à partir de la colonne 2
str(macrophytes)
# à partir de la colonne 3

cols_sp_algues=2:ncol(algues)  #on somme à partir de la 2è col
cols_sp_macro=3:ncol(macrophytes) #idem mais à partir de la 3è col

#je rajoute la richesse dans mon tableau environnement
env$richesse_algues = rowSums(algues[, cols_sp_algues]>0, na.rm=TRUE)
#' je fais la somme pour l'ensemble des colonnes définies au dessus
#' je rajoute 1 à chaque fois qu'une sp est présente
#' fait ça pour chaque relevé et le range dans le tableau "env"
#' et le na.rm sert à ignorer les NA pour éviter les bugs au cas où
env$richesse_macro = rowSums(macrophytes[, cols_sp_macro]>0, na.rm=TRUE)
#'même procédure mais pour macrophyres 

dim(env)        # 51 lagunes on est bon
sum(is.na(env))
#IL Y A UN NA 
#C'est SIGEAN LAGUNE 4 --> salinité en g/L  ---> Est-ce qu'on impute ou est-ce qu'on dégage la ligne ? Imputer avec la médiane des relevés du même site ? 

## enregistrement de "env" pour avoir le total
write.csv(env, "data/processed/1_Final/env.csv", row.names = FALSE, fileEncoding = "UTF-8")


# Une clr par site (palette Okabe-Ito OK pour les daltoniens)
couleurs = palette.colors(8, "Okabe-Ito")
names(couleurs) = levels(env$site)
col_site = couleurs[env$site]     # la couleur de chaque lagune pour faire graphs 


### Graphes simples 

# histogrammes de toutes les variables dans une même fenêtre pour voir la 

###sels dissouts
par(mfrow = c(3, 2))

for (v in names(sels[, -1])) {
  hist(sels[[v]], main = v, xlab = "")
}
par(mfrow = c(1, 1))
##' a priori il faudra réfléchir à tout log 
##' pour les sels
##' 

###sédiments
par(mfrow = c(2, 2))

for (v in names(sediment[, -1])) {
  hist(sediment[[v]], main = v, xlab = "")
}
par(mfrow = c(1, 1))
#'c'est moins dégueu mais à discuter 

###hydro
str(hydro)
hydro$turbidite=as.numeric(hydro$turbidite) #petit souci de format, passer la turbidité en numérique
par(mfrow = c(2, 2))

for (v in names((hydro)[7:12])) {
  hist(hydro[[v]], main = v, xlab = "")
}
par(mfrow = c(1, 1))

mean(hydro$turbidite)
which(hydro$turbidite>400)
#ON A SIGEAN QUI DEFONCE TOUS LES SCORES EN TURBIDITE

###La même chose mais avec des boxplots 

###sels dissous
par(mfrow = c(2, 3))
for (v in names(hydro)[7:12]) {
  if (all(is.na(hydro[[v]]))) next   # passe les colonnes vides
  boxplot(hydro[[v]], main = v, col = "lightblue", border = "grey30",
          outline = FALSE, ylim = range(hydro[[v]], na.rm = TRUE))
  stripchart(hydro[[v]], vertical = TRUE, method = "jitter",
             pch = 16, col = adjustcolor("darkblue", alpha.f = 0.5), add = TRUE)
}

par(mfrow = c(1, 1))


###sediments
par(mfrow = c(2, 3))
for (v in names(sediment)[7:12]) {
  if (all(is.na(sediment[[v]]))) next   # passe les colonnes vides
  boxplot(sediment[[v]], main = v, col = "lightblue", border = "grey30",
          outline = FALSE, ylim = range(sediment[[v]], na.rm = TRUE))
  stripchart(sediment[[v]], vertical = TRUE, method = "jitter",
             pch = 16, col = adjustcolor("darkblue", alpha.f = 0.5), add = TRUE)
}
par(mfrow = c(1, 1))


### hydro
par(mfrow = c(2, 3))
for (v in names(hydro)[7:12]) {
  if (all(is.na(hydro[[v]]))) next   # passe les colonnes vides
  boxplot(hydro[[v]], main = v, col = "lightblue", border = "grey30",
          outline = FALSE, ylim = range(hydro[[v]], na.rm = TRUE))
  stripchart(hydro[[v]], vertical = TRUE, method = "jitter",
             pch = 16, col = adjustcolor("darkblue", alpha.f = 0.5), add = TRUE)
}
par(mfrow = c(1, 1))


###Comment les var varient entre les sites d'études

# Boxplot par var, 1 grp = site = 1 clr, tout dans une même fenêtre


# Richesse algues et macrophytes par site

#' IMPORTANT PEC origine --> une différence d'algues entre sites peut venir de l'observateur et pas de la lagune


###12. Corrélations entre var

