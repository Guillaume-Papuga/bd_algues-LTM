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

hydro$turbidite=as.numeric(hydro$turbidite) #petit souci de format, passer la turbidité en numérique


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


algues$richesse_algues = rowSums(algues[, sapply(algues, is.numeric)])
macrophytes$richesse_macro = rowSums(macrophytes[, 3:ncol(macrophytes)])

env = merge(env, algues[, c("code", "richesse_algues")], by = "code")
env = merge(env, macrophytes[, c("code", "richesse_macro")], by = "code")
#je rajoute la richesse dans mon tableau environnement
#' je fais la somme pour l'ensemble des colonnes définies au dessus
#' je rajoute 1 à chaque fois qu'une sp est présente
#' fait ça pour chaque relevé et le range dans le tableau "env"
#' et le na.rm sert à ignorer les NA pour éviter les bugs au cas où
#'même procédure mais pour macrophyres 

dim(env)        # 51 lagunes on est bon
sum(is.na(env))
#IL Y A UN NA 
#C'est SIGEAN LAGUNE 4 --> salinité en g/L  ---> Est-ce qu'on impute ou est-ce qu'on dégage la ligne ? Imputer avec la médiane des relevés du même site ? 
####IMPORTANT c'est une OFL ! 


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
par(mfrow = c(2, 2))

for (v in names((hydro)[7:12])) {
  hist(hydro[[v]], main = v, xlab = "")
}
par(mfrow = c(1, 1))

mean(hydro$turbidite)
which(hydro$turbidite>400)
#ON A SIGEAN QUI DEFONCE TOUS LES SCORES EN TURBIDITE
# avec les sites 45 et 48

###La même chose mais avec des boxplots 

###sels dissous
par(mfrow = c(2, 3))
for (v in names(sels)[-1]) {        # bloc sels
  if (all(is.na(sels[[v]]))) next   # passe les colonnes vides
  boxplot(sels[[v]], main = v, col = "lightblue", border = "grey30",
          outline = FALSE, ylim = range(sels[[v]], na.rm = TRUE))
  stripchart(sels[[v]], vertical = TRUE, method = "jitter",
             pch = 16, col = adjustcolor("darkblue", alpha.f = 0.5), add = TRUE)
}

par(mfrow = c(1, 1))


###sediments
par(mfrow = c(2, 3))
for (v in names(sediment)[-1]) {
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

vars = names(env)[sapply(env, is.numeric)]
vars = setdiff(vars, c("Lon", "Lat", "num_lagune", "richesse_algues", "richesse_macro"))

par(mfrow = c(1, 1), mar = c(9, 4, 2, 1)) # marge du bas agrandie pour les noms de sites

for (v in vars) {
  if (all(is.na(env[[v]]))) next
  boxplot(env[[v]] ~ env$site, main = v, xlab = "", ylab = "",
          las = 2, col = couleurs, outline = FALSE,
          ylim = range(env[[v]], na.rm = TRUE))
  stripchart(env[[v]] ~ env$site, vertical = TRUE, method = "jitter",
             pch = 16, cex = 0.7, col = "grey20", add = TRUE)
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)   # remet les réglages par défaut

# Richesse algues et macrophytes par site
par(mfrow = c(1, 2), mar = c(9, 4, 2, 1))

boxplot(richesse_algues ~ site, data = env, main = "Algues",
        xlab = "", ylab = "Nombre de taxons", las = 2, col = couleurs)
stripchart(richesse_algues ~ site, data = env, vertical = TRUE,
           method = "jitter", pch = 16, col = "grey20", add = TRUE)


boxplot(richesse_macro ~ site, data = env, main = "Macrophytes",
        xlab = "", ylab = "Nombre de taxons", las = 2, col = couleurs)
stripchart(richesse_macro ~ site, data = env, vertical = TRUE,
           method = "jitter", pch = 16, col = "grey20", add = TRUE)

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)


### Log celles dont il y a besoin dans env et dans les jeux de données 

###12. Corrélations entre var après avoir log
# Je fais un objet avec que ce qui est numérique
# et je cherche les corrélations que au sein d'un groupe de variables 
#je mélange pas les tableaux ici sinon risque de cacher des liens qui peuvent etre
# intéressants à regarder 
hydro_num = hydro[, sapply(hydro, is.numeric)]
hydro_num = hydro_num[, !(names(hydro_num) %in% c("Lon", "Lat", "num_lagune"))]

sed_num  = sediment[, sapply(sediment, is.numeric)]
sels_num = sels[, sapply(sels, is.numeric)]

# Matrices de corrélation, arrondies pour la lecture
round(cor(hydro_num, method = "spearman", use = "complete.obs"), 2)
## serait bien de regarder de plus près la turbidité et la chlA, peut-être que la turbi 
# à 500 c'est un bloom ?
round(cor(sed_num,   method = "spearman", use = "complete.obs"), 2)
round(cor(sels_num,  method = "spearman", use = "complete.obs"), 2)


### COMMENTER JUSQU'ICI

### SUITE : on va réfléchir à dégager la température et SB la turbidité mais à réfléchir 
# ce qui va être important à garder c'est selon moi : 
#' La ChlA, la MVA, la hauteur en eau, etc etc --> à discuter 
#' 
#' 
#' IMPORTANT A NOTER : On a un bassin versant différent à chaque fois donc on peut essayer de faire des conclusions et
#' des recherches sur les bassins versants 
#' 

###Pour la salinité : courbe de distribution sur toutes les données printemps 2025 
plot(density(hydro_num$salinite.g.L., na.rm = TRUE),
     main = "Distribution de la salinité", xlab = "Salinité (g/L)")


###Pour la turbidité : courbe de distribution sur toutes les données printemps 2025 
plot(density(hydro_num$turbidite),
     main = "Distribution de la turbidité", xlab = "Turbidité")


###Regarder les corrélations entre hauteur en eau et turbidité
plot(hydro_num$hauteur_eau.cm., hydro_num$turbidite, pch = 16,
     xlab = "Hauteur d'eau (cm)", ylab = "Turbidité", log = "y")

cor.test(hydro_num$hauteur_eau.cm., hydro$turbidite, method = "spearman")

#Non pas de lien dans ces données 

###et pour les 2 turbidité=500 à Sigean, quelle hauteur en eau 
hydro_num$hauteur_eau.cm.[hydro_num$turbidite==500]
# on a des valeurs de 7 et 5 en hauteur en eau pour les 2 sites à turbidité = 500 
mean(hydro_num$hauteur_eau.cm.)
min(hydro_num$hauteur_eau.cm.)
head(sort(hydro_num$hauteur_eau.cm.), 4)

hydro_num$turbidite[hydro_num$hauteur_eau.cm.==5]

# Bon ben pas de lien simple direct entre la turbidité et la hauteur en eau 


### et lien entre salinité et hauteur en eau
plot(hydro_num$hauteur_eau.cm., hydro_num$salinite.g.L., pch = 16,
     xlab = "Hauteur d'eau (cm)", ylab = "Salinité g/L", log = "y")

cor.test(hydro_num$hauteur_eau.cm., hydro_num$salinite.g.L., method = "spearman")

###Non pas de corrélation 


###Nombre de lagunes sans algues : 
sum(env$richesse_algues==0)
###Nombre de lagunes sans macrophytes : 
sum(env$richesse_macro==0)

cor(hydro_num$temperature, hydro_num$hauteur_eau.cm.)

###Nombre de lagunes sans algues NI macrophytes 
sum(env$richesse_algues == 0 & env$richesse_macro == 0)
### 3 lagunes sans rien 
which(env$richesse_algues == 0 & env$richesse_macro == 0)



####Puisque lien logique entre chlA et P (avec le phytoP) et que possiblement 
#certains sites + enrichis que d'autres avec +/- agri et viticulture +
# pâtures + tourisme et urbanisation --> essayer en log et sans log
plot(chla ~ P, data = env, log = "xy", col = couleurs[site], pch = 19,
     cex = 1 + richesse_macro / 2,
     xlab = "Phosphates (µM)", ylab = "Chlorophylle a")


