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
# pâtures + tourisme et urbanisation 

####Graphe qui mmontre la richesse par lagune et par site (clr) sur échelle log 
#en fonction de la concentration en phosphates et en ChlA

#avec échelle log pour macrophytes
sites=factor(env$site)   
cols=unname(palette.colors(palette = "Okabe-Ito"))[2:(nlevels(sites) + 1)] #permet de choper les couleurs 
#couleurs OK pour daltoniens 
#Tout sauf le noir
par(mar = c(5, 4, 4, 8), xpd = TRUE) #pour avoir la bonne taille de graphe, et pour pouvoir sortir la légende du graphique sinon ça cache
plot(env$chlorophylleA~env$phosphates, log = "xy", #pour avoir les graduations sur échelle logarithmique
     col = cols[sites], #j'applique ma couleur
     pch = 19, cex = 1 + env$richesse_macro / 2,
     xlab = "Phosphates (µM, échelle log)", ylab = "Chlorophylle a (échelle log)",
     main = "Richesse en macrophytes par lagunes et sites (clr) \n classées en fonction des phosphates et de la clrA" )

legend("topright", inset = c(-0.37, 0), legend = levels(sites), col = cols,
       pch = 19, bty = "n", title = "Site")


#avec échelle log pour algues
par(mar = c(5, 4, 4, 8), xpd = TRUE) #pour avoir la bonne taille de graphe, et pour pouvoir sortir la légende du graphique sinon ça cache
plot(env$chlorophylleA~env$phosphates, log = "xy", #pour avoir les graduations sur échelle logarithmique
     col = cols[sites], #j'applique ma couleur
     pch = 19, cex = 1 + env$richesse_algues / 2,
     xlab = "Phosphates (µM, échelle log)", ylab = "Chlorophylle a (échelle log)",
     main = "Richesse en algues par lagunes et sites (clr) \n classées en fonction des phosphates et de la clrA")

legend("topright", inset = c(-0.37, 0), legend = levels(sites), col = cols,
       pch = 19, bty = "n", title = "Site")

sum(env$richesse_algues)
sum(env$richesse_macro)

###toutes lagunes comprises, on tombe sur 2x plus d'espèces d'algues que de macrophytes
# 118 VS 60

### COMMENTAIRES
#'
#'
#'
#'
#'
#'



##### Sous-jeu de données par site comparaison algues VS macrophytes 
## 1. Richesse par site pour chaque groupe
occ_alg   <- tapply(env$richesse_algues, sites, sum)
occ_macro <- tapply(env$richesse_macro,  sites, sum)

# rapport global (le "patron" de référence)
ratio_global <- sum(occ_alg) / sum(occ_macro)
ratio_global
#on revoit bien qu'on a quasi 2x plus d'algues toutes lagunes confondues

# rapport par site
ratio <- occ_alg / occ_macro
round(ratio, 3)
# sigean = 0 car pas du tout d'algues 
#pour Canet St Nazaire, potentiellement un des plus eutrophisés
# on a 3 fois plus d'espèces d'algues que de macrophytes 
# mais attention on n'a pas les abondances ni les recouvrement 
# donc veut rien dire



##################################################################"
#'Tableau qui résume pour chaque espèce / genre d'algues et de macrophytes
#'dans quel(s) site(s) on les a vues 
#'pour voir si une espèce / un genre est uniquement à un endroit par ex
#'##################################################################"

##### Tableau : dans quel(s) site(s) chaque taxon a été trouvé

## 1. Récupérer le site de chaque lagune depuis env, via le code
site_alg=env$site[match(algues$code, env$code)]
site_macro=env$site[match(macrophytes$code, env$code)]
sum(is.na(site_alg)); sum(is.na(site_macro))   # doit donner 0 et 0
#OK

## 2. Ne garder que les colonnes de taxons
esp_alg=algues[, -1]                       # espèces à partir de la colonne 2
esp_alg=esp_alg[, !(names(esp_alg) %in% c("richesse_algues", "source"))]

esp_macro=macrophytes[, 3:ncol(macrophytes)] # espèces à partir de la colonne 3
esp_macro=esp_macro[, !(names(esp_macro) %in% "richesse_macro")]

## 3. Pour chaque taxon : liste des sites où il est présent = avec Claude
liste_sites <- function(esp, site, groupe) {
  res <- data.frame(taxon = colnames(esp), groupe = groupe)
  res$sites   <- sapply(esp, function(x) paste(sort(unique(as.character(site[which(x > 0)]))), collapse = ", "))
  res$n_sites <- sapply(esp, function(x) length(unique(site[which(x > 0)])))
  res
}
#OK

tab_taxons=rbind(liste_sites(esp_alg,   site_alg,   "Algue"),
                    liste_sites(esp_macro, site_macro, "Macrophyte"))
tab_taxons=tab_taxons[order(tab_taxons$groupe, tab_taxons$taxon), ]
tab_taxons

###Retirer les espèces ou taxons jamais rencontrés (donc avec n_sites=0)
tab_taxons=tab_taxons[tab_taxons$n_sites > 0, ]
nrow(tab_taxons)

# nombre de taxons restants : 27 en comptant "algue épiphyte de caillou"

write.csv(tab_taxons, "data/processed/1_Final/taxons_par_site.csv",
          row.names = FALSE, fileEncoding = "UTF-8")

#je veux le reprendre au format excel 
library(writexl)
write_xlsx(tab_taxons, "output/figure/tableau_taxons.xlsx")

####Commentaire : 
#' on a des espèces retrouvées dans la plupart des sites (>= 5/8) : 
#' - Cladophora.vagabunda
#' - Ulva.intestinalis
#' - Vaucheria.cf.dichotoma
#' - Althenia.filiformis
#' - Ruppia.maritima
#'  == espèces courantes 

#' et on a des espèces/taxons qu'on retrouve a contrario dans seulement 1 site sur les 8 =
#' - Binuclearia.sp.
#' - Callithamnion.corymbosum
#' - Ceramium.ciliatum
#' - Cf.Ulothrix
#' - Chaetomorpha.lima
#' - Diatoma.ou.algue.beue
#' - Ectocarpaceae.sp.
#' - Mougeotia.sp.
#' - Ulva.rigida
#' - Chara.canescens
#' - Riella.sp.
#' - Ruppia.sp (même que Ruppia maritima peut-être ?)
#' - Tolypella.hispanica
#' 

##################################################################"
#' Utilisation de ce tableau pour résumer l'info de composition en présence/absence
#'##################################################################"
tab_taxons=read.csv("data/processed/1_Final/taxons_par_site.csv", fileEncoding = "UTF-8")


## 1. Nombre de taxons et à quel point ils sont répandus
table(tab_taxons$groupe)                    # nb de taxons par groupe = 19 algues et 8 macrophytes
table(tab_taxons$n_sites, tab_taxons$groupe)       # nb de taxons vus dans 1, ou X sites
###COMMENTAIRE IMPORTANT ECOLOGIE DES COMM : 
#' La richesse en algues est > 2.4 X supérieure à celle des macrophytes (19 contre 8 taxons), 
#' mais les deux groupes ont globalement la même structure d'occurrence : 
#' environ 50% des taxons dans chaque groupe est observée dans un seul site, 
#' alors qu'une petite partie des taxons (Cladophora vagabunda, Vaucheria cf. dichotoma, Althenia filiformis, 
#' Ruppia maritima) est présent dans la majorité des sites
#' = TYPIQUE


## 2. Nombre de taxons par site et par groupe (Avec Claude)
lst <- strsplit(tab_taxons$sites, ", ")     # découpe la colonne "sites" en liste
table(rep(tab_taxons$groupe, lengths(lst)), unlist(lst))
#' les plus déséquilibrés sont : 
#' --> Canet St Nazaire avec entre 4 et 5 fois plus d'espèces d'algues que d'espèces de macrophytes
#' Orpellières avec que des sp d'algues
#' --> et Sigean avec aucune algue et 3 sp de macrophytes 
#' Plus de RS en algues dans : CAN, Grande camargue, Orpellières, petit Bagnas
#' Plus de RS en macrophytes dans Sigean seulement (car aucune algue, et RS macro = 3)

#' MAIS pas le même nombre de lagunes comparées par site

## 3. Taxons vus dans un seul site, par site et par groupe
exclu=tab_taxons[tab_taxons$n_sites == 1, ]
table(exclu$groupe, exclu$sites)
#' Sortie OK : 10 algues + 4 macrophytes exclusifs
#'DONC on a : 
#'#---------
#'-> L'étang de Pissevaches dont la seule exclu est l'algue épiphyte caillou dont on se fiche
#' La Grande Motte et Sigean sont absents du tableau = 0 taxon exclusif (à rajouter
#' avec des 0 si on présente le tableau peut-être pour pas qu'on croit qu'ils sont zappés)
#'
#' ATTENTION : une partie des exclusivités tombe après nettoyage nomenclature
#' - Pissevaches : seule exclu = "Algue épiphyte de caillou" --> pas un taxon
#' - Orpellières : 1 des 2 exclus = "Diatoma ou algue bleue" --> identif incertaine
#' - Grande Camargue : macrophyte exclu = Ruppia sp --> potentiellement R. maritima
#'   (si on fusionne, plus d'exclu macrophyte pour Grande Camargue)
#' --> à régler AVANT de figer les chiffres 
#'
#' IMPORTANT ++ : 2 patrons symétriques
#'
#' 1= Canet St Nazaire = site des algues exclusives (3)
#'    Chaetomorpha lima, Mougeotia sp., Ulva rigida
#'    Ulva et Chaetomorpha = connues pour proliferation en milieu enrichi
#'    --> va dans le sens d'un site + eutrophisé (cohérent avec fortes valeurs
#'    de phosphates et chlA sur les graphes) 
#'
#' 2=Salins du Relais = site des macrophytes exclusifs (3)
#'    Chara canescens, Riella sp., Tolypella hispanica
#'    = characées + hépatique aquatique, typiques lagunes temporaires
#'    saumâtres à salées, souvent patrimoniales : chercher si celles-ci le sont dans notre context
#'    
#'
#' Ici on a des exclusivités = 
#' -->  dépendant effort d'échantillonnage 
table(env$site)  # cb de lag échantillonnées dans chaq site --> va de 5 à 9
#' --> écrire "observé slmt dans ce sitee"
#'     = signifie pas que le taxon ou l'sp n'est pas réellement présent dans les autres lagunes/sites
#'     
#'     
#'##################################################################"
#' Utilisation de tab_taxon pour le représenter sous forme de diagramme horizontal 
#' avec chaq sp sur axe Y et nbr de sites dans lesquels observée en X
#' pour montrer visuellement à quel point répandue dans la zone étudiée 
#'##################################################################"  
#'
library(ggplot2)
library(dplyr)
library(stringr)

#avec claude
df <- tab_taxons %>%
  arrange(desc(groupe), n_sites) %>%
  mutate(taxon = factor(taxon, levels = unique(taxon)))
#en écrivant DANS les barres pour que ça dégueule pas de tous les côtés 
p <- ggplot(df, aes(x = n_sites, y = taxon, fill = groupe)) +
  geom_col() +
  geom_text(aes(label = sites), hjust = 1, nudge_x = -0.08, size = 3) +
  scale_fill_manual(values = c("Algue" = "lightblue", "Macrophyte" = "lightgreen")) +
  scale_x_continuous(breaks = 0:6, expand = c(0, 0)) +
  theme_minimal() +
  theme(legend.position = "bottom")
p
ggsave("output/figure/histogramme_taxons.png", p,
       width = 14, height = 8, dpi = 300)
###C'est gagné ça fonctionne !



####Essai avec une autre version sous forme de tableau pour que ce soit plus clair --> avec claude
library(ggplot2)

# 1. Compter dans combien de lagunes chaque taxon est présent
n_lag <- c(colSums(esp_alg > 0), colSums(esp_macro > 0))
#  esp_alg > 0      -> transforme le tableau en VRAI/FAUX (présent ou non)
#  colSums(...)     -> compte les VRAI par colonne = nb de lagunes par taxon
#  c(..., ...)      -> met algues et macrophytes bout à bout dans un seul vecteur

names(n_lag) <- trimws(gsub("\\.", " ", names(n_lag)))
#  gsub("\\.", " ", ...) -> remplace les points par des espaces ("Ulva.rigida" -> "Ulva rigida")
#  trimws(...)           -> enlève l'espace en trop à la fin ("Riella sp " -> "Riella sp")

# 2. Construire le tableau pour le graphique : une ligne = un taxon présent dans un site
lst <- strsplit(tab_taxons$sites, ", ")
#  découpe "Canet St Nazaire, Sigean" en deux noms séparés

d <- data.frame(taxon  = trimws(gsub("\\.", " ", rep(tab_taxons$taxon, lengths(lst)))),
                groupe = rep(tab_taxons$groupe, lengths(lst)),
                site   = unlist(lst))
#  lengths(lst)  -> nb de sites de chaque taxon
#  rep(...)      -> répète le nom du taxon (et son groupe) autant de fois qu'il a de sites
#  unlist(lst)   -> met tous les noms de sites à la suite
#  => une ligne par couple taxon-site, avec les noms de taxons nettoyés comme au-dessus

# 3. Ajouter la richesse à côté du nom de site
n_sp     <- table(d$site)       # nb de taxons par site
n_lagune <- table(env$site)     # nb de lagunes par site (une ligne de env = une lagune)
d$site   <- paste0(d$site, " (RS ", n_sp[d$site], " ; Lag ", n_lagune[d$site], ")")
#  ex. "Canet St Nazaire (RS 11 ; Lag 6)"

# 4. Ajouter le nb de lagunes à côté du nom de taxon
d$taxon <- paste0(d$taxon, " (", n_lag[d$taxon], ")")
#  va chercher dans n_lag le chiffre du taxon et le colle : "Ulva rigida" -> "Ulva rigida (2)"

# 5. Ranger les taxons
d$taxon <- reorder(d$taxon, d$taxon, length)
#  trie les taxons selon leur nb de sites : les plus répandus en haut du graphique


ggplot(d, aes(site, taxon, fill = groupe)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  facet_grid(groupe ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = c(Algue = "#56B4E9", Macrophyte = "#009E73"), guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1),
        axis.text.y  = element_text(face = "italic"),
        panel.grid   = element_blank(),
        strip.text.y = element_text(angle = 0, face = "bold"))

ggsave("output/figure/taxons_par_site_tableau.png", width = 8, height = 8, dpi = 300)
