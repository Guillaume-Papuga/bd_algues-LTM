###### 07 - essai ACP fonctionnelle 
##############################################################"
#' Biodiv-data
#' Groupe Algues 
#' Bonneaudet ; Fraboulet 
#' 2026-2027
#'Essais pour faire une ACP fonctionnelle  
#'données de Valentine Anstett
#' ####################################################"
#' 
#' 
#' Principe : Plutôt que de traiter chaque point de mesure comme une variable 
#' isolée, la méthode considère la courbe entière comme un objet unique
#' 
#' 
#' # ACP fonctionnelle (FPCA) d'une variable hydro
#'
#' Principe : pour chaque lagune, on a une courbe qui correspond à la variation de la 
#' variable au fil des campagnes. La FPCA calcule la courbe moyenne, puis résume les différences
#' entre lagunes créant des axes synthétiques. Pour chaque lagune ça calcule ensuite un score par axe
#'
#' On fait une variable à la fois : pour en traiter une autre, il suffit de
#' changer le nom à l'étape 3 et de relancer le script.

#' ## 0. Charger le package 
library(fdapace)

#' ## 1. Créer le dossier où ranger les résultats
dir.create("data/processed/processed_PCAfunct", showWarnings = FALSE)

#' ## 2. Lire le tableau hydro (une ligne = une lagune à une date)
#' check.names = FALSE garde les noms de colonnes tels quels, par exemple "salinite(g/L)".
hydro=read.csv("data/processed/data_hydro_2023_2025.csv", check.names = FALSE)

#' ## 3. Choisir la variable à analyser et le nom court utilisé pour les fichiers
variable="salinite(g/L)"
nom="salinite"

#' ## 4. Transformer les dates en nombre de jours depuis la première campagne
#' La FPCA a besoin d'un temps sous forme de nombre (jours depuis le premier passage).
#' Les dates sont au format année-mois ("2023-12") : il manque le jour, donc R
#' ne peut pas les lire. On place chaque relevé au premier du mois en ajoutant "-01".

head(hydro$date_releve) # format d'origine : "2023-12" = c'est pas bon, R le comprend pas comme une date
hydro$date <- as.Date(paste0(hydro$date_releve, "-01"))    # "2023-12" devient "2023-12-01" - on met le 1er du mois pour ajouter un jour
summary(hydro$date)                                        # vérifier qu'il n'y a pas de NA

#' Nombre de jours écoulés depuis la première campagne (la première campagne = 0).
hydro$jour <- as.numeric(hydro$date - min(hydro$date, na.rm = TRUE))
summary(hydro$jour)

#' ## 5. On doit garder seulement les lignes où la variable a été mesurée
#' D'abord, forcer la variable en nombres : un texte comme "OFL" (appareil
#' hors gamme) devient NA. Puis trier par lagune et par date, pour que
#' chaque courbe soit dans l'ordre.
hydro[[variable]] <- as.numeric(hydro[[variable]])
d <- hydro[!is.na(hydro[[variable]]) & !is.na(hydro$jour), ]
d <- d[order(d$code, d$jour), ]
d
#' ## 6. On doit retirer les lagunes qui ont moins de 8 mesures (parce que les courbes seront trop incertaines)
nb_mesures=table(d$code)
nb_mesures
###on voit déjà que c'est impossible,on va perdre toutes les lagunes 
nb_mesures[nb_mesures < 8]                        # affiche les lagunes retirées
d <- d[d$code %in% names(nb_mesures)[nb_mesures >= 8], ]

####Effectivement on perd TOUTES les lagunes. 
###Donc à moins de combiner les lagunes d'un même site pour comparer les sites 
#entre eux ça ne sert à rien ; mais il y a tellement de variabilité intra-sites que ce serait 
# bête de toute rassembler ? 

