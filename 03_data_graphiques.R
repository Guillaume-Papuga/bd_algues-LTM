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
algues = read.csv("data/processed/1_Final/algues_final2.csv")
hydro = read.csv("data/processed/1_Final/hydro_final.csv")
sediment = read.csv("data/processed/1_Final/sediment_final.csv")
sels = read.csv("data/processed/1_Final/sels_final.csv")

setdiff(algues$code, macrophytes$code)
#On est bon 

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
env$richesse_algues = rowSums(algues)
env$richesse_macro = rowSums(macro_pa( -1])

dim(env)        # 51 lagunes ou 50

# Une clr par site (palette Okabe-Ito OK pour les daltoniens)
couleurs = palette.colors(8, "Okabe-Ito")
names(couleurs) = levels(env$site)
col_site = couleurs[env$site]        # la couleur de chaque lagune

# Les variables environnementales qu'on va explorer
#' La salinité mais NA pour SIG_GSA_04 (OFL) 
var_env = c("conductivite.mS.cm.", "hauteur_eau.cm.", "turbidite", "temperature", "chlorophylleA",
            "silicates", "nitrites", "phosphates", "nitrates", "ammonium",
            "Matière.organique", "Azote", "P2O5.TOTAL", "Calcaire.Total", "Fer.DTPA",
            "Argile", "LimonsFins", "SablesGrossiers", "Masse.volumique", "C/N")


###10. Déscription données : asymétrie 

# f° pour istogrammes de toutes les variables dans une même fenêtre


###11. Comment les var varient entre les sitesd'études

# Boxplot par var, 1 grp par site, tout dans une même fenêtre


# Richesse algues et macrophytes par site

#' IMPORTANT PEC origine --> une différence d'algues entre sites peut venir de l'observateur et pas de la lagune


###12. Corrélations entre var

