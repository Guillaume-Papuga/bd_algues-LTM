##############################################################"
#' Biodiv-data
#' Groupe Algues 
#' Bonnaudet ; Fraboulet 
#' 2026-2027
#'Modèles avec Phosphates et ChlA + temporel
#'données de Valentine Anstett
#' ####################################################"
#' 
#' Objectifs : 
#' modèle Phosphates et chlorophylle A qui prend en compte la temporalité 
#' et qui vise à trouver un lien ou des dynamiques +/- similaires ou opposées 
#' entre eutrophisation de l'eau et eutro du sol 
#' 
#'Eutrophisation du sédiment et de l'eau dans le temps
#'
#' Q° :
#' Le P accumulé dans le sédiment qui sèche des LTM entretient-il une eutroph° chronique de l'eau (phosphates
#'puis chlorophylle a), et est-ce que cette eutrophisation
#' se répercute sur les communautés de macro et d'algues ?
#'
#'Objectifs 
#'  1. P sédiment VS phosphates eau sur les 6 campagnes
#'2: Eqt-ce que l'eutroph° de l'eau est persistante (propre à chaque lag) ?
#'  3: est-ce qu'on peut trouver une chaîne d'effet P sédiment -> phosphates -> ChlA ?
#'  4: Les communautés de 2025 répondent-elles + au P du sédiment ou aux phosphates de l'eau ?

library(lme4)    
library(vegan)  

#### 0: charger données 
# Sels : 6 campagnes (de 2023-12 à 2025-05), sans connexions "co"
sel <- read.csv("data/processed/data_sel.csv")
sel <- sel[!grepl("_co", sel$ID_LAG), ]
names(sel)[names(sel) == "ID_LAG"] <- "code"

# Hydro : même campagnes, on garde la chlorophylle a
hydro <- read.csv("data/processed/data_hydro_2023_2025.csv")
names(hydro)[names(hydro) == "date_releve"] <- "date"

# Sédiment : 1 seul prélèvement par lagune
sed <- read.csv("data/processed/data_mineraux.csv")
names(sed)[1] <- "code"
sed$code[sed$code == "OBR_ORP_01"] <- "ORB_ORP_01"   # faute de frappe

# Un seul tableau : 1 ligne = 1 lagune à 1 date
d <- merge(sel, hydro[, c("code", "date", "chlorophylleA")], by = c("code", "date"), all.x = TRUE)
d <- merge(d, sed[, c("code", "P2O5.TOTAL")], by = "code")

# Log des concentrations (distributions très asymétriques)
d$log_PO4  <- log10(d$phosphates)
d$log_chlA <- log10(d$chlorophylleA)

# P du sédiment centré-réduit : l'effet se lit "pour +1 écart-type de P"
d$P_sed <- as.numeric(scale(d$P2O5.TOTAL))

d$date <- factor(d$date)
nrow(d); length(unique(d$code)); table(d$date)
# 285 relevés, 52 lagunes, 8 sites, 6 campagnes
# chlA absente en 2023-12 -> les étapes avec chlA utilisent 5 campagnes


### 1: P sédiment -> phosphates de l'eau 
#' Modèle mixte : campagne en effet fixe (différences entre dates),
#' lagune dans site en effet aléatoire (pls sur une même lagune, pls lag ds le même site...)
m1 <- lmer(log_PO4 ~ P_sed + date + (1 | Site/code), data = d)
summary(m1)$coefficients
# P_sed : +0.26 (t ~ 5) ; mars 2025 = campagne la plus pauvre, mai 2025 la plus riche -> les lagunes au sédiment riche en P
# ont plus de phosphates dans l'eau, toutes campagnes confondues

# Vérification : l'effet ne vient pas seulement de Canet (site le plus enrichi)
m1b <- update(m1, data = d[d$Site != "Canet St Nazaire", ])
summary(m1b)$coefficients["P_sed", ]
# toujours positif et net (t ~ 5.5) -> effet robuste

# L'effet du sédiment change-t-il selon la campagne ?
m1c <- lmer(log_PO4 ~ P_sed * date + (1 | Site/code), data = d)
anova(m1, m1c)
# p ~ 0.73 : pas d'interaction -> l'effet du sédiment est le même à chaque campagne


#### 2. Eutrophisation persistante ? 
#' Part de la variance des phosphates due au site, à la lagune, ou à la date
m0 <- lmer(log_PO4 ~ date + (1 | Site/code), data = d)
vc <- as.data.frame(VarCorr(m0))
vc$part <- round(vc$vcov / sum(vc$vcov), 2)
vc[, c("grp", "part")]
# 42 % site, 32 % lagune, 26 % résiduel (variations dans le temps)
# -> l'eutrophisation de l'eau est surtout une propriété stable de la lagune


### 3: Chaîne P sédiment -> phosphates -> ChlA
dc <- d[!is.na(d$log_chlA), ]

# Effet total du sédiment sur la chlA
m3a <- lmer(log_chlA ~ P_sed + date + (1 | Site/code), data = dc)
# Même modèle en ajoutant les phosphates
m3b <- lmer(log_chlA ~ P_sed + scale(log_PO4) + date + (1 | Site/code), data = dc)

summary(m3a)$coefficients["P_sed", ]
summary(m3b)$coefficients[c("P_sed", "scale(log_PO4)"), ]
# Sans PO4 : le sédiment augmente la chlA (t ~ 3.6)
# Avec PO4 : les phosphates portent l'effet (t ~ 7.7), le sédiment n'a plus d'effet propre (t ~ 1.5)
# -> l'effet du sédiment sur la chlA passe par les phosphates de l'eau


#### 4: Communautés 2025 : sédiment ou eau ? 
env <- read.csv("data/processed/1_Final/env.csv")
mac <- read.csv("data/processed/1_Final/macrophytes_pa_final.csv")
alg <- read.csv("data/processed/1_Final/algues_final.csv")

# Phosphates "chroniques" = moyenne 2023-2025 de chaque lagune
chron <- aggregate(log_PO4 ~ code, data = d, FUN = mean)
names(chron)[2] <- "log_PO4_chron"
env <- merge(env, chron, by = "code")

# Tableaux d'espèces dans le même ordre que env
M <- mac[match(env$code, mac$code), -(1:2)]                     # sans code et "algues"
A <- alg[match(env$code, alg$code), !(names(alg) %in% c("code", "source"))]

# RDA partielle (effet du site retiré) sur les lagunes non vides
rda_P <- function(Y, x) {
  k  <- rowSums(Y) > 0
  Yh <- decostand(Y[k, ], "hellinger")
  r  <- rda(Yh ~ x[k] + Condition(factor(env$site[k])))
  c(R2adj = round(RsquareAdj(r)$adj.r.squared, 3), p = anova(r)$`Pr(>F)`[1])
}

rbind(P_sediment   = rda_P(M, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(M, log10(env$phosphates)),
      PO4_chronique = rda_P(M, env$log_PO4_chron))
# Macrophytes : seul le P du sédiment est significatif (R2adj = 0.044, p ~ 0.02)
# -> plantes enracinées : elles répondent au sédiment plutôt qu'à l'eau

rbind(P_sediment   = rda_P(A, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(A, log10(env$phosphates)),
      PO4_chronique = rda_P(A, env$log_PO4_chron))
# Algues : même patron, plus faible (P sédiment R2adj = 0.024, p ~ 0.01 ; PO4 de l'eau non)
# -> les deux groupes répondent au stock du sédiment plutôt qu'à l'eau


#Graphiques +++ et Résumé des results 