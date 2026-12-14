##############################################################"
#' Biodiv-data
#' Groupe Algues 
#' Bonnaudet ; Fraboulet 
#' 2026-2027
#'Modèles avec Phosphates et ChlA + temporel
#'données de Valentine Anstett
#' ####################################################"
set.seed(123) 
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
sel=read.csv("data/processed/data_sel.csv")
sel=sel[!grepl("_co", sel$ID_LAG), ]
names(sel)[names(sel) == "ID_LAG"]="code"

# Hydro : même campagnes, on garde la chlorophylle a
hydro=read.csv("data/processed/data_hydro_2023_2025.csv")
names(hydro)[names(hydro) == "date_releve"]="date"

# Sédiment : 1 seul prélèvement par lagune
sed=read.csv("data/processed/data_mineraux.csv")
names(sed)[1]="code"
sed$code[sed$code == "OBR_ORP_01"]="ORB_ORP_01"   # faute de frappe

# Un seul tableau : 1 ligne = 1 lagune à 1 date
d=merge(sel, hydro[, c("code", "date", "chlorophylleA")], by = c("code", "date"), all.x = TRUE)
d=merge(d, sed[, c("code", "P2O5.TOTAL")], by = "code")

# Log des concentrations (distributions très asymétriques)
d$log_PO4 =log10(d$phosphates)
d$log_chlA=log10(d$chlorophylleA)

# P du sédiment centré-réduit : l'effet se lit "pour +1 écart-type de P"
d$P_sed=as.numeric(scale(d$P2O5.TOTAL))

d$date=factor(d$date)
nrow(d); length(unique(d$code)); table(d$date)
# 285 relevés, 52 lagunes, 8 sites, 6 campagnes
# chlA absente en 2023-12 donc les étapes avec chlA utilisent 5 campagnes pour tous 
#au lieu de 6 


### 1: P sédiment -> phosphates de l'eau 
#' Modèle mixte : campagne en effet fixe (différences entre dates),
#' lagune dans site en effet aléatoire (pls sur une même lagune, pls lag ds le même site...)
m1=lmer(log_PO4 ~ P_sed + date + (1 | Site/code), data = d)
summary(m1)$coefficients
# P_sed : +0.26 (t ~ 5) ; mars 2025 = campagne la plus pauvre, mai 2025 la plus riche -> les lagunes au sédiment riche en P
# ont plus de phosphates dans l'eau, toutes campagnes confondues
cor(d$log_PO4, d$P_sed)
# Vérification : l'effet ne vient pas seulement de Canet (le plus riche +++)
m1b=update(m1, data = d[d$Site != "Canet St Nazaire", ]) #on refait sans CAN
summary(m1b)$coefficients["P_sed", ]
# toujours positif et net (t ~ 5.5)
#effet robuste, m^meme sans le site le + enrichi on a des lagunes avec bcp de phosphates 
# dans l'eau quand le sédiment est riche en P 
#

#Est-ce que l'effet du sédiment change en fonction de la campagne ? 
m1c=lmer(log_PO4 ~ P_sed * date + (1 | Site/code), data = d)
anova(m1, m1c)
# p=0.73 : pas d'interaction=l'effet du sédiment est le même à chaque campagne

# Résidus des modèles mixtes (nuage sans forme + points alignés sur la droite = OK)
plot(m1); qqnorm(resid(m1)); qqline(resid(m1))
#OK
plot(m3a); qqnorm(resid(m3a)); qqline(resid(m3a))
#OK
plot(m3b); qqnorm(resid(m3b)); qqline(resid(m3b))
#OK
plot(m3c); qqnorm(resid(m3c)); qqline(resid(m3c))
#OK


################################################################################"
#'Peu importe la campagne, quand on a un sédiment riche en P on a une eau dans les lagunes 
#' riche en phosphates ; et le lien est robuste et reste stable même quand on retire le site le + riche
#' ########################################################################################
#' 

#### 2. Eutrophisation persistante ? 
#' Proportioin de la variance des phosphates due au site, à la lagune, ou à la date
m0=lmer(log_PO4 ~ date + (1 | Site/code), data = d)
vc=as.data.frame(VarCorr(m0))
vc$part=round(vc$vcov / sum(vc$vcov), 2)
vc[, c("grp", "part")]
# 42% de la variation en phosphates viennent des différences entre sites - mais que 8 sites
#'32% viennent des différences entre lagunes ! 
#' et il reste 26% résiduels 
confint(m0, oldNames = FALSE)   # IC des écarts-types (sd_...) 
#' ############################################################################################################"
#' Ca signifie que : 
#' Une fois l'effet de la campagne pris en compte :
#' la géographie (qui comprend aussi BV, gestion de l'eau +histoire) explique 
#' la plus grande part mais qu'il y a une variation de conditions entre lagunes au sein d'un même site,
#' donc intra-site, qui explique quasi autant (3/4) que l'inter-sites
#' 
#' DONC oui, l'eutrophisatoion dure dans le temps
#' - les lagunes riches en P le restent d'une campagne à l'autre
#' - 74% vient du lieu à +/- grande échelle et pas du moment où ça a été échantillonné (campagne fixe)
#' ############################################################################################################"



### 3: Chaîne P sédiment -> phosphates -> ChlA
dc=d[!is.na(d$log_chlA), ]

# Effet total du sédiment sur la chlA
m3a=lmer(log_chlA ~ P_sed + date + (1 | Site/code), data = dc)
# Même modèle en ajoutant les phosphates
m3b=lmer(log_chlA ~ P_sed + scale(log_PO4) + date + (1 | Site/code), data = dc)

summary(m3a)$coefficients["P_sed", ]
summary(m3b)$coefficients[c("P_sed", "scale(log_PO4)"), ]
# Sans PO4: le P sédiment est associé à une hausse de la chlA (t ~ 3.6)
# Avec PO4: les phosphates portent l'effet (t ~ 7.7), le sédiment n'a plus d'effet propre (t ~ 1.5)
# == DONC l'effet du sédiment sur la chlA passe par les PO4 dans l'eau

#il me manque l'effet ici Psed--> PO4
m3c <- lmer(scale(log_PO4) ~ P_sed + date + (1 | Site/code), data = dc)
summary(m3c)$coefficients["P_sed", ]
#Le Psed est associé à la hausse du PO4 dans l'eau(t ~ 4.5)
#Donc j'ai tous les éléments de ma chaîne 

#' Médiation complète : sédiment -> PO4 (t = 4.5) -> chlA (t = 7.7)
#' Effet total du sédiment sur chlA significatif (t = 3.6), effet direct non significatif une fois PO4 ajouté (t = 1.5)
#' -> Compatible avec une chaîne P sédiment -> PO4 eau -> chlA
#' MAIS sens non démontré parce que le PhytoP qui sédimente peut aussi enrichir le sédiment!

#' Je veux ajouter le FerDTPA qui représente les engrais lessivés vers les LTM dans nos données 
#' test des liens entre FerDTPA et mes différents compartiments
#' Il faut que je merge avant pour ajouter le Fer à mon tableau d 
d  = merge(d, sed[, c("code", "Fer.DTPA")], by = "code")   # ajoute le fer à chaque ligne de la lagune
dc = d[!is.na(d$log_chlA), ]                                # refaire dc pour qu'il contienne aussi le fer

# Fer -> PO4 
m4a = lmer(scale(log_PO4) ~ scale(Fer.DTPA) + date + (1 | Site/code), data = d) 
# Fer -> chlA
m4c = lmer(log_chlA ~ scale(Fer.DTPA) + date + (1 | Site/code), data = dc)
# Fer -> P sédiment : une seule valeur par lagune, donc une ligne par lagune
lag = d[!duplicated(d$code), ]
m4b = lmer(scale(P_sed) ~ scale(Fer.DTPA) + (1 | Site), data = lag)

summary(m4a)$coefficients["scale(Fer.DTPA)", ]
summary(m4b)$coefficients["scale(Fer.DTPA)", ]
summary(m4c)$coefficients["scale(Fer.DTPA)", ]


####Graphique (merci Claude)
png("figures/schema_chaine_P_sed_PO4_ChlA.png", 1800, 1100, res = 200)
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, 10), ylim = c(0, 6), axes = FALSE, xlab = "", ylab = "")
# boîtes avec mes composantes
rect(c(0.2, 3.6, 7), c(0.6, 4.2, 0.6), c(3, 6.4, 9.8), c(1.6, 5.4, 1.6), col = "grey95", border = "grey40")
text(c(1.6, 5, 8.4), c(1.1, 4.8, 1.1), c("P du sédiment", "Phosphates\n(eau)", "Chlorophylle a"), font = 2)
# sédiment <-> PO4 (double flèche)
arrows(1.8, 1.7, 4, 4.1, lwd = 3, col = "#0072B2", code = 3, length = 0.12)
text(2.2, 3.2, "t = 4.5", col = "#0072B2", font = 2)
# PO4 -> chlA : sens logique : le phytoP assimile
arrows(6, 4.1, 8.2, 1.7, lwd = 3, col = "#0072B2", length = 0.12)
text(7.8, 3.2, "t = 7.7", col = "#0072B2", font = 2)
# effet direct non significatif
arrows(3.1, 1.1, 6.9, 1.1, lwd = 2, lty = 2, col = "grey50", length = 0.12)
text(5, 1.4, "effet direct n.s. (t = 1.5)", col = "grey40", cex = 0.85)
# sens possible : sédimentation après lyse du phytoplancton (mort)
arrows(8.4, 0.45, 2.0, 0.45, lwd = 3, lty = 3, col = "#D55E00", length = 0.1)
#je veux ajouter les processus bio-physico-chimiques qui peuvent expliquer ces liens (en sens unique ou dans les 2 sens)
# 1. Sédiment <-> PO4
text(1.8, 2.6, "Relargages,\nadsorption,\nprécipitation", font = 3, cex = 0.85)
# 2. Phytoplancton -> sédiment
text(5, 0.15, "Sédimentation, lyse (rétroaction possible)", col = "#D55E00", font = 3, cex = 0.85)
# 3. PO4 -> phytoplancton
text(8.3, 2.7, "Assimilation", font = 3, cex = 0.85)
dev.off()

#### 4: Communautés 2025 : plutôt structurées par sédiment ou qualité eau ? 
env=read.csv("data/processed/1_Final/env.csv")
macro=read.csv("data/processed/1_Final/macrophytes_pa_final.csv")
algues=read.csv("data/processed/1_Final/algues_final.csv")

# Phosphates "chroniques" = moyenne 2023-2025 de chaque lagune
chron=aggregate(log_PO4 ~ code, data = d, FUN = mean)
names(chron)[2]="log_PO4_chron"
env=merge(env, chron, by = "code")

# Tableaux d'espèces dans le même ordre que env
M=macro[match(env$code, macro$code), -(1:2)]                     # sans code et "algues"
A=algues[match(env$code, algues$code), !(names(algues) %in% c("code", "source"))]

# RDA partielle (effet du site retiré) sur les lagunes non vides
rda_P=function(Y, x) {
  k =rowSums(Y) > 0
  Yh=decostand(Y[k, ], "hellinger")
  r =rda(Yh ~ x[k] + Condition(factor(env$site[k])))
  c(R2adj = round(RsquareAdj(r)$adj.r.squared, 3), p = anova(r)$`Pr(>F)`[1])
}

rbind(P_sediment   = rda_P(M, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(M, log10(env$phosphates)),
      PO4_chronique = rda_P(M, env$log_PO4_chron))
# Macrophytes : seul le P du sédiment est significatif (R2a = 0.044, p ~ 0.02)
# == logiq = plantes fixées substrat : elles répondent au sédiment plutôt qu'à l'eau

rbind(P_sediment   = rda_P(A, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(A, log10(env$phosphates)),
      PO4_chronique = rda_P(A, env$log_PO4_chron))
# Algues : même patron, plus faible (P sédiment R2adj = 0.024, p ~ 0.01 ; PO4 de l'eau non)
# -> les deux groupes répondent au stock du sédiment plutôt qu'à l'eau

####uniquement sur relevés de phosphates 2025 pour éviter de moyenner les données sur des commus qui répondent relativement rapidement a priori

env=read.csv("data/processed/1_Final/env.csv")
macro=read.csv("data/processed/1_Final/macrophytes_pa_final.csv")
algues=read.csv("data/processed/1_Final/algues_final.csv")

# Tableaux d'espèces dans le même ordre que env
M=macro[match(env$code, macro$code), -(1:2)]                     # sans code et "algues"
A=algues[match(env$code, algues$code), !(names(algues) %in% c("code", "source"))]

# RDA partielle (effet du site retiré) sur les lagunes non vides
rda_P=function(Y, x) {
  k =rowSums(Y) > 0
  Yh=decostand(Y[k, ], "hellinger")
  r =rda(Yh ~ x[k] + Condition(factor(env$site[k])))
  c(R2adj = round(RsquareAdj(r)$adj.r.squared, 3), p = anova(r)$`Pr(>F)`[1])
}

# Macrophytes
rbind(P_sediment   = rda_P(M, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(M, log10(env$phosphates)))

# Algues
rbind(P_sediment   = rda_P(A, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(A, log10(env$phosphates)))

#même schéma = c'est le P du sédiment qui structure 
#pour les algues, peut-être que ça vient du fait que le P du sol est plus stable ou alors on a 
#des algues majoritairement fixées au substrat ? 

k  = rowSums(A) > 0
Yh = decostand(A[k, ], "hellinger")
r  = rda(Yh ~ env$P2O5.TOTAL[k] + Condition(factor(env$site[k]) + log10(env$phosphates[k])))
RsquareAdj(r)$adj.r.squared; anova(r)$`Pr(>F)`[1]

# Macrophytes
rbind(P_sediment   = rda_P(M, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(M, log10(env$phosphates)))

# Algues
rbind(P_sediment   = rda_P(A, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(A, log10(env$phosphates)))

#  Même résultat avec Jaccard au lieu de Hellinger ? (robustesse)
k = rowSums(M) > 0
anova(dbrda(vegdist(M[k, ], "jaccard", binary = TRUE) ~ env$P2O5.TOTAL[k] + Condition(factor(env$site[k]))))
#OK 

#Graphiques 
#1.b Graphique lien P du sédiment et phosphates de l'eau
library(ggplot2)
ggplot(d, aes(P2O5.TOTAL, phosphates, colour = date)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = FALSE) +
  scale_y_log10() +
  labs(x = "P2O5 du sédiment (%)", y = "Phosphates de l'eau (µM, échelle log)", colour = "Campagne") +
  theme_minimal() + 
  annotate("text", x = Inf, y = Inf, label = "cor: 0.59", hjust = 1.1, vjust = 1.0)


ggsave("figures/regress_Psed_PO4_campagnes.png", width = 8, height = 5, dpi = 300)

# 2.b Graphique maintien dans le temps de l'eutrophisation 
# Pour montrer que des sites riches en P le restent dans le temps 
# et que les concentrations en P viennent du lieu (de la lagune ou du site)
# (à 75%) peu importe le moment

###
png("figures/P_expliqué_par_lieu.png", 1600, 1200, res = 200)
part = vc$part * 100 #pourcentage de var liée à chaque élément = lieu (lagune ou site) VS pas expliqué ici
barplot(part, names.arg = c("Lagune", "Site", "Résiduel"), col = c("#56B4E9", "#0072B2", "grey80"),
        ylab = "% de variance des phosphates", ylim = c(0, 50), las = 1,
        main = "Origine des variations de phosphates dans l'eau des lagunes")
mtext("Part de la variance de log(phosphates) entre sites, entre lagunes d'un même site et résiduelle,\nune fois l'effet de la campagne retiré (modèle mixte, 6 campagnes, 2023-2025)",
      side = 3, line = -0.1, cex = 0.75)
text(seq(0.7, by = 1.2, length = 3), part + 3, paste0(part, " %"))
dev.off()

# 3.b Chaîne d'effets Psed-PO4-ChlA
# cf graphique en point 3

# 4.b commus algues et macrophytes semblent répondre plutôt au P_sed ou aux PO4 ?
# quel compartiment va impacter quels taxons on trouve ? 
R2 = matrix(c(0.044, -0.014, 0.024, 0.005), nrow = 2,
            dimnames = list(c("P sédiment (mars 2025)", "PO4 eau (mars 2025)"), c("Macrophytes", "Algues")))
p  = matrix(c(0.023, 0.825, 0.021, 0.230), nrow = 2)
R2[R2 < 0] = 0                                   # un R2 ajusté négatif s'affiche comme 0
b = barplot(R2 * 100, beside = TRUE, col = c("#E69F00", "#56B4E9"), ylim = c(0, 6),
            ylab = "% de composition expliquée (R2 ajusté)", legend.text = TRUE,
            args.legend = list(x = "topright", bty = "n"))
text(b, R2 * 100 + 0.4, ifelse(p < 0.05, "*", "n.s."))

###ou alors je joins ça à la figure 3 avec la chaîne d'effet ? Encore merci Claude
png("figures/schema_chaine_ajout_communautes.png", 1800, 1600, res = 200)
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, 10), ylim = c(-4.1, 6), axes = FALSE, xlab = "", ylab = "")
# boîtes avec mes composantes
rect(c(0.2, 3.6, 7), c(0.6, 4.2, 0.6), c(3, 6.4, 9.8), c(1.6, 5.4, 1.6), col = "grey95", border = "grey40")
text(c(1.6, 5, 8.4), c(1.1, 4.8, 1.1), c("P du sédiment", "Phosphates\n(eau)", "Chlorophylle a"), font = 2)
# sédiment <-> PO4 (double flèche)
arrows(1.8, 1.7, 4, 4.1, lwd = 3, col = "#0072B2", code = 3, length = 0.12)
text(2.2, 3.2, "t = 4.5", col = "#0072B2", font = 2)
# PO4 -> chlA
arrows(6, 4.1, 8.2, 1.7, lwd = 3, col = "#0072B2", length = 0.12)
text(7.8, 3.2, "t = 7.7", col = "#0072B2", font = 2)
# effet direct non significatif
arrows(3.1, 1.1, 6.9, 1.1, lwd = 2, lty = 2, col = "grey50", length = 0.12)
text(5, 1.4, "effet direct n.s. (t = 1.5)", col = "grey40", cex = 0.85)
# rétroaction : sédimentation après lyse du phytoplancton
arrows(8.4, 0.45, 2.4, 0.45, lwd = 3, lty = 3, col = "#D55E00", length = 0.1)
text(4.1, 0.15, "Sédimentation, lyse (rétroaction possible)", col = "#D55E00", font = 3, cex = 0.8)
# processus
text(1.8, 2.6, "Relargages,\nadsorption,\nprécipitation", font = 3, cex = 0.85)
text(8.3, 2.7, "Assimilation", font = 3, cex = 0.85)

# --- Communautés 2025 ---
rect(c(0.2, 2.8), c(-2.8, -2.8), c(2.4, 5), c(-1.8, -1.8), col = "#E8F5EE", border = "#009E73")
text(c(1.3, 3.9), c(-2.2, -2.2), c("Macrophytes", "Algues"), font = 2)
text(c(1.3, 3.9), c(-2.55, -2.55), "composition (prés./abs.)", font = 3, cex = 0.75)
# P sédiment -> communautés (significatif)
arrows(0.8, 0.55, 0.8, -1.7, lwd = 3, col = "#009E73", length = 0.12)
text(0.9, -0.6, "R²ajusté = 4,4 %\np = 0,02", col = "#009E73", font = 2, adj = 0, cex = 0.85)
arrows(1.6, 0.55, 3.4, -1.7, lwd = 3, col = "#009E73", length = 0.12)
text(3.0, -0.75, "R²ajusté = 2,4 %\np = 0,02", col = "#009E73", font = 2, adj = 0, cex = 0.85)
# phosphates de l'eau -> communautés : non significatif (flèches courbes en pointillés)
fleche_courbe = function(p0, p1, p2, ...) {
  t = seq(0, 1, length = 60)
  x = (1-t)^2 * p0[1] + 2*(1-t)*t * p1[1] + t^2 * p2[1]
  y = (1-t)^2 * p0[2] + 2*(1-t)*t * p1[2] + t^2 * p2[2]
  lines(x, y, ...)
  arrows(x[59], y[59], x[60], y[60], length = 0.12, ...)
}
fleche_courbe(c(5.6, 4.1), c(7.2, -1.5), c(5.1, -2.3), lwd = 2, lty = 2, col = "grey40")   # PO4 -> algues
fleche_courbe(c(6.0, 4.1), c(8.6, -5.6), c(1.3, -2.85), lwd = 2, lty = 2, col = "grey40")  # PO4 -> macrophytes
text(5.85, -1.4, "n.s. (p = 0,23)", col = "grey40", cex = 0.8, adj = 1)
text(7.4, -2.9, "n.s. (p = 0,83)", col = "grey40", cex = 0.8)
text(5, -3.95, "Communautés 2025 (effet du site retiré), R² ajusté", font = 3, cex = 0.8, col = "grey30")
dev.off()


####################
#'5. Je veux faire le même test sur le lien entre composition 
#'des commus et P mais avec seulement les algues eutrophiles (donc pas macrophytes, que algues, 
#'pour avoir des algues connues pour leur affinités pour les milieux eutrophes donc 
#'riches en P, et voir si elles repondent effectivement + au P du sol qu'au PO4)

# Algues eutrophiles (liste fixée a priori via écologie et tableau TdV)
eutro = c("Ulva.intestinalis", "Ulva.clathrata", "Ulva.rigida",
          "Cladophora.vagabunda", "Cladophora.vadorum", "Chaetomorpha.lima", "Spirogyra.sp.")
Ae = A[, eutro]
sum(rowSums(Ae) > 0)          # nb de lagunes avec au moins une algue eutrophile

set.seed(2026)
rbind(P_sediment   = rda_P(Ae, env$P2O5.TOTAL),
      PO4_mars2025 = rda_P(Ae, log10(env$phosphates)))
#même patern 

###Pour ce qui est des macrophytes je les garde toutes 
#Donc au final figure : 

R2_sed_alg = "5.5%"   # P sédiment -> algues eutrophiles
R2_po4_alg = "2.6%"   # PO4 eau -> algues eutrophiles

png("figures/schema_chaine_commus_sub_algues_eutrophiles.png", 1800, 1600, res = 200)
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, 10), ylim = c(-4.1, 6), axes = FALSE, xlab = "", ylab = "")
# boîtes avec mes composantes
rect(c(0.2, 3.6, 7), c(0.6, 4.2, 0.6), c(3, 6.4, 9.8), c(1.6, 5.4, 1.6), col = "grey95", border = "grey40")
text(c(1.6, 5, 8.4), c(1.1, 4.8, 1.1), c("P du sédiment", "Phosphates\n(eau)", "Chlorophylle a"), font = 2)
# sédiment <-> PO4 (double flèche)
arrows(1.8, 1.7, 4, 4.1, lwd = 3, col = "#0072B2", code = 3, length = 0.12)
text(2.2, 3.2, "t = 4.5", col = "#0072B2", font = 2)
# PO4 -> chlA
arrows(6, 4.1, 8.2, 1.7, lwd = 3, col = "#0072B2", length = 0.12)
text(7.8, 3.2, "t = 7.7", col = "#0072B2", font = 2)
# effet direct non significatif
arrows(3.1, 1.1, 6.9, 1.1, lwd = 2, lty = 2, col = "grey50", length = 0.12)
text(5, 1.4, "effet direct n.s. (t = 1.5)", col = "grey40", cex = 0.85)
# rétroaction : sédimentation après lyse du phytoplancton
arrows(8.4, 0.45, 2.4, 0.45, lwd = 3, lty = 3, col = "#D55E00", length = 0.1)
text(4.1, 0.15, "Sédimentation, lyse (rétroaction possible)", col = "#D55E00", font = 3, cex = 0.8)
# processus
text(1.8, 2.6, "Relargages,\nadsorption,\nprécipitation", font = 3, cex = 0.85)
text(8.3, 2.7, "Assimilation", font = 3, cex = 0.85)

# --- Communautés 2025 ---
rect(c(0.2, 2.8), c(-2.8, -2.8), c(2.4, 5), c(-1.8, -1.8), col = "#E8F5EE", border = "#009E73")
text(c(1.3, 3.9), c(-2.15, -2.1), c("Macrophytes", "Algues\neutrophiles"), font = 2)
text(c(1.3, 3.9), c(-2.55, -2.62), "composition (prés./abs.)", font = 3, cex = 0.75)
# P sédiment -> communautés (significatif)
arrows(0.8, 0.55, 0.8, -1.7, lwd = 3, col = "#009E73", length = 0.12)
text(0.9, -0.6, "R²ajusté = 4,4 %\np = 0,02", col = "#009E73", font = 2, adj = 0, cex = 0.85)
arrows(1.6, 0.55, 3.4, -1.7, lwd = 3, col = "#009E73", length = 0.12)
text(3.0, -0.75, paste0("R²ajusté = ", R2_sed_alg, " %\np = 0,003"), col = "#009E73", font = 2, adj = 0, cex = 0.85)
# phosphates de l'eau -> communautés : non significatif (flèches courbes en pointillés)
fleche_courbe = function(p0, p1, p2, ...) {
  t = seq(0, 1, length = 60)
  x = (1-t)^2 * p0[1] + 2*(1-t)*t * p1[1] + t^2 * p2[1]
  y = (1-t)^2 * p0[2] + 2*(1-t)*t * p1[2] + t^2 * p2[2]
  lines(x, y, ...)
  arrows(x[59], y[59], x[60], y[60], length = 0.12, ...)
}
fleche_courbe(c(5.6, 4.1), c(7.2, -1.5), c(5.1, -2.3), lwd = 2.5, col = "#009E73")   # PO4 -> algues
fleche_courbe(c(6.0, 4.1), c(8.6, -5.6), c(1.3, -2.85), lwd = 2, lty = 2, col = "grey40")  # PO4 -> macrophytes
text(5.85, -1.3, paste0("R²adj = ", R2_po4_alg, " %"), col = "#009E73", font = 2, cex = 0.8, adj = 1)
text(5.85, -1.6, "p = 0,049", col = "red", font = 2, cex = 0.8, adj = 1)
text(7.4, -2.9, "n.s. (p = 0,83)", col = "grey40", cex = 0.8)
text(5, -3.95, "Communautés 2025(effet du site retiré)", font = 3, cex = 0.8, col = "grey30")
dev.off()
