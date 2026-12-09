library(ade4)
#install.packages("psych")
library(psych)
library(dplyr)

env  <- read.csv("./data/processed/1_Final/env.csv")
str(env)


rownames(env) <- env$code

d <- env[,c(7:31)]

d$limon <- d$LimonsFins+d$LimonsGrossiers
d$sable <- d$SablesFins+d$SablesGrossiers


d$LimonsFins <- NULL
d$LimonsGrossiers <- NULL
d$SablesFins <- NULL
d$SablesGrossiers <- NULL



#salinité = 1 NA du a l'off limite -> mettre une valeur plus elever que la max vu
#ici 70
summary(d$salinite.g.L.)
d$salinite.g.L.[is.na(d$salinite.g.L.)] <- 70

pdf("figures/pairs_panels_env.pdf", width = 16, height = 16)


pairs.panels(d, 
             method = "spearman", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = FALSE # show correlation ellipses
)
dev.off()

cor(d, method = "spearman")

# choix des variables:
# on enlève sable car corrélé à argile et limon 
d$sable <- NULL
d$conductivite.mS.cm.<- NULL
d$turbidite <- NULL
d$temperature <- NULL
#Matière orga corrélée C et Azote
d$Matière.organique <- NULL
d$Azote <- NULL
# ACP (nf = nombre d'axes conservés, sans question interactive)
acp <- dudi.pca(d, center = TRUE, scale = TRUE, scannf = FALSE, nf = 4)

pc <- round(acp$eig / sum(acp$eig) * 100, 2)
pc
cumsum(pc)    # pour voir ce que les 2 premiers axes expliquent réellement

# BarPlot des % d'inertie
# Definir le min et max de l'axe des y
ylim <- c(0, 1.2*max(pc))
xx <- barplot(pc, xaxt = 'n', xlab = '', width = 0.85, ylim = ylim, ylab = "% d'inertie")
## Ajout des valeurs de % en dessus des barres
text(x = xx, y = pc, label = pc, pos = 3, cex = 0.8, col = "black")
## Ajout des labels sur l'axe des x (ie. numero des axes factoriels)
axis(1, at=xx, labels=c(1:length(pc)), tick=FALSE, las=1, line=-0.5, cex.axis=0.8)


# 1. Cercle des corrélations (axes 1 et 2)
s.corcircle(acp$co, xax = 1, yax = 2, clabel = 0.9)

# 2. Plan des individus (lagunes), colorés par site
# Les lignes de d et env sont dans le même ordre (d vient de env)
site <- factor(env$site)
couleurs <- scales::hue_pal()(nlevels(site))

s.class(acp$li, fac = site, xax = 1, yax = 2,
        col = couleurs, cstar = 0, cellipse = 1.5, clabel = 0.9)

# Même plan avec les codes des lagunes
s.label(acp$li, xax = 1, yax = 2, clabel = 0.6)

#a partir de là on va garder les variables suivantes
colnames(d)
var_sel <- c("salinite.g.L.", "chlorophylleA", "silicates", "nitrates", "phosphates",
             "X.C.N.", "C", "matière.sèche", "Masse.volumique")


# ACP sur les variables retenues (centrée, réduite), 3 axes conservés
acp <- dudi.pca(d[, var_sel], center = TRUE, scale = TRUE, scannf = FALSE, nf = 4)

# Inertie par axe
pc <- round(acp$eig / sum(acp$eig) * 100, 2)
pc
cumsum(pc)
# BarPlot des % d'inertie
# Definir le min et max de l'axe des y
ylim <- c(0, 1.2*max(pc))
xx <- barplot(pc, xaxt = 'n', xlab = '', width = 0.85, ylim = ylim, ylab = "% d'inertie")
## Ajout des valeurs de % en dessus des barres
text(x = xx, y = pc, label = pc, pos = 3, cex = 0.8, col = "black")
## Ajout des labels sur l'axe des x (ie. numero des axes factoriels)
axis(1, at=xx, labels=c(1:length(pc)), tick=FALSE, las=1, line=-0.5, cex.axis=0.8)
# Éboulis
xx <- barplot(pc, xaxt = "n", xlab = "", width = 0.85,
              ylim = c(0, 1.2 * max(pc)), ylab = "% d'inertie")
text(x = xx, y = pc, labels = pc, pos = 3, cex = 0.8)
axis(1, at = xx, labels = seq_along(pc), tick = FALSE, line = -0.5, cex.axis = 0.8)

# Cercle des corrélations (axes 1 et 2)
s.corcircle(acp$co, xax = 1, yax = 2, clabel = 0.9)

# Plan des individus, colorés par site
site <- factor(env$site)
s.class(acp$li, fac = site, xax = 1, yax = 2,
        col = scales::hue_pal()(nlevels(site)),
        cstar = 0, cellipse = 1.5, clabel = 0.9)

#clean, dendrogramme et jaccard des espèces, est ce que l'on retrouver les sites

# ---------- 1. Données ----------
dossier <- "data/processed/1_Final"
algue <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]
env   <- read.csv(file.path(dossier, "env.csv"))

pa <- inner_join(algue, macro, by = "code")     # lagunes présentes dans les deux tableaux
rownames(pa) <- pa$code
pa$code <- NULL

vide <- rowSums(pa) == 0
sum(vide)                                        # lagunes sans aucun taxon (gardées)

# ---------- 2. Dissimilarité de Jaccard ----------
# Espèce fictive présente partout : évite les NaN entre deux lagunes vides
d_jac <- vegdist(cbind(pa, dummy = 1), method = "jaccard", binary = TRUE)
anyNA(d_jac)                                     # doit afficher FALSE

hc  <- hclust(d_jac, method = "average")
ord <- hc$order

# ---------- 3. Couleur par site (depuis env) ----------
site <- env$site[match(rownames(pa), env$code)]
anyNA(site)                                      # doit afficher FALSE
sites_u <- sort(unique(site))
cols    <- setNames(palette.colors(length(sites_u), "Dark2"), sites_u)

labs <- ifelse(vide, paste0(rownames(pa), " (vide)"), rownames(pa))

# ---------- 4. Dendrogramme ----------
dessiner <- function() {
  par(mar = c(9, 4, 3, 1))
  plot(hc, hang = -1, labels = FALSE, xlab = "", sub = "",
       main = "Classification des lagunes (Jaccard)")
  text(x = seq_along(ord), y = par("usr")[3], labels = labs[ord],
       srt = 90, adj = c(1, 0.5), xpd = TRUE, cex = 0.7, col = cols[site[ord]])
  legend("topright", legend = sites_u, col = cols, pch = 15, bty = "n", cex = 0.8)
}
dessiner()
