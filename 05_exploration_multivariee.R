############################################################
# 1. Packages et données (lus une seule fois)
############################################################
library(ade4)
library(vegan)
#install.packages("psych")
library(psych)
library(dplyr)
library(ggplot2)

dossier <- "data/processed/1_Final"
env   <- read.csv(file.path(dossier, "env.csv"))
algue <- read.csv(file.path(dossier, "algues_final.csv"))[, -21]
macro <- read.csv(file.path(dossier, "macrophytes_pa_final.csv"))[, -2]
str(env)

colnames(algue)
algue$Diatoma.ou.algue.beue <-NULL
algue$Algue.épiphyte.de.caillou <- NULL
rownames(env) <- env$code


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

# salinité : 1 NA dû à l'off limite -> valeur plus élevée que le max vu, ici 70
summary(d$salinite.g.L.)
d$salinite.g.L.[is.na(d$salinite.g.L.)] <- 70

pdf("figures/pairs_panels_env.pdf", width = 16, height = 16)
pairs.panels(d,
             method = "spearman",
             hist.col = "#00AFBB",
             density = TRUE,
             ellipses = FALSE)
dev.off()

cor(d, method = "spearman")

# choix des variables :
# on enlève sable car corrélé à argile et limon
d$sable <- NULL
d$conductivite.mS.cm. <- NULL
d$turbidite <- NULL
d$temperature <- NULL
# matière organique corrélée à C et azote
d$C <- NULL
d$Azote <- NULL


############################################################
# 3. ACP, première sélection
############################################################
acp <- dudi.pca(d, center = TRUE, scale = TRUE, scannf = FALSE, nf = 4)

pc <- round(acp$eig / sum(acp$eig) * 100, 2)
pc
cumsum(pc)

# Barplot des % d'inertie
ylim <- c(0, 1.2 * max(pc))
xx <- barplot(pc, xaxt = 'n', xlab = '', width = 0.85, ylim = ylim, ylab = "% d'inertie")
text(x = xx, y = pc, label = pc, pos = 3, cex = 0.8, col = "black")
axis(1, at = xx, labels = c(1:length(pc)), tick = FALSE, las = 1, line = -0.5, cex.axis = 0.8)

# Cercle des corrélations (axes 1 et 2)
s.corcircle(acp$co, xax = 1, yax = 2, clabel = 0.9)

# Plan des individus (lagunes), colorés par site
# (les lignes de d et env sont dans le même ordre)
site <- factor(env$site)
couleurs <- scales::hue_pal()(nlevels(site))

s.class(acp$li, fac = site, xax = 1, yax = 2,
        col = couleurs, cstar = 0, cellipse = 1.5, clabel = 0.9)


# Même plan avec les codes des lagunes
s.label(acp$li, xax = 1, yax = 2, clabel = 0.6)


############################################################
# 4. ACP, variables retenues
############################################################
colnames(d)
var_sel <- c("salinite.g.L.", "chlorophylleA", "silicates", "nitrates", "phosphates",
             "X.C.N.", "matière.sèche", "Masse.volumique")

acp <- dudi.pca(d[, var_sel], 
                center = TRUE, 
                scale = TRUE, 
                scannf = FALSE, 
                nf = 4)

pc <- round(acp$eig / sum(acp$eig) * 100, 2)
pc
cumsum(pc)

ylim <- c(0, 1.2 * max(pc))
xx <- barplot(pc, xaxt = 'n', xlab = '', width = 0.85, ylim = ylim, ylab = "% d'inertie")
text(x = xx, y = pc, label = pc, pos = 3, cex = 0.8, col = "black")
axis(1, at = xx, labels = c(1:length(pc)), tick = FALSE, las = 1, line = -0.5, cex.axis = 0.8)

s.corcircle(acp$co, xax = 1, yax = 2, clabel = 0.9)

site <- factor(env$site)
s.class(acp$li, fac = site, xax = 1, yax = 2,
        col = scales::hue_pal()(nlevels(site)),
        cstar = 0, cellipse = 1.5, clabel = 0.9)


############################################################
# 5. Taxa : Jaccard et dendrogramme
############################################################
pa <- inner_join(algue, macro, by = "code")     # lagunes présentes dans les deux tableaux
rownames(pa) <- pa$code
pa$code <- NULL

vide <- rowSums(pa) == 0
sum(vide)                                        # lagunes sans taxon (gardées)

# site de chaque lagune de pa (nouvel ordre de lignes)
site <- factor(env$site[match(rownames(pa), env$code)])
anyNA(site)                                      # doit afficher FALSE
table(site)

cols <- setNames(palette.colors(nlevels(site), "Dark2"), levels(site))

# Espèce fictive présente partout : évite les NaN entre deux lagunes vides
bju <- vegdist(cbind(pa, dummy = 1), method = "jaccard", binary = TRUE)
anyNA(bju)                                       # doit afficher FALSE

hc   <- hclust(bju, method = "average")
ord  <- hc$order
labs <- ifelse(vide, paste0(rownames(pa), " (vide)"), rownames(pa))

plot(hc, hang = -1, labels = FALSE, xlab = "", sub = "",
     main = "Classification des lagunes (Jaccard)")
text(x = seq_along(ord), y = par("usr")[3], labels = labs[ord],
     srt = 90, adj = c(1, 0.5), xpd = TRUE, cex = 0.6,
     col = cols[as.character(site[ord])])
legend("topright", legend = levels(site), col = cols, pch = 15,
       cex = 0.7, bg = "white")

############################################################
# 6. PCoA sur Jaccard
############################################################
# Racine carrée : distance euclidienne, indispensable pour la PCoA
bj <- sqrt(bju)

plot(bj, bju, xlim = c(0, 1), ylim = c(0, 1))
abline(0, 1)

is.euclid(bj)
# si FALSE : bj1 <- cailliez(bj), puis vérifier avec plot(bj1, bj)

pcj <- dudi.pco(bj, scannf = FALSE, nf = 3)

pourc <- round(pcj$eig / sum(pcj$eig) * 100, 2)
pourc
cumsum(pourc)
barplot(pourc[1:15], names.arg = 1:15, xlab = "Axe", ylab = "% d'inertie")

# Projection des lagunes
s.label(pcj$li, sub = "Jaccard")
s.class(pcj$li, site, col = cols, cstar = 0, cellipse = 1.5)

