############################################################
# 1. Packages et données (lus une seule fois)
############################################################
library(ade4)
library(vegan)
#install.packages("psych")
library(psych)
library(dplyr)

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
d$Matière.organique <- NULL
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
             "X.C.N.", "C", "matière.sèche", "Masse.volumique")

acp <- dudi.pca(d[, var_sel], center = TRUE, scale = TRUE, scannf = FALSE, nf = 4)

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


#### db-RDA : composition (Jaccard) ~ variables environnementales
vars <- as.data.frame(scale(d[rownames(pa), var_sel]))   # mêmes lagunes, variables centrées-réduites

dbr <- dbrda(cbind(pa, dummy = 1) ~ ., data = vars,
             distance = "jaccard", binary = TRUE)

dbr
RsquareAdj(dbr)                                          # R2 ajusté
anova(dbr, permutations = 9999)                           # modèle global
anova(dbr, by = "term", permutations = 9999)            # effet de chaque variable
vif.cca(dbr)                                             # colinéarité (> 10 : problème)

plot(dbr, scaling = 2)




# Coordonnées des lagunes et des flèches des variables (axes 1 et 2)
sc_sites <- as.data.frame(scores(dbr, display = "sites", choices = 1:2, scaling = 2))
sc_vars  <- as.data.frame(scores(dbr, display = "bp",    choices = 1:2, scaling = 2))
names(sc_sites) <- names(sc_vars) <- c("A1", "A2")
sc_sites$site     <- site                 # site de chaque lagune (même ordre que pa)
sc_vars$variable  <- rownames(sc_vars)

# Flèches mises à l'échelle du nuage de lagunes
k <- 0.8 * min(max(abs(sc_sites$A1)) / max(abs(sc_vars$A1)),
               max(abs(sc_sites$A2)) / max(abs(sc_vars$A2)))
sc_vars[, c("A1", "A2")] <- sc_vars[, c("A1", "A2")] * k

# % de variance totale expliquée par chaque axe contraint
pct <- round(100 * dbr$CCA$eig[1:2] / dbr$tot.chi, 1)

ggplot() +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  stat_ellipse(data = sc_sites, aes(A1, A2, colour = site),
               type = "norm", level = 0.8, linewidth = 0.5) +
  geom_point(data = sc_sites, aes(A1, A2, colour = site), size = 3) +
  geom_segment(data = sc_vars, aes(x = 0, y = 0, xend = A1, yend = A2),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey30") +
  geom_text_repel(data = sc_vars, aes(A1, A2, label = variable),
                  size = 3.5, colour = "grey20") +
  scale_colour_manual(values = cols) +
  labs(x = paste0("dbRDA1 (", pct[1], " %)"),
       y = paste0("dbRDA2 (", pct[2], " %)"),
       colour = "Site") +
  coord_equal() +
  theme_minimal()

###


### db-RDA avec l'ensemble des variables de d
vars_all <- as.data.frame(scale(d[rownames(pa), ]))
anyNA(vars_all)                                          # doit afficher FALSE
ncol(vars_all)                                           # nombre de variables

dbr_all <- dbrda(cbind(pa, dummy = 1) ~ ., data = vars_all,
                 distance = "jaccard", binary = TRUE)

dbr_all
RsquareAdj(dbr_all)                                      # R2 ajusté du modèle complet
anova(dbr_all, permutations = 999)                       # modèle global
anova(dbr_all, by = "margin", permutations = 999)        # effet de chaque variable
vif.cca(dbr_all)                                         # colinéarité (> 10 : problème)



dbr0 <- dbrda(cbind(pa, dummy = 1) ~ 1, data = vars_all,
              distance = "jaccard", binary = TRUE)             # modèle vide

dbr_sel <- ordiR2step(dbr0, scope = formula(dbr_all),          # variables candidates
                      permutations = 999)

dbr_sel                                                        # modèle retenu
dbr_sel$anova                                                  # ordre d'entrée des variables
RsquareAdj(dbr_sel)
anova(dbr_sel, by = "margin", permutations = 999)



mod <- dbr_sel          # modèle à représenter : dbr, dbr_all ou dbr_sel

# Lagunes et variables (axes 1 et 2)
sc_sites <- as.data.frame(scores(mod, display = "sites", choices = 1:2, scaling = 2))
sc_vars  <- as.data.frame(scores(mod, display = "bp",    choices = 1:2, scaling = 2))
names(sc_sites) <- names(sc_vars) <- c("A1", "A2")
sc_sites$site    <- site
sc_vars$variable <- rownames(sc_vars)

# Taxa : moyenne pondérée des positions des lagunes où ils sont présents
sc_taxa <- as.data.frame(wascores(sc_sites[, c("A1", "A2")], pa))
names(sc_taxa) <- c("A1", "A2")
sc_taxa$taxon <- rownames(sc_taxa)
sc_taxa <- na.omit(sc_taxa)                  # taxa absents de toutes les lagunes

# Flèches mises à l'échelle du nuage de lagunes
k <- 0.8 * min(max(abs(sc_sites$A1)) / max(abs(sc_vars$A1)),
               max(abs(sc_sites$A2)) / max(abs(sc_vars$A2)))
sc_vars[, c("A1", "A2")] <- sc_vars[, c("A1", "A2")] * k

# % de variance totale expliquée par chaque axe contraint
pct <- round(100 * mod$CCA$eig[1:2] / mod$tot.chi, 1)

ggplot() +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  stat_ellipse(data = sc_sites, aes(A1, A2, colour = site),
               type = "norm", level = 0.8, linewidth = 0.5) +
  geom_point(data = sc_sites, aes(A1, A2, colour = site), size = 3) +
  geom_text_repel(data = sc_taxa, aes(A1, A2, label = taxon),
                  size = 2.5, colour = "grey55", max.overlaps = 20) +
  geom_segment(data = sc_vars, aes(x = 0, y = 0, xend = A1, yend = A2),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey30") +
  geom_text_repel(data = sc_vars, aes(A1, A2, label = variable),
                  size = 3.5, colour = "grey20") +
  scale_colour_manual(values = cols) +
  labs(x = paste0("dbRDA1 (", pct[1], " %)"),
       y = paste0("dbRDA2 (", pct[2], " %)"),
       colour = "Site") +
  coord_equal() +
  theme_minimal()


taxa_alg   <- setdiff(names(algue), "code")
taxa_macro <- setdiff(names(macro), "code")
rich <- data.frame(rich_alg   = rowSums(pa[, taxa_alg]),
                   rich_macro = rowSums(pa[, taxa_macro]))

ef <- envfit(mod, rich, scaling = 2, permutations = 999)


mod <- dbr_sel          # modèle à représenter : dbr, dbr_all ou dbr_sel

# Lagunes et variables du modèle (axes 1 et 2)
sc_sites <- as.data.frame(scores(mod, display = "sites", choices = 1:2, scaling = 2))
sc_vars  <- as.data.frame(scores(mod, display = "bp",    choices = 1:2, scaling = 2))
names(sc_sites) <- names(sc_vars) <- c("A1", "A2")
sc_sites$site    <- site
sc_vars$variable <- rownames(sc_vars)

# Taxa : moyenne pondérée des positions des lagunes où ils sont présents
sc_taxa <- as.data.frame(wascores(sc_sites[, c("A1", "A2")], pa))
names(sc_taxa) <- c("A1", "A2")
sc_taxa$taxon <- rownames(sc_taxa)
sc_taxa <- na.omit(sc_taxa)

# Richesses projetées a posteriori (variables passives)
sc_pas <- as.data.frame(scores(ef, display = "vectors"))   # ou ef_lc
names(sc_pas) <- c("A1", "A2")
sc_pas$variable <- c("Richesse algues", "Richesse macrophytes")

# Flèches mises à l'échelle du nuage de lagunes
k <- 0.8 * min(max(abs(sc_sites$A1)) / max(abs(sc_vars$A1)),
               max(abs(sc_sites$A2)) / max(abs(sc_vars$A2)))
sc_vars[, c("A1", "A2")] <- sc_vars[, c("A1", "A2")] * k

k2 <- 0.8 * min(max(abs(sc_sites$A1)) / max(abs(sc_pas$A1)),
                max(abs(sc_sites$A2)) / max(abs(sc_pas$A2)))
sc_pas[, c("A1", "A2")] <- sc_pas[, c("A1", "A2")] * k2

# % de variance totale expliquée par chaque axe contraint
pct <- round(100 * mod$CCA$eig[1:2] / mod$tot.chi, 1)

ggplot() +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  stat_ellipse(data = sc_sites, aes(A1, A2, colour = site),
               type = "norm", level = 0.6, linewidth = 0.5) +
  geom_point(data = sc_sites, aes(A1, A2, colour = site), size = 3) +
  geom_text_repel(data = sc_taxa, aes(A1, A2, label = taxon),
                  size = 2.5, colour = "grey55", max.overlaps = 20) +
  geom_segment(data = sc_vars, aes(x = 0, y = 0, xend = A1, yend = A2),
               arrow = arrow(length = unit(0.2, "cm")), colour = "grey30") +
  geom_text_repel(data = sc_vars, aes(A1, A2, label = variable),
                  size = 3.5, colour = "grey20") +
  geom_segment(data = sc_pas, aes(x = 0, y = 0, xend = A1, yend = A2),
               arrow = arrow(length = unit(0.2, "cm")),
               colour = "firebrick", linetype = "dashed") +
  geom_text_repel(data = sc_pas, aes(A1, A2, label = variable),
                  size = 3.5, colour = "firebrick") +
  scale_colour_manual(values = cols) +
  labs(x = paste0("dbRDA1 (", pct[1], " %)"),
       y = paste0("dbRDA2 (", pct[2], " %)"),
       colour = "Site") +
  coord_equal() +
  theme_minimal()
ef                                      # r2 et p-value de chaque richesse
