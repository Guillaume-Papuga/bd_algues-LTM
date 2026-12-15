###################################################################################
#Script pour figure communautés 
###################################################################################
library(ggplot2)
library(ggrepel)
library(patchwork)

env    = read.csv("data/processed/1_Final/env.csv")
algues = read.csv("data/processed/1_Final/algues_final.csv")
macro  = read.csv("data/processed/1_Final/macrophytes_pa_final.csv")

# Tableaux d'sp alignés sur env (colonne "algues" retiré et les non identifiés dégagés))
A = algues[match(env$code, algues$code), !(names(algues) %in% c("code", "source",
                                                                "Diatoma.ou.algue.beue", "Algue.épiphyte.de.caillou"))]
M = macro[match(env$code, macro$code), -(1:2)] #on retire ce qu'on utilise pas 

#   Sur les lagunes  
d = data.frame(site = env$site, MO = env$Matière.organique, P2O5 = env$P2O5.TOTAL,
               rA = rowSums(A > 0), rM = rowSums(M > 0))
d$rich   = d$rA + d$rM
d$pc_alg = ifelse(d$rich > 0, 100 * d$rA / d$rich, NA)     # % d'algues parmi les taxons


# il y a un bug avec d$MO
names(d)                                   # MO doit apparaître
grep("organ", names(env), value = TRUE)    # vrai nom de la colonne dans env
MO = env[[grep("organique", names(env))]]
#   Niveau site : médiane et quartiles des lagunes, taxons distincts du site  
q = function(x, p) tapply(x, d$site, quantile, p)
s = data.frame(site = levels(factor(d$site)),
               MO = q(d$MO, .5),  MO1 = q(d$MO, .25),  MO3 = q(d$MO, .75),
               P2O5 = q(d$P2O5, .5), P2O51 = q(d$P2O5, .25), P2O53 = q(d$P2O5, .75))
nA = rowSums(rowsum((A > 0) * 1, d$site) > 0)     # taxons d'algues distincts par site
nM = rowSums(rowsum((M > 0) * 1, d$site) > 0)
s$rich   = nA[s$site] + nM[s$site]
s$pc_alg = 100 * nA[s$site] / s$rich

#   Éléments communs aux deux panneaux  
xl = range(d$MO); yl = range(d$P2O5)
commun = list(
  geom_vline(xintercept = median(d$MO),  linetype = "dashed", colour = "grey70"),
  geom_hline(yintercept = median(d$P2O5), linetype = "dashed", colour = "grey70"),
  coord_cartesian(xlim = xl, ylim = yl),
  scale_fill_gradient2(low = "#d95f02", mid = "grey95", high = "#1b9e77", midpoint = 50,
                       limits = c(0, 100), breaks = c(0, 50, 100),
                       labels = c("0 (macrophytes)", "50", "100 (algues)"),
                       name = "% d'algues\nparmi les taxons"),
  labs(x = "Matière organique du sédiment (%)",
       y = "Phosphore Total (P2O5, %)"),
  theme_classic(base_size = 12))    #pour ccréer un gradient de sites représentés plutôt par la MO ou par les P totaux

pA = ggplot(d, aes(MO, P2O5)) + commun +
  geom_point(data = d[d$rich == 0, ], shape = 4, size = 2.5, stroke = 0.9, colour = "grey30") +
  geom_point(data = d[d$rich > 0, ], aes(fill = pc_alg, size = rich), shape = 21, colour = "grey20") +
  scale_size_continuous(range = c(2, 7), name = "Taxons\nde la lagune") +
  labs(title = "A. Lagunes")

pB = ggplot(s, aes(MO, P2O5)) + commun +
  geom_errorbarh(aes(xmin = MO1, xmax = MO3), height = 0, colour = "grey55") +
  geom_errorbar(aes(ymin = P2O51, ymax = P2O53), width = 0, colour = "grey55") +
  geom_point(aes(fill = pc_alg, size = rich), shape = 21, colour = "grey20") +
  geom_text_repel(aes(label = site), size = 3.4, fontface = "bold", colour = "grey15",
                  bg.color = "white", bg.r = 0.15, box.padding = 0.9, seed = 1) +
  annotate("text", x = Inf, y = Inf, label = "Riche en MO, \nRiche en P",
           hjust = 1.05, vjust = 1.3, fontface = "italic", colour = "grey45", size = 3.2) +
  annotate("text", x = -Inf, y = Inf, label = "Riche en P,\npauvre en MO",
           hjust = -0.05, vjust = 1.3, fontface = "italic", colour = "grey45", size = 3.2) +
  annotate("text", x = Inf, y = min(d$P2O5), label = "Riche en MO,\npauvre en P",
           hjust = 1.05, vjust = 0, fontface = "italic", colour = "grey45", size = 3.2) +
  scale_size_continuous(range = c(4, 11), name = "Taxons\ndu site") +
  labs(title = "B. Sites")

fig = (pA | pB) + plot_layout(guides = "collect") +
  plot_annotation(caption = paste0(
    "A : chaque point = lagune (mars 2025) ; croix = lagune vide.\n",
    "B : point = médiane des lagunes du site ; barres = 1er et 3e quartiles ; couleur et taille calculées sur l'ensemble des taxons du site.\n",
    "Tirets : médianes de toutes les lagunes."),
    theme = theme(plot.caption = element_text(hjust = 0, colour = "grey40", size = 9)))

ggsave("figures/communautes_MO_P.png", fig, width = 14, height = 6.5, dpi = 300)