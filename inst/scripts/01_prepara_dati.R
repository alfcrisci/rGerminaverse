###############################################################################
# 01_prepara_dati.R
# Dati: Ugolini et al. - estratto acquoso di aghi di Abies alba (AWE) ottenuto
#       per cavitazione idrodinamica; 8 specie x 4 trattamenti
#       (CTRL, 50-AWE, 75-AWE, 100-AWE), 4-5 capsule Petri per combinazione.
# Fonte: https://github.com/alfcrisci/germination_ugolini (code/paper_data.xlsx)
#
# Produce:
#   dati/ugolini_long_grouped.csv  -> formato per drcte (timeBef, timeAf, count)
#   dati/ugolini_wide.csv          -> formato per GerminaR / germinationmetrics
#                                     (una riga per capsula, colonne D1, D2, ...)
#
# Lanciare con la cartella di lavoro = lav_germination
###############################################################################

library(openxlsx)

g <- read.xlsx("dati/paper_data.xlsx", sheet = "data_trials")   # conteggi giornalieri
f <- read.xlsx("dati/paper_data.xlsx", sheet = "full_counts")[, 1:5]  # semi per capsula

# NB 1: N_seeds_ger e' il numero di semi germinati NEL GIORNO (non cumulato).
# NB 2: il giorno 0 e' l'avvio della prova (conteggi tutti 0). Un seme contato
#       al giorno k e' germinato nell'intervallo (k-1, k]  -> censura per intervallo.
# NB 3: per Lolium perenne la colonna 'germinated' di full_counts non coincide
#       con la somma dei conteggi giornalieri (sembra contenere il numero di
#       replica): si usano SEMPRE i conteggi giornalieri e la colonna 'seeds'.

names(g) <- c("Species", "Treatment", "Dish", "Day", "Count")
names(f) <- c("Treatment", "Dish", "Species", "germinated_sheet", "Seeds")

ord <- c("CTRL", "50-AWE", "75-AWE", "100-AWE")
g$Treatment <- factor(g$Treatment, levels = ord)
f$Treatment <- factor(f$Treatment, levels = ord)

g <- g[order(g$Species, g$Treatment, g$Dish, g$Day), ]
g <- subset(g, Day > 0)                      # il giorno 0 non e' un'ispezione

## ---------------------------------------------------------------- LONG GROUPED
long <- do.call(rbind, lapply(split(g, list(g$Species, g$Treatment, g$Dish), drop = TRUE),
  function(d) {
    seeds <- f$Seeds[f$Species == d$Species[1] & f$Treatment == d$Treatment[1] &
                     f$Dish == d$Dish[1]]
    ungerm <- seeds - sum(d$Count)
    data.frame(Species   = d$Species[1],
               Treatment = d$Treatment[1],
               Dish      = d$Dish[1],
               timeBef   = c(d$Day - 1, max(d$Day)),
               timeAf    = c(d$Day, Inf),
               count     = c(d$Count, ungerm),
               nSeeds    = seeds)
  }))
long$Units <- paste(long$Species, long$Treatment, long$Dish, sep = "_")
rownames(long) <- NULL
stopifnot(all(long$count >= 0))

## ---------------------------------------------------------------- WIDE
wide <- reshape(g[, c("Species", "Treatment", "Dish", "Day", "Count")],
                idvar = c("Species", "Treatment", "Dish"), timevar = "Day",
                direction = "wide", sep = "")
names(wide) <- sub("^Count", "D", names(wide))
wide <- merge(f[, c("Species", "Treatment", "Dish", "Seeds")], wide,
              by = c("Species", "Treatment", "Dish"))
wide <- wide[order(wide$Species, wide$Treatment, wide$Dish), ]
# le specie hanno durate diverse: i giorni mancanti restano NA

dir.create("dati", showWarnings = FALSE)
write.csv(long, "dati/ugolini_long_grouped.csv", row.names = FALSE)
write.csv(wide, "dati/ugolini_wide.csv", row.names = FALSE)

## riepilogo
riep <- aggregate(cbind(germ = count * is.finite(timeAf), seeds = count) ~ Species + Treatment,
                  data = long, FUN = sum)
riep$perc_germ <- round(100 * riep$germ / riep$seeds, 1)
print(riep)
