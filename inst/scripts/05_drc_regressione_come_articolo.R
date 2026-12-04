###############################################################################
# 05_drc_regressione_come_articolo.R
# Riproduce l'approccio del codice originale (code/modeling_drc.R del repo):
# regressione NON LINEARE sulla proporzione cumulata (drc::drm, LL.3),
# che IGNORA la censura. Serve come termine di confronto con 02_drcte.R.
###############################################################################

library(drc); library(sandwich); library(lmtest)

long <- read.csv("dati/ugolini_long_grouped.csv")
long$Treatment <- factor(long$Treatment, levels = c("CTRL", "50-AWE", "75-AWE", "100-AWE"))

# proporzione cumulata per capsula a ogni ispezione (righe finite)
cum <- do.call(rbind, lapply(split(long, long$Units), function(u) {
  u <- u[is.finite(u$timeAf), ]
  u$propCum <- cumsum(u$count) / u$nSeeds
  u }))

res <- list()
for (sp in sort(unique(cum$Species))) {
  d <- droplevels(subset(cum, Species == sp))
  m <- try(drm(propCum ~ timeAf, curveid = Treatment, data = d, fct = LL.3()))
  if (inherits(m, "try-error")) next
  ct <- coeftest(m, vcov = sandwich)          # come nell'articolo
  res[[sp]] <- data.frame(Species = sp, Parametro = rownames(ct), ct[, 1:2],
                          row.names = NULL)
  # ED(m, 50) con type = "relative" (default) = T50 RISTRETTO (= parametro e)
  print(ED(m, c(10, 50), interval = "delta"))
}
write.csv(do.call(rbind, res), "risultati/drc_regressione_parametri.csv", row.names = FALSE)

# Nota: nel codice originale il modello era propCum ~ timeBef con day + 1:
# l'asse dei tempi risulta spostato; qui si usa timeAf (fine dell'intervallo).
