###############################################################################
# 04_germinationmetrics.R - Catalogo di indici + curva di Hill a 4 parametri
#                           (Aravind et al., ICAR-NBPGR) sui dati Ugolini
# Output: risultati/germinationmetrics_indici.csv
#         risultati/germinationmetrics_FourPHF.csv
###############################################################################

library(germinationmetrics)

wide <- read.csv("dati/ugolini_wide.csv", check.names = FALSE)

ind <- hill <- list()
for (sp in sort(unique(wide$Species))) {
  w <- subset(wide, Species == sp)
  w <- w[, colSums(is.na(w)) == 0]
  dcols <- grep("^D[0-9]+$", names(w), value = TRUE)
  days  <- as.numeric(sub("D", "", dcols))

  # tutti gli indici in una volta (conteggi giornalieri -> partial = TRUE)
  ind[[sp]] <- germination.indices(w, total.seeds.col = "Seeds",
                                   counts.intervals.cols = dcols,
                                   intervals = days, partial = TRUE)

  # curva di Hill a 4 parametri (El-Kassaby et al. 2008) per capsula
  hill[[sp]] <- tryCatch(
    FourPHFfit.bulk(w, total.seeds.col = "Seeds", counts.intervals.cols = dcols,
                    intervals = days, partial = TRUE, tmax = max(days)),
    error = function(e) { message(sp, ": ", conditionMessage(e)); NULL })
}

ind <- do.call(rbind, ind)
write.csv(ind, "risultati/germinationmetrics_indici.csv", row.names = FALSE)

hill <- do.call(rbind, lapply(hill, function(h) if (!is.null(h))
  h[, !sapply(h, is.list)]))                 # togli le colonne-lista (modelli)
write.csv(hill, "risultati/germinationmetrics_FourPHF.csv", row.names = FALSE)

# Indici utili per il confronto con gli altri pacchetti:
#   GermPercent, t50.Coolbear, t50.Farooq, MeanGermTime, MeanGermRate,
#   GermUncertainty, GermSynchrony, CUGerm, GermValue_Czabator, ...
# Anche qui t50 e MeanGermTime sono calcolati sui soli semi germinati
# (quantili "ristretti", sconsigliati nel tutorial di Onofri, cap. 9).
