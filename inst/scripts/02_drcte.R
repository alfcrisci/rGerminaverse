###############################################################################
# 02_drcte.R  -  Analisi time-to-event (Onofri et al. 2022) sui dati Ugolini
#
# Per ogni specie:
#   1. log-logistica a 3 parametri (d, e, b) per ciascun trattamento,
#      con censura per intervallo e a destra (semi non germinati)
#   2. ES robusti per capsula (units = Units)
#   3. confronto fra le curve: test LR con permutazioni (compCDF)
#   4. NPMLE (Turnbull) + test di Wilcoxon con permutazioni
#   5. quantili T10, T50 (NON ristretti) e velocita' GR50 con IC robusti
# Output: risultati/drcte_*.csv  figure/drcte_<specie>.png
###############################################################################

library(drcte)

long <- read.csv("dati/ugolini_long_grouped.csv")          # "Inf" -> Inf
long$Treatment <- factor(long$Treatment, levels = c("CTRL", "50-AWE", "75-AWE", "100-AWE"))
dir.create("risultati", showWarnings = FALSE); dir.create("figure", showWarnings = FALSE)

specie <- sort(unique(long$Species))
out_par <- out_test <- out_q <- list()

for (sp in specie) {
  message("==== ", sp)
  d <- droplevels(subset(long, Species == sp))
  nT <- nlevels(d$Treatment)

  ## 1) modello parametrico: d <= 1 per ogni curva (parametri d in posizione nT+1 ... 2nT)
  mod <- tryCatch(
    drmte(count ~ timeBef + timeAf, fct = LL.3(), curveid = Treatment, data = d,
          upperl = c(rep(NA, nT), rep(1, nT), rep(NA, nT))),
    error = function(e) {
      message("  fit congiunto fallito, provo separate = TRUE: ", conditionMessage(e))
      drmte(count ~ timeBef + timeAf, fct = LL.3(), curveid = Treatment, data = d,
            separate = TRUE)
    })

  ## 2) parametri con ES ingenui e robusti per capsula
  sn <- summary(mod)
  sr <- summary(mod, robust = TRUE, units = Units)
  cf <- if (is.list(sr) && !is.null(sr$coefficients)) sr$coefficients else coef(sr)
  out_par[[sp]] <- data.frame(Species = sp, Parametro = rownames(cf), cf, row.names = NULL)

  ## 3) confronto parametrico (LR) con permutazioni
  ct <- compCDF(mod, type = "permutation", units = d$Units, B = 999)

  ## 4) NPMLE + Wilcoxon con permutazioni
  modNP <- drmte(count ~ timeBef + timeAf, fct = NPMLE(), curveid = Treatment, data = d)
  ctNP  <- compCDF(modNP, units = d$Units, B = 999)

  # output completo su file di testo (sempre leggibile, qualunque versione)
  capture.output(cat("####", sp, "\n"), sn, sr, ct, ctNP,
                 file = "risultati/drcte_output_completo.txt", append = TRUE)
  # tabella compatta: testo dei due test su una riga per specie
  out_test[[sp]] <- data.frame(Species = sp,
                               LR_parametrico = paste(capture.output(ct), collapse = " | "),
                               NPMLE_Wilcoxon = paste(capture.output(ctNP), collapse = " | "))

  ## 5) quantili (tempi e velocita'), IC robusti
  q  <- quantile(mod, probs = c(0.10, 0.50), robust = TRUE, units = Units,
                 interval = TRUE, display = FALSE)
  qr <- quantile(mod, probs = c(0.10, 0.50), robust = TRUE, units = Units,
                 interval = TRUE, rate = TRUE, display = FALSE)
  out_q[[sp]] <- data.frame(Species = sp, Quantile = rownames(q), q,
                            GR = qr[, 1], row.names = NULL)

  ## grafico: curva parametrica + NPMLE
  png(sprintf("figure/drcte_%s.png", gsub(" ", "_", sp)), 900, 600, res = 110)
  plot(mod, log = "", ylim = c(0, 1), legendPos = c(max(d$timeBef), 0.9),
       xlab = "Giorni", ylab = "Proporzione cumulata di semi germinati", main = sp)
  dev.off()
}

write.csv(do.call(rbind, out_par),  "risultati/drcte_parametri.csv",  row.names = FALSE)
write.csv(do.call(rbind, out_test), "risultati/drcte_test.csv",       row.names = FALSE)
write.csv(do.call(rbind, out_q),    "risultati/drcte_quantili.csv",   row.names = FALSE)

## Possibile estensione didattica: concentrazione come covariata continua
## (0, 50, 75, 100 % AWE) -> la mediana e la frazione germinabile come funzione
## della dose, con pmodels:
# d$conc <- c(CTRL = 0, `50-AWE` = 50, `75-AWE` = 75, `100-AWE` = 100)[as.character(d$Treatment)]
# drmte(count ~ timeBef + timeAf, fct = LL.3(), data = d,
#       pmodels = list(~ 1, ~ conc, ~ conc))
