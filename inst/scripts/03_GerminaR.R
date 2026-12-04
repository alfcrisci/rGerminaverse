###############################################################################
# 03_GerminaR.R  -  Indici di germinazione per capsula + ANOVA (approccio
#                   "classico", Lozano-Isla et al. 2019) sui dati Ugolini
#
# GerminaR vuole il formato WIDE: una riga per capsula, una colonna con i semi
# seminati (SeedN) e colonne di conteggio con prefisso comune (evalName = "D").
# Output: risultati/GerminaR_indici.csv, risultati/GerminaR_anova.txt
###############################################################################

library(GerminaR)

wide <- read.csv("dati/ugolini_wide.csv", check.names = FALSE)
wide$Treatment <- factor(wide$Treatment, levels = c("CTRL", "50-AWE", "75-AWE", "100-AWE"))
wide$Dish <- factor(wide$Dish)

ind <- list()
sink("risultati/GerminaR_anova.txt")
for (sp in sort(unique(wide$Species))) {
  w <- subset(wide, Species == sp)
  w <- w[, colSums(is.na(w)) == 0]          # tieni solo i giorni osservati per la specie

  smr <- ger_summary(SeedN = "Seeds", evalName = "D", data = w)
  ind[[sp]] <- smr

  cat("\n\n#####", sp, "#####\n")
  # germinazione % (grp) e tempo medio (mgt): disegno completamente randomizzato
  for (y in c("grp", "mgt")) {
    ok <- is.finite(smr[[y]])
    if (sum(ok) < 3) next
    m <- aov(as.formula(paste(y, "~ Treatment")), data = smr[ok, ])
    cat("\n--", y, "--\n"); print(summary(m))
    print(ger_testcomp(aov = m, comp = "Treatment", type = "tukey")$table)
  }
}
sink()

ind <- do.call(rbind, ind)
write.csv(ind, "risultati/GerminaR_indici.csv", row.names = FALSE)

# Indici calcolati: grs (semi germinati), grp (% germinazione), mgt (tempo medio),
# mgr (velocita' media = 1/mgt), gsp (velocita' %), unc (incertezza), syn
# (sincronia), vgt / sdg / cvg (varianza, dev. standard e CV del tempo medio).
#
# Attenzione: mgt e' calcolato solo sui semi germinati (e' un indice "ristretto")
# e non e' definito per le capsule senza germinazione (es. Conyza 100-AWE).

# App interattiva (stessi calcoli, senza codice):
# GerminaR::GerminaQuant()
