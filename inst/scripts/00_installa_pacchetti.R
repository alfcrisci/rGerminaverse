###############################################################################
# 00_installa_pacchetti.R  - da eseguire una sola volta
###############################################################################
options(repos = "https://cloud.r-project.org")

pkgs <- c("drc", "drcte",                 # Onofri: time-to-event (drcte ora su CRAN)
          "GerminaR",                      # Lozano-Isla: indici + ANOVA + app Shiny
          "germinationmetrics",            # Aravind: catalogo di indici + curva di Hill
          "seedr",                         # Fernandez-Pascual: idro/termo-tempo classici
          "openxlsx", "ggplot2", "dplyr", "tidyr",
          "sandwich", "lmtest", "multcomp", "survival", "remotes")
nuovi <- setdiff(pkgs, rownames(installed.packages()))
if (length(nuovi)) install.packages(nuovi)

# drcSeedGerm solo su GitHub (versione di sviluppo di drcte opzionale)
remotes::install_github("OnofriAndreaPG/drcSeedGerm", upgrade = "never")
# remotes::install_github("OnofriAndreaPG/drcte", upgrade = "never")

sapply(c(pkgs, "drcSeedGerm"), function(p) as.character(packageVersion(p)))
