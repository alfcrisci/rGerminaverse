## Risultati precalcolati per vignettes/bayes.Rmd
## (la vignetta non esegue Stan durante la costruzione del pacchetto).
## Eseguire dalla cartella del pacchetto, con rstan o cmdstanr installati.
devtools::load_all(".")
options(mc.cores = 2)
out <- "vignettes/bayes"
dir.create(out, showWarnings = FALSE)

fit <- germ_fit(ugolini, curve = "Treatment", strata = "Species", engine = "stan",
                chains = 4, iter = 2000, seed = 2026)
base <- germ_fit(ugolini, curve = "Treatment", strata = "Species", engine = "base")

res <- list(
  diagnostics = germ_diagnostics(fit),
  coef        = coef(fit),
  coef_base   = coef(base),
  contrasts   = germ_contrasts(fit),
  quantiles   = germ_quantiles(fit, probs = c(0.1, 0.5)),
  versions    = c(R = as.character(getRversion()),
                  rstan = as.character(tryCatch(packageVersion("rstan"), error = function(e) NA)))
)

## sensibilita' alle priori: Conyza canadensis con priori piu' informative su e
con <- germ_subset(ugolini, Species == "Conyza canadensis")
f_inf <- germ_fit(con, engine = "stan", seed = 2026,
                  prior = germ_prior(log_e = c(log(18), 0.3)))
res$sens_conyza <- rbind(
  cbind(prior = "default", subset(coef(fit), stratum == "Conyza canadensis" & param %in% c("d", "e"))),
  cbind(prior = "log(e) ~ N(log 18, 0.3)", subset(coef(f_inf), param %in% c("d", "e"))))
saveRDS(res, file.path(out, "risultati.rds"))

png(file.path(out, "curve_bayes.png"), width = 1100, height = 650, res = 110)
plot(fit, strata = c("Amaranthus retroflexus", "Conyza canadensis",
                     "Lactuca sativa", "Pisum sativum"), ncol = 2)
dev.off()
