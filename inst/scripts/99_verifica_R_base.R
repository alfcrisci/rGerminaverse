###############################################################################
# 99_verifica_R_base.R
# Implementazione INDIPENDENTE (R base + survival + numDeriv + ggplot2) degli
# stessi metodi usati dai pacchetti, per avere numeri di controllo:
#   A. time-to-event log-logistico LL.3 con censura (come drcte::drmte)
#      + ES ingenui e robusti per capsula (sandwich, come robust = TRUE)
#   B. test LR fra trattamenti, chi-quadro e con permutazioni delle capsule
#      (come drcte::compCDF(type = "permutation"))
#   C. T10/T50 NON ristretti e ristretti
#   D. regressione non lineare sulla proporzione cumulata (come drc::drm,
#      approccio dell'articolo)
#   E. indici per capsula (formule di GerminaR / germinationmetrics) + ANOVA
#   F. NPMLE di Turnbull (survival::survfit) per i grafici
###############################################################################

suppressPackageStartupMessages({
  library(survival); library(numDeriv); library(ggplot2)
})
set.seed(2026)
B_PERM <- 199          # come il default di drcte::compCDF

long <- read.csv("dati/ugolini_long_grouped.csv")
lev <- c("CTRL", "50-AWE", "75-AWE", "100-AWE")
long$Treatment <- factor(long$Treatment, levels = lev)
dir.create("risultati", showWarnings = FALSE); dir.create("figure", showWarnings = FALSE)

## ---------------------------------------------------------------- A. LL.3 TE
# F(t) = d / (1 + exp(-b (log t - log e)))   (b > 0; in drc il segno e' opposto)
Fll <- function(t, p) ifelse(t <= 0, 0, ifelse(is.infinite(t), 1,   # Inf: anche i non germinabili
                       p[2] / (1 + exp(-p[1] * (log(t) - log(p[3]))))))
nat <- function(th) c(b = exp(th[1]), d = plogis(th[2]), e = exp(th[3]))

ll_rows <- function(p, d) {                        # log-verosimiglianza per riga
  pr <- Fll(d$timeAf, p) - Fll(d$timeBef, p)
  ifelse(d$count > 0, d$count * log(pmax(pr, 1e-300)), 0)
}
fit_te <- function(d, start = NULL) {
  nll <- function(th) -sum(ll_rows(nat(th), d))
  if (!is.null(start)) {                 # avvio unico (veloce, per le permutazioni)
    if (sum(d$count[is.finite(d$timeAf)]) == 0) return(list(ll = 0))
    o <- optim(start, nll, method = "BFGS", control = list(maxit = 500))
    return(list(ll = -o$value))
  }
  tf <- d$timeAf[is.finite(d$timeAf)]
  germ <- sum(d$count[is.finite(d$timeAf)]); tot <- sum(d$count)
  if (germ == 0) return(list(ok = FALSE, ll = 0, p = c(b = NA, d = 0, e = NA)))
  starts <- expand.grid(lb = log(c(1, 3, 8)),
                        ld = qlogis(min(max(germ / tot, .02), .98)),
                        le = log(c(median(rep(d$timeAf[is.finite(d$timeAf)],
                                             d$count[is.finite(d$timeAf)])),
                                   max(tf))))
  best <- NULL
  for (i in seq_len(nrow(starts))) {
    o <- try(optim(unlist(starts[i, ]), nll, method = "BFGS",
                   control = list(maxit = 2000, reltol = 1e-12)), silent = TRUE)
    if (!inherits(o, "try-error") && (is.null(best) || o$value < best$value)) best <- o
  }
  list(ok = TRUE, ll = -best$value, p = nat(best$par), th = best$par)
}

# ES ingenui (Hessiana) e robusti per capsula (sandwich), sulla scala naturale
se_te <- function(d, th) {
  # derivate sulla scala trasformata (log b, logit d, log e), poi metodo delta
  f_ll <- function(q, dd) sum(ll_rows(nat(q), dd))
  H <- numDeriv::hessian(f_ll, th, dd = d)
  Hinv <- tryCatch(solve(-H), error = function(e) matrix(NA, 3, 3))
  G <- t(sapply(split(d, d$Units), function(u) numDeriv::grad(f_ll, th, dd = u)))
  p <- nat(th); J <- diag(c(p[1], p[2] * (1 - p[2]), p[3]))
  Vth_r <- Hinv %*% crossprod(G) %*% Hinv
  Vr <- J %*% Vth_r %*% J
  Hinv <- J %*% Hinv %*% J
  list(V = Hinv, Vr = Vr, Vth_r = Vth_r, se = sqrt(pmax(diag(Hinv), 0)), se_r = sqrt(pmax(diag(Vr), 0)))
}

# quantili: non ristretti (P di TUTTI i semi) e ristretti (P dei germinati)
tq <- function(p, prob, restricted = FALSE) {
  b <- p[1]; d <- p[2]; e <- p[3]
  if (restricted) return(exp(log(e) - log(1 / prob - 1) / b))
  if (prob >= d) return(NA)
  exp(log(e) - log(d / prob - 1) / b)
}
tq_se <- function(th, V, prob, restricted = FALSE) {   # V sulla scala trasformata
  if (is.na(tq(nat(th), prob, restricted))) return(NA)
  g <- tryCatch(numDeriv::grad(function(q) tq(nat(q), prob, restricted), th),
                error = function(e) rep(NA, 3))
  sqrt(drop(t(g) %*% V %*% g))
}

## ---------------------------------------------------------------- D. NLS su cumulate
cum_data <- function(d) do.call(rbind, lapply(split(d, d$Units), function(u) {
  u <- u[is.finite(u$timeAf), ]; u$propCum <- cumsum(u$count) / u$nSeeds; u }))
fit_nls <- function(dc) {
  if (max(dc$propCum) == 0) return(NULL)
  st <- list(b = 3, d = max(dc$propCum), e = dc$timeAf[which.max(dc$propCum >= max(dc$propCum) / 2)])
  m <- try(nls(propCum ~ d / (1 + exp(-b * (log(timeAf) - log(e)))), data = dc,
               start = st, algorithm = "port", lower = c(0.1, 0.001, 0.1),
               upper = c(100, 1.5, 100), control = list(maxiter = 500)), silent = TRUE)
  if (inherits(m, "try-error")) return(NULL)
  m
}

## ---------------------------------------------------------------- E. indici
indici <- function(u) {
  u <- u[is.finite(u$timeAf), ]
  n <- u$count; t <- u$timeAf; N <- sum(n); S <- u$nSeeds[1]
  mgt <- if (N > 0) sum(n * t) / N else NA
  vgt <- if (N > 1) sum(n * (t - mgt)^2) / (N - 1) else NA
  f <- if (N > 0) n[n > 0] / N else NA
  cumn <- cumsum(n)
  t50c <- NA                                         # Coolbear (ristretto)
  if (N > 0) { h <- N / 2; j <- which(cumn > h)[1]
    if (j == 1) t50c <- t[1] else { i <- j - 1
      t50c <- t[i] + (h - cumn[i]) * (t[j] - t[i]) / (cumn[j] - cumn[i]) } }
  data.frame(Species = u$Species[1], Treatment = u$Treatment[1], Dish = u$Dish[1],
             Seeds = S, Germ = N, GRP = 100 * N / S, MGT = mgt,
             MGR = if (N > 0) 1 / mgt else NA, SDG = sqrt(vgt),
             CVG = 100 * sqrt(vgt) / mgt,
             UNC = if (N > 0) -sum(f * log2(f)) else NA,
             SYN = if (N > 1) sum(n * (n - 1) / 2) / (N * (N - 1) / 2) else NA,
             T50_Coolbear = t50c)
}

## ---------------------------------------------------------------- ciclo specie
par_tab <- q_tab <- test_tab <- nls_tab <- curve_tab <- npmle_tab <- list()
ind_tab <- do.call(rbind, lapply(split(long, long$Units), indici))
ind_tab$Treatment <- factor(ind_tab$Treatment, levels = lev)

for (sp in sort(unique(long$Species))) {
  message("== ", sp)
  d <- droplevels(subset(long, Species == sp))
  fits <- lapply(split(d, d$Treatment), fit_te)
  ll_full <- sum(sapply(fits, `[[`, "ll"))
  pool <- fit_te(d); ll_pool <- pool$ll
  LR <- 2 * (ll_full - ll_pool); df <- 3 * (nlevels(d$Treatment) - 1)

  # permutazioni: si rimescolano le etichette dei trattamenti fra capsule
  dish_tr <- unique(d[, c("Units", "Treatment")])
  LRp <- replicate(B_PERM, {
    pt <- setNames(sample(dish_tr$Treatment), dish_tr$Units)
    dp <- d; dp$Treatment <- pt[dp$Units]
    2 * (sum(sapply(split(dp, dp$Treatment), function(x) fit_te(x, pool$th)$ll)) - ll_pool)
  })
  # ANOVA sugli indici
  I <- subset(ind_tab, Species == sp)
  p_grp <- summary(aov(GRP ~ Treatment, I))[[1]][1, 5]
  p_mgt <- tryCatch(summary(aov(MGT ~ Treatment, I))[[1]][1, 5], error = function(e) NA)
  p_bin <- anova(glm(cbind(Germ, Seeds - Germ) ~ Treatment, quasibinomial, I),
                 test = "F")[2, 6]
  test_tab[[sp]] <- data.frame(Species = sp, LR = LR, df = df,
                               P_LR_chisq = pchisq(LR, df, lower.tail = FALSE),
                               P_LR_perm = (1 + sum(LRp >= LR)) / (B_PERM + 1),
                               P_ANOVA_GRP = p_grp, P_ANOVA_MGT = p_mgt,
                               P_quasibinom_GRP = p_bin)

  for (tr in names(fits)) {
    ft <- fits[[tr]]; dt <- subset(d, Treatment == tr)
    if (!ft$ok) { par_tab[[paste(sp, tr)]] <- data.frame(Species = sp, Treatment = tr,
        Germ_tot = 0, b = NA, d = 0, e = NA, se_b = NA, se_d = NA, se_e = NA,
        seR_b = NA, seR_d = NA, seR_e = NA); next }
    s <- se_te(dt, ft$th)
    par_tab[[paste(sp, tr)]] <- data.frame(Species = sp, Treatment = tr,
      Germ_tot = sum(dt$count[is.finite(dt$timeAf)]),
      b = ft$p[1], d = ft$p[2], e = ft$p[3],
      se_b = s$se[1], se_d = s$se[2], se_e = s$se[3],
      seR_b = s$se_r[1], seR_d = s$se_r[2], seR_e = s$se_r[3])
    for (pr in c(0.1, 0.5)) {
      q_tab[[paste(sp, tr, pr)]] <- data.frame(Species = sp, Treatment = tr, prob = pr,
        T_nonristretto = tq(ft$p, pr), seR_T = tq_se(ft$th, s$Vth_r, pr),
        T_ristretto = tq(ft$p, pr, TRUE), seR_Tr = tq_se(ft$th, s$Vth_r, pr, TRUE))
    }
    tt <- seq(0.05, max(d$timeBef), length.out = 200)
    curve_tab[[paste(sp, tr)]] <- data.frame(Species = sp, Treatment = tr, t = tt,
                                             F = Fll(tt, ft$p))
    # D. regressione non lineare (ignora la censura)
    m <- fit_nls(cum_data(dt))
    if (!is.null(m)) {
      cs <- summary(m)$coefficients
      nls_tab[[paste(sp, tr)]] <- data.frame(Species = sp, Treatment = tr,
        b = cs["b", 1], d = cs["d", 1], e = cs["e", 1],
        se_b = cs["b", 2], se_d = cs["d", 2], se_e = cs["e", 2])
    }
    # F. NPMLE di Turnbull
    dd <- dt[dt$count > 0, ]
    sv <- survfit(Surv(ifelse(dd$timeBef == 0, 1e-8, dd$timeBef),
                       ifelse(is.finite(dd$timeAf), dd$timeAf, NA),
                       type = "interval2") ~ 1, weights = dd$count)
    npmle_tab[[paste(sp, tr)]] <- data.frame(Species = sp, Treatment = tr,
                                             t = c(0, sv$time), F = c(0, 1 - sv$surv))
  }
}

bind <- function(x) { y <- do.call(rbind, x); rownames(y) <- NULL; y }
par_tab <- bind(par_tab); q_tab <- bind(q_tab); test_tab <- bind(test_tab)
nls_tab <- bind(nls_tab); curve_tab <- bind(curve_tab); npmle_tab <- bind(npmle_tab)

write.csv(par_tab,  "risultati/verifica_TE_parametri.csv", row.names = FALSE)
write.csv(q_tab,    "risultati/verifica_TE_quantili.csv",  row.names = FALSE)
write.csv(test_tab, "risultati/verifica_test_confronto.csv", row.names = FALSE)
write.csv(nls_tab,  "risultati/verifica_NLS_parametri.csv", row.names = FALSE)
write.csv(ind_tab,  "risultati/verifica_indici_per_capsula.csv", row.names = FALSE)

## medie degli indici per specie x trattamento
agg <- aggregate(cbind(GRP, MGT, UNC, SYN, T50_Coolbear) ~ Species + Treatment,
                 ind_tab, mean, na.action = na.pass)
write.csv(agg, "risultati/verifica_indici_medie.csv", row.names = FALSE)

## ---------------------------------------------------------------- figure
for (x in c("curve_tab", "npmle_tab")) {
  y <- get(x); y$Treatment <- factor(y$Treatment, levels = lev); assign(x, y) }
pal <- c(CTRL = "#2a6f97", `50-AWE` = "#8ab17d", `75-AWE` = "#e9c46a", `100-AWE` = "#c0392b")
g1 <- ggplot() +
  geom_step(data = npmle_tab, aes(t, F, colour = Treatment), linewidth = .5, alpha = .6) +
  geom_line(data = curve_tab, aes(t, F, colour = Treatment), linewidth = .9) +
  facet_wrap(~ Species, scales = "free_x", ncol = 4) +
  scale_colour_manual(values = pal, name = "Trattamento") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Giorni", y = "Proporzione cumulata di semi germinati",
       title = "Curve time-to-event LL.3 (linee) e NPMLE di Turnbull (gradini)",
       subtitle = "Dati Ugolini et al. - estratto di Abies alba (AWE)") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("figure/curve_TE_tutte_le_specie.png", g1, width = 11, height = 6.5, dpi = 150)

cmp <- merge(par_tab[, c("Species", "Treatment", "e", "seR_e", "se_e")],
             nls_tab[, c("Species", "Treatment", "e", "se_e")],
             by = c("Species", "Treatment"), suffixes = c("_TE", "_NLS"))
write.csv(cmp, "risultati/verifica_confronto_ES_TE_vs_NLS.csv", row.names = FALSE)

print(test_tab, digits = 3)
print(par_tab, digits = 3)
