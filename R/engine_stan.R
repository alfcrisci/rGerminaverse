#' Distribuzioni a priori per il motore bayesiano
#'
#' Priori debolmente informative per il modello gerarchico LL.3 di
#' `germ_fit(engine = "stan")`. I parametri sono su scala trasformata:
#' `logit(d)` (frazione germinabile), `log(e)` (tempo mediano dei
#' germinabili), `log(b)` (pendenza). Gli effetti casuali delle unita'
#' (capsule) agiscono su `logit(d)` e `log(e)` con deviazioni standard
#' `sigma_d` e `sigma_e` (priori semi-normali).
#'
#' @param logit_d media e deviazione standard della normale su logit(d).
#'   Il default `c(0, 1.5)` e' quasi uniforme fra 0 e 1.
#' @param log_e media e deviazione standard su log(e). Con media `NA` si usa
#'   log(meta' della durata della prova) per ogni strato.
#' @param log_b media e deviazione standard su log(b): il default mette il
#'   95% della probabilita' fra b = 0,9 e b = 17.
#' @param sigma_d,sigma_e scale delle semi-normali sugli effetti di capsula.
#' @return lista di classe `germprior`.
#' @examples
#' germ_prior()
#' germ_prior(logit_d = c(1, 1))   # attesa di alta germinabilita'
#' @export
germ_prior <- function(logit_d = c(0, 1.5), log_e = c(NA, 1),
                       log_b = c(log(4), 0.75), sigma_d = 1, sigma_e = 0.5) {
  structure(list(logit_d = logit_d, log_e = log_e, log_b = log_b,
                 sigma_d = sigma_d, sigma_e = sigma_e), class = "germprior")
}

#' @export
print.germprior <- function(x, ...) {
  cat("Priori del modello gerarchico LL.3:\n")
  cat(sprintf("  logit(d) ~ Normale(%.2f, %.2f)\n", x$logit_d[1], x$logit_d[2]))
  cat(sprintf("  log(e)   ~ Normale(%s, %.2f)\n",
              if (is.na(x$log_e[1])) "log(durata/2)" else sprintf("%.2f", x$log_e[1]), x$log_e[2]))
  cat(sprintf("  log(b)   ~ Normale(%.2f, %.2f)\n", x$log_b[1], x$log_b[2]))
  cat(sprintf("  sigma_d ~ Semi-normale(%.2f), sigma_e ~ Semi-normale(%.2f)\n", x$sigma_d, x$sigma_e))
  invisible(x)
}

.rgv_cache <- new.env(parent = emptyenv())

stan_backend <- function(backend) {
  if (backend == "auto") {
    if (requireNamespace("cmdstanr", quietly = TRUE) &&
        !is.null(tryCatch(getExportedValue("cmdstanr", "cmdstan_path")(), error = function(e) NULL)))
      return("cmdstanr")
    if (requireNamespace("rstan", quietly = TRUE)) return("rstan")
    stop("Il motore 'stan' richiede 'cmdstanr' (con CmdStan) oppure 'rstan'.")
  }
  if (!requireNamespace(backend, quietly = TRUE)) stop("Il pacchetto '", backend, "' non e' installato.")
  backend
}

stan_model_obj <- function(backend) {
  key <- paste0("model_", backend)
  if (!is.null(.rgv_cache[[key]])) return(.rgv_cache[[key]])
  f <- system.file("stan", "germ_ll3.stan", package = "rGerminaverse")
  message("Compilo il modello Stan (solo la prima volta in questa sessione)...")
  m <- if (backend == "cmdstanr") getExportedValue("cmdstanr", "cmdstan_model")(f)
       else getExportedValue("rstan", "stan_model")(file = f, model_name = "germ_ll3")
  .rgv_cache[[key]] <- m
  m
}

stan_data <- function(d, curve, prior, pooled = FALSE) {
  lev <- if (pooled) "(comune)" else levels(droplevels(factor(d[[curve]])))
  units <- unique(d$Units)
  ucurve <- if (pooled) rep(1L, length(units))
            else match(as.character(d[[curve]][match(units, d$Units)]), lev)
  r <- d[d$count > 0, ]
  tmax <- max(d$timeBef)
  le <- prior$log_e; if (is.na(le[1])) le[1] <- log(tmax / 2)
  list(N = nrow(r), K = length(lev), J = length(units), curve = as.array(ucurve),
       unit = as.array(match(r$Units, units)), tb = r$timeBef,
       ta = ifelse(is.finite(r$timeAf), r$timeAf, 0),
       right = as.array(as.integer(!is.finite(r$timeAf))),
       count = as.array(as.integer(r$count)), P = 2L, probs = c(0.1, 0.5),
       p_logit_d = prior$logit_d, p_log_e = le, p_log_b = prior$log_b,
       p_sigma_d = prior$sigma_d, p_sigma_e = prior$sigma_e,
       .levels = lev, .units = units)
}

fit_stan_stratum <- function(d, curve, prior, chains = 4, iter = 2000, seed = 1,
                             cores = getOption("mc.cores", 1L), adapt_delta = 0.99,
                             backend = "auto", pooled = FALSE, refresh = 0) {
  backend <- stan_backend(backend)
  sd <- stan_data(d, curve, prior, pooled)
  dat <- sd[!startsWith(names(sd), ".")]
  m <- stan_model_obj(backend)
  pars <- c("d", "e", "b", "mu_d", "mu_e", "mu_b", "sigma_d", "sigma_e", "log_lik")
  if (backend == "cmdstanr") {
    f <- m$sample(data = dat, chains = chains, parallel_chains = cores, iter_warmup = iter / 2,
                  iter_sampling = iter / 2, seed = seed, adapt_delta = adapt_delta,
                  refresh = refresh, show_messages = FALSE)
    dr <- f$draws(variables = pars, format = "draws_matrix")
    dr <- matrix(unclass(dr), nrow = nrow(dr), dimnames = list(NULL, colnames(dr)))
    s <- f$summary(variables = c("mu_d", "mu_e", "mu_b", "sigma_d", "sigma_e"))
    diag <- list(rhat_max = max(s$rhat, na.rm = TRUE), ess_min = min(s$ess_bulk, na.rm = TRUE),
                 divergent = sum(f$diagnostic_summary(quiet = TRUE)$num_divergent))
  } else {
    f <- getExportedValue("rstan", "sampling")(m, data = dat, chains = chains, iter = iter,
                  cores = cores, seed = seed, refresh = refresh,
                  control = list(adapt_delta = adapt_delta))
    dr <- as.matrix(f, pars = pars)
    s <- getExportedValue("rstan", "summary")(f, pars = c("mu_d", "mu_e", "mu_b", "sigma_d", "sigma_e"))$summary
    diag <- list(rhat_max = max(s[, "Rhat"], na.rm = TRUE), ess_min = min(s[, "n_eff"], na.rm = TRUE),
                 divergent = getExportedValue("rstan", "get_num_divergent")(f))
  }
  if (diag$divergent > 0 || diag$rhat_max > 1.01)
    warning("Diagnostiche MCMC da controllare (R-hat max ", round(diag$rhat_max, 3),
            ", transizioni divergenti ", diag$divergent, "): aumentare 'iter' o 'adapt_delta'.",
            call. = FALSE)
  list(ok = TRUE, draws = dr, levels = sd$.levels, units = sd$.units, diag = diag,
       backend = backend, prior = prior, tmax = max(d$timeBef))
}

stan_cols <- function(dr, p, k) dr[, sprintf("%s[%d]", p, k)]

summ <- function(x, level = 0.95) {
  a <- (1 - level) / 2
  c(estimate = stats::median(x), se = stats::sd(x),
    lower = unname(stats::quantile(x, a)), upper = unname(stats::quantile(x, 1 - a)))
}

coef_stan <- function(f, s) {
  out <- list()
  for (k in seq_along(f$levels)) for (p in c("b", "d", "e")) {
    v <- summ(stan_cols(f$draws, p, k))
    out[[length(out) + 1]] <- data.frame(stratum = s, curve = f$levels[k], param = p,
                                         estimate = v[["estimate"]], se = v[["se"]],
                                         lower = v[["lower"]], upper = v[["upper"]])
  }
  for (p in c("sigma_d", "sigma_e")) {
    v <- summ(f$draws[, p])
    out[[length(out) + 1]] <- data.frame(stratum = s, curve = "(capsule)", param = p,
                                         estimate = v[["estimate"]], se = v[["se"]],
                                         lower = v[["lower"]], upper = v[["upper"]])
  }
  do.call(rbind, out)
}

tq_draws <- function(f, k, prob, restricted = FALSE) {
  d <- stan_cols(f$draws, "d", k); e <- stan_cols(f$draws, "e", k); b <- stan_cols(f$draws, "b", k)
  if (restricted) return(exp(log(e) - log(1 / prob - 1) / b))
  out <- rep(Inf, length(d)); ok <- prob < d
  out[ok] <- exp(log(e[ok]) - log(d[ok] / prob - 1) / b[ok])
  out
}

quant_stan <- function(f, s, probs, rate, restricted) {
  do.call(rbind, lapply(seq_along(f$levels), function(k) do.call(rbind, lapply(probs, function(p) {
    t <- tq_draws(f, k, p, restricted)
    q <- stats::quantile(t, c(0.025, 0.5, 0.975), names = FALSE)
    r <- stats::quantile(1 / t, c(0.025, 0.5, 0.975), names = FALSE)
    data.frame(stratum = s, curve = f$levels[k], prob = p,
               time = q[2], lower = q[1], upper = q[3],
               p_reached = mean(is.finite(t)),
               rate = r[2], rate_lower = r[1], rate_upper = r[3])
  }))))
}

#' Contrasti a posteriori fra trattamenti (motore bayesiano)
#'
#' Per ogni livello confrontato con il riferimento: differenza della frazione
#' germinabile d, rapporto dei tempi mediani e, differenza del tempo al
#' `prob` (T10 di default, non ristretto) e la probabilita' a posteriori che
#' l'effetto vada nella direzione indicata.
#'
#' @param fit oggetto `germfit` con `engine = "stan"`.
#' @param ref livello di riferimento (default: il primo).
#' @param prob proporzione per il quantile confrontato.
#' @return data frame di classe `germcontrast`.
#' @export
germ_contrasts <- function(fit, ref = NULL, prob = 0.1) {
  stopifnot(inherits(fit, "germfit"), fit$engine == "stan")
  out <- lapply(names(fit$fits), function(s) {
    f <- fit$fits[[s]]
    r <- if (is.null(ref)) 1L else match(ref, f$levels)
    if (is.na(r)) stop("Livello di riferimento non trovato: ", ref)
    dr <- f$draws
    res <- do.call(rbind, lapply(setdiff(seq_along(f$levels), r), function(k) {
      dd <- stan_cols(dr, "d", k) - stan_cols(dr, "d", r)
      er <- stan_cols(dr, "e", k) / stan_cols(dr, "e", r)
      tk <- tq_draws(f, k, prob); tr <- tq_draws(f, r, prob)
      td <- tk - tr; td[!is.finite(tk) & is.finite(tr)] <- Inf
      row <- function(q, x, lab, p) {
        x2 <- x[!is.nan(x)]
        qq <- stats::quantile(x2, c(0.025, 0.5, 0.975), names = FALSE)
        data.frame(stratum = s, curve = f$levels[k], vs = f$levels[r], quantity = q,
                   estimate = qq[2], lower = qq[1], upper = qq[3],
                   direction = lab, probability = p)
      }
      rbind(row("d: differenza", dd, "d piu' bassa", mean(dd < 0)),
            row("e: rapporto", er, "germinazione piu' lenta", mean(er > 1)),
            row(sprintf("T%d: differenza (giorni)", round(100 * prob)), td,
                "T piu' lungo", mean(td > 0)))
    }))
    res
  })
  res <- do.call(rbind, out); rownames(res) <- NULL
  structure(res, class = c("germcontrast", "data.frame"))
}

#' @export
print.germcontrast <- function(x, ...) {
  y <- as.data.frame(unclass(x))[, c("stratum", "curve", "vs", "quantity", "estimate",
                                     "lower", "upper", "probability")]
  names(y)[8] <- "P(direzione)"
  print(y, row.names = FALSE, digits = 3)
  cat("\nP(direzione): probabilita' a posteriori che d sia piu' bassa, e piu' lungo,",
      "T piu' lungo rispetto a 'vs'.\n")
  invisible(x)
}

#' Diagnostiche MCMC di un adattamento bayesiano
#'
#' @param fit oggetto `germfit` con `engine = "stan"`.
#' @return data frame con R-hat massimo, numero effettivo minimo di campioni e
#'   transizioni divergenti per strato.
#' @export
germ_diagnostics <- function(fit) {
  stopifnot(inherits(fit, "germfit"), fit$engine == "stan")
  do.call(rbind, lapply(names(fit$fits), function(s) {
    g <- fit$fits[[s]]$diag
    data.frame(stratum = s, rhat_max = g$rhat_max, ess_min = g$ess_min,
               divergent = g$divergent,
               ok = g$rhat_max < 1.01 && g$ess_min > 400 && g$divergent == 0)
  }))
}
