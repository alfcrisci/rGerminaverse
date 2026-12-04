#' Adatta curve time-to-event di germinazione
#'
#' Adatta una curva per ogni livello di `curve`, separatamente per ogni
#' combinazione di `strata` (es. una analisi per specie, una curva per
#' trattamento), tenendo conto della censura per intervallo e a destra.
#'
#' @param x oggetto `germdata`.
#' @param curve fattore le cui curve si vogliono confrontare (default: ultimo
#'   fattore di `groups`).
#' @param strata fattori che definiscono analisi separate (default: gli altri).
#' @param model `"LL.3"` (log-logistica), `"W1.3"`, `"W2.3"` (Weibull),
#'   `"LN.3"` (log-normale), `"NPMLE"` (Turnbull), `"KDE"` (kernel). Il motore
#'   `"base"` supporta `"LL.3"` (e `"NPMLE"` per i grafici, con 'survival').
#' @param engine `"auto"` (drcte se installato, altrimenti base), `"drcte"`,
#'   `"base"`, oppure `"stan"`: modello bayesiano gerarchico LL.3 con effetti
#'   casuali di capsula (vedi `vignette("bayes", package = "rGerminaverse")`).
#' @param upper_d1 vincola la frazione germinabile d <= 1 (solo drcte).
#' @param prior per `engine = "stan"`: priori, vedi [germ_prior()].
#' @param ... per `engine = "stan"`: `chains`, `iter`, `seed`, `cores`,
#'   `adapt_delta`, `backend` (`"auto"`, `"cmdstanr"`, `"rstan"`).
#' @return oggetto `germfit`; usare [coef()], [germ_compare()],
#'   [germ_quantiles()], [plot()].
#' @examples
#' am <- germ_subset(ugolini, Species == "Amaranthus retroflexus")
#' fit <- germ_fit(am, engine = "base")
#' coef(fit)
#' @export
germ_fit <- function(x, curve = NULL, strata = NULL, model = "LL.3",
                     engine = c("auto", "drcte", "base", "stan"), upper_d1 = TRUE,
                     prior = germ_prior(), ...) {
  stopifnot(inherits(x, "germdata"))
  engine <- resolve_engine(match.arg(engine))
  g <- attr(x, "groups")
  if (is.null(curve)) curve <- g[length(g)]
  if (is.null(strata)) strata <- setdiff(g, curve)
  if (any(x$count < 0)) stop("Dati non validi: vedi germ_check().")
  if (engine == "stan" && model != "LL.3")
    stop("Il motore 'stan' supporta solo model = 'LL.3'.")
  if (engine == "base" && !model %in% c("LL.3", "NPMLE"))
    stop("Il motore 'base' supporta solo model = 'LL.3' o 'NPMLE'.")

  sl <- split_strata(x, strata)
  fits <- lapply(sl, function(d) {
    d[[curve]] <- droplevels(factor(d[[curve]]))
    if (engine == "stan") return(fit_stan_stratum(d, curve, prior, ...))
    if (engine == "base") {
      if (model == "NPMLE") return(lapply(split(d, d[[curve]]), npmle_base))
      lapply(split(d, d[[curve]]), ll3_fit_base)
    } else fit_drcte(d, curve, model, upper_d1)
  })
  structure(list(fits = fits, engine = engine, model = model, curve = curve,
                 strata = strata, data = x),
            class = "germfit")
}

resolve_engine <- function(engine, pkg = "drcte") {
  if (engine == "stan") return("stan")
  if (engine != "auto") {
    if (engine != "base" && !requireNamespace(engine, quietly = TRUE))
      stop("Il pacchetto '", engine, "' non e' installato: rgv_install() oppure engine = 'base'.")
    return(engine)
  }
  if (requireNamespace(pkg, quietly = TRUE)) pkg else {
    message("'", pkg, "' non installato: uso il motore 'base'.")
    "base"
  }
}

split_strata <- function(x, strata) {
  df <- as_df(x)
  if (!length(strata)) return(list(`(tutti)` = df))
  key <- do.call(paste, c(unname(as.list(df[, strata, drop = FALSE])), sep = " / "))
  lapply(split(df, factor(key, levels = unique(key))), function(d) {
    for (s in strata) d[[s]] <- droplevels(factor(d[[s]])); d })
}

drcte_fct <- function(model) {
  switch(model,
         LL.3 = drc::LL.3(), W1.3 = drc::W1.3(), W2.3 = drc::W2.3(),
         LN.3 = drc::LN.3(), NPMLE = drcte::NPMLE(), KDE = drcte::KDE(),
         stop("Modello non riconosciuto: ", model))
}

fit_drcte <- function(d, curve, model, upper_d1) {
  nl <- nlevels(d[[curve]])
  args <- list(quote(drcte::drmte), count ~ timeBef + timeAf, fct = drcte_fct(model),
               data = quote(d))
  if (nl > 1) args$curveid <- as.name(curve)
  if (upper_d1 && model %in% c("LL.3", "W1.3", "W2.3", "LN.3"))
    args$upperl <- c(rep(NA, nl), rep(1, nl), rep(NA, nl))
  m <- tryCatch(eval(as.call(args)), error = function(e) {
    message("  drmte congiunto fallito (", conditionMessage(e), "): separate = TRUE")
    args$upperl <- NULL; args$separate <- TRUE
    eval(as.call(args))
  })
  attr(m, "rgv_data") <- d
  m
}

npmle_base <- function(d) {
  if (!requireNamespace("survival", quietly = TRUE)) stop("Serve il pacchetto 'survival'.")
  dd <- d[d$count > 0, ]
  sv <- survival::survfit(survival::Surv(ifelse(dd$timeBef == 0, 1e-8, dd$timeBef),
                                         ifelse(is.finite(dd$timeAf), dd$timeAf, NA),
                                         type = "interval2") ~ 1, weights = dd$count)
  list(ok = TRUE, npmle = data.frame(t = c(0, sv$time), F = c(0, 1 - sv$surv)))
}

#' Parametri delle curve adattate
#'
#' @param object oggetto `germfit`.
#' @param robust per il motore drcte, chiede ES robusti per unita'.
#' @param ... non usato.
#' @return data frame con stima, ES ingenuo e ES robusto per capsula
#'   (motore base; con drcte, la colonna disponibile).
#' @export
coef.germfit <- function(object, robust = TRUE, ...) {
  if (object$model %in% c("NPMLE", "KDE")) stop("Nessun parametro per modelli non parametrici.")
  out <- lapply(names(object$fits), function(s) {
    f <- object$fits[[s]]
    if (object$engine == "stan") return(coef_stan(f, s))
    if (object$engine == "base") {
      do.call(rbind, lapply(names(f), function(k) {
        fk <- f[[k]]
        se  <- if (!is.null(fk$V))  sqrt(pmax(diag(fk$V), 0))  else rep(NA, 3)
        ser <- if (!is.null(fk$Vr)) sqrt(pmax(diag(fk$Vr), 0)) else rep(NA, 3)
        data.frame(stratum = s, curve = k, param = c("b", "d", "e"),
                   estimate = unname(fk$par), se = unname(se), se_robust = unname(ser),
                   germinated = fk$germ, seeds = fk$seeds)
      }))
    } else drcte_coef(f, robust, s)
  })
  res <- do.call(rbind, out); rownames(res) <- NULL
  res
}

drcte_coef <- function(m, robust, stratum) {
  d <- attr(m, "rgv_data")
  cl <- if (robust) as.call(list(quote(summary), m, robust = TRUE, units = quote(Units)))
        else as.call(list(quote(summary), m))
  s <- tryCatch(eval(cl, d, environment()), error = function(e) {
    if (robust) warning("ES robusti non disponibili: ", conditionMessage(e), call. = FALSE)
    summary(m)
  })
  cf <- if (!is.null(s$coefficients)) s$coefficients else stats::coef(s)
  nm <- rownames(cf)
  r <- data.frame(stratum = stratum, curve = sub("^[^:]*:", "", nm),
                  param = sub(":.*$", "", nm), estimate = cf[, 1],
                  se = NA_real_, se_robust = NA_real_)
  if (robust) r$se_robust <- cf[, 2] else r$se <- cf[, 2]
  # in drc/drcte b ha segno opposto rispetto al motore base: lo riportiamo > 0
  r$estimate[r$param == "b"] <- abs(r$estimate[r$param == "b"])
  r
}

#' @export
print.germfit <- function(x, ...) {
  cat("<germfit> modello", x$model, "| motore", x$engine, "| curve:", x$curve,
      "| strati:", length(x$fits), "\n")
  if (!x$model %in% c("NPMLE", "KDE")) {
    cf <- stats::coef(x)
    w <- stats::reshape(cf[, c("stratum", "curve", "param", "estimate")],
                        idvar = c("stratum", "curve"), timevar = "param",
                        direction = "wide")
    names(w) <- sub("estimate.", "", names(w), fixed = TRUE)
    print(w, row.names = FALSE, digits = 3)
  }
  invisible(x)
}
