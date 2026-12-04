#' Confronta le curve di germinazione fra i livelli di un fattore
#'
#' Verifica l'ipotesi nulla che le curve (capacita', velocita' e uniformita'
#' insieme) siano uguali fra i livelli di `curve`, in ogni strato.
#' Il P-value di riferimento e' quello con **permutazioni delle unita'**
#' (capsule), che rispetta la loro indipendenza; quello chi-quadro e'
#' riportato per confronto ed e' di solito troppo ottimista.
#'
#' * motore `"base"`: test del rapporto di verosimiglianza fra il modello con
#'   una LL.3 per livello e il modello con una sola curva; permutazioni delle
#'   etichette fra unita'.
#' * motore `"drcte"`: `drcte::compCDF()` (LR per modelli parametrici,
#'   Wilcoxon/log-rank per NPMLE, Cramer-von Mises per KDE).
#'
#' Con `engine = "stan"` restituisce i contrasti a posteriori di
#' [germ_contrasts()] invece dei P-value.
#'
#' @param fit oggetto `germfit`.
#' @param B numero di permutazioni (199 => P minimo 0,005).
#' @param seed seme casuale, per risultati riproducibili.
#' @return data frame (classe `germcompare`), una riga per strato.
#' @examples
#' pis <- germ_subset(ugolini, Species == "Pisum sativum")
#' germ_compare(germ_fit(pis, engine = "base"), B = 49)
#' @export
germ_compare <- function(fit, B = 199, seed = 1) {
  stopifnot(inherits(fit, "germfit"))
  if (fit$engine == "stan") return(germ_contrasts(fit))
  set.seed(seed)
  res <- lapply(names(fit$fits), function(s) {
    if (fit$engine == "base") compare_base(fit, s, B) else compare_drcte(fit, s, B)
  })
  res <- do.call(rbind, res); rownames(res) <- NULL
  class(res) <- c("germcompare", "data.frame")
  res
}

compare_base <- function(fit, s, B) {
  if (fit$model != "LL.3") stop("Il motore base confronta solo modelli LL.3.")
  d <- split_strata(fit$data, fit$strata)[[s]]
  cv <- fit$curve
  f <- fit$fits[[s]]
  ll_full <- sum(vapply(f, function(z) z$ll, 0))
  pool <- ll3_fit_base(d, se = FALSE)
  k <- length(f)
  LR <- 2 * (ll_full - pool$ll); df <- 3 * (k - 1)
  ut <- d[!duplicated(d$Units), c("Units", cv)]
  perm <- replicate(B, {
    lab <- stats::setNames(sample(as.character(ut[[cv]])), ut$Units)
    dp <- d; dp$.lab <- lab[dp$Units]
    2 * (sum(vapply(split(dp, dp$.lab), function(z)
      if (sum(z$count[is.finite(z$timeAf)]) == 0) 0 else ll3_fit_base(z, start = pool$th)$ll, 0)) - pool$ll)
  })
  data.frame(stratum = s, test = "LR (LL.3)", statistic = LR, df = df,
             p_chisq = stats::pchisq(LR, df, lower.tail = FALSE),
             p_permutation = (1 + sum(perm >= LR - 1e-8)) / (B + 1),
             B = B, units = nrow(ut))
}

compare_drcte <- function(fit, s, B) {
  m <- fit$fits[[s]]; d <- attr(m, "rgv_data")
  ct <- if (fit$model %in% c("NPMLE", "KDE"))
    drcte::compCDF(m, units = d$Units, B = B, display = FALSE)
  else drcte::compCDF(m, type = "permutation", units = d$Units, B = B, display = FALSE)
  txt <- paste(utils::capture.output(print(ct)), collapse = "\n")
  data.frame(stratum = s,
             test = switch(fit$model, NPMLE = "Wilcoxon (NPMLE)",
                           KDE = "Cramer-von Mises (KDE)", "LR"),
             statistic = pick_num(ct, c("val", "statistic", "LR", "Tobs", "T", "D")),
             df = pick_num(ct, c("df", "Df")),
             p_chisq = pick_num(ct, c("pval", "p.value", "pvalue")),
             p_permutation = pick_num(ct, c("pval.perm", "pvalPerm", "p.perm", "permutation")),
             B = B, units = length(unique(d$Units)), output = txt)
}

pick_num <- function(obj, keys) {
  if (!is.list(obj)) return(NA_real_)
  nm <- names(obj)
  for (k in keys) {
    hit <- which(tolower(nm) == tolower(k))
    if (length(hit)) { v <- suppressWarnings(as.numeric(unlist(obj[[hit[1]]]))); if (length(v)) return(v[length(v)]) }
  }
  NA_real_
}

#' @export
print.germcompare <- function(x, ...) {
  y <- as_df(x); y$output <- NULL
  print(y, row.names = FALSE, digits = 3)
  if (!is.null(x$output) && anyNA(x$p_permutation))
    cat("\nP non estratti automaticamente: vedi la colonna 'output' (testo di compCDF).\n")
  invisible(x)
}
