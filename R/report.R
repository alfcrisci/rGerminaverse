#' Analisi completa in una riga
#'
#' Esegue in sequenza [germ_check()], [germ_fit()], [germ_compare()],
#' [germ_quantiles()], [germ_indices()] e [germ_anova()], e mette a confronto
#' in una tabella il test sulle curve e le ANOVA sugli indici.
#'
#' @inheritParams germ_fit
#' @param B permutazioni per [germ_compare()].
#' @param probs quantili da stimare.
#' @return lista di classe `germreport`.
#' @examples
#' \donttest{
#' r <- germ_report(ugolini, engine = "base", B = 49)
#' r$confronto
#' }
#' @export
germ_report <- function(x, curve = NULL, strata = NULL, engine = c("auto", "drcte", "base"),
                        B = 199, probs = c(0.1, 0.5)) {
  g <- attr(x, "groups")
  if (is.null(curve)) curve <- g[length(g)]
  if (is.null(strata)) strata <- setdiff(g, curve)
  chk <- germ_check(x, curve, strata)
  fit <- germ_fit(x, curve, strata, model = "LL.3", engine = match.arg(engine))
  cmp <- germ_compare(fit, B = B)
  q <- germ_quantiles(fit, probs = probs)
  ind <- germ_indices(x)
  a1 <- germ_anova(ind, "GRP", curve, strata)
  a2 <- germ_anova(ind, "MGT", curve, strata)
  conf <- data.frame(stratum = cmp$stratum,
                     p_curve_permutazioni = cmp$p_permutation,
                     p_curve_chisq = cmp$p_chisq,
                     p_ANOVA_GRP = a1$p_value[match(cmp$stratum, a1$stratum)],
                     p_ANOVA_MGT = a2$p_value[match(cmp$stratum, a2$stratum)])
  structure(list(check = chk, fit = fit, parametri = stats::coef(fit), confronto = conf,
                 test = cmp, quantili = q, indici = ind),
            class = "germreport")
}

#' @export
print.germreport <- function(x, ...) {
  cat("== Controllo dei dati ==\n"); print(x$check)
  cat("\n== Confronto fra curve e ANOVA sugli indici (P-value) ==\n")
  print(x$confronto, row.names = FALSE, digits = 3)
  cat("\nAltri elementi: $parametri, $test, $quantili, $indici, $fit\n")
  invisible(x)
}
