#' Modelli di tempo fisiologico: idro-tempo, termo-tempo, idro-termo-tempo
#'
#' Adatta modelli in cui la curva di germinazione dipende da una covariata
#' ambientale continua (potenziale idrico, temperatura, o entrambe).
#'
#' * `engine = "drcSeedGerm"` (consigliato): modelli time-to-event in una sola
#'   fase con `drcte::drmte()` e le funzioni di 'drcSeedGerm' (es. `HTE1`,
#'   `HTLL`, `HTnorm`, `TTEM`, `TTERF`, `TTERFc`, `HTTEM`, `HTTLL.BS`...).
#'   Alcuni modelli richiedono valori iniziali (`start`).
#' * `engine = "seedr"`: modelli classici di Bradford (idro-tempo) e di
#'   Garcia-Huidobro (termo-tempo) con `seedr::physiotime()`.
#'
#' @param x oggetto `germdata` con la/le covariate fra le colonne.
#' @param covariates nome/i delle colonne delle covariate (nell'ordine voluto
#'   dal modello, es. `c("water", "temp")`).
#' @param model nome della funzione di 'drcSeedGerm'.
#' @param engine `"drcSeedGerm"` o `"seedr"`.
#' @param method per seedr: `"bradford"` o `"huidobro"`.
#' @param strata fattori per analisi separate (es. specie o lotto).
#' @param start valori iniziali (drcSeedGerm).
#' @param ... altri argomenti passati a `drmte()` o `physiotime()`.
#' @return lista di modelli, uno per strato (classe `germphysio`).
#' @export
germ_physiotime <- function(x, covariates, model = "HTE1",
                            engine = c("drcSeedGerm", "seedr"),
                            method = c("bradford", "huidobro"),
                            strata = NULL, start = NULL, ...) {
  stopifnot(inherits(x, "germdata"))
  engine <- match.arg(engine)
  if (!requireNamespace(engine, quietly = TRUE))
    stop("Il pacchetto '", engine, "' non e' installato: vedi rgv_install().")
  miss <- setdiff(covariates, names(x))
  if (length(miss)) stop("Covariate non trovate: ", paste(miss, collapse = ", "))
  sl <- split_strata(x, strata)
  mods <- lapply(sl, function(d) {
    if (engine == "drcSeedGerm") {
      if (!requireNamespace("drcte", quietly = TRUE)) stop("Serve anche 'drcte'.")
      fct <- getExportedValue("drcSeedGerm", model)()
      f <- stats::as.formula(paste("count ~ timeBef + timeAf +", paste(covariates, collapse = " + ")))
      a <- list(f, fct = fct, data = d, ...)
      if (!is.null(start)) a$start <- start
      m <- do.call(drcte::drmte, a)
      attr(m, "rgv_data") <- d
      m
    } else {
      if (length(covariates) != 1) stop("seedr usa una sola covariata.")
      dd <- d[is.finite(d$timeAf), ]
      seedr::physiotime(d = dd, t = "timeAf", x = covariates, g = "count",
                        pg = "nSeeds", reps = "Units", method = match.arg(method), ...)
    }
  })
  structure(mods, class = "germphysio", engine = engine, model = model)
}

#' @rdname germ_physiotime
#' @export
germ_hydrotime <- function(x, covariates = "Psi", model = "HTE1", ...) {
  germ_physiotime(x, covariates, model = model, method = "bradford", ...)
}

#' @rdname germ_physiotime
#' @export
germ_thermaltime <- function(x, covariates = "Temp", model = "TTEM", ...) {
  germ_physiotime(x, covariates, model = model, method = "huidobro", ...)
}

#' @export
print.germphysio <- function(x, ...) {
  cat("<germphysio> motore", attr(x, "engine"), "| modello", attr(x, "model"),
      "| strati:", length(x), "\n")
  for (s in names(x)) { cat("\n##", s, "\n"); print(x[[s]]) }
  invisible(x)
}
