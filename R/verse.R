rgv_packages <- function() {
  data.frame(
    package = c("drcte", "drc", "drcSeedGerm", "GerminaR", "germinationmetrics", "seedr", "survival", "rstan"),
    source  = c("CRAN", "CRAN", "GitHub: OnofriAndreaPG/drcSeedGerm", "CRAN", "CRAN", "CRAN", "CRAN", "CRAN"),
    role    = c("curve time-to-event, confronti, quantili",
                "funzioni di base dose-risposta",
                "idro-, termo-, idro-termo-tempo",
                "indici + ANOVA + app GerminaQuant",
                "catalogo di indici, curva di Hill",
                "idro/termo-tempo classici (Bradford, Garcia-Huidobro)",
                "NPMLE nel motore base",
                "motore bayesiano (in alternativa: cmdstanr)"),
    stringsAsFactors = FALSE)
}

#' Stato, installazione e caricamento dei pacchetti dell'ecosistema
#'
#' `rgv_status()` mostra quali pacchetti sono installati e la loro versione;
#' `rgv_install()` installa quelli mancanti (CRAN e GitHub);
#' `rgv_attach()` li carica tutti, come `library(tidyverse)`.
#'
#' @param upgrade reinstallare anche quelli presenti.
#' @return `rgv_status()`: data frame; gli altri: invisibile.
#' @export
rgv_status <- function() {
  p <- rgv_packages()
  p$installed <- vapply(p$package, requireNamespace, logical(1), quietly = TRUE)
  p$version <- vapply(p$package, function(k)
    if (requireNamespace(k, quietly = TRUE)) as.character(utils::packageVersion(k)) else "-",
    character(1))
  p[, c("package", "installed", "version", "role", "source")]
}

#' @rdname rgv_status
#' @export
rgv_install <- function(upgrade = FALSE) {
  p <- rgv_packages()
  todo <- if (upgrade) p$package else p$package[!vapply(p$package, requireNamespace, logical(1), quietly = TRUE)]
  cran <- intersect(todo, p$package[p$source == "CRAN"])
  if (length(cran)) utils::install.packages(cran)
  if ("drcSeedGerm" %in% todo) {
    if (!requireNamespace("remotes", quietly = TRUE)) utils::install.packages("remotes")
    getExportedValue("remotes", "install_github")("OnofriAndreaPG/drcSeedGerm", upgrade = "never")
  }
  invisible(rgv_status())
}

#' @rdname rgv_status
#' @export
rgv_attach <- function() {
  ok <- character()
  for (k in rgv_packages()$package)
    if (requireNamespace(k, quietly = TRUE)) {
      suppressPackageStartupMessages(attachNamespace_safe(k)); ok <- c(ok, k)
    }
  message("Caricati: ", paste(ok, collapse = ", "))
  invisible(ok)
}

attachNamespace_safe <- function(k) {
  if (!paste0("package:", k) %in% search())
    do.call("library", list(k, character.only = TRUE))
}

.onAttach <- function(libname, pkgname) {
  st <- vapply(rgv_packages()$package, requireNamespace, logical(1), quietly = TRUE)
  packageStartupMessage(
    "rGerminaverse ", utils::packageVersion(pkgname), " - pacchetti disponibili: ",
    paste(names(st)[st], collapse = ", "),
    if (any(!st)) paste0("\n  mancanti: ", paste(names(st)[!st], collapse = ", "),
                         " (rgv_install(); intanto engine = \"base\")"))
}
