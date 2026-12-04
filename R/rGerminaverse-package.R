#' rGerminaverse: un'interfaccia unica per l'analisi della germinazione
#'
#' Il pacchetto riunisce il meglio dei pacchetti R per la germinazione dei
#' semi dietro poche funzioni coerenti:
#'
#' * **dati**: [germ_from_daily()], [germ_from_wide()], [germ_from_cumulative()]
#'   creano un oggetto `germdata` (formato LONG GROUPED con censura);
#'   [germ_wide()] lo riporta in formato WIDE; [germ_check()] cerca errori.
#' * **curve time-to-event**: [germ_fit()], [germ_compare()], [germ_quantiles()]
#'   (motore `"drcte"` oppure `"base"`, scritto in R base).
#' * **indici**: [germ_indices()] (motori `"base"`, `"GerminaR"`,
#'   `"germinationmetrics"`).
#' * **tempo fisiologico**: [germ_hydrotime()], [germ_thermaltime()]
#'   (motori `"drcSeedGerm"` e `"seedr"`).
#' * **sintesi**: [germ_report()].
#' * **ecosistema**: [rgv_install()], [rgv_attach()], [rgv_status()].
#'
#' I pacchetti specializzati sono in `Suggests`: si usano se installati.
#' Il motore `"base"` permette di verificare i risultati senza di essi.
#'
#' @keywords internal
"_PACKAGE"
