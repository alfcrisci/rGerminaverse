# rGerminaverse <img src="man/figures/logo.png" align="right" height="139" alt="rGerminaverse logo" />

Un'interfaccia unica per l'analisi dei dati di germinazione ed emergenza dei semi in R.

`rGerminaverse` non riscrive i pacchetti esistenti: li riunisce dietro un formato di dati
unico e poche funzioni coerenti, e rende predefinito l'approccio statisticamente corretto
(curve time-to-event con censura, test con permutazioni delle capsule).

| Funzione | Cosa fa | Motore |
| --- | --- | --- |
| `germ_from_daily()`, `germ_from_wide()`, `germ_from_cumulative()` | dati → `germdata` | proprio |
| `germ_wide()`, `germ_subset()` | conversione e selezione | proprio |
| `germ_check()` | controlli prima dell'analisi | proprio |
| `germ_fit()` | curve LL.3, W1.3, W2.3, LN.3, NPMLE, KDE | `drcte`, `base` o `stan` (bayesiano gerarchico) |
| `germ_compare()` | confronto fra trattamenti con permutazioni | `drcte::compCDF` o `base` |
| `germ_quantiles()` | T10, T50... e velocità, ES robusti o intervalli credibili | `drcte`, `base` o `stan` |
| `germ_contrasts()`, `germ_diagnostics()`, `germ_prior()` | effetti a posteriori dei trattamenti, diagnostiche MCMC, priori | `stan` |
| `germ_indices()`, `germ_anova()` | indici classici e ANOVA | `base`, `GerminaR`, `germinationmetrics` |
| `germ_hydrotime()`, `germ_thermaltime()`, `germ_physiotime()` | tempo fisiologico | `drcSeedGerm`, `seedr` |
| `germ_report()` | tutta l'analisi e la tabella di confronto | – |
| `rgv_status()`, `rgv_install()`, `rgv_attach()` | gestione dell'ecosistema | – |

## Installazione

```r
# install.packages("remotes")
remotes::install_github("alfcrisci/rGerminaverse", build_vignettes = TRUE)

library(rGerminaverse)
rgv_install()   # installa drcte, GerminaR, germinationmetrics, seedr, drcSeedGerm...
```

## Esempio

```r
library(rGerminaverse)
germ_check(ugolini)
r <- germ_report(ugolini)      # usa drcte se installato, altrimenti il motore base
r$confronto
plot(r$fit)
```

## Vignette

- `vignette("rGerminaverse")` – l'interfaccia unica, passo per passo, sui dati `ugolini`.
- `vignette("bayes")` – estensione bayesiana: modello gerarchico con effetti casuali di
  capsula in Stan, contrasti a posteriori, casi difficili, sensibilità alle priori.
- *In preparazione:* un manuale didattico in italiano sull'analisi time-to-event della
  germinazione, adattato dal tutorial di Andrea Onofri, che sarà aggiunto con il suo
  consenso.

## Riconoscimenti

Questo pacchetto è un'interfaccia: il lavoro scientifico e il software di base sono
di altri, che vanno citati.

- **Andrea Onofri** (Università di Perugia) – l'approccio time-to-event alla
  germinazione su cui si basa il pacchetto (Onofri, Mesgaran & Ritz 2022,
  *Weed Science* 70: 259–271, [doi:10.1017/wsc.2022.8](https://doi.org/10.1017/wsc.2022.8)),
  il tutorial [*Analysing seed germination and emergence data with R*](https://www.statforbiology.com/seedtutorial/),
  riferimento per l'uso dei metodi, e i pacchetti
  [`drcte`](https://CRAN.R-project.org/package=drcte) e
  [`drcSeedGerm`](https://github.com/OnofriAndreaPG/drcSeedGerm). Il motore `"base"`
  di rGerminaverse è una reimplementazione indipendente degli stessi modelli, scritta
  per verificarne i risultati, non un sostituto.
- **Flavio Lozano-Isla** e coautori – [`GerminaR`](https://CRAN.R-project.org/package=GerminaR).
- **J. Aravind** e coautori (ICAR-NBPGR) – [`germinationmetrics`](https://CRAN.R-project.org/package=germinationmetrics).
- **Eduardo Fernández-Pascual** e coautori – [`seedr`](https://CRAN.R-project.org/package=seedr).
- **Francesca Ugolini** e coautori (IBE-CNR, IBBR-CNR) – i dati del dataset `ugolini`
  ([repository](https://github.com/alfcrisci/germination_ugolini)).

Per citare: `citation("rGerminaverse")`, `citation("drcte")` e i pacchetti usati.

## Stato (versione 0.1.0)

- Il motore `base`, i dati, i controlli, gli indici e il report sono testati
  e superano `R CMD check`.
- Il motore `stan` è stato provato con `rstan` 2.32 su tutte le specie del dataset
  `ugolini` (R-hat < 1,01, nessuna divergenza); con `cmdstanr` non ancora.
- I collegamenti a `drcte`, `GerminaR`, `germinationmetrics`, `drcSeedGerm` e `seedr`
  sono scritti secondo la loro documentazione ma **non ancora provati** con i pacchetti
  installati: è il primo passo da fare (`devtools::check()` con tutti i Suggests).

Licenza GPL-3, come i pacchetti che richiama.
