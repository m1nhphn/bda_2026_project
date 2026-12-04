# Notes: how `analysis/setup.R` uses the `fits/` folder

Chat session, 2026-11-29. Questions about `setup.R`, asked from a copy of the code taken out of the report PDF.

## `dir.create("fits", showWarnings = FALSE)`

- Creates `fits/` in the working directory (run from `analysis/`, so `analysis/fits/`, which is git-ignored).
- `showWarnings = FALSE` stops the "already exists" warning on re-runs. Nothing is overwritten.
- It does not create parent folders. Nested paths need `recursive = TRUE`.

## What uses `fits/`

The data prep, `specs`, `make_formula()`, `make_priors()`, `priors` and `key_pars()` do **not** touch `fits/`. These three helpers do:

| Function | Cache file | Contents |
|---|---|---|
| `fit_prior(m)` | `fits/wf_<m>_prior.rds` | Prior-only fits (`sample_prior = "only"`) for prior predictive checks |
| `fit_model(m, f, tag)` | `fits/wf_<m><tag>.rds` | Posterior fits; `f` scales the priors, `tag` keeps prior-sensitivity fits separate |
| `fit_kfold(m)` | `fits/wf_<m>_kfold.rds` | Leave-states-out 10-fold CV (`state_folds`); cached by hand with `file.exists()`/`readRDS()`/`saveRDS()` because `kfold()` has no `file` argument |

So the `dir.create()` line is needed: without the folder, the first save fails.

## Things to watch

- **Stale caches:** brms `file =` does not refit when the formula, priors or data change. It loads the old `.rds`. Delete the file in `fits/`, or add `file_refit = "on_change"`. The K-fold caches never refresh, so delete them whenever the model they came from is refitted.
- **Lazy default:** in `fit_kfold(m, fit = fit_model(m))`, the model is only fitted/loaded if the K-fold cache is missing.
- **`SEED`:** must be defined before these helpers run (`SEED <- 2026` in `setup.R`).

## Damage when the code is copied from the PDF

The code in the repo is fine. Copying it out of the PDF breaks it like this:

- Line breaks inside strings: `"\nDelaware"`, `"\nIndiana"`, `"\nMassachusetts"`, `"\nNebraska"`, `"\nVermont"`.
- A page number pasted into the code: `22"Nevada"` (syntax error).
- The hierarchical block of `make_priors()` comes out in the wrong order.
- `sample_new_` / `levels` split across lines (syntax error). Splits inside parentheses (`specs$` / `trend`, `warmup` / `= 1000`) still parse.

Worth checking how the appendix code is set in `report.tex` (e.g. `breaklines`/`columns=fullflexible` in listings) so readers can copy it cleanly.
