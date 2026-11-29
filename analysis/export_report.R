source("setup.R")
fits <- get_fits()
prior_fits <- setNames(lapply(specs$model, fit_prior), specs$model)

fig_dir <- file.path("..", "report", "figures")
tab_dir <- file.path("..", "report", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(p, name, w, h) ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
save_tab <- function(x, name, digits = 2, col_names = NA, align = NULL) {
  writeLines(kable(x, format = "latex", booktabs = TRUE, digits = digits,
                   col.names = if (identical(col_names, NA)) names(x) else col_names,
                   align = align, linesep = "", escape = FALSE, row.names = FALSE),
             file.path(tab_dir, paste0(name, ".tex")))
}
fmt <- function(x, d) formatC(x, format = "f", digits = d)
interval <- function(lo, hi, d) paste0("[", fmt(lo, d), ", ", fmt(hi, d), "]")
grid <- function(plots, ncol = 3) wrap_plots(plots, ncol = ncol)

p_pooled <- ggplot(cigar, aes(log_rprice, log_sales)) +
  geom_point(aes(colour = year_full), alpha = 0.5, size = 1) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", se = FALSE) +
  scale_colour_viridis_c(name = "Year") +
  labs(title = "Pooled", x = "log real price", y = "log packs per person")
p_state <- ggplot(cigar, aes(log_rprice, log_sales, group = state)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "steelblue") +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, colour = "black", se = FALSE) +
  labs(title = "By state", x = "log real price", y = NULL)
save_fig((p_pooled | p_state) + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
         "intro", 10, 5)

trend <- cigar |>
  select(state, year_full, rprice, sales) |>
  pivot_longer(c(rprice, sales), names_to = "var", values_to = "value") |>
  mutate(var = recode(var, rprice = "Real price (1983 cents)", sales = "Packs per person"))
trend_median <- trend |>
  group_by(var, year_full) |>
  summarise(value = median(value), .groups = "drop")
save_fig(ggplot(trend, aes(year_full, value)) +
           geom_line(aes(group = state), colour = "grey60", alpha = 0.5) +
           geom_line(data = trend_median, linewidth = 1.1) +
           facet_wrap(~ var, scales = "free_y") +
           labs(x = "Year", y = NULL),
         "trends", 10, 4)

save_fig((ggplot(cigar, aes(sales)) + geom_histogram(bins = 40) + labs(x = "Packs per person", y = "Count")) |
           (ggplot(cigar, aes(log_sales)) + geom_histogram(bins = 40) + labs(x = "log packs per person", y = NULL)),
         "outcome", 9, 3.5)

cor_labels <- c("log real price", "log neighbour min. price", "log real income", "year")
cor_tab <- cigar |> select(log_rprice_c, log_rpimin_c, log_rincome_c, year_c) |> cor() |> as.data.frame()
names(cor_tab) <- cor_labels
save_tab(cbind(` ` = cor_labels, cor_tab), "cor", 2)

save_fig(grid(lapply(specs$model, function(m) {
  pp_check(prior_fits[[m]], ndraws = 50) + coord_cartesian(xlim = c(-1, 11)) + labs(title = m)
})) + plot_layout(guides = "collect"),
"prior_pc", 12, 6)

convergence <- function(fit) {
  s <- summarise_draws(as_draws_df(fit), "rhat", "ess_bulk", "ess_tail")
  np <- nuts_params(fit)
  tibble(
    max_rhat = max(s$rhat, na.rm = TRUE),
    min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
    min_ess_tail = min(s$ess_tail, na.rm = TRUE),
    divergences = sum(np$Value[np$Parameter == "divergent__"]),
    treedepth = sum(np$Value[np$Parameter == "treedepth__"] >= 10)
  )
}
conv <- bind_rows(lapply(specs$model, function(m) mutate(convergence(fits[[m]]), model = m, .before = 1)))
save_tab(conv, "convergence", c(0, 3, 0, 0, 0, 0),
         c("Model", "max $\\hat{R}$", "min bulk ESS", "min tail ESS", "Divergences", "Max treedepth hits"))

save_fig(grid(lapply(specs$model, function(m) {
  pp_check(fits[[m]], type = "dens_overlay", ndraws = 100) + labs(title = m)
})) + plot_layout(guides = "collect"),
"ppc_dens", 12, 6)
save_fig(grid(lapply(specs$model, function(m) {
  pp_check(fits[[m]], type = "stat_2d", stat = c("min", "max")) + labs(title = m)
})) + plot_layout(guides = "collect"),
"ppc_minmax", 12, 6)
save_fig(grid(lapply(specs$model, function(m) {
  pp_check(fits[[m]], type = "loo_pit_qq", ndraws = 1000) + labs(title = m)
})),
"ppc_loopit", 12, 6)

resid_df <- bind_rows(lapply(specs$model, function(m) {
  cigar |> mutate(model = m, resid = log_sales - colMeans(posterior_epred(fits[[m]])))
}))
lag1 <- resid_df |>
  arrange(model, state, year_full) |>
  group_by(model, state) |>
  summarise(acf1 = cor(resid[-1], resid[-n()]), .groups = "drop")
save_fig(ggplot(resid_df, aes(year_full, resid, group = state)) +
           geom_hline(yintercept = 0, colour = "grey40") +
           geom_line(alpha = 0.3) +
           facet_wrap(~ model, nrow = 1) +
           scale_x_continuous(breaks = c(1965, 1980, 1990)) +
           labs(x = "Year", y = "Residual"),
         "resid", 12, 3)
acf_tab <- lag1 |> group_by(model) |> summarise(median = median(acf1), min = min(acf1), max = max(acf1))
save_tab(acf_tab, "acf", 2, c("Model", "Median", "Min", "Max"))

ps <- bind_rows(lapply(specs$model, function(m) {
  as.data.frame(powerscale_sensitivity(fits[[m]], variable = pars[[m]])) |> mutate(model = m, .before = 1)
}))
save_tab(ps |> mutate(variable = gsub("_", "\\\\_", variable)), "powerscale", 3,
         c("Model", "Parameter", "Prior", "Likelihood", "Diagnosis"))

alt_scales <- c(narrow = 0.25, wide = 5)
alt_fits <- list()
for (m in specs$model) for (a in names(alt_scales)) alt_fits[[paste(m, a)]] <- fit_model(m, alt_scales[[a]], paste0("_", a))
prior_alt <- bind_rows(
  lapply(specs$model, function(m) {
    summarise_draws(as_draws_df(fits[[m]], variable = "b_log_rprice_c"), "mean", ~quantile2(.x, probs = c(0.05, 0.95))) |>
      mutate(model = m, prior = "baseline")
  }),
  lapply(names(alt_fits), function(n) {
    summarise_draws(as_draws_df(alt_fits[[n]], variable = "b_log_rprice_c"), "mean", ~quantile2(.x, probs = c(0.05, 0.95))) |>
      mutate(model = sub(" .*", "", n), prior = sub(".* ", "", n))
  })
) |> mutate(prior = factor(prior, levels = c("narrow", "baseline", "wide")))
save_fig(ggplot(prior_alt, aes(mean, prior, colour = prior)) +
           geom_pointrange(aes(xmin = q5, xmax = q95)) +
           facet_wrap(~ model, nrow = 1, scales = "free_x") +
           scale_x_continuous(n.breaks = 3) +
           labs(x = "Price elasticity", y = NULL) +
           theme(legend.position = "none", panel.spacing = unit(1.2, "lines")),
         "prior_alt", 12, 3)
save_tab(prior_alt |> arrange(model, prior) |> select(model, prior, mean, q5, q95), "prior_alt", 2,
         c("Model", "Prior", "Mean", "5\\%", "95\\%"))

raw_k <- sapply(specs$model, function(m) sum(loo(fits[[m]])$diagnostics$pareto_k > 0.7))
for (m in specs$model) {
  fits[[m]] <- add_criterion(fits[[m]], criterion = "loo", moment_match = TRUE)
}
loos <- setNames(lapply(specs$model, function(m) fits[[m]]$criteria$loo), specs$model)
k_tab <- tibble(model = specs$model, k_raw = raw_k,
                k_mm = sapply(loos, function(l) sum(l$diagnostics$pareto_k > 0.7)))
loo_tab <- as.data.frame(loo_compare(loos))
if (!"model" %in% names(loo_tab)) loo_tab$model <- rownames(loo_tab)
loo_tab <- loo_tab |>
  select(model, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo) |>
  left_join(k_tab, by = "model")
save_tab(loo_tab, "loo", c(0, 1, 1, 1, 1, 1, 0, 0),
         c("Model", "elpd\\_diff", "SE diff", "elpd\\_loo", "SE", "$p_\\mathrm{loo}$",
           "$\\hat{k}>0.7$ before MM", "$\\hat{k}>0.7$ after MM"))

kf_models <- c("M1b", "M2b", "M3")
kf <- setNames(lapply(kf_models, function(m) fit_kfold(m, fits[[m]])), kf_models)
kf_tab <- as.data.frame(loo_compare(kf))
if (!"model" %in% names(kf_tab)) kf_tab$model <- rownames(kf_tab)
kf_tab <- kf_tab |> select(model, elpd_diff, se_diff, elpd_kfold, se_elpd_kfold)
save_tab(kf_tab, "kfold", c(0, 1, 1, 1, 1),
         c("Model", "elpd\\_diff", "SE diff", "elpd\\_kfold", "SE"))

r2_tab <- bind_rows(lapply(specs$model, function(m) as.data.frame(loo_R2(fits[[m]])) |> mutate(model = m, .before = 1)))
rownames(r2_tab) <- NULL
save_tab(r2_tab, "loo_r2", c(0, 2, 3, 2, 2), c("Model", "LOO-$R^2$", "SE", "2.5\\%", "97.5\\%"))

fix_tab <- bind_rows(lapply(specs$model, function(m) {
  fixef(fits[[m]], probs = c(0.05, 0.95)) |> as.data.frame() |>
    tibble::rownames_to_column("parameter") |> mutate(model = m, .before = 1)
}))
save_tab(fix_tab |> mutate(parameter = gsub("_", "\\\\_", parameter)), "fixef", c(0, 0, 2, 3, 2, 2),
         c("Model", "Parameter", "Mean", "SD", "5\\%", "95\\%"))

el <- bind_rows(lapply(specs$model, function(m) {
  as_draws_df(fits[[m]], variable = "b_log_rprice_c") |>
    mutate_variables(pct_10 = 100 * (1.1^b_log_rprice_c - 1)) |>
    summarise_draws("mean", "sd", "mcse_mean", ~quantile2(.x, probs = c(0.05, 0.95))) |>
    mutate(model = m, .before = 1)
}))
el_b <- filter(el, variable == "b_log_rprice_c")
el_p <- filter(el, variable == "pct_10")
el_tab <- tibble(
  model = el_b$model,
  b = fmt(el_b$mean, 2), b_sd = fmt(el_b$sd, 2), b_mcse = fmt(el_b$mcse_mean, 3),
  b_ci = interval(el_b$q5, el_b$q95, 2),
  p = fmt(el_p$mean, 1), p_ci = interval(el_p$q5, el_p$q95, 1)
)
save_tab(el_tab, "elasticity", 2,
         c("Model", "Elasticity", "SD", "MCSE", "90\\% interval", "\\% change", "90\\% interval"),
         align = "lrrrcrc")

save_fig(bind_rows(lapply(specs$model, function(m) {
  tibble(model = m, b = as_draws_df(fits[[m]], variable = "b_log_rprice_c")$b_log_rprice_c)
})) |>
  mutate(model = factor(model, levels = rev(specs$model))) |>
  ggplot(aes(x = b, y = model)) + stat_halfeye() + labs(x = "Price elasticity", y = NULL),
  "elasticity", 8, 3.5)

pref <- loo_tab$model[1]
state_el <- coef(fits[[pref]], probs = c(0.05, 0.95))$state[, , "log_rprice_c"] |>
  as.data.frame() |> tibble::rownames_to_column("state") |>
  mutate(state_name = unname(state_names[state]))
save_fig(state_el |> mutate(state_name = reorder(state_name, Estimate)) |>
           ggplot(aes(Estimate, state_name)) +
           geom_vline(xintercept = fixef(fits[[pref]])["log_rprice_c", "Estimate"]) +
           geom_vline(xintercept = fixef(fits$M1b)["log_rprice_c", "Estimate"], linetype = "dashed") +
           geom_pointrange(aes(xmin = Q5, xmax = Q95), size = 0.2) +
           labs(x = "Price elasticity", y = NULL) +
           theme(axis.text.y = element_text(size = 8)),
         "state_elasticity", 7, 8.5)

sd_tab <- bind_rows(lapply(c("M2a", "M2b", "M3"), function(m) {
  summarise_draws(as_draws_df(fits[[m]], variable = "^(sd|cor)_state", regex = TRUE),
                  "mean", "sd", ~quantile2(.x, probs = c(0.05, 0.95))) |> mutate(model = m, .before = 1)
}))

versions <- tibble(
  software = c("R", "CmdStan", "brms", "cmdstanr", "posterior", "loo", "priorsense", "bayesplot", "ggplot2"),
  version = c(paste(R.version$major, R.version$minor, sep = "."), as.character(cmdstanr::cmdstan_version()),
              sapply(c("brms", "cmdstanr", "posterior", "loo", "priorsense", "bayesplot", "ggplot2"),
                     function(p) as.character(packageVersion(p))))
)
save_tab(versions, "versions", 0, c("Software", "Version"))

sink(file.path("..", "report", "numbers.txt"))
cat("== preferred model by PSIS-LOO:", pref, "\n")
cat("\n== convergence\n"); print(as.data.frame(conv))
cat("\n== acf\n"); print(as.data.frame(acf_tab))
cat("\n== loo\n"); print(as.data.frame(loo_tab))
cat("\n== kfold (leave states out)\n"); print(kf_tab)
cat("\n== loo_r2\n"); print(r2_tab)
cat("\n== elasticity\n"); print(as.data.frame(el))
cat("\n== prior_alt\n"); print(as.data.frame(prior_alt))
cat("\n== fixef\n"); print(as.data.frame(fix_tab))
cat("\n== state sd/cor\n"); print(as.data.frame(sd_tab))
cat("\n== state elasticities (", pref, ")\n"); print(state_el |> arrange(Estimate) |> select(state_name, Estimate, Q5, Q95))
cat("\n== powerscale flagged\n"); print(ps[ps$diagnosis != "-", ])
cat("\n== session info\n"); print(sessionInfo())
sink()
