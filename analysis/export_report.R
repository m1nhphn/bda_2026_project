source("setup.R")
fits <- get_fits()
prior_fits <- setNames(lapply(specs$model, fit_prior), specs$model)

fig_dir <- file.path("..", "report", "figures")
tab_dir <- file.path("..", "report", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(p, name, w, h) ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
save_tab <- function(x, name, digits, col_names = NA, align = NULL) {
  writeLines(kable(x, format = "latex", booktabs = TRUE, digits = digits,
                   col.names = if (identical(col_names, NA)) names(x) else col_names,
                   align = align, linesep = "", escape = FALSE, row.names = FALSE),
             file.path(tab_dir, paste0(name, ".tex")))
}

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

save_fig(wrap_plots(lapply(specs$model, function(m) pp_check(prior_fits[[m]], ndraws = 50) + labs(title = m)),
                    ncol = 2) + plot_layout(guides = "collect"),
         "prior_pc", 10, 6)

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

save_fig(wrap_plots(lapply(specs$model, function(m) pp_check(fits[[m]], type = "dens_overlay", ndraws = 100) + labs(title = m)),
                    ncol = 2) + plot_layout(guides = "collect"),
         "ppc_dens", 10, 6)
save_fig(wrap_plots(lapply(specs$model, function(m) pp_check(fits[[m]], type = "stat_2d", stat = c("min", "max")) + labs(title = m)),
                    ncol = 2) + plot_layout(guides = "collect"),
         "ppc_minmax", 10, 6)
save_fig(wrap_plots(lapply(specs$model, function(m) pp_check(fits[[m]], type = "loo_pit_qq", ndraws = 1000) + labs(title = m)),
                    ncol = 2),
         "ppc_loopit", 10, 6)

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
           labs(x = "Year", y = "Residual"),
         "resid", 10, 3)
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
           facet_wrap(~ model, nrow = 1) +
           labs(x = "Price elasticity", y = NULL) +
           theme(legend.position = "none"),
         "prior_alt", 10, 3)
save_tab(prior_alt |> arrange(model, prior) |> select(model, prior, mean, q5, q95), "prior_alt", 2,
         c("Model", "Prior", "Mean", "5\\%", "95\\%"))

for (m in specs$model) {
  fits[[m]] <- add_criterion(fits[[m]], criterion = "loo", moment_match = TRUE)
}
k_tab <- tibble(model = specs$model,
                k = sapply(specs$model, function(m) sum(fits[[m]]$criteria$loo$diagnostics$pareto_k > 0.7)))
loo_tab <- as.data.frame(loo_compare(setNames(lapply(specs$model, function(m) fits[[m]]$criteria$loo), specs$model)))
if (!"model" %in% names(loo_tab)) loo_tab$model <- rownames(loo_tab)
loo_tab <- loo_tab |>
  select(model, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo) |>
  left_join(k_tab, by = "model")
save_tab(loo_tab, "loo", c(0, 1, 1, 1, 1, 1, 0),
         c("Model", "elpd\\_diff", "SE diff", "elpd\\_loo", "SE", "$p_\\mathrm{loo}$", "$\\hat{k}>0.7$"))
r2_tab <- bind_rows(lapply(specs$model, function(m) as.data.frame(loo_R2(fits[[m]])) |> mutate(model = m, .before = 1)))
rownames(r2_tab) <- NULL
save_tab(r2_tab, "loo_r2", 2, c("Model", "LOO-$R^2$", "SE", "2.5\\%", "97.5\\%"))

fix_tab <- bind_rows(lapply(specs$model, function(m) {
  fixef(fits[[m]], probs = c(0.05, 0.95)) |> as.data.frame() |>
    tibble::rownames_to_column("parameter") |> mutate(model = m, .before = 1)
}))
save_tab(fix_tab |> mutate(parameter = gsub("_", "\\\\_", parameter)), "fixef", 2,
         c("Model", "Parameter", "Mean", "SD", "5\\%", "95\\%"))

el_tab <- bind_rows(lapply(specs$model, function(m) {
  as_draws_df(fits[[m]], variable = "b_log_rprice_c") |>
    mutate_variables(pct_10 = 100 * (1.1^b_log_rprice_c - 1)) |>
    summarise_draws("mean", "sd", "mcse_mean", ~quantile2(.x, probs = c(0.05, 0.95))) |>
    mutate(model = m, .before = 1)
})) |> mutate(variable = recode(variable, b_log_rprice_c = "elasticity", pct_10 = "\\% change, +10\\% price"))
save_tab(el_tab, "elasticity", c(0, 0, 2, 2, 3, 2, 2), c("Model", "Quantity", "Mean", "SD", "MCSE", "5\\%", "95\\%"))

save_fig(bind_rows(lapply(specs$model, function(m) {
  tibble(model = m, b = as_draws_df(fits[[m]], variable = "b_log_rprice_c")$b_log_rprice_c)
})) |>
  ggplot(aes(x = b, y = model)) + stat_halfeye() + labs(x = "Price elasticity", y = NULL),
  "elasticity", 8, 3.5)

state_el <- coef(fits$M2b, probs = c(0.05, 0.95))$state[, , "log_rprice_c"] |>
  as.data.frame() |> tibble::rownames_to_column("state")
save_fig(state_el |> mutate(state = reorder(state, Estimate)) |>
           ggplot(aes(Estimate, state)) +
           geom_vline(xintercept = fixef(fits$M2b)["log_rprice_c", "Estimate"]) +
           geom_vline(xintercept = fixef(fits$M1b)["log_rprice_c", "Estimate"], linetype = "dashed") +
           geom_pointrange(aes(xmin = Q5, xmax = Q95), size = 0.2) +
           labs(x = "Price elasticity", y = "State") +
           theme(axis.text.y = element_text(size = 7)),
         "state_elasticity", 7, 8)

sd_tab <- bind_rows(lapply(c("M2a", "M2b"), function(m) {
  summarise_draws(as_draws_df(fits[[m]], variable = c("sd_state__Intercept", "sd_state__log_rprice_c",
                                                       "cor_state__Intercept__log_rprice_c")),
                  "mean", "sd", ~quantile2(.x, probs = c(0.05, 0.95))) |> mutate(model = m, .before = 1)
}))

sink(file.path("..", "report", "numbers.txt"))
cat("== convergence\n"); print(as.data.frame(conv))
cat("\n== acf\n"); print(as.data.frame(acf_tab))
cat("\n== loo\n"); print(as.data.frame(loo_tab))
cat("\n== loo_r2\n"); print(r2_tab)
cat("\n== elasticity\n"); print(as.data.frame(el_tab))
cat("\n== prior_alt\n"); print(as.data.frame(prior_alt))
cat("\n== fixef\n"); print(as.data.frame(fix_tab))
cat("\n== state sd/cor\n"); print(as.data.frame(sd_tab))
cat("\n== state elasticity range\n"); print(summary(state_el$Estimate))
cat("\n== powerscale flagged\n"); print(ps[ps$diagnosis != "-", ])
sink()
