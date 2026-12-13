# =============================================================================
# SNA4DS - Group 7 - Supporting material: nested models and model explorations
#
# Nested models (each adds terms to the previous one)
#   M1  gravity controls: edges + wealth, size (origin and destination) + distance
#   M2  + H1:             origin female vulnerable employment
#   M3  + gwidegree:      in-degree distribution
#   M4  + H2 = FINAL:     directed transitivity (dgwesp)
#   M1 and M2 have no network-dependent terms (logistic regression, fast).
#   M3 is estimated by MCMC. M4 is the saved final model (not refitted).
#
# D models: threshold sensitivity (the final model with different tie rules)
#   D1  fixed threshold: at least 1,000 women (the rule we started with)
#   D2  lighter: SHR >= 0.005% and >= 50 women (half of our final threshold)
#   D3  stricter: SHR in the top quartile of all non-zero SHRs and >= 100 women
#
# E models: specification checks (the final model with one change)
#   E1  decay 0.5 instead of 1 for both dgwesp and gwidegree
#   E2  without origin wealth 
#
# Run model_final.R first: this script loads output/m_final.rds.
# Files needed in "output/": un_migration_2015_enriched.rds, geodist_PSW24.csv,
#                            m_final.rds
# Results are written to "output_supporting/".
# Set the working directory to the folder that contains "output".
# =============================================================================


# ---- Settings ----------------------------------------------------------------
SEED      <- 1011      # same seed as the final model
CORES     <- 6         # number of MCMC chains run in parallel
SHR_MIN   <- 0.0001    # main rule: 0.01% of the origin's female population ...
MIN_WOMEN <- 100       # ... and at least 100 women
OUT_DIR   <- "output/"
SUP_DIR   <- "output_supporting/"
dir.create(SUP_DIR, showWarnings = FALSE)


# ---- 1. Load the data (same steps as model_final.R) ---------------------------
g_all  <- readRDS(paste0(OUT_DIR, "un_migration_2015_enriched.rds"))
no_gdp <- which(is.na(snafun::extract_vertex_attribute(g_all, "gdppc_ppp")))
g_all  <- snafun::remove_vertices(g_all, no_gdp)

women      <- snafun::extract_edge_attribute(g_all, "female_2015")
women[is.na(women)] <- 0
origin     <- igraph::ends(g_all, igraph::E(g_all), names = FALSE)[, 1]
female_pop <- snafun::extract_vertex_attribute(g_all, "population") / 2
shr        <- women / female_pop[origin]

# Build a binary network from a TRUE/FALSE vector of corridors
make_net <- function(keep) {
  keep[is.na(keep)] <- FALSE
  snafun::to_network(igraph::delete_edges(g_all, which(!keep)))
}

net <- make_net(shr >= SHR_MIN & women >= MIN_WOMEN)
stopifnot(snafun::count_edges(net) == 3139)    # same network as the final model
n <- snafun::count_vertices(net)


# ---- 2. Distance matrix (same as model_final.R) --------------------------------
geo <- utils::read.csv(paste0(OUT_DIR, "geodist_PSW24.csv"))
iso <- snafun::extract_vertex_attribute(net, "iso3")
key <- paste(geo$countrycode_1, geo$countrycode_2)

log_dist_km <- matrix(0, n, n)
for (i in 1:n) {
  k <- match(paste(iso[i], iso), key)
  log_dist_km[i, ] <- log(geo$avg_distance_km[k])
}
diag(log_dist_km) <- 0


# ---- 3. Tie rules compared (before any modelling) --------------------------------
q3 <- stats::quantile(shr[women > 0], 0.75)    # top-quartile SHR cut-off
cat("Top-quartile SHR cut-off:", signif(100 * q3, 3), "% of the origin's women\n")

rules_all <- list(
  "Main: SHR >= 0.01% and >= 100 women"     = shr >= SHR_MIN & women >= MIN_WOMEN,
  "D1 Fixed: >= 1,000 women"                = women >= 1000,
  "D2 SHR >= 0.005% and >= 50 women"        = shr >= 0.00005 & women >= 50,
  "D3 SHR top quartile and >= 100 women"    = shr >= q3 & women >= MIN_WOMEN
)
rules <- rules_all[-1]                         # the alternatives, fitted as D1-D3

any_women   <- sum(women > 0)                  # country pairs with at least one woman
total_women <- sum(women)                      # all female migrants between the 172 countries

tie_table <- do.call(rbind, lapply(names(rules_all), function(r) {
  keep <- rules_all[[r]]
  keep[is.na(keep)] <- FALSE
  data.frame(rule           = r,
             ties_kept      = sum(keep),
             out_of         = any_women,
             pct_ties_kept  = round(100 * sum(keep) / any_women, 1),
             density        = round(sum(keep) / (n * (n - 1)), 3),
             women_kept     = sum(women[keep]),
             out_of_women   = total_women,
             pct_women_kept = round(100 * sum(women[keep]) / total_women, 1))
}))
print(tie_table, row.names = FALSE)
utils::write.csv(tie_table, paste0(SUP_DIR, "table_tie_rules_coverage.csv"), row.names = FALSE)


# ---- 4. Settings for the models ---------------------------------------------------
# Lighter MCMC settings than the final model (interval 5e4 instead of 1e5,
# burn-in 1e6 instead of 2e6): these models are for comparison only.
make_ctrl <- function(init = NULL) {
  ergm::control.ergm(
    init                = init,
    seed                = SEED,
    parallel            = CORES,
    MCMLE.maxit         = 60,
    MCMLE.effectiveSize = NULL,
    MCMC.burnin         = 1e6,
    MCMC.interval       = 5e4,
    MCMC.samplesize     = 1536
  )
}

# Fit a model without stopping the script if it fails
try_fit <- function(expr, name) {
  cat("\nFitting", name, "-", format(Sys.time(), "%H:%M"), "\n")
  tryCatch(expr, error = function(e) { cat("  FAILED:", conditionMessage(e), "\n"); NULL })
}

# Save summary, odds ratios and MCMC diagnostics of a model to text files
save_model <- function(m, name, mcmc = TRUE) {
  if (is.null(m)) return(invisible(NULL))
  saveRDS(m, paste0(SUP_DIR, name, ".rds"))
  utils::capture.output(summary(m), snafun::stat_ef_int(m, type = "odds"),
                        file = paste0(SUP_DIR, name, "_summary.txt"))
  if (mcmc) {
    utils::capture.output(ergm::mcmc.diagnostics(m, which = "texts"),
                          file = paste0(SUP_DIR, name, "_mcmc.txt"))
    grDevices::png(paste0(SUP_DIR, name, "_mcmc_%d.png"), width = 1600, height = 1200, res = 150)
    ergm::mcmc.diagnostics(m)
    grDevices::dev.off()
  }
}

# Labels for the tables (same order as in the report). Decay-0.5 terms get their own rows.
coef_labels <- list(
  "edges"                                 = "Edges",
  "nodeocov.scale(female_vulnerable_emp)" = "H1: Female vulnerable employment (origin)",
  "gwesp.OTP.fixed.1"                     = "H2: Directed transitivity (dgwesp OTP, decay 1)",
  "gwesp.OTP.fixed.0.5"                   = "H2: Directed transitivity (dgwesp OTP, decay 0.5)",
  "nodeocov.scale(log(gdppc_ppp))"        = "GDP per capita (origin)",
  "nodeicov.scale(log(gdppc_ppp))"        = "GDP per capita (destination)",
  "nodeocov.scale(log(population))"       = "Population (origin)",
  "nodeicov.scale(log(population))"       = "Population (destination)",
  "edgecov.log_dist_km"                   = "Distance (log km)",
  "gwideg.fixed.1"                        = "In-degree distribution (gwidegree, decay 1)",
  "gwideg.fixed.0.5"                      = "In-degree distribution (gwidegree, decay 0.5)"
)

# Write a texreg table to the console, an html file and a text file.
# Models that failed (NULL) are left out.
save_table <- function(models, model_names, file) {
  ok          <- !vapply(models, is.null, logical(1))
  models      <- unname(models[ok])
  model_names <- unname(model_names[ok])
  texreg::screenreg(models, custom.model.names = model_names, custom.coef.map = coef_labels)
  texreg::htmlreg(models, custom.model.names = model_names, custom.coef.map = coef_labels,
                  file = paste0(SUP_DIR, file, ".html"))
  utils::capture.output(texreg::screenreg(models, custom.model.names = model_names,
                                          custom.coef.map = coef_labels),
                        file = paste0(SUP_DIR, file, ".txt"))
}

# The final model formula, for any network (used for D1-D3)
fit_final <- function(nw, control) {
  ergm::ergm(nw ~ edges +
               nodeocov(~scale(female_vulnerable_emp)) +
               dgwesp(1, fixed = TRUE, type = "OTP") +
               nodeocov(~scale(log(gdppc_ppp))) + nodeicov(~scale(log(gdppc_ppp))) +
               nodeocov(~scale(log(population))) + nodeicov(~scale(log(population))) +
               edgecov(log_dist_km) +
               gwidegree(1, fixed = TRUE),
             control = control)
}


# =============================================================================
# NESTED MODELS
# =============================================================================

# M1: gravity controls (no network-dependent terms, so a logistic regression)
m1 <- ergm::ergm(net ~ edges +
                   nodeocov(~scale(log(gdppc_ppp))) + nodeicov(~scale(log(gdppc_ppp))) +
                   nodeocov(~scale(log(population))) + nodeicov(~scale(log(population))) +
                   edgecov(log_dist_km),
                 control = make_ctrl())
save_model(m1, "M1_gravity_controls", mcmc = FALSE)

# M2: + H1 (still a logistic regression)
m2 <- ergm::ergm(net ~ edges +
                   nodeocov(~scale(female_vulnerable_emp)) +
                   nodeocov(~scale(log(gdppc_ppp))) + nodeicov(~scale(log(gdppc_ppp))) +
                   nodeocov(~scale(log(population))) + nodeicov(~scale(log(population))) +
                   edgecov(log_dist_km),
                 control = make_ctrl())
save_model(m2, "M2_H1", mcmc = FALSE)

# M3: + in-degree distribution (MCMC)
m3 <- try_fit(ergm::ergm(net ~ edges +
                           nodeocov(~scale(female_vulnerable_emp)) +
                           nodeocov(~scale(log(gdppc_ppp))) + nodeicov(~scale(log(gdppc_ppp))) +
                           nodeocov(~scale(log(population))) + nodeicov(~scale(log(population))) +
                           edgecov(log_dist_km) +
                           gwidegree(1, fixed = TRUE),
                         control = make_ctrl()),
              "M3 + gwidegree")
save_model(m3, "M3_gwidegree")

# M4: + H2 = the final model, loaded from model_final.R (not refitted)
m4 <- readRDS(paste0(OUT_DIR, "m_final.rds"))
start <- stats::coef(m4)    # starting values for the D models and E2


# =============================================================================
# D MODELS - threshold sensitivity
# =============================================================================

d_models <- vector("list", length(rules))
for (i in seq_along(rules)) {
  nw <- make_net(rules[[i]])
  d_models[i] <- list(try_fit(fit_final(nw, make_ctrl(init = start)),
                              paste(names(rules)[i], "-", snafun::count_edges(nw), "ties")))
  save_model(d_models[[i]], paste0("D", i))
}


# =============================================================================
# E MODELS - specification checks
# =============================================================================

# E1: decay 0.5 for both geometrically weighted terms
#     (default starting values: the final estimates do not fit another decay)
e1 <- try_fit(ergm::ergm(net ~ edges +
                           nodeocov(~scale(female_vulnerable_emp)) +
                           dgwesp(0.5, fixed = TRUE, type = "OTP") +
                           nodeocov(~scale(log(gdppc_ppp))) + nodeicov(~scale(log(gdppc_ppp))) +
                           nodeocov(~scale(log(population))) + nodeicov(~scale(log(population))) +
                           edgecov(log_dist_km) +
                           gwidegree(0.5, fixed = TRUE),
                         control = make_ctrl()),
              "E1 decay 0.5")
save_model(e1, "E1_decay_0.5")

# E2: without origin wealth
e2 <- try_fit(ergm::ergm(net ~ edges +
                           nodeocov(~scale(female_vulnerable_emp)) +
                           dgwesp(1, fixed = TRUE, type = "OTP") +
                           nodeicov(~scale(log(gdppc_ppp))) +                 # destination wealth only
                           nodeocov(~scale(log(population))) + nodeicov(~scale(log(population))) +
                           edgecov(log_dist_km) +
                           gwidegree(1, fixed = TRUE),
                         control = make_ctrl(init = start[names(start) != "nodeocov.scale(log(gdppc_ppp))"])),
              "E2 without origin wealth")
save_model(e2, "E2_no_origin_wealth")


# =============================================================================
# COMPARISON TABLES
# =============================================================================

# Table 1: nested models
save_table(list(m1, m2, m3, m4),
           c("M1 Gravity controls", "M2 + H1", "M3 + gwidegree", "M4 + H2 (final)"),
           "table_nested_models")

# Table 2: final model and threshold sensitivity (D1-D3)
save_table(c(list(m4), d_models),
           c("Final", names(rules)),
           "table_D_threshold_sensitivity")

# Table 3: final model and specification checks (E1-E2)
save_table(list(m4, e1, e2),
           c("Final", "E1 Decay 0.5", "E2 No origin wealth"),
           "table_E_specification_checks")



# Rebuild the threshold-sensitivity table with short column names (no refitting)
SUP_DIR <- "output_supporting/"

coef_labels <- list(
  "edges"                                 = "Edges",
  "nodeocov.scale(female_vulnerable_emp)" = "H1: Female vulnerable employment (origin)",
  "gwesp.OTP.fixed.1"                     = "H2: Directed transitivity (dgwesp OTP)",
  "nodeocov.scale(log(gdppc_ppp))"        = "GDP per capita (origin)",
  "nodeicov.scale(log(gdppc_ppp))"        = "GDP per capita (destination)",
  "nodeocov.scale(log(population))"       = "Population (origin)",
  "nodeicov.scale(log(population))"       = "Population (destination)",
  "edgecov.log_dist_km"                   = "Distance (log km)",
  "gwideg.fixed.1"                        = "In-degree distribution (gwidegree)"
)

models <- list(readRDS("output/m_final.rds"),
               readRDS(paste0(SUP_DIR, "D1.rds")),
               readRDS(paste0(SUP_DIR, "D2.rds")),
               readRDS(paste0(SUP_DIR, "D3.rds")))

texreg::htmlreg(models,
                custom.model.names = c("Final", "D1", "D2", "D3"),
                custom.coef.map    = coef_labels,
                include.aic = FALSE, include.bic = FALSE, include.loglik = FALSE,
                file = paste0(SUP_DIR, "table_D_threshold_sensitivity_short.html"))
