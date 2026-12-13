# =============================================================================
# SNA4DS - Group 7 - Final ERGM
#
# RQ: Are female migrant-stock corridors associated with origin-country female
#     vulnerable employment (H1) and directed transitive structure (H2)?
#
# Tie: A -> B if the women born in A who live in B are at least 0.01% of A's
#      female population (sent-home ratio, Windzio 2018) and at least 100 women.
#
# Files needed in the folder "output/":
#   un_migration_2015_enriched.rds   (network)
#   geodist_PSW24.csv                (distances between countries)
# Set the working directory to the folder that contains "output".
# =============================================================================


# ---- Settings ----------------------------------------------------------------
SEED      <- 1011      # fixed seed, so the results can be reproduced
CORES     <- 6         # number of MCMC chains run in parallel
SHR_MIN   <- 0.0001    # 0.01% of the origin's female population
MIN_WOMEN <- 100       # minimum number of women in a corridor
OUT_DIR   <- "output/" # This folder needs to have the un_migration_2015_enriched.rds file 
                       # and geodist_PSW24.csv


# ---- 1. Load the data ----------------------------------------------------------
g <- readRDS(paste0(OUT_DIR, "un_migration_2015_enriched.rds"))

# ERGM cannot handle missing values: drop the 4 countries without GDP data
no_gdp <- which(is.na(snafun::extract_vertex_attribute(g, "gdppc_ppp")))
g <- snafun::remove_vertices(g, no_gdp)


# ---- 2. Make the tie definition (sent-home ratio) -------------------------------
women      <- snafun::extract_edge_attribute(g, "female_2015")
women[is.na(women)] <- 0
origin     <- igraph::ends(g, igraph::E(g), names = FALSE)[, 1]
female_pop <- snafun::extract_vertex_attribute(g, "population") / 2   # approximation
shr        <- women / female_pop[origin]

keep <- shr >= SHR_MIN & women >= MIN_WOMEN
g    <- igraph::delete_edges(g, which(!keep))

net <- snafun::to_network(g)
n   <- snafun::count_vertices(net)

snafun::count_edges(net)     # number of corridors
snafun::g_density(net)       # density


# ---- 3. Distance matrix (edgecov needs a value for every pair) -------------------
geo <- utils::read.csv(paste0(OUT_DIR, "geodist_PSW24.csv"))
iso <- snafun::extract_vertex_attribute(net, "iso3")
key <- paste(geo$countrycode_1, geo$countrycode_2)

log_dist_km <- matrix(0, n, n)
for (i in 1:n) {
  k <- match(paste(iso[i], iso), key)
  log_dist_km[i, ] <- log(geo$avg_distance_km[k])
}
diag(log_dist_km) <- 0


# ---- 4. Fit the final model -------------------------------------------------------
ctrl <- ergm::control.ergm(
  seed                = SEED,
  parallel            = CORES,
  MCMLE.maxit         = 60,
  MCMLE.effectiveSize = NULL,   # turn off adaptive interval/sample size
  MCMC.burnin         = 2e6,
  MCMC.interval       = 1e5,    # 100k steps between samples
  MCMC.samplesize     = 1536    # 256 per chain across 6 chains
)

m_final <- ergm::ergm(net ~ edges +
                        nodeocov(~scale(female_vulnerable_emp)) +    # H1
                        dgwesp(1, fixed = TRUE, type = "OTP") +      # H2
                        nodeocov(~scale(log(gdppc_ppp))) +           # wealth origin
                        nodeicov(~scale(log(gdppc_ppp))) +           # wealth destination
                        nodeocov(~scale(log(population))) +          # size origin
                        nodeicov(~scale(log(population))) +          # size destination
                        edgecov(log_dist_km) +                       # distance
                        gwidegree(1, fixed = TRUE),                  # in-degree distribution
                      control = ctrl)

saveRDS(m_final, paste0(OUT_DIR, "m_final.rds"))


# ---- 5. Results ----------------------------------------------------------------------
summary(m_final)
snafun::stat_ef_int(m_final, type = "odds")    # odds ratios

utils::capture.output(summary(m_final), snafun::stat_ef_int(m_final, type = "odds"),
                      file = paste0(OUT_DIR, "m_final_summary.txt"))


# ---- 6. MCMC diagnostics ---------------------------------------------------------------
grDevices::png(paste0(OUT_DIR, "m_final_mcmc_%d.png"), width = 1600, height = 1200, res = 150)
ergm::mcmc.diagnostics(m_final)
grDevices::dev.off()

utils::capture.output(ergm::mcmc.diagnostics(m_final, which = "texts"),
                      file = paste0(OUT_DIR, "m_final_mcmc.txt"))


# ---- 7. Goodness of fit -------------------------------------------------------------------
gof_final <- ergm::gof(m_final, control = ergm::control.gof.ergm(seed = SEED))
gof_final

saveRDS(gof_final, paste0(OUT_DIR, "m_final_gof.rds"))
utils::capture.output(gof_final, file = paste0(OUT_DIR, "m_final_gof.txt"))

grDevices::png(paste0(OUT_DIR, "m_final_gof_%d.png"), width = 2400, height = 1000, res = 150)
snafun::stat_plot_gof(gof_final)
grDevices::dev.off()

# ---- VIF (multicollinearity) -------------------------------------------------------
# Computed from the covariance matrix of the estimates, without the edges term.
# ERGM rule of thumb: VIF > 20 is a problem (Duxbury, 2021).
v   <- stats::vcov(m_final)[-1, -1]
vif <- round(diag(solve(stats::cov2cor(v))), 2)
vif

utils::capture.output(vif, file = paste0(OUT_DIR, "m_final_vif.txt"))

