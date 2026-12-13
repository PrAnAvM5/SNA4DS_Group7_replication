# =============================================================================
# SNA4DS - Group 7 - Build the enriched UN migration network (2015)
#
# Sources (matched on ISO3 country codes):
#   - UN DESA migrant stocks 2015 (Netzschleuder "un_migrations": nodes.csv, edges.csv)
#   - World Bank World Development Indicators (downloaded at run time with WDI)
#   - Geographic Distance data, Pellegrino et al. (2025) (geodist_PSW24.csv)
#
# Two filters on countries, nothing else:
#   1. UN member states only                         232 units -> 193
#   2. at least 150,000 inhabitants in 2015          193       -> 176
# Edges: every origin -> destination pair with at least one migrant in 2015.
#
# Folder: put nodes.csv, edges.csv and geodist_PSW24.csv in "build/" and set the
# working directory to the folder that contains "build". Output is written to
# "build/" (it does not overwrite output/un_migration_2015_enriched.rds).
# Note: the World Bank data are downloaded live; values may differ slightly from
# the dataset used in the analyses if the World Bank has revised them since.
# Needs: WDI, countrycode, igraph (no library() calls)
# =============================================================================

DIR      <- "build/"
YEAR     <- 2015
MIN_POP  <- 150000

# ---- 1. Load the UN DESA network ---------------------------------------------
nodes <- utils::read.csv(paste0(DIR, "nodes.csv"), check.names = FALSE, encoding = "UTF-8")
edges <- utils::read.csv(paste0(DIR, "edges.csv"), check.names = FALSE)
names(nodes) <- trimws(sub("^#", "", names(nodes)))     # headers start with "# "
names(edges) <- trimws(sub("^#", "", names(edges)))
nodes <- nodes[, c("index", "name", "code", "region", "sub_region")]
nodes$index <- as.character(nodes$index)

# ---- 2. Filter 1: UN member states -------------------------------------------
# UN membership is not in the data, so the 39 units that are not UN member states
# are listed here by their UN (M49) code.
not_member <- c(
  # non-sovereign territories (34)
  16, 660, 533, 60, 535, 92, 136, 830, 184, 531, 234, 238, 254, 258, 292, 304, 312,
  316, 833, 474, 175, 500, 540, 570, 580, 638, 654, 666, 534, 772, 796, 850, 876, 732,
  # UN observer states (2): Holy See, State of Palestine
  336, 275,
  # special administrative regions and Puerto Rico (3): Hong Kong, Macao, Puerto Rico
  344, 446, 630)
dropped <- data.frame(name = nodes$name[nodes$code %in% not_member], reason = "not a UN member state")
nodes   <- nodes[!nodes$code %in% not_member, ]
stopifnot(length(not_member) == 39, nrow(nodes) == 193)

nodes$iso3 <- countrycode::countrycode(nodes$code, origin = "un", destination = "iso3c")
stopifnot(!anyNA(nodes$iso3))

# ---- 3. World Bank indicators (2015, else the nearest year within 3 years) ----
wb_ind <- c(
  female_vulnerable_emp = "SL.EMP.VULN.FE.ZS", gdppc_ppp = "NY.GDP.PCAP.PP.CD",
  population = "SP.POP.TOTL", female_lfp = "SL.TLF.CACT.FE.ZS",
  lfp_ratio_fm = "SL.TLF.CACT.FM.ZS", female_services_emp = "SL.SRV.EMPL.FE.ZS",
  women_parliament = "SG.GEN.PARL.ZS", female_life_exp = "SP.DYN.LE00.FE.IN",
  adolescent_fertility = "SP.ADO.TFRT", fertility_rate = "SP.DYN.TFRT.IN",
  oldage_dependency = "SP.POP.DPND.OL", pop65_share = "SP.POP.65UP.TO.ZS",
  nurses_midwives = "SH.MED.NUMW.P3", unemployment = "SL.UEM.TOTL.ZS",
  urban_share = "SP.URB.TOTL.IN.ZS",
  # used only to compute the share aged 80+
  pop80_f = "SP.POP.80UP.FE.5Y", pop80_m = "SP.POP.80UP.MA.5Y",
  pop_f = "SP.POP.TOTL.FE.IN", pop_m = "SP.POP.TOTL.MA.IN")

# Downloaded one indicator at a time; the World Bank server sometimes times out,
# so each download is retried up to 5 times before the script stops.
options(timeout = 300)
for (v in names(wb_ind)) {
  wb <- NULL
  for (attempt in 1:5) {
    wb <- tryCatch(suppressWarnings(WDI::WDI(country = "all", indicator = wb_ind[v],
                                             start = YEAR - 3, end = YEAR + 3)),
                   error = function(e) NULL)
    if (!is.null(wb) && v %in% names(wb)) break
    message("Retrying ", wb_ind[[v]], " (attempt ", attempt, " failed)")
    Sys.sleep(10)
  }
  if (is.null(wb) || !v %in% names(wb)) stop("Could not download ", wb_ind[[v]], ". Run the script again later.")
  if (!"iso3c" %in% names(wb)) wb$iso3c <- countrycode::countrycode(wb$iso2c, "iso2c", "iso3c", warn = FALSE)
  wb <- wb[!is.na(wb[[v]]), ]
  wb <- wb[order(abs(wb$year - YEAR), wb$year), ]        # closest year first (earlier on ties)
  nodes[[v]] <- wb[[v]][match(nodes$iso3, wb$iso3c)]     # first match = closest year
}
nodes$pop80_share <- with(nodes, (pop80_f * pop_f + pop80_m * pop_m) / (pop_f + pop_m))
nodes[c("pop80_f", "pop80_m", "pop_f", "pop_m")] <- NULL
stopifnot(!anyNA(nodes$population))

# ---- 4. Filter 2: at least 150,000 inhabitants ---------------------------------
small   <- nodes$population < MIN_POP
dropped <- rbind(dropped, data.frame(name = nodes$name[small], reason = "fewer than 150,000 inhabitants"))
nodes   <- nodes[!small, ]
stopifnot(nrow(nodes) == 176)

# ---- 5. Edges: pairs with at least one migrant in 2015 -------------------------
e <- edges[as.character(edges$source) %in% nodes$index &
           as.character(edges$target) %in% nodes$index &
           edges$migration_2015_total > 0, ]
edges <- data.frame(from = as.character(e$source), to = as.character(e$target),
                    weight = e$migration_2015_total, male_2015 = e$migration_2015_male,
                    female_2015 = e$migration_2015_female,
                    female_share_2015 = e$migration_2015_female / e$migration_2015_total,
                    total_1990 = e$migration_1990_total, male_1990 = e$migration_1990_male,
                    female_1990 = e$migration_1990_female)

# Distance (km) and shared land border, from the Geographic Distance data.
# Two border values corrected after checking against an independent source:
# Cuba-USA = 0 (only the Guantanamo base), Botswana-Zambia = 1 (Kazungula).
geo <- utils::read.csv(paste0(DIR, "geodist_PSW24.csv"))
fix <- function(a, b, val) {
  r <- (geo$countrycode_1 == a & geo$countrycode_2 == b) | (geo$countrycode_1 == b & geo$countrycode_2 == a)
  geo$border[r] <<- val
}
fix("CUB", "USA", 0); fix("BWA", "ZMB", 1)
k <- match(paste(nodes$iso3[match(edges$from, nodes$index)], nodes$iso3[match(edges$to, nodes$index)]),
           paste(geo$countrycode_1, geo$countrycode_2))
edges$dist_km <- geo$avg_distance_km[k]
edges$border  <- geo$border[k]
stopifnot(nrow(edges) == 9402, !anyNA(edges$dist_km))

# ---- 6. Derived node attributes ---------------------------------------------------
sum_by <- function(x, id) as.numeric(tapply(x, factor(id, levels = nodes$index), sum))
nodes$immigrants_2015         <- sum_by(edges$weight, edges$to)
nodes$female_share_immig      <- sum_by(edges$female_2015, edges$to) / nodes$immigrants_2015
nodes$n_origin_countries      <- sum_by(rep(1, nrow(edges)), edges$to)
nodes$emigrants_2015          <- sum_by(edges$weight, edges$from)
nodes$female_share_emig       <- sum_by(edges$female_2015, edges$from) / nodes$emigrants_2015
nodes$n_destination_countries <- sum_by(rep(1, nrow(edges)), edges$from)
nodes$emigration_rate         <- nodes$emigrants_2015 / nodes$population
nodes$gcc_kafala <- as.integer(nodes$iso3 %in% c("BHR", "KWT", "OMN", "QAT", "SAU", "ARE"))  # Gulf kafala states

# ---- 7. Build and save the network ---------------------------------------------
names(nodes)[names(nodes) == "name"] <- "country"     # igraph reserves "name" for the vertex id
net <- igraph::graph_from_data_frame(edges, vertices = nodes, directed = TRUE)
stopifnot(igraph::vcount(net) == 176, igraph::ecount(net) == 9402)

saveRDS(net, paste0(DIR, "un_migration_2015_enriched.rds"))
utils::write.csv(dropped, paste0(DIR, "dropped_countries.csv"), row.names = FALSE)
cat("Countries:", igraph::vcount(net), "| ties:", igraph::ecount(net),
    "| dropped:", nrow(dropped), "(see build/dropped_countries.csv)\n")
