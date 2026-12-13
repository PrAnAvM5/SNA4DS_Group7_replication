# =============================================================================
# SNA4DS - Group 7 - THRESHOLD SELECTION 
#
# Steps:
#   1. compute the sent-home ratio (SHR) for every country pair:
#        SHR(A -> B) = women born in A living in B / female population of A
#      (female population approximated as half of the total population)
#   2. look at the distribution of all SHRs
#   3. choose a cut-off: above it (and with at least 100 women), the pair is a tie
#
# Plots (saved as PNG in OUT_DIR):
#   shr_heatmap.png        SHR for every country pair, countries sorted by region
#   shr_distribution.png   distribution of the SHR with the quartiles and the chosen cut-off
#   women_needed.png       women needed for a tie by origin population: fixed vs relative rule
#
# Needs: igraph, snafun, ggplot2, scales 
# Reads:  output/un_migration_2015_enriched.rds
# Set the working directory to the folder that contains "output".
# Runtime: under a minute.
# =============================================================================

# ---- 0. Settings ---------------------------------------------------------------------
IN_DIR   <- "output/"
OUT_DIR  <- "output_threshold_selection/"
NET_FILE <- paste0(IN_DIR, "un_migration_2015_enriched.rds")
MAIN_SHR   <- 1e-4     # chosen rule: SHR >= 0.01% ...
MAIN_FLOOR <- 100      # ... and at least 100 women
FIXED      <- 1000     # fixed head count, for comparison in the women-needed plot

dir.create(OUT_DIR, showWarnings = FALSE)
stopifnot(file.exists(NET_FILE))

pct <- function(x) paste0(format(signif(100 * x, 2), scientific = FALSE, drop0trailing = TRUE, trim = TRUE), "%")
save_plot <- function(p, file, width = 10, height = 6) {
  ggplot2::ggsave(paste0(OUT_DIR, file), p, width = width, height = height, dpi = 150, bg = "white")
}

# ---- 1. SHR for every country pair ----------------------------------------------------
g <- readRDS(NET_FILE)
g <- snafun::remove_vertices(g, which(is.na(snafun::extract_vertex_attribute(g, "gdppc_ppp"))))
v <- igraph::as_data_frame(g, "vertices")
e <- igraph::as_data_frame(g, "edges")
e$women <- e$female_2015
e$women[is.na(e$women)] <- 0

# Full origin x destination grid: every ordered pair, also those with no women at all
pairs <- expand.grid(from = v$name, to = v$name, stringsAsFactors = FALSE)
pairs <- pairs[pairs$from != pairs$to, ]
pairs$women <- e$women[match(paste(pairs$from, pairs$to), paste(e$from, e$to))]
pairs$women[is.na(pairs$women)] <- 0
female_pop <- stats::setNames(v$population / 2, v$name)
pairs$shr <- pairs$women / female_pop[pairs$from]

n_pairs <- nrow(pairs)
pos <- pairs$shr[pairs$women > 0]
cat("Country pairs:", n_pairs, "| with at least one woman:", length(pos),
    sprintf("(%.0f%%)", 100 * length(pos) / n_pairs), "\n")

# Quartiles, computed over the pairs with at least one woman
quart <- stats::quantile(pos, c(0.25, 0.50, 0.75))
cat("SHR quartiles (% of the origin's women):", paste(signif(100 * quart, 3), collapse = " / "), "\n")
cat("Smallest and largest SHR:", pct(min(pos)), "/", pct(max(pos)), "\n")

# ---- 2. Plot: SHR heatmap --------------------------------------------------------------
# Countries sorted by region, then by population (largest first), so regional blocks show.
ord <- v$name[order(v$region, -v$population)]
pairs$from_f <- factor(pairs$from, levels = ord)
pairs$to_f   <- factor(pairs$to,   levels = rev(ord))
pairs$log_shr <- ifelse(pairs$women > 0, log10(pairs$shr), NA)
region_breaks <- cumsum(table(v$region[match(ord, v$name)]))
region_mid    <- ord[floor((c(0, utils::head(region_breaks, -1)) + region_breaks) / 2) + 1]   # middle country of each region
region_lab    <- names(region_breaks)
region_lab[region_lab == "Latin America and the Caribbean"] <- "Latin America\n& Caribbean"
region_lab[region_lab == "Northern America"] <- "N. America"

p1 <- ggplot2::ggplot(pairs, ggplot2::aes(x = from_f, y = to_f, fill = log_shr)) +
  ggplot2::geom_tile() +
  ggplot2::scale_fill_viridis_c(name = "SHR", na.value = "grey95",
                                labels = function(x) pct(10^x)) +
  ggplot2::geom_vline(xintercept = region_breaks + 0.5, colour = "grey40", linewidth = 0.2) +
  ggplot2::geom_hline(yintercept = length(ord) - region_breaks + 0.5, colour = "grey40", linewidth = 0.2) +
  ggplot2::scale_x_discrete(breaks = region_mid, labels = region_lab) +
  ggplot2::scale_y_discrete(breaks = region_mid, labels = region_lab) +
  ggplot2::labs(title = "Sent-home ratio for every country pair",
                subtitle = "Grey = no female migrants; countries grouped by region",
                x = "Origin", y = "Destination") +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(axis.text = ggplot2::element_text(size = 8), panel.grid = ggplot2::element_blank(),
                 axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
save_plot(p1, "shr_heatmap.png", width = 9, height = 8)

# ---- 3. Plot: SHR distribution with the quartiles and the chosen cut-off ------------------
cutlines <- data.frame(
  cut   = c(quart, MAIN_SHR),
  label = c(paste0("Q1 (", pct(quart[1]), ")"), paste0("Median (", pct(quart[2]), ")"),
            paste0("Q3 (", pct(quart[3]), ")"), "Chosen (0.01%)"),
  type  = c("Quartiles", "Quartiles", "Quartiles", "Chosen cut-off"))
p2 <- ggplot2::ggplot(data.frame(shr = pos), ggplot2::aes(x = shr)) +
  ggplot2::geom_histogram(bins = 60, fill = "grey70", colour = "white") +
  ggplot2::geom_vline(data = cutlines, ggplot2::aes(xintercept = cut, linetype = type, colour = type), linewidth = 0.8) +
  ggplot2::geom_text(data = cutlines, ggplot2::aes(x = cut, y = Inf, label = label, colour = type),
                     angle = 90, vjust = -0.4, hjust = 1.1, size = 3.2, show.legend = FALSE) +
  ggplot2::scale_x_log10(breaks = 10^(-9:0), labels = pct) +   # one label per factor of 10
  ggplot2::scale_colour_manual(values = c("Quartiles" = "#185FA5", "Chosen cut-off" = "#D85A30")) +
  ggplot2::labs(title = "Distribution of the sent-home ratio",
                x = "Sent-home ratio (log scale)", y = "Country pairs",
                colour = NULL, linetype = NULL) +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(legend.position = "bottom", axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
save_plot(p2, "shr_distribution.png")

# ---- 4. Plot: women needed for a tie, by origin population ------------------------------
need <- data.frame(country = v$country, population = v$population,
                   fixed = FIXED,
                   relative = pmax(MAIN_FLOOR, MAIN_SHR * v$population / 2))
need_long <- rbind(data.frame(need[, 1:2], rule = "Fixed: 1,000 women", women = need$fixed),
                   data.frame(need[, 1:2], rule = "Relative: 0.01% (min. 100 women)", women = need$relative))
label_these <- c("India", "United States of America", "Germany", "Netherlands", "Saint Lucia", "Republic of Moldova")
p3 <- ggplot2::ggplot(need_long, ggplot2::aes(x = population, y = women, colour = rule)) +
  ggplot2::geom_point(size = 1.4, alpha = 0.8) +
  ggplot2::geom_text(data = need_long[need_long$country %in% label_these & grepl("Relative", need_long$rule), ],
                     ggplot2::aes(label = country), size = 3, vjust = -0.8, hjust = "inward", show.legend = FALSE) +
  ggplot2::scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  ggplot2::scale_y_continuous(trans = scales::pseudo_log_trans(base = 10),
                              breaks = c(0, 10, 100, 1000, 10000, 100000),
                              labels = scales::label_comma(), limits = c(0, 100000)) +
  ggplot2::scale_colour_manual(values = c("#888780", "#D85A30")) +
  ggplot2::labs(title = "Women needed for a corridor, by origin population",
                x = "Origin population (log scale)", y = "Women needed (log scale)", colour = NULL) +
  ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
save_plot(p3, "women_needed.png")

cat("\nPlots saved in", OUT_DIR, "\n")
