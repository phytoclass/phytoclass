suppressMessages({library(phytoclass); library(ggplot2)})
dir.create("figures", showWarnings = FALSE); dir.create("out", showWarnings = FALSE)
out <- readRDS("real.rds")
pal <- c("Diatoms-2" = "#257de0", "Haptophytes" = "#f47230", "Prasinophytes" = "#00b894", "Chlorophytes" = "#f2a600",
         "Pelagophytes" = "#ee7fac", "Cryptophytes" = "#008a17", "Syn" = "#6a4ce2", "Dinoflagellates-1" = "#ec4647")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        axis.text = element_text(colour = "#666666"), plot.title = element_text(face = "bold", colour = "#191919"),
        plot.subtitle = element_text(colour = "#666666"), legend.position = "bottom", strip.text = element_text(face = "bold"))
# R1 composition per sample
comp <- do.call(rbind, lapply(names(out), function(d) { A <- out[[d]][["Class abundances"]]; A <- A[, intersect(names(pal), names(A))]
  tot <- rowSums(out[[d]][["Class abundances"]]); data.frame(data = d, sample = rep(seq_len(nrow(A)), ncol(A)), class = rep(names(A), each = nrow(A)), frac = as.vector(as.matrix(A) / tot) * 100) }))
comp$class <- factor(comp$class, names(pal))
p1 <- ggplot(comp, aes(sample, frac, fill = class)) + geom_col(width = 0.85, colour = "white", linewidth = 0.25) + facet_wrap(~ data, scales = "free_x") +
  scale_fill_manual(values = pal, name = NULL) + labs(x = "Sample", y = "% of Tchla", title = "Group composition of the example datasets",
  subtitle = "simulated_annealing() 3.0.0.9005, default settings (absent groups removed)") + th + guides(fill = guide_legend(nrow = 2))
ggsave("figures/fig_real1_composition.png", p1, width = 10, height = 5.2, dpi = 160, bg = "white")
# R2 Sp diatoms and haptophytes: estimate +-1 sd, feasible range, and sum
r <- out$Sp; A <- as.matrix(r[["Class abundances"]]); tot <- rowSums(A); n <- nrow(A)
tl <- trade_limits(r); lo <- tl$range$lower["Diatoms-2", "Haptophytes"]; hi <- tl$range$upper["Diatoms-2", "Haptophytes"]
H <- A[, "Haptophytes"]; D <- A[, "Diatoms-2"]; sdm <- as.matrix(r[["Class abundances sd"]])
df <- rbind(
  data.frame(panel = "Haptophytes", sample = 1:n, est = H / tot * 100, sd = sdm[, "Haptophytes"] / tot * 100, rlo = (1 - hi) * H / tot * 100, rhi = (1 - lo) * H / tot * 100),
  data.frame(panel = "Diatoms-2", sample = 1:n, est = D / tot * 100, sd = sdm[, "Diatoms-2"] / tot * 100, rlo = (D + lo * H) / tot * 100, rhi = (D + hi * H) / tot * 100),
  data.frame(panel = "Diatoms-2 + Haptophytes", sample = 1:n, est = (D + H) / tot * 100, sd = r[["Group abundances sd"]]$DH / tot * 100, rlo = (D + H) / tot * 100, rhi = (D + H) / tot * 100))
df$panel <- factor(df$panel, c("Diatoms-2", "Haptophytes", "Diatoms-2 + Haptophytes"))
pcol <- c("Diatoms-2" = "#257de0", "Haptophytes" = "#f47230", "Diatoms-2 + Haptophytes" = "#191919")
p2 <- ggplot(df, aes(sample)) + geom_linerange(aes(ymin = rlo, ymax = rhi), colour = "#cccccc", linewidth = 5) +
  geom_errorbar(aes(ymin = est - sd, ymax = est + sd, colour = panel), width = 0, linewidth = 0.9) + geom_point(aes(y = est, colour = panel), size = 2.2) +
  facet_wrap(~ panel, nrow = 1) + scale_colour_manual(values = pcol, guide = "none") + coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Sample", y = "% of Tchla", title = "Sp: diatoms and haptophytes cannot be separated, their sum can",
       subtitle = "Points: fit; bars: +/- 1 sd; grey: range with an identical fit to every pigment (trade_limits)") + th
ggsave("figures/fig_real2_sp_identifiability.png", p2, width = 11, height = 4.6, dpi = 160, bg = "white")
# R3 correlation across draws
cr <- do.call(rbind, lapply(names(out), function(d) { C <- out[[d]]$uncertainty$correlation; k <- intersect(names(pal), rownames(C)); C <- C[k, k]
  data.frame(data = d, a = factor(rep(k, length(k)), k), b = factor(rep(k, each = length(k)), rev(k)), r = ifelse(as.vector(diag(length(k))) == 1, NA, as.vector(C))) }))
p3 <- ggplot(cr, aes(a, b, fill = r)) + geom_tile(colour = "white", linewidth = 1) + geom_text(aes(label = ifelse(is.na(r), "", sprintf("%.2f", r))), size = 2.8, colour = "#191919") +
  facet_wrap(~ data, scales = "free") + scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", midpoint = 0, limits = c(-1, 1), name = "Correlation", na.value = "#ffffff") +
  labs(x = NULL, y = NULL, title = "Correlation between groups across uncertainty draws", subtitle = "Mean over samples; strong negative values mark groups that trade off") +
  th + theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(), legend.position = "right")
ggsave("figures/fig_real3_correlation.png", p3, width = 11, height = 5, dpi = 160, bg = "white")
# R4 ratios with +-1 sd and bounds (Sm)
r <- out$Sm; b <- r$bounds; Fm_ <- r[["F matrix"]]; iv <- r[["F interval"]]
idx <- cbind(match(b$class, rownames(Fm_)), match(b$pigment, colnames(Fm_)))
rd <- data.frame(label = paste(b$class, b$pigment, sep = " : "), class = b$class, est = Fm_[idx], lo = iv$lower[idx], hi = iv$upper[idx], bmin = b$min_used, bmax = b$max_used)
rd$label <- factor(rd$label, rd$label[order(rd$class, rd$label)])
p4 <- ggplot(rd, aes(y = label)) + geom_linerange(aes(xmin = bmin, xmax = bmax), colour = "#e0e0e0", linewidth = 4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi, colour = class), height = 0, linewidth = 1) + geom_point(aes(x = est, colour = class), size = 2) +
  scale_x_log10() + scale_colour_manual(values = pal, guide = "none") +
  labs(x = "Ratio to Tchla (log scale)", y = NULL, title = "Sm: fitted pigment ratios", subtitle = "Points: fit; bars: +/- 1 sd; grey: min_max bounds") + th + theme(panel.grid.major.y = element_blank())
ggsave("figures/fig_real4_sm_ratios.png", p4, width = 8, height = 7, dpi = 160, bg = "white")
cat("ok\n")
