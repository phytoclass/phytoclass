suppressMessages(library(ggplot2))
dir.create("figures", showWarnings = FALSE); dir.create("out", showWarnings = FALSE)
pal <- c("Diatoms-2" = "#257de0", "Haptophytes" = "#f47230", "Prasinophytes" = "#00b894", "Chlorophytes" = "#f2a600",
         "Pelagophytes" = "#ee7fac", "Cryptophytes" = "#008a17", "Syn" = "#6a4ce2", "Dinoflagellates-1" = "#ec4647")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "#666666"),
  plot.title = element_text(face = "bold", colour = "#191919"), plot.subtitle = element_text(colour = "#666666"),
  legend.position = "bottom", strip.text = element_text(face = "bold"))
noise_note <- "Simulated: 5% relative noise on every pigment plus 0.002 detection-limit noise"
rd <- readRDS("gen_rand.rds"); sp <- readRDS("gen_sp.rds")
rd$ratios <- ifelse(rd$tau == 0, "Constant ratios", "Ratios vary 20% between samples")
# S1 accuracy: new vs old
long <- rbind(data.frame(rd[, c("ratios", "class", "truth")], method = "simulated_annealing_old()", est = rd$old),
              data.frame(rd[, c("ratios", "class", "truth")], method = "simulated_annealing() 3.0.0.9003", est = rd$new))
mae <- aggregate(cbind(err = abs(est - truth)) ~ method + ratios, long, mean)
mae$lab <- sprintf("mean error %.1f points", mae$err * 100)
p1 <- ggplot(long, aes(truth * 100, est * 100)) + geom_abline(colour = "#999999", linewidth = 0.5) +
  geom_point(aes(colour = class), size = 1.1, alpha = 0.55) + facet_grid(ratios ~ method) +
  geom_text(data = mae, aes(x = 2, y = 97, label = lab), hjust = 0, size = 3.3, colour = "#191919") +
  scale_colour_manual(values = pal, name = NULL) + coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
  labs(x = "True % of Tchla", y = "Estimated % of Tchla", title = "Estimated against true group shares",
       subtitle = paste0("24 datasets of 30 samples, 8 groups\n", noise_note)) + th + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 3, alpha = 1)))
ggsave("figures/fig_syn1_accuracy.png", p1, width = 9, height = 9.6, dpi = 160, bg = "white")
# S2 calibration from sd: coverage at nominal levels
lev <- c(0.25, 0.5, 0.6827, 0.8, 0.9, 0.95)
cal <- function(d, label) do.call(rbind, lapply(lev, function(p) data.frame(set = label, nominal = p,
  empirical = mean(abs(d$truth - d$new) <= qnorm((1 + p) / 2) * d$sd + 1e-12))))
pres <- rd$truth >= 0.05; small <- rd$truth < 0.02
calib <- rbind(cal(rd[pres & rd$tau == 0, ], "Random, groups over 5%: constant ratios"),
               cal(rd[pres & rd$tau > 0, ], "Random, groups over 5%: ratios vary"),
               cal(rd[small, ], "Random, groups under 2%"),
               cal(sp[sp$class == "Diatoms + haptophytes", ], "Sp-based: diatoms + haptophytes (class_groups)"))
cc <- c("Random, groups over 5%: constant ratios" = "#257de0", "Random, groups over 5%: ratios vary" = "#f47230",
        "Random, groups under 2%" = "#00b894",
        "Sp-based: diatoms + haptophytes (class_groups)" = "#6a4ce2")
qi <- function(d) mean(d$truth >= d$lower - 1e-12 & d$truth <= d$upper + 1e-12)
qpts <- data.frame(set = names(cc), nominal = 0.6827, empirical = c(qi(rd[pres & rd$tau == 0, ]), qi(rd[pres & rd$tau > 0, ]), qi(rd[small, ]),
                   qi(sp[sp$class == "Diatoms + haptophytes", ])))
p2 <- ggplot(calib, aes(nominal * 100, empirical * 100, colour = set)) + geom_abline(colour = "#999999", linewidth = 0.5) +
  geom_vline(xintercept = 68.27, colour = "#dddddd") + geom_line(linewidth = 1) + geom_point(size = 2.4) +
  geom_point(data = qpts, shape = 23, size = 4, stroke = 1.2, fill = "white") +
  scale_colour_manual(values = cc, name = NULL) + coord_equal(xlim = c(20, 100), ylim = c(20, 100)) +
  labs(x = "Nominal coverage (%), mean +/- z sd", y = "Share of true values inside (%)", title = "How well the uncertainty is calibrated",
       subtitle = "On the diagonal: well calibrated. Above: too wide. Below: too narrow.\nLines: mean +/- z sd. Diamonds: the reported lower to upper interval (default level, grey line)") +
  th + theme(legend.position = "right") + guides(colour = guide_legend(ncol = 1))
ggsave("figures/fig_syn2_calibration.png", p2, width = 10, height = 6, dpi = 160, bg = "white")
# S3 identifiability: truth placed along the Sp ambiguity
sh <- readRDS("shift.rds"); sh$truth <- factor(sh$truth, c("low end", "fitted", "high end"), c("Truth at low end", "Truth = fitted", "Truth at high end"))
ag <- aggregate(cbind(true_hapto, est_hapto, range_low, range_high) ~ truth, sh, mean)
p3 <- ggplot(ag, aes(y = truth)) + geom_linerange(aes(xmin = range_low, xmax = range_high), colour = "#dddddd", linewidth = 9) +
  geom_point(aes(x = est_hapto, shape = "Estimate (mean of 6 fits)"), colour = "#f47230", size = 3.5) +
  geom_point(aes(x = true_hapto, shape = "Truth"), colour = "#191919", size = 3.5) +
  scale_shape_manual(values = c("Estimate (mean of 6 fits)" = 16, "Truth" = 4), name = NULL) + xlim(0, 70) +
  guides(shape = guide_legend(override.aes = list(colour = c("#f47230", "#191919")))) +
  labs(x = "Haptophytes, median % of Tchla", y = NULL, title = "Sp: three compositions that fit every pigment identically",
       subtitle = "Grey: range reported by trade_limits(); the warning fired in all 18 fits") + th
ggsave("figures/fig_syn3_sp_ambiguity.png", p3, width = 8, height = 3.6, dpi = 160, bg = "white")
# S4 fixes: widening and weighting benchmarks (from the runs in this session)
wb <- data.frame(data = rep(c("Truth inside bounds", "A quarter of ratios outside bounds", "Sp-based"), each = 3),
  cfg = rep(c("No widening", "Widening, sole markers allowed (3.0.0.9002)", "Widening, sole markers protected (3.0.0.9003)"), 3),
  err = c(1.53, 1.56, 1.56, 6.63, 3.09, 3.27, 1.72, 4.04, 1.72))
wb$data <- factor(wb$data, unique(wb$data)); wb$cfg <- factor(wb$cfg, unique(wb$cfg))
p4 <- ggplot(wb, aes(data, err, fill = cfg)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", err)), position = position_dodge(width = 0.8), vjust = -0.4, size = 3.2, colour = "#191919") +
  scale_fill_manual(values = c("#9e9e9e", "#f47230", "#257de0"), name = NULL) + guides(fill = guide_legend(ncol = 1)) +
  labs(x = NULL, y = "Mean error, points of Tchla", title = "Protecting single-marker groups from widening",
       subtitle = "Simulated: 5% relative noise; 8 to 12 datasets each") + th + theme(panel.grid.major.x = element_blank())
ggsave("figures/fig_syn4_widening.png", p4, width = 8, height = 5, dpi = 160, bg = "white")
# Numbers for the reply
cat("coverage at 68% (quantile intervals):\n")
f <- function(d) round(mean(d$truth >= d$lower - 1e-12 & d$truth <= d$upper + 1e-12) * 100, 1)
cat(" random present const", f(rd[pres & rd$tau == 0, ]), " vary", f(rd[pres & rd$tau > 0, ]), " small", f(rd[small, ]), " all", f(rd), "\n")
cat(" sp D or H", f(sp[sp$class %in% c("Diatoms-2", "Haptophytes"), ]), " sp sum", f(sp[sp$class == "Diatoms + haptophytes", ]), " sp others present",
    f(sp[!(sp$class %in% c("Diatoms-2", "Haptophytes", "Diatoms + haptophytes")) & sp$truth >= 0.05, ]), "\n")
print(mae)
cat("time new/old per dataset:", round(mean(unique(rd$t_new)), 1), round(mean(unique(rd$t_old)), 1), "\n")
