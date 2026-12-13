suppressMessages({library(phytoclass); library(ggplot2)})
dir.create("figures", showWarnings = FALSE)
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "#666666"),
  plot.title = element_text(face = "bold", colour = "#191919"), plot.subtitle = element_text(colour = "#666666"),
  legend.position = "bottom", strip.text = element_text(face = "bold"))
quiet <- function(expr) suppressMessages(suppressWarnings(expr))
# 1. Outcome of the absent-group test on the example data
runs <- list(Sm_warn = quiet(simulated_annealing(Sm, verbose = FALSE)),
             Sm_test = quiet(simulated_annealing(Sm, verbose = FALSE, rare_marker = "test", test_absent = "remove")),
             Sp_warn = quiet(simulated_annealing(Sp, verbose = FALSE)),
             Sp_remove = quiet(simulated_annealing(Sp, verbose = FALSE, test_absent = "remove")))
runs$Sm_keep <- runs$Sm_warn
lab <- c(Sm_warn = "Sm (default: test_absent = \"warn\")", Sm_test = "Sm, rare_marker = \"test\", test_absent = \"remove\"",
         Sp_warn = "Sp (default: test_absent = \"warn\")", Sp_remove = "Sp, test_absent = \"remove\"")
tab <- do.call(rbind, lapply(names(lab), function(n) { t <- runs[[n]]$absent_test; t$run <- lab[[n]]; t }))
tab$outcome <- ifelse(tab$removed, "Removed",
               ifelse(tab$favours_removal, "Flagged: kept with a warning",
               ifelse(grepl("(rare)", tab$note, fixed = TRUE), "Kept: own marker in few samples (warning)",
               ifelse(grepl("^kept", tab$note), "Kept: own marker detected", "Kept by the evidence test"))))
lev <- c("Kept: own marker detected", "Kept: own marker in few samples (warning)", "Kept by the evidence test",
         "Flagged: kept with a warning", "Removed")
tab$outcome <- factor(tab$outcome, lev)
tab$label <- ifelse(is.na(tab$delta_log_evidence), sub(" \\(rare\\)", "", sub("^kept: ", "", tab$note)),
                    sprintf("evidence for removal %+.1f", tab$delta_log_evidence))
tab$run <- factor(tab$run, lab)
oc <- c("Kept: own marker detected" = "#257de0", "Kept: own marker in few samples (warning)" = "#f47230",
        "Kept by the evidence test" = "#00b894", "Flagged: kept with a warning" = "#f2a600", "Removed" = "#9e9e9e")
p1 <- ggplot(tab, aes(mean_share, class, colour = outcome)) + geom_segment(aes(x = 0, xend = mean_share, yend = class), linewidth = 1) +
  geom_point(size = 3.5) + geom_text(aes(label = label), hjust = -0.08, size = 3.1, colour = "#191919") +
  facet_wrap(~ run, ncol = 1, scales = "free_y") + scale_colour_manual(values = oc, name = NULL, drop = FALSE) +
  scale_x_continuous(limits = c(0, 6.5), breaks = 0:2) + guides(colour = guide_legend(nrow = 2)) +
  labs(x = "Mean share of Tchla in the quick fit (%); groups under 2% are tested", y = NULL,
       title = "Which small groups are kept, flagged or removed", subtitle = "Evidence threshold 10 log units") + th
ggsave("figures/fig_absent1_outcome.png", p1, width = 9, height = 8.5, dpi = 160, bg = "white")
# 1b. What drives the evidence: change in fit against the complexity penalty
dec <- do.call(rbind, lapply(c("Sm_warn", "Sp_warn"), function(n) { t <- runs[[n]]$absent_test; t <- t[!is.na(t$delta_fit), ]
  if (!nrow(t)) return(NULL)
  rbind(data.frame(data = sub("_warn", "", n), class = t$class, part = "Change in fit", value = t$delta_fit),
        data.frame(data = sub("_warn", "", n), class = t$class, part = "Complexity penalty saved", value = t$delta_penalty),
        data.frame(data = sub("_warn", "", n), class = t$class, part = "Net evidence for removal", value = t$delta_log_evidence)) }))
dec$part <- factor(dec$part, c("Change in fit", "Complexity penalty saved", "Net evidence for removal"))
dec$who <- paste(dec$data, dec$class, sep = ": ")
p1b <- ggplot(dec, aes(value, who, fill = part)) + geom_vline(xintercept = 0, colour = "#999999") +
  geom_vline(xintercept = 10, colour = "#f2a600", linetype = 2) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.1f", value), hjust = ifelse(value >= 0, -0.15, 1.15)), position = position_dodge(width = 0.8), size = 3.1, colour = "#191919") +
  scale_fill_manual(values = c("Change in fit" = "#257de0", "Complexity penalty saved" = "#9e9e9e", "Net evidence for removal" = "#f2a600"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  labs(x = "Log evidence for removing the group (dashed: threshold 10)", y = NULL, title = "Why a small group is flagged",
       subtitle = "Removing a group saves the complexity penalty (n/2 log p per group); the fit decides whether that is outweighed") + th
ggsave("figures/fig_absent4_evidence.png", p1b, width = 9, height = 3.8, dpi = 160, bg = "white")
# 2. Sm: peridinin by sample and the dinoflagellates under each mode
n <- nrow(Sm)
d2 <- rbind(data.frame(panel = "Peridinin : Tchla", sample = 1:n, value = Sm$Per / Sm$Tchla, mode = "Measured"),
            data.frame(panel = "Dinoflagellates, % of Tchla", sample = 1:n, mode = "rare_marker = \"keep\" (default)",
                       value = runs$Sm_warn[["Class abundances"]][["Dinoflagellates-1"]] / Sm$Tchla * 100),
            data.frame(panel = "Dinoflagellates, % of Tchla", sample = 1:n, mode = "rare_marker = \"test\", test_absent = \"remove\"",
                       value = runs$Sm_test[["Class abundances"]][["Dinoflagellates-1"]] / Sm$Tchla * 100))
d2$panel <- factor(d2$panel, c("Peridinin : Tchla", "Dinoflagellates, % of Tchla"))
p2 <- ggplot(d2, aes(sample, value, fill = mode)) + geom_col(position = position_dodge(width = 0.85), width = 0.8) +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c("Measured" = "#ec4647", "rare_marker = \"keep\" (default)" = "#257de0", "rare_marker = \"test\", test_absent = \"remove\"" = "#f47230"), name = NULL) +
  labs(x = "Sample", y = NULL, title = "Sm: peridinin is detected in 1 of 29 samples",
       subtitle = "By default dinoflagellates are kept, with a warning; rare_marker = \"test\" with test_absent = \"remove\" removes them") + th
ggsave("figures/fig_absent2_sm_peridinin.png", p2, width = 9, height = 5.5, dpi = 160, bg = "white")
# 3. Calibration of the evidence test alone (Sp-based simulations)
acc <- rbind(readRDS("acc_Syn.rds"), readRDS("acc_Dinoflagellates-1.rds"))
acc <- acc[acc$cfg != "off", ]
acc$thr <- factor(sub("ev", "", acc$cfg), c("0", "5", "10"), paste("Threshold", c(0, 5, 10)))
acc$true <- factor(acc$level, c(0, 0.01, 0.05), c("Absent", "1% of Tchla", "5% of Tchla"))
acc$group <- ifelse(acc$group == "Syn", "Syn (zeaxanthin shared)", "Dinoflagellates (own marker, peridinin)")
rr <- aggregate(removed_group ~ group + true + thr, acc, mean)
p3 <- ggplot(rr, aes(true, removed_group * 100, fill = thr)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.0f", removed_group * 100)), position = position_dodge(width = 0.8), vjust = -0.4, size = 3, colour = "#191919") +
  facet_wrap(~ group) + scale_fill_manual(values = c("#9dc8f7", "#519ced", "#1757ac"), name = "log evidence needed to remove") +
  scale_y_continuous(limits = c(0, 108)) +
  labs(x = "True share in the simulation", y = "Datasets where the group was removed (%)",
       title = "How often the evidence test removes a group",
       subtitle = "8 Sp-based datasets per bar; 5% relative plus detection-limit noise; evidence test alone (before the marker rule)\nDefault threshold 10. With the marker rule, dinoflagellates are kept whenever peridinin is reported") + th
ggsave("figures/fig_absent3_calibration.png", p3, width = 10, height = 5.5, dpi = 160, bg = "white")
cat("ok\n")
