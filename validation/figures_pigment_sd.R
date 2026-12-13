suppressMessages(library(ggplot2))
res <- readRDS("het.rds")
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  axis.text = element_text(colour = "#666666"), plot.title = element_text(face = "bold", colour = "#191919"),
  plot.subtitle = element_text(colour = "#666666"), legend.position = "bottom", strip.text = element_text(face = "bold"))
a <- aggregate(cbind(cov_present, width) ~ cfg + noise, res, mean)
long <- rbind(data.frame(a[, 1:2], metric = "Coverage of groups over 5% (%)", value = a$cov_present * 100),
              data.frame(a[, 1:2], metric = "Median interval width (points of Tchla)", value = a$width))
long$noise <- factor(long$noise, c(0.03, 0.2), c("Samples with 3% noise", "Samples with 20% noise"))
long$cfg <- factor(long$cfg, c("default", "pigment_sd"), c("Default (one residual noise level)", "pigment_sd (known noise of each sample)"))
target <- data.frame(metric = "Coverage of groups over 5% (%)", y = 68.27)
p <- ggplot(long, aes(noise, value, fill = cfg)) + geom_hline(data = target, aes(yintercept = y), colour = "#999999", linetype = 2) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", value)), position = position_dodge(width = 0.8), vjust = -0.4, size = 3.2, colour = "#191919") +
  facet_wrap(~ metric, scales = "free_y") + scale_fill_manual(values = c("#9e9e9e", "#257de0"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = NULL, title = "Propagating known pigment uncertainty",
       subtitle = "10 random datasets of 30 samples; half the samples measured with 3% noise, half with 20%\nDashed: nominal 68% coverage of +/- 1 sd intervals") + th
dir.create("figures", showWarnings = FALSE); ggsave("figures/fig_pigment_sd.png", p, width = 9.5, height = 5, dpi = 160, bg = "white")
cat("ok\n")
