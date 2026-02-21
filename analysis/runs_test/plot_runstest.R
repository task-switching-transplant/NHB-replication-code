setwd("~/data")

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# ---- read data ----
dfsft <- read_csv("runs_test_df.csv", show_col_types = FALSE)

vars <- c(
  "pval_rt_male","pval_rt_bldA","pval_rt_bldB","pval_rt_bldO",
  "pval_rt_raceblack","pval_rt_racehisp","pval_rt_age","pval_rt_bmi"
)
titles <- c("DonorMale","DonorBloodA","DonorBloodB","DonorBloodO",
            "DonorBlack","DonorHispanic","DonorAge","DonorBMI")

# Use YOUR exact Julia bin_edges here if different:
bin_width <- 0.05
bin_edges <- seq(0, 1, by = bin_width)

# helper: compute histogram shares with fixed breaks
hist_share_df <- function(x, breaks) {
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(tibble(bin_left = breaks[-length(breaks)],
                  bin_right = breaks[-1],
                  share = 0))
  }
  h <- hist(x, breaks = breaks, plot = FALSE, right = FALSE)
  share <- h$counts / sum(h$counts)
  tibble(bin_left = h$breaks[-length(h$breaks)],
         bin_right = h$breaks[-1],
         share = share)
}

# build a binned dataset for all vars
binned <- bind_rows(lapply(seq_along(vars), function(i) {
  v <- vars[i]
  out <- hist_share_df(dfsft[[v]], bin_edges)
  out$var <- titles[i]
  out
})) %>%
  mutate(var = factor(var, levels = titles),
         bin_mid = (bin_left + bin_right) / 2,
         bin_w   = (bin_right - bin_left))

# common y limit (like your y_tick_range idea)
ymax <- max(binned$share, na.rm = TRUE)
y_breaks <- pretty(c(0, ymax), n = 5)


p <- ggplot(binned, aes(x = bin_mid, y = share)) +
  geom_col(width = binned$bin_w[1], fill = "grey70", color = "black") +
  facet_wrap(~ var, ncol = 2) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, max(y_breaks)), breaks = y_breaks, expand = c(0, 0)) +
  labs(x = "p-value", y = "Share") +
  theme_minimal(base_size = 12) +
  theme(
    # facet (subplot) titles
    strip.text = element_text(size = 14, face = "bold"),

    # axis titles
    axis.title.x = element_text(size = 14, face = "bold"),
    axis.title.y = element_text(size = 14, face = "bold"),

    # margins
    plot.margin = margin(10, 10, 10, 10),      # outer margins (pt)
    panel.spacing = unit(8, "pt"),              # vertical spacing between rows
    panel.spacing.x = unit(24, "pt")            # <-- space between the two columns
  )


# ---- save to PDF ----
ggsave("figureS2_runstest.pdf", p, width = 6, height = 10, units = "in")
