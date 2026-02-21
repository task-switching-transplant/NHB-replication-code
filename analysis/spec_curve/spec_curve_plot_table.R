setwd("~/data")
library(lubridate)
library(foreign)
library(stargazer)
library(dplyr)
library(nlme)
library(MASS)
library(caret)
library(gridExtra)
library(ggplot2)
library(ggthemes)
library(gsubfn)
library(stringr)
library(psych)
library(Hmisc)
library(corrplot)
library(DescTools)
library(scales)
library(tidyr)
library(stats)
library(fitdistrplus)
library(plotrix)
library(Hmisc)
library(plm)
library(lfe)
library(lawstat)
library(specr)
library(furrr)



# load the 2048 estimation results  -----------------------------------
# (estimation is performed in STATA spec_curve_reg.do)
dtspec = read.csv("specurvep1.csv",header = T)
dtspec2 = read.csv("specurvep2.csv",header = T)
dtspec2$model = paste(dtspec2$model," p2")

# merge the two parts
dtspec = rbind(dtspec,dtspec2)


dtspec <- dtspec %>% arrange(beta)
# randomly choose the 20 middle-sized estimates
rand_middle_20 <- sample(c(21:(nrow(dtspec)-20)), 20, replace = FALSE)
rand_middle_20 <- sort(rand_middle_20)

# also include the "full model" estimates
dt2 <- dtspec[c(1:20,rand_middle_20, which.max(nchar(dtspec$cmd)),(nrow(dtspec)-19):nrow(dtspec)),]
dt2 <- dt2 %>% arrange(beta)



counts <- sapply(dt2$rhs_excl_focal, function(x) length(strsplit(x, ",\\s*")[[1]]))
full_combination <- dt2$rhs_excl_focal[which.max(counts)]

# Extract the individual variables from the full combination
all_vars <- strsplit(full_combination, ",\\s*")[[1]]
print(all_vars)

all_vars <- c("Baseline", "sequse","patientage", "patientgender", "patientrace","patientbmi",
              "patienteducation", "patientprevioustransplant", "patienthypertension",
              "patientdiabetes", "patientinsurancetype","dialdur", "epts", "meld",
              "donorage", "donorgender", "donorrace",  "donorbmi","donordiabetes",
              "donorhypertension", "donorhepatitisC", "ldri", "kdpi")
# 2. Create dummy variables for each variable in the full combination
# For each variable, check for its presence in each row's rhs_excl_focal and create a dummy column.
for (var in all_vars) {
  dt2[[var]] <- sapply(dt2$rhs_excl_focal, function(x) {
    # Split the string and check if the variable is present
    var %in% strsplit(x, ",\\s*")[[1]]
  })
}

dt2$SurgeonFE = ifelse(dt2$fe %in% c("Surgeon","Center & Surgeon","Surgeon & Time","All"),T,F)
dt2$TimeFE = ifelse(dt2$fe %in% c("Time","Center & Time","Surgeon & Time","All"),T,F)
dt2$CenterFE = ifelse(dt2$fe %in% c("Center","Center & Time","Center & Surgeon","All"),T,F)

# leave a copy
dt2copy = dt2



# -----------------------------
# Prepare the Data
# Ensure 'model' is a factor so that its ordering is preserved across plots.
dt2$model <- factor(dt2$model, levels = unique(dt2$model))

# Specify the names of the binary indicator columns (controls) that indicate inclusion.
binary_columns <- c("Baseline", "seqinday", "patientage", "patientgender",
                    "patientrace", "patientbmi", "patienteducation",
                    "patientprevioustransplant", "patienthypertension",
                    "patientdiabetes", "donorage", "donorgender", "donorrace",
                    "donorbmi", "donordiabetes", "donorhypertension",
                    "donorhepatitisC","ldri","kdpi", "dialdur",
                    "epts", "meld",
                    "CenterFE","SurgeonFE", "TimeFE")


binary_col2 = c("SeqinDay", "CandiAge", "CandiSex", "CandiRace",
                "CandiBMI",      "CandiEdu",
                "CandiPreviousTx", "CandiHyper",
                "CandiDiabetes",      "CandiInsurance", "CandiDialDur",
                "CandiEPTS", "CandiMELD", "DonorAge", "DonorSex",
                "DonorRace",     "DonorBMI",      "DonorDiabetes", "DonorHyper",
                "DonorHepaC",   "DonorLDRI", "DonorKDPI")

names(dt2)
names(dt2)[21:42] = binary_col2


model_order <- unique(dt2$model)
# Ensure dt2 uses this order
dt2$model <- factor(dt2$model, levels = model_order)


# Use one_of() to be compatible with older versions of dplyr.
df_long <- dt2 %>%
  dplyr::select(model, any_of(binary_col2)) %>%
  pivot_longer(cols = -model,
               names_to = "control",
               values_to = "included") %>%
  mutate(
    included = as.logical(included)
  )


df_long <- dt2 %>%
  dplyr::select(model, any_of(binary_col2)) %>%
  pivot_longer(cols = -model,
               names_to = "control",
               values_to = "included") %>%
  mutate(
    included = as.logical(included),
    control = factor(control, levels = rev(binary_col2)) # reverse for ggplot y-axis order
  )


# Set common margins for both plots so that the plotting areas align.
common_margin <- margin(t = 5, r = 30, b = 5, l = 40, unit = "pt")


# p1: Coefficient Plot with Shaded 95% and 99% Confidence Intervals

p1 <- ggplot(dt2, aes(x = model, y = beta)) +
  # 99% CI rectangle (outer shading)
  geom_rect(aes(xmin = as.numeric(model) - 0.4,
                xmax = as.numeric(model) + 0.4,
                ymin = lb99, ymax = ub99, fill = "99% CI"),
            alpha = 0.3, color = NA) +
  # 95% CI rectangle (inner shading, now pink)
  geom_rect(aes(xmin = as.numeric(model) - 0.3,
                xmax = as.numeric(model) + 0.3,
                ymin = lb95, ymax = ub95, fill = "95% CI"),
            alpha = 0.5, color = NA) +
  geom_point(color = "black", size = 3) +
  # Highlight the point where beta is ~ the full model regression with a red star
  geom_point(data = dt2 %>% filter(abs(beta - dtspec$beta[which.max(nchar(dtspec$cmd))]) < 1e-8),
             aes(x = model, y = beta, shape = "Full model coef", color = "Full model coef"),
             size = 6, show.legend = TRUE) +
  scale_fill_manual(name = "Confidence Interval",
                    values = c("99% CI" = "lightblue", "95% CI" = "pink"),
                    breaks = c("95% CI", "99% CI"),
                    guide = guide_legend(override.aes = list(shape = NA)))+
  scale_shape_manual(name = "Point Type", values = c("Full model coef" = 8)) +
  scale_color_manual(name = "Point Type", values = c("Full model coef" = "red")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  labs(x = NULL, y = "Coefficient") +
  scale_x_discrete(expand = c(0, 0)) +
  theme_minimal() +
  theme(axis.text.x = element_blank(),  # Remove x-axis model names
        axis.ticks.x = element_blank(),
        plot.title = element_text(hjust = 0.5),
        legend.position = "bottom",
        plot.margin = common_margin)

# -----------------------------
# p2: Control Variable Combinations Plot
# -----------------------------
p2 <- ggplot(df_long, aes(x = model, y = control, fill = included)) +
  geom_tile(color = "white") +
  scale_fill_manual(values = c("FALSE" = "lightgrey", "TRUE" = "steelblue")) +
  labs(x = "Model Specifications", y = NULL) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  #coord_fixed() +  # Force equal aspect ratio for tiles
  theme_minimal() +
  theme(axis.text.x = element_blank(),      # Remove x-axis model names
        axis.ticks.x = element_blank(),
        # Shift y-axis text leftward (adjust -20 as needed)
        axis.text.y = element_text(margin = margin(l = -30, unit = "pt")),
        plot.title = element_text(hjust = 0.5),
        legend.position = "none",
        plot.margin = common_margin)

# -----------------------------
# Combine p1 and p2 Vertically
# -----------------------------
combined_plot <- grid.arrange(p1, p2, heights = c(3, 2))

# Save to PDF
ggsave("figureS5_speccurve.pdf", combined_plot, width = 10, height = 8, units = "in")




# create a coef table in LATEX for Supplementary Table  --------------
# Table 10: Coefficients from the 61 Specifications in the Specification Curve

# use the old copy
dt2 = dt2copy

# 5-column LaTeX table, 3 panels
# - Panel A: smallest 20 betas
# - Panel B: middle 21 betas (rows 21:41)
# - Panel C: largest 20 betas


# ---------- helpers ----------
fmt4  <- function(x) ifelse(is.na(x), "", sprintf("%.4f", x))
fmtci <- function(lb, ub) {
  ifelse(is.na(lb) | is.na(ub), "", paste0("$[", fmt4(lb), ", ", fmt4(ub), "]$"))
}

fmtP <- function(p) {
  ifelse(
    is.na(p), "",
    ifelse(p < 0.001, "$P<0.001$", paste0("$P = ", sprintf("%.4f", p), "$"))
  )
}

# Make one 5-column block with GLOBAL model labels
block_tex_5 <- function(df_panel, start_idx_panel, global_offset) {
  sub <- df_panel %>% slice(start_idx_panel:min(start_idx_panel + 4, n()))
  k <- nrow(sub)

  # global numbering
  global_ids <- (global_offset + start_idx_panel):(global_offset + start_idx_panel + k - 1)
  labels <- paste0("Model ", global_ids)

  row1 <- c(labels, rep("", 5 - k))
  row2 <- c(fmt4(sub$beta), rep("", 5 - k))
  row3 <- c(fmtci(sub$lb95, sub$ub95), rep("", 5 - k))
  row4 <- c(fmtP(sub$pval), rep("", 5 - k))

  paste0(
    paste(row1, collapse = " & "), " \\\\\n",
    paste(row2, collapse = " & "), " \\\\\n",
    paste(row3, collapse = " & "), " \\\\\n",
    paste(row4, collapse = " & "), " \\\\\n"
  )
}

panel_tex_5 <- function(df_panel, panel_title, global_offset) {
  out <- paste0("\\multicolumn{5}{l}{\\textbf{", panel_title, "}} \\\\\n")
  for (s in seq(1, nrow(df_panel), by = 5)) {
    out <- paste0(out, block_tex_5(df_panel, s, global_offset))
  }
  out
}

# ---------- sort + panels ----------
dt2s <- dt2 %>% arrange(beta)

panelA <- dt2s %>% slice(1:20)
panelB <- dt2s %>% slice(21:41)  # middle 21, in order
panelC <- dt2s %>% slice(42:61)

# global offsets (how many rows precede each panel in dt2s)
offA <- 0
offB <- 20
offC <- 41

# ---------- build LaTeX ----------
latex_table <- paste0(
  "\\begin{table}[!htbp]\\centering\n",
  "\\caption{Regression results (sorted by coefficient)}\n",
  "\\label{tab:tableS10_speccurve_coef}\n",
  "\\begin{tabular}{lllll}\n",
  "\\toprule\n",
  panel_tex_5(panelA, "Panel A. Smallest 20 coefficients", offA),
  "\\midrule\n",
  panel_tex_5(panelB, "Panel B. Middle 21 coefficients", offB),
  "\\midrule\n",
  panel_tex_5(panelC, "Panel C. Largest 20 coefficients", offC),
  "\\bottomrule\n",
  "\\end{tabular}\n",
  "\\end{table}\n"
)

cat(latex_table)

# Save to file
writeLines(latex_table, "tableS10_speccurve_coef.tex")
