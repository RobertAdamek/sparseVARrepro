library(this.path)
setwd(this.path::here())

library(sparseVARboot)
library(readxl)

# load and process data ---------------------------------------------------
data <- read_xlsx("pwt110.xlsx", sheet = 3)

countries <- unique(data$countrycode)
years <- unique(data$year)
real_gdp <- matrix(data$rgdpna, ncol = length(countries),
                   dimnames = list(year = years, countries = countries))

real_gdp_clean <- real_gdp[-(1:20), ]
nT <- nrow(real_gdp_clean)
real_gdp_clean <- t(na.omit(t(real_gdp_clean)))

country_names <- unique(data$country)
country_names <- country_names[countries %in% colnames(real_gdp_clean)]
country_key <- cbind(colnames(real_gdp_clean), country_names)

# generate LaTeX country list table ---------------------------------------
n_countries <- nrow(country_key)
n_rows <- ceiling(n_countries / 3)

padded_key <- rbind(
  country_key,
  matrix("", nrow = n_rows * 3 - n_countries, ncol = 2)
)

col1 <- padded_key[seq_len(n_rows), , drop = FALSE]
col2 <- padded_key[n_rows + seq_len(n_rows), , drop = FALSE]
col3 <- padded_key[2 * n_rows + seq_len(n_rows), , drop = FALSE]

body_lines <- vapply(seq_len(n_rows), function(i) {
  if (!nzchar(col3[i, 1])) {
    sprintf("%s & %s & %s & %s &  & \\\\",
            col1[i, 1], col1[i, 2], col2[i, 1], col2[i, 2])
  } else {
    sprintf("%s & %s & %s & %s & %s & %s\\\\ ",
            col1[i, 1], col1[i, 2], col2[i, 1], col2[i, 2], col3[i, 1], col3[i, 2])
  }
}, character(1))

tex_lines <- c(
  "\\begin{table}[ht!]",
  "\\centering",
  "\\caption{Country list}\\label{tab:country_list}",
  "\\resizebox{0.85\\textwidth}{!}{\\makebox[\\textwidth]{",
  "\\begin{tabular}{ll|ll|ll}",
  "  \\hline",
  " Code & Name & Code & Name & Code & Name \\\\ ",
  "  \\hline",
  body_lines,
  "   \\hline",
  "\\end{tabular}",
  "}}",
  "\\end{table}"
)

writeLines(tex_lines, con = "./output/country_list_table.tex", useBytes = TRUE)

# run and plot the analysis -----------------------------------------------
gdp_growth <- 100 * (log(real_gdp_clean[-1, ]) - log(real_gdp_clean[-nT,]))
nN <- ncol(gdp_growth)


source("StepM.R")
names_units <- country_key[, 1]
boot_vec <- c("VAR-TF", #"VAR-EB", #"VAR-GP",
              "MBB", "BWB", "DWB",
              "MB", "EB")

set.seed(13682)
mu = 2 # set the null hypothesis
abs_val = FALSE # set one-tailed vs two-tailed
standardize = FALSE # standardize test statistic

#test <- StepM(x = gdp_growth, names_units = names_units, mu0 = mu, boot = boot_vec, abs_val = abs_val, standardize = standardize)
scaled_data <- scale(gdp_growth, center = FALSE, scale = TRUE)
test <- StepM(x = scaled_data, names_units = names_units, mu0 = mu/attributes(scaled_data)$"scaled:scale", boot = boot_vec, abs_val = abs_val, standardize = standardize)

pval <- reshape2::melt(test$p_val[, -2], id.vars = "unit")
colnames(pval) <- c("Country", "Bootstrap", "Pvalue")
pval$Country <- factor(rep(1:nN, length(boot_vec)), labels = test$p_val[, 1])
pval$index <- as.numeric(pval$Country)


library(ggplot2)
palette <- c("VAR-TF"="steelblue", "VAR-EB"="turquoise3", "VAR-GP"="springgreen4",
             "MBB"="sienna1", "BWB"="sienna3",  "DWB"="sienna4",
             "MB"="violetred", "EB"="violetred4")

pvalsub <- pval[pval$Country %in% pval$Country[1:20], ]

ggplot(pvalsub,
       aes(x = Country, y = Pvalue, fill = Bootstrap)) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = 0.2, ymax = 0.25),
            fill = "grey95", alpha = 1) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = 0.15, ymax = 0.2),
            fill = "grey90", alpha = 1) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = 0.1, ymax = 0.15),
            fill = "grey95", alpha = 1) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = 0.05, ymax = 0.1),
            fill = "grey90", alpha = 1) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = 0.01, ymax = 0.05),
            fill = "grey95", alpha = 1) +
  geom_rect(aes(xmin = -Inf, xmax = Inf, ymin = 0, ymax = 0.01),
            fill = "grey90", alpha = 1) +
  geom_hline(yintercept = 0.25, colour = "grey70") +
  geom_hline(yintercept = 0.2, colour = "grey70") +
  geom_hline(yintercept = 0.15, colour = "grey70") +
  geom_hline(yintercept = 0.1, colour = "grey70") +
  geom_hline(yintercept = 0.05, colour = "grey70") +
  geom_hline(yintercept = 0.01, colour = "grey70") +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_col(position = "dodge") +
  scale_fill_manual(values = palette) +
  coord_cartesian(ylim = c(0, 0.24)) +
  scale_x_discrete(guide = guide_axis(angle = 45)) +
  scale_y_continuous(name = "p-value", breaks = c(0.01, 0.05, 0.1, 0.15, 0.2),
                     expand = expansion(mult = c(0, 0))) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme(legend.position = "bottom",
        panel.background = element_rect(fill = "grey95"),
        plot.background =  element_rect(fill = "transparent"),
        panel.grid.major.x = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = rel(1.2)),
        axis.title.y = element_text(size = rel(1.2)),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = rel(1.2)),
        legend.key = element_blank())
        #+ ggtitle(paste0("mu_0=",mu,", ",ifelse(standardize, "Standardized", "Non-standardized")))

ggsave("./output/pval_gdp.pdf", width = 8, height = 4)
