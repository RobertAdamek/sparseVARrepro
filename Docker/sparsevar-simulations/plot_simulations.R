library(ggplot2)
library(ggh4x)
library(reshape2)
library(grid)

# Plotting the main simulation results ------------------------------------
sim_result_files <- list.files("/home/output")
sim_result_files <- sim_result_files[!grepl("power_curve", sim_result_files,fixed = TRUE)]
sim_result_files <- sim_result_files[substr(sim_result_files, 1, 3) == "dgp"]
dgps <- unique(substr(sim_result_files, 1, 4))
level <- 0.05

clean_name<-function(meth){
  meth<-gsub(pattern="-L1-unpen-own", replacement="", meth)
  meth<-gsub(pattern="VAR-GP-unpen-own", replacement="GPI", meth)
  meth<-gsub(pattern="-11", replacement="", meth)
  meth<-gsub(pattern="04", replacement="0.4", meth)
  meth<-gsub(pattern="08", replacement="0.8", meth)
  return(meth)
}

extract_pars <- function(x) {
  N <- substr(x, regexpr("N = ", x), regexpr("n = ", x) - 3)
  n <- substr(x, regexpr("n = ", x) + 4, regexpr("prop = ", x) - 3)
  prop <- substr(x, regexpr("prop = ", x) + 7, regexpr("mu = ", x) - 3)
  mu <- substr(x, regexpr("mu = ", x) + 5, regexpr(")", x) - 1)
  sp <- ifelse(mu == 0, "Size", paste0("Pw: µ = ", mu, ", p = ", prop))
  return(c(sp = sp, N = N, n = n))
}

method_colors <- c("VAR-BIC" = "steelblue1", "VAR-TF"="steelblue",
                   "MBB" = "sienna1", "BWB" = "sienna3", "DWB"="sienna4",
                   "GPI-BIC" = "springgreen3", "GPI-TF" = "springgreen4",
                   "VAR-oracle" = "purple4")

for (dgp in dgps) {
  results <- sim_result_files[substr(sim_result_files, 1, 4) == dgp & grepl(".RData", sim_result_files)]
  nr_results <- length(results)
  results <- c(results[nr_results], results[-nr_results])
  load(paste0("/home/output/", results[1]))
  methods <- clean_name(colnames(reject))
  nr_rows <- nrow(reject)
  table <- data.frame(matrix(nrow = nr_rows * nr_results, ncol = 3 + length(methods)))
  colnames(table) <- c("size_power", "N", "T", methods)
  for (i in 1:nr_results) {
    load(paste0("/home/output/", results[i]))
    table[(i - 1) * nr_rows + 1:nr_rows, 3 + 1:length(methods)] <- reject[, , dimnames(reject)[[3]] == as.character(level)]
    table[(i - 1) * nr_rows + 1:nr_rows, 1:3] <- extract_pars(rownames(reject))
  }

  df <- reshape2::melt(table, id.vars = 1:3)
  df$size_power <- factor(df$size_power, levels = unique(df$size_power))
  df$N <- factor(df$N, levels = unique(df$N))
  df$T <- factor(df$T, levels = unique(df$T))
  colnames(df)[4:5] <- c("Method", "Rejection Frequency")
  y_facet_size <- 9*20/max(nchar(as.character(df$size_power)))
  if(nr_results == 4){
    y_facet_size = y_facet_size * 1.3
  }
  ggplot(df, aes(x = T, y = `Rejection Frequency`, fill = Method)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = method_colors)+
    facet_grid(vars(size_power), vars(N), scales = "free_y") +
    theme(strip.text.y = element_text(size = y_facet_size)) +
    theme(legend.position = "bottom",
          legend.title = element_blank()) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
    geom_hline(data = data.frame(size = level, size_power = factor("Size", levels = unique(df$size_power))),
               aes(yintercept = size)) +
    scale_y_continuous(limits = c(0, 1)) +
    facetted_pos_scales(
      y = list(
        size_power == "Size" ~ scale_y_continuous(limits = c(0, 0.2))
      )
    )
  ggsave(paste0("/home/output/", dgp, "_size_power.pdf"), width = 8, height = 2 * length(unique(table$size_power)))
}
color_switch <- c("VAR-TF" = "steelblue", "GPI-TF" = "springgreen4")
which_methods_plot <- c("VAR-TF", "GPI-TF")
for (dgp in dgps) {
  results <- sim_result_files[substr(sim_result_files, 1, 4) == dgp & grepl(".RData", sim_result_files)]
  nr_results <- length(results)
  results <- c(results[nr_results], results[-nr_results])
  load(paste0("/home/output/", results[1]))
  methods <- clean_name(colnames(timing))
  nr_rows <- nrow(timing)
  table <- data.frame(matrix(nrow = nr_rows * nr_results, ncol = 3 + length(which_methods_plot)))
  colnames(table) <- c("size_power", "N", "T", which_methods_plot)
  for (i in 1:nr_results) {
    load(paste0("/home/output/", results[i]))
    mean_runtimes <- -1*apply(timing, c(1,2), mean)
    colnames(mean_runtimes) <- c(methods)
    table[(i - 1) * nr_rows + 1:nr_rows, 3 + 1:length(which_methods_plot)] <- mean_runtimes[,which_methods_plot]
    table[(i - 1) * nr_rows + 1:nr_rows, 1:3] <- extract_pars(rownames(mean_runtimes))
  }
  table$Relative <- table$`GPI-TF` / table$`VAR-TF`
  table$`GPI-TF` <- table$`VAR-TF` <- NULL
  table$which_faster <- ifelse(table$Relative >= 1, "VAR-TF", "GPI-TF")

  df <- melt(table, id.vars = c(1:3, 5))
  df$size_power <- factor(df$size_power, levels = unique(df$size_power))
  df$N <- factor(df$N, levels = unique(df$N))
  df$T <- factor(df$T, levels = unique(df$T))
  colnames(df)[5:6] <- c("Method", "Runtime")
  y_facet_size <- 9*20/max(nchar(as.character(df$size_power)))
  if(nr_results == 4){
    y_facet_size = y_facet_size * 1.3
  }
  ggplot(df, aes(x = T, y = Runtime - 1, fill = which_faster)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = color_switch)+
    facet_grid(vars(size_power), vars(N), scales = "free_y") +
    theme(legend.position = "none") +
    geom_hline(aes(yintercept = 0)) +
    ylab(expression("Relative runtime  "*over("GPI-TF", "VAR-TF"))) +
    scale_y_continuous(labels = function(y){y + 1}, limits = c(min(c(0.99, df$Runtime))-1, max(c(1.01,df$Runtime))-1))
  ggsave(paste0("/home/output/", dgp, "_runtime.pdf"), width = 8, height = 2 * length(unique(table$size_power)))
}
# Plotting the power curve simulation results -----------------------------
level <- 0.05
mus <- seq(from = -0.25, to = 0.25, length.out = 51)
load(paste0("/home/output/dgp1_power_curve_mu1.RData"))
methods <- clean_name(colnames(reject))
nr_rows <- nrow(reject)
table <- data.frame(matrix(nrow = nr_rows * length(mus), ncol = 3 + length(methods)))
colnames(table) <- c("mu", "N", "T", methods)
for(m in 1:length(mus)){
  load(paste0("/home/output/dgp1_power_curve_mu", m, ".RData"))
  table[(m - 1) * nr_rows + 1:nr_rows, 3 + 1:length(methods)] <- reject[, , dimnames(reject)[[3]] == as.character(level)]
  table[(m - 1) * nr_rows + 1:nr_rows, 1:3] <- extract_pars(rownames(reject))
}
table[,1] <- rep(mus, each = nr_rows)
df <- melt(table, id.vars = 1:3)

df$N <- factor(df$N, levels = unique(df$N))
df$T <- paste0("T = ",df$T)
df$T <- factor(df$T, levels = unique(df$T))
colnames(df)[4:5] <- c("Method", "Rejection Frequency")

ggplot(df, aes(x = mu, y = `Rejection Frequency`, color = Method)) +
  geom_line() +
  scale_color_manual(values = method_colors)+
  facet_grid(vars(N), vars(T), scales = "free_y") +
  theme(legend.position = "bottom") +
  geom_hline(data = data.frame(size = level, size_power = factor("Size", levels = unique(df$mu))),
             aes(yintercept = size)) +
  scale_y_continuous(limits = c(0, 1))
ggsave(paste0("/home/output/power_curve.pdf"), width = 4 * length(unique(table$T)), height = 4 * length(unique(table$N)))

level <- 0.05
mus <- seq(from = -0.25, to = 0.25, length.out = 51)
load("/home/output/dgp1_power_curve_mu1.RData")
methods <- clean_name(colnames(timing))
nr_rows <- nrow(timing)
table <- data.frame(matrix(nrow = nr_rows * length(mus), ncol = 3 + length(methods)))
colnames(table) <- c("mu", "N", "T", methods)
mus <- seq(from = -0.25, to = 0.25, length.out = 51)
for(m in 1:length(mus)){
  load(paste0("/home/output/dgp1_power_curve_mu", m, ".RData"))
  table[(m - 1) * nr_rows + 1:nr_rows, 3 + 1:length(methods)] <- -1*apply(X = timing, MARGIN = 1:2, FUN = mean)
  table[(m - 1) * nr_rows + 1:nr_rows, 1:3] <- extract_pars(rownames(timing))
}
table[,1] <- rep(mus, each = nr_rows)
table$relative = table$`GPI-TF`/table$`VAR-TF`
table <- table[,c(1,2,3,6)]
df <- melt(table, id.vars = 1:3)

df$N <- factor(df$N, levels = unique(df$N))
df$T <- paste0("T = ",df$T)
df$T <- factor(df$T, levels = unique(df$T))
colnames(df)[4:5] <- c("Method", "Runtime")

ggplot(df, aes(x = mu, y = Runtime - 1)) +

  geom_line(color = "steelblue") +
  facet_grid(vars(N), vars(T), scales = "free_y") +
  theme(legend.position = "bottom") +
  ylab(expression("Relative runtime  "*over("GPI-TF", "VAR-TF"))) +
  geom_hline(aes(yintercept = 0)) +
  xlab(expression(mu)) +
  scale_y_continuous(labels = function(y){y + 1}, limits = c(min(c(0.99, df$Runtime))-1, max(c(1.01,df$Runtime))-1))

ggsave(paste0("/home/output/power_curve_runtimes.pdf"), width = 2 * length(unique(table$T)), height = 2 * length(unique(table$N)))

# Plotting the blocks of the Krampe DGP -----------------------------------

#### DGP2                                            ####
#### Krampe et al. (2021), see Appendix D            ####
#### https://arxiv.org/pdf/1806.11083.pdf            ####
DGP_Krampe <- function(N, xi = 0.6){
  #### Function to generate data from a sparse VAR(1) process according to Krampe et al. (2021)
  # N: Number of variables should be either 20, 100 or 200! N needs to be a multiple of 20 for code to work
  # xi: Should be either 0.6, 0.9

  # Size of cluster
  block_N <- 20

  #### AR parameter matrix ####
  D <- diag(c(xi, -0.7, xi, -0.6, 0.6, 0, 0, 0, 0, 0.2, 0.5, -0.8, 0, 0))
  B <- matrix(c(0.8, 0.2, -0.4, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.6, -0.7, 0.0, 0.0, 0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, -0.9, 0.0, 0.0, 0.0, 0.0, 0.0, -0.6, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, 0.8, 0.0, 0.0, 0.2, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.7, 0.0, 0.0, 0.0, -0.3, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.7,
                0.3, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.9, 0.0, 0.0, 0.0, 0.0, 0.0),
              nrow = 6, ncol = 14, byrow = T)
  C <- matrix(c(xi, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, 0.3, 0.0, 0.0,
                0.0, 0.0, 0.0, 0.0, -0.3, 0.0,
                0.6, 0.0, 0.0, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.6, 0.0, 0.0, 0.0,
                0.0, 0.0, 0.0, 0.0, 0.0, xi), nrow = 6, ncol = 6, byrow = T)
  A_xi_block <- rbind(cbind(D, matrix(0, nrow = nrow(D), ncol = ncol(C))),
                      cbind(B, C))
  # View(A_xi_block)
  A <- kronecker(diag(1, N/block_N), A_xi_block)
  # View(A)

  max_eigenvalue <- max(abs(eigen(A)$values))
  # max is 0.8 for xi=0.6, their paper mentions 0.7?
  # max is 0.9 for xi=0.9


  ### Error Variance Covariance Matrix ####
  Sigma_22 <- matrix(0, 6, 6)
  Sigma_22[, 1] <- Sigma_22[1, ] <- 0.25
  diag(Sigma_22) <- 1

  Sigma_11  <- matrix(0, 14, 14)
  diag(Sigma_11[1:5, 1:5][-1, ]) = 0.5
  diag(Sigma_11[1:5, 1:5][, -1]) = 0.5
  diag(Sigma_11[10:12, 10:12][-1, ]) = -0.5
  diag(Sigma_11[10:12, 10:12][, -1]) = -0.5
  diag(Sigma_11) <- 1

  Sigma_block <- rbind(cbind(Sigma_11, matrix(0, nrow = nrow(Sigma_11), ncol = ncol(Sigma_22))),
                       cbind(matrix(0, nrow= nrow(Sigma_22), ncol = ncol(Sigma_11)), Sigma_22))
  # View(Sigma_block)

  Sigma <- kronecker(diag(1, N/block_N), Sigma_block)


  #### Output ####
  # A: VAR(1) parameter matrix
  # Sigma: variance-covariance matrix
  # lambda_max: max eigenvalue of A

  out <- list("A" = A, "Sigma" = Sigma, "lambda_max" = max_eigenvalue)
}

heat <- function(mat, min_lim = 0, max_lim = 1, title = "", legend = FALSE,
                 negative = FALSE, mid_lim = 0, max_dot = FALSE, frontier = FALSE) {
  dat <- t(as.matrix(mat))
  n_col <- ncol(mat)
  dat2 <- data.frame(
    Var1 = factor(rep(1:n_col, times = n_col), levels = 1:n_col),
    Var2 = factor(rep(1:n_col, each = n_col), levels = 1:n_col),
    value = as.vector(dat)
  )
  p <- ggplot(dat2, aes(Var1, Var2)) +
    geom_tile(aes(fill = value)) +
    scale_y_discrete(limits = rev)
  if (negative) {
    p <- p + scale_fill_gradient2(
      low = "darkblue", high = "darkred", mid = "white",
      midpoint = 0, limits = c(-max_lim, max_lim), trans = "pseudo_log"
    )
  } else {
    p <- p + scale_fill_gradient(
      low = "white", high = "black",
      limits = c(min_lim, max_lim), trans = "pseudo_log"
    )
  }
  if (max_dot) {
    dat3 <- data.frame(Var1 = 1:n_col, Var2 = n_col:1)
    for (k in 1:n_col) {
      dat3$Var1[k] <- which.max(abs(mat[k, ]))
    }
    p <- p + geom_point(data = dat3, aes(x = Var1, y = Var2), color = "darkorange", shape = 19)
  }
  if (frontier) {
    dat4 <- data.frame(Var1 = 1:n_col, Var2 = n_col:1)
    for (k in 1:n_col) {
      dat4$Var1[k] <- max(which(mat[k, ] != 0))
    }
    p <- p + geom_point(data = dat4, aes(x = Var1, y = Var2), color = "darkorange", shape = 1)
  }
  p <- p +
    labs(title = title) +
    theme_void() +
    theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.caption = element_text(hjust = 0)
    )
  if (legend) {
    p <- p + theme(legend.position = "right")
  } else {
    p <- p + theme(legend.position = "none")
  }
  return(p)
}

N=20
krampe<-DGP_Krampe(N=N)
krampe_left<-heat(krampe$A, max_lim=max(krampe$A), negative=TRUE, legend=TRUE)+
  theme(panel.border=element_rect(color = "black",
                                  fill = NA,
                                  linewidth = 2))+
  theme(plot.title = element_text(hjust = 0.5, size=20))+
  theme(legend.position="bottom")+
  ggtitle("A")+
  coord_fixed()

krampe_right<-heat(krampe$Sigma, max_lim=max(krampe$Sigma), negative=TRUE, legend=TRUE)+
  theme(panel.border=element_rect(color = "black",
                                  fill = NA,
                                  linewidth = 2))+
  theme(plot.title = element_text(hjust = 0.5, size=20))+
  theme(legend.position="bottom")+
  ggtitle(expression(Sigma[epsilon]))+
  coord_fixed()
pdf(
  file = "/home/output/Krampe_blocks.pdf",
  width = 270 / 25.4,
  height = 150 / 25.4
)
grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2)))
print(krampe_left, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(krampe_right, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
dev.off()
