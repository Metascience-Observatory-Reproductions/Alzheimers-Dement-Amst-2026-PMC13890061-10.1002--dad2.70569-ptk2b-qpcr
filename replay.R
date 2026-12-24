# Regenerate Supplementary Files 4 and 5 of PMC13890061 (doi:10.1002/dad2.70569) in base R and
# compare every cell with the transcriptions in this repository. A cell counts as reproduced when
# the generated value written with 15 significant digits equals the published value.
# Run: Rscript replay.R   (exits non-zero on any mismatch)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # R's defaults
same15 <- function(pub, gen) as.numeric(pub) == as.numeric(sprintf("%.15g", gen))

s4 <- read.csv("supplementary_file_4_s002.csv", encoding = "UTF-8", check.names = FALSE,
               colClasses = "character")
s5 <- read.csv("supplementary_file_5_s005.csv", encoding = "UTF-8", check.names = FALSE,
               colClasses = "character")

ok <- 0; n <- 0
file4_group <- function(grp, n_rows, fc_mean, fc_sd, ct_mean, ct_sd) {
  set.seed(777)
  fc <- rnorm(n_rows, fc_mean, fc_sd)          # 2^(-ddCT)
  ct <- rnorm(n_rows, ct_mean, ct_sd)          # CT(PTK2B)
  ddct <- -log2(fc)
  dct <- ddct + 5.24
  gapdh <- ct - dct
  gen <- list("CT(PTK2B)" = ct, "CT(GAPDH)" = gapdh, "∆CT" = dct, "∆∆CT" = ddct, "2^(-∆∆CT)" = fc)
  rows <- s4[s4$group == grp, ]
  stopifnot(nrow(rows) == n_rows)
  for (col in names(gen)) {
    k <- sum(same15(rows[[col]], gen[[col]]))
    cat(sprintf("s002.xlsx %-8s %-10s %4d of %4d\n", grp, col, k, n_rows))
    ok <<- ok + k; n <<- n + n_rows
  }
}
file4_group("Patient", 798, 2.83, 0.2, 25, 1.1)
file4_group("Control", 819, 1.22, 0.1, 27, 1.4)

set.seed(123)
groups <- list(c("Control", "TT", 218, 0.999, 0.05), c("Control", "TC", 52, 1.23, 0.15),
               c("Control", "CC", 3, 1.274, 0.14), c("Patient", "TT", 192, 2.742, 0.13),
               c("Patient", "TC", 68, 3.303, 0.14), c("Patient", "CC", 6, 2.566, 0.14))
row <- 0
for (g in groups) {
  m <- as.integer(g[3])
  x <- rnorm(m, as.numeric(g[4]), as.numeric(g[5]))
  rows <- s5[(row + 1):(row + m), ]
  stopifnot(all(rows$sample == g[1]), all(rows$genotype == g[2]))
  k <- sum(same15(rows$expression, x))
  cat(sprintf("s005.xlsx %-8s expression %s %4d of %4d\n", g[1], g[2], k, m))
  ok <- ok + k; n <- n + m; row <- row + m
}
cat(sprintf("%d of %d published cells reproduced in R\n", ok, n))
quit(status = if (ok == n) 0 else 1)
