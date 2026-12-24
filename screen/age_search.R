# Search for the Age column of Supplementary File 5 (DAD2-18-e70569-s005.xlsx) among sorted R draws.
# Age is sorted ascending within each sample group, so a generated column would be sort(a + b * x)
# for x = runif() or rnorm(). Sorted values equal a sorted draw vector up to a linear map exactly
# when their correlation is 1. Tested: R seeds 0-10000, runif and rnorm, for (1) all ages of the
# group and (2) only the ages that are not whole numbers. Run: Rscript screen/age_search.R
d <- read.csv("supplementary_file_5_s005.csv")
best <- 0
for (grp in c("Control", "Patient")) {
  a <- sort(d$Age[d$sample == grp]); b <- a[a != round(a)]
  for (seed in 0:10000) {
    for (f in c(runif, rnorm)) {
      set.seed(seed); x <- sort(f(length(a))); r1 <- cor(a, x)
      set.seed(seed); x <- sort(f(length(b))); r2 <- cor(b, x)
      best <- max(best, r1, r2)
      if (max(r1, r2) > 1 - 1e-9) cat("candidate", grp, seed, r1, r2, "\n")
    }
  }
}
cat(sprintf("Highest correlation over 2 groups x 10001 seeds x 2 distributions x 2 subsets: %.6f\n", best))
cat("An exact match needs correlation 1 (to about 1e-12).\n")
