# Does a regime's contrast with never differ between the levels of a modifier? Exploratory
# Welch tests on the level estimates of estimate_cate(), pooled with Rubin's rules.

# t-test for each pair of levels, later minus earlier. Levels share no people, so variances
# add. The mean Welch-Satterthwaite df is the complete-data df (n - 1) of Barnard-Rubin.
pair_tests <- function(x) {
  x[, if (.N > 1L) {
    ij <- utils::combn(.N, 2L)
    a  <- ij[2L, ]
    b  <- ij[1L, ]
    v  <- variance[a] + variance[b]
    .(comparison = paste(level[a], "-", level[b]),
      estimate = estimate[a] - estimate[b], variance = v,
      df = v^2 / (variance[a]^2 / (n_j[a] - 1) + variance[b]^2 / (n_j[b] - 1)))
  }, by = .(imp, modifier, estimand)][, {
    r    <- mice::pool.scalar(estimate, variance, n = mean(df) + 1)
    se   <- sqrt(r$t)
    half <- stats::qt(0.975, r$df) * se
    .(test = "Welch t", effect = r$qbar, ll = r$qbar - half, ul = r$qbar + half,
      statistic = r$qbar / se, df1 = NA_real_, df2 = r$df,
      p = 2 * stats::pt(-abs(r$qbar / se), r$df))
  }, by = .(modifier, estimand, comparison)]
}

# ANOVA for k > 2 levels, over the imputations that have them all. testConstraints() pools
# the between-level Wald statistic (D1: Li, Raghunathan & Rubin 1991; its Reiter 2007 df
# needs at least 4 imputations when k = 3). lambda is Welch's small-sample term.
anova_tests <- function(x) {
  x[, {
    k <- data.table::uniqueN(level)
    if (k > 2L) {
      full   <- purrr::keep(split(.SD, by = "imp"), \(d) nrow(d) == k)
      lambda <- mean(purrr::map_dbl(full, \(d) {
        w <- 1 / d$variance
        sum((1 - w / sum(w))^2 / (d$n_j - 1))
      }))
      wald <- mitml::testConstraints(
        qhat        = purrr::map(full, \(d) stats::setNames(d$estimate, letters[1:k])),
        uhat        = purrr::map(full, \(d) diag(d$variance)),
        constraints = paste(letters[2:k], "- a"),
        df.com      = (k^2 - 1) / (3 * lambda))$test
      f   <- wald[1, "F.value"] / (1 + 2 * (k - 2) / (k^2 - 1) * lambda)
      df2 <- wald[1, "df2"]
      .(comparison = "Any difference", test = "Welch ANOVA", statistic = f, df1 = k - 1,
        df2 = df2, p = stats::pf(f, k - 1, df2, lower.tail = FALSE))
    }
  }, by = .(modifier, estimand)]
}

# One family per call: every test of one window x SF-12 scale. For Bonferroni, change
# p_adjust here (any p.adjust() method) and the sentence in 09_ltmle.qmd that names it.
level_tests <- function(cate_one, p_adjust = "BH") {
  x <- data.table::rbindlist(purrr::map(cate_one, "gate"))[type == "ate"]
  data.table::rbindlist(list(anova_tests(x), pair_tests(x)), fill = TRUE)[
    , p_adj := stats::p.adjust(p, p_adjust)][]
}
