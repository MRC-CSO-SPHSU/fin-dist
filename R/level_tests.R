# Does a regime's contrast with never differ between the levels of a modifier?
# Exploratory: Welch t-tests between levels, plus Welch's ANOVA when a modifier has
# more than two, on the DR-learner pseudo-outcomes and pooled with Rubin's rules.
# p_adj covers every test of one estimate_cate() target, that is, one window x SF-12 scale.

# Every pair of levels (later minus earlier, in the data's order). The levels share no
# people, so the variances add. The Welch-Satterthwaite df enters pool.scalar() as the
# complete-data df (n - k), which gives the Barnard-Rubin df.
pair_tests <- function(x) {
  x[, if (.N > 1L) {
    ij <- utils::combn(.N, 2L)
    a  <- ij[2L, ]
    b  <- ij[1L, ]
    .(comparison = paste(level[a], "-", level[b]),
      estimate   = estimate[a] - estimate[b],
      variance   = variance[a] + variance[b],
      df         = (variance[a] + variance[b])^2 /
                     (variance[a]^2 / (n_j[a] - 1) + variance[b]^2 / (n_j[b] - 1)))
  }, by = .(imp, modifier, estimand)][, {
    r    <- mice::pool.scalar(Q = estimate, U = variance, n = mean(df) + 1, k = 1)
    se   <- sqrt(r$t)
    half <- stats::qt(0.975, r$df) * se
    .(test = "Welch t", effect = r$qbar, ll = r$qbar - half, ul = r$qbar + half,
      statistic = r$qbar / se, df1 = NA_real_, df2 = r$df,
      p = 2 * stats::pt(-abs(r$qbar / se), r$df))
  }, by = .(modifier, estimand, comparison)]
}

# Welch's ANOVA for modifiers with more than two levels, over the imputations that have
# all of them. testConstraints() pools the between-level Wald statistic (D1: Li,
# Raghunathan & Rubin 1991, with Reiter 2007's df); lambda is Welch's small-sample term.
# Reiter's df needs more than 3 imputations for 3 levels; below that p is NaN.
anova_tests <- function(x) {
  x[, {
    k <- data.table::uniqueN(level)
    if (k > 2L) {
      full   <- purrr::keep(split(data.table::copy(.SD), by = "imp"), \(d) nrow(d) == k)
      lambda <- mean(purrr::map_dbl(full, \(d) {
        w <- 1 / d$variance
        sum((1 - w / sum(w))^2 / (d$n_j - 1))
      }))
      nm  <- paste0("l", seq_len(k))
      wald <- mitml::testConstraints(
        qhat        = purrr::map(full, \(d) stats::setNames(d$estimate, nm)),
        uhat        = purrr::map(full, \(d) diag(d$variance)),
        constraints = paste(nm[-1], "-", nm[1]),
        method      = "D1",
        df.com      = (k^2 - 1) / (3 * lambda))$test
      f   <- wald[1, "F.value"] / (1 + 2 * (k - 2) / (k^2 - 1) * lambda)
      df2 <- wald[1, "df2"]
      .(comparison = "Any difference", test = "Welch ANOVA",
        effect = NA_real_, ll = NA_real_, ul = NA_real_,
        statistic = f, df1 = k - 1, df2 = df2,
        p = stats::pf(f, k - 1, df2, lower.tail = FALSE))
    }
  }, by = .(modifier, estimand)]
}

# cate_one: the list of estimate_cate() results, one per imputation.
level_tests <- function(cate_one, p_adjust = "BH") {
  x <- data.table::rbindlist(purrr::map(cate_one, \(r) merge(
    r$gate[type == "ate"], unique(r$diag[, .(modifier, level, n_j)]),
    by = c("modifier", "level"), sort = FALSE)))
  # fill: anova_tests() is empty when every modifier has two levels
  data.table::rbindlist(list(anova_tests(x), pair_tests(x)), fill = TRUE)[
    , p_adj := stats::p.adjust(p, method = p_adjust)][]
}
