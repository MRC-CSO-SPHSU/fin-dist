# Pool DR-learner results across imputations with Rubin's rules. Mirrors pool_ltmle(),
# which does the pooling; diag is a per-level overlap check, not a pooled estimate.
# A level can be absent from some imputations (imputed sex/race/hiqual can empty a sparse
# level), so each level is pooled over the imputations that have it.
# level_tests compares the levels of each modifier; p_adjust is any p.adjust() method.
pool_cate <- function(cate_one, p_adjust = "BH") {
  if (!is.null(cate_one$gate)) {
    stop("pool_cate() got a single estimate_cate() result, not a list of them -- ",
         "is the upstream target missing pattern = map(ltmle_imp_idx), iteration = \"list\"?",
         call. = FALSE)
  }
  # NA when every value is NA, without min()/max() warnings
  na_safe <- \(f) \(x) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)

  diag <- data.table::rbindlist(purrr::map(cate_one, "diag"))[, .(
    n_j_min          = min(n_j),
    n_j_max          = max(n_j),
    n_follow_min     = min(n_follow),
    pct_follow       = mean(pct_follow),
    min_g            = na_safe(min)(min_g),
    median_g         = na_safe(stats::median)(median_g),
    share_g_at_bound = na_safe(mean)(share_g_at_bound)
  ), by = .(modifier, level, regime)]

  list(
    gate    = pool_ltmle(purrr::map(cate_one, "gate"),
                         by = c("modifier", "level", "estimand", "type")),
    overall = pool_ltmle(purrr::map(cate_one, "overall")),
    diag    = diag,
    level_tests = level_tests(cate_one, p_adjust),
    m       = length(cate_one)
  )
}
