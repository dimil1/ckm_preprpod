cat_vars_test <- c("SEXE", "AGE", "DEP")

ckm_table <- function(freq_empiriq = FALSE) {
  tabulate_cnt_micro_data(make_keyed_microdata(), cat_vars = cat_vars_test, freq_empiriq = freq_empiriq)
}

# Joins the perturbed table back to the input table to recover the cell keys.
with_keys <- function(tab, res_tab) {
  dplyr::inner_join(tab, res_tab, by = c(cat_vars_test, "nb_obs"))
}

test_that("apply_ckm returns the perturbed table, utility measures and the ptable", {
  tab <- ckm_table()
  res <- suppressMessages(apply_ckm(tab, D = 5, V = 3))

  expect_named(res, c("tab", "risque", "utilite", "ptab"))
  expect_s3_class(res$tab, "tbl_df")
  expect_null(res$risque)
  expect_s4_class(res$ptab, "ptable")
  expect_setequal(names(res$tab), c(cat_vars_test, "nb_obs", "nb_obs_ckm"))
  expect_equal(nrow(res$tab), nrow(tab))
})

test_that("each cell is perturbed according to its cell key and the transition matrix", {
  tab <- ckm_table()

  for (js in c(0, 2)) {
    res <- suppressMessages(apply_ckm(tab, D = 5, V = 3, js = js))
    merged <- with_keys(tab, res$tab)
    expected <- mapply(ckm_lookup, merged$nb_obs, merged$ckey, MoreArgs = list(ptab = res$ptab))

    expect_equal(nrow(merged), nrow(tab), info = paste("js =", js))
    expect_equal(merged$nb_obs_ckm, expected, info = paste("js =", js))
  }
})

test_that("counts above the last row of the matrix are perturbed with that row", {
  tab <- ckm_table()
  res <- suppressMessages(apply_ckm(tab, D = 5, V = 3))
  merged <- with_keys(tab, res$tab)
  large <- merged[merged$nb_obs > 5, ]

  expect_gt(nrow(large), 0)
  expected <- mapply(ckm_lookup, large$nb_obs, large$ckey, MoreArgs = list(ptab = res$ptab))
  expect_equal(large$nb_obs_ckm, expected)
})

test_that("perturbation respects D and js and never produces negative counts", {
  res <- suppressMessages(apply_ckm(ckm_table(), D = 30, V = 20, js = 2))
  deviation <- res$tab$nb_obs_ckm - res$tab$nb_obs

  expect_true(all(abs(deviation) <= 50))
  expect_true(all(res$tab$nb_obs_ckm >= 0))
  expect_false(any(res$tab$nb_obs_ckm %in% 1:2))
  expect_true(any(deviation != 0))
})

test_that("apply_ckm is deterministic: the same keys give the same perturbation", {
  tab <- ckm_table()

  expect_identical(suppressMessages(apply_ckm(tab, D = 5, V = 3)$tab),
                   suppressMessages(apply_ckm(tab, D = 5, V = 3)$tab))
})

test_that("a cell shared by two tables receives the same perturbation in both", {
  keys <- make_keyed_microdata()
  detailed <- suppressMessages(apply_ckm(tabulate_cnt_micro_data(keys, cat_vars = c("SEXE", "AGE")), D = 5, V = 3)$tab)
  margin <- suppressMessages(apply_ckm(tabulate_cnt_micro_data(keys, cat_vars = "SEXE"), D = 5, V = 3)$tab)

  merged <- dplyr::inner_join(
    detailed[detailed$AGE == "Total", c("SEXE", "nb_obs", "nb_obs_ckm")],
    margin,
    by = "SEXE",
    suffix = c("_detailed", "_margin")
  )
  expect_equal(nrow(merged), 3)
  expect_equal(merged$nb_obs_detailed, merged$nb_obs_margin)
  expect_equal(merged$nb_obs_ckm_detailed, merged$nb_obs_ckm_margin)
})

test_that("utility measures are computed on the perturbed table", {
  res <- suppressMessages(apply_ckm(ckm_table(), D = 5, V = 3))
  o <- res$tab$nb_obs
  p <- res$tab$nb_obs_ckm

  expect_named(res$utilite, c("MAD", "RMAD", "HD"))
  expect_equal(res$utilite$MAD, mean(abs(p - o)))
  expect_equal(res$utilite$RMAD, mean(abs(p - o) / o) * 100)
  expect_equal(res$utilite$HD, distance_hellinger(o, p))
})

test_that("empty cells stay at zero and are left out of the utility measures", {
  tab <- tibble::tibble(
    A = c("a", "b", "c", "d"),
    nb_obs = c(0L, 0L, 3L, 12L),
    ckey = c(0.01, 0.99, 0.5, 0.25)
  )
  res <- suppressMessages(apply_ckm(tab, D = 3, V = 1))
  non_empty <- res$tab[res$tab$nb_obs > 0, ]

  expect_equal(res$tab$nb_obs_ckm[res$tab$nb_obs == 0], c(0, 0))
  expect_equal(res$utilite$MAD, mean(abs(non_empty$nb_obs_ckm - non_empty$nb_obs)))
})

test_that("risk measures are computed when frequencies, I and J are provided", {
  tab_f <- ckm_table(freq_empiriq = TRUE)
  res <- suppressMessages(apply_ckm(tab_f, D = 5, V = 3, js = 2, I = 1:4, J = 3))

  expect_s3_class(res$risque, "data.frame")
  expect_equal(res$risque, assess_risk(res$ptab, tab_f$freq, I = 1:4, J = 3))
  expect_equal(res$tab, suppressMessages(apply_ckm(tab_f$tab, D = 5, V = 3, js = 2)$tab))
  expect_null(suppressMessages(apply_ckm(tab_f, D = 5, V = 3, js = 2)$risque))
})

test_that("cnt_var and ck_var select the count and cell key columns", {
  tab <- ckm_table()
  renamed <- dplyr::rename(tab, effectif = nb_obs, cle = ckey)
  res <- suppressMessages(apply_ckm(renamed, cnt_var = "effectif", ck_var = "cle", D = 5, V = 3))
  ref <- suppressMessages(apply_ckm(tab, D = 5, V = 3))

  expect_setequal(names(res$tab), c(cat_vars_test, "effectif", "effectif_ckm"))
  merged <- dplyr::inner_join(res$tab, ref$tab, by = cat_vars_test)
  expect_equal(merged$effectif_ckm, merged$nb_obs_ckm)
})

test_that("apply_ckm does not modify its input", {
  dt <- data.table::as.data.table(ckm_table())
  before <- data.table::copy(dt)

  suppressMessages(apply_ckm(dt, D = 5, V = 3))

  expect_equal(dt, before)
  expect_null(data.table::key(dt))
})

test_that("a stacked matrix is used when stack is provided", {
  tab <- ckm_table()
  res <- suppressMessages(apply_ckm(tab, D = 5, V = 3, js = 2, stack = list(D = 5, V = 1)))
  stacked <- build_stacked_matrix(D = 5, V = 3, js = 2, D1 = 5, V1 = 1)

  expect_equal(res$ptab@pTable, stacked@pTable)
  merged <- with_keys(tab, res$tab)
  expected <- mapply(ckm_lookup, merged$nb_obs, merged$ckey, MoreArgs = list(ptab = stacked))
  expect_equal(merged$nb_obs_ckm, expected)
})

test_that("stack must provide both D and V", {
  tab <- ckm_table()

  expect_error(apply_ckm(tab, D = 5, V = 3, stack = list(V = 1)), "stack argument")
  expect_error(apply_ckm(tab, D = 5, V = 3, stack = list(D = 5)), "stack argument")
})

test_that("extra arguments are forwarded to the transition matrix", {
  res <- suppressMessages(apply_ckm(ckm_table(), D = 3, V = 1, pstay = 0.5))

  expect_true(all(res$ptab@pParams@pstay == 0.5))
})

test_that("non-numeric extra arguments are forwarded unchanged", {
  res <- suppressMessages(apply_ckm(ckm_table(), D = 5, V = 1, mono = FALSE))

  expect_s4_class(res$ptab, "ptable")
  expect_false(any(res$ptab@pParams@mono))
})

test_that("apply_ckm fails when the transition matrix cannot be built", {
  expect_error(quietly(apply_ckm(ckm_table(), D = 5, V = 1, js = 1)))
})

test_that("apply_ckm validates its inputs", {
  tab <- ckm_table()

  expect_error(apply_ckm(list(a = 1), D = 5, V = 3), "must be a data.frame/tibble or a list")
  expect_error(apply_ckm(tab, cnt_var = "absent", D = 5, V = 3), "count variable .* does not exist")
  expect_error(apply_ckm(dplyr::mutate(tab, nb_obs = as.numeric(nb_obs)), D = 5, V = 3), "must be integer")
  expect_error(apply_ckm(dplyr::mutate(tab, nb_obs = -nb_obs), D = 5, V = 3), "non-negative")
  expect_error(apply_ckm(tab, ck_var = "absent", D = 5, V = 3), "cell key variable .* does not exist")
  expect_error(apply_ckm(dplyr::mutate(tab, ckey = as.character(ckey)), D = 5, V = 3), "must be numeric")
  expect_error(apply_ckm(dplyr::mutate(tab, ckey = ckey + 1), D = 5, V = 3), "between 0 and 1")
})
