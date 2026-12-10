

dt<-make_microdata(n=50)



test_that("build_individual_keys returns the perturbed table with a additional coloms at the end", {

  set.seed(1546654)
  dt_key<- suppressMessages(build_individual_keys(dt))

  expect_s3_class(dt_key,"data.table")
  expect_equal(nrow(dt_key), nrow(dt))
  expect_equal(ncol(dt_key),ncol(dt)+1)
  expect_equal(as.data.frame(dt_key[,1:5]), as.data.frame(dt))
  expect_identical(sapply(dt_key[, 1:5, with = FALSE], class), sapply(dt, class))

})


test_that("build_individual_keys give a column name as define by name and rkey is the default",{
  dt_key<- suppressMessages(build_individual_keys(dt))
  dt_key_rename<- suppressMessages(build_individual_keys(dt,name = "toto"))

  expect_true("rkey"%in% names(dt_key))
  expect_true("toto"%in% names(dt_key_rename))


})



test_that("build_individual_keys do not modify orinal data",
{
  dt <- data.table::as.data.table(make_microdata(n = 50))
  avant <- data.table::copy(dt)

  set.seed(1546654)

  dt_key <- build_individual_keys(dt)

  expect_equal(dt, avant)
  expect_false("rkey" %in% names(dt))
})

test_that("keys ar either on (O,1) either interger", {

  dt_key<- suppressMessages(build_individual_keys(make_microdata(n=10000)))

  expect_true(all(dt_key[,rkey]>0)&all(dt_key[,rkey]<1))

  dt_key<- suppressMessages(build_individual_keys(make_microdata(n=10000), int_key = T))
  expect_all_true(dt_key[,rkey]%%1==0)

  # expect_named(res, c("tab", "risque", "utilite", "ptab"))
  # expect_s3_class(res$tab, "tbl_df")
  # expect_null(res$risque)
  # expect_s4_class(res$ptab, "ptable")
  # expect_setequal(names(res$tab), c(cat_vars_test, "nb_obs", "nb_obs_ckm"))
  #
})
all(dt_key$rkey * 2^32 == floor(dt_key$rkey * 2^32))





