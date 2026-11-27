test_that("IDs align named labels and reject ambiguous input", {
  d <- small_data()
  y <- stats::setNames(d$class, d$sample_ids)
  b <- stats::setNames(d$batch, d$sample_ids)
  z <- ssv_data(d$data, rev(y), rev(b))
  expect_identical(z$class, d$class)
  expect_identical(z$batch, d$batch)
  bad <- d$data; colnames(bad)[2] <- colnames(bad)[1]
  expect_error(ssv_data(bad, d$class, d$batch), "unique")
  expect_error(ssv_data(unname(d$data), d$class, d$batch), "sample IDs")
  expect_error(ssv_data(d$data, rep("one", 100), d$batch), "two")
  names(y)[1] <- "unknown"
  expect_error(ssv_data(d$data, y, d$batch), "match")
  bad <- d$data; bad[1,1] <- NA
  expect_error(ssv_data(bad, d$class, d$batch), "nonfinite")
  expect_s3_class(ssv_data(bad, d$class, d$batch, allow_missing=TRUE), "ssv_data")
})

test_that("equal and unequal source sizes retain valid complement splits", {
  d <- small_data()
  p <- ssv_splits(d, n=2, batch_time=TRUE, early_batch_id="early", batch_balance=TRUE)
  expect_length(p, 10)
  expect_identical(p, ssv_splits(d, n=2, batch_time=TRUE, early_batch_id="early", batch_balance=TRUE))
  for (s in p) {
    expect_length(intersect(s$train, s$test), 0)
    expect_equal(length(s$train)+length(s$test), 100)
  }
  expect_equal(length(p[['1__100']]$train), 50)
  expect_true(all(d$batch[p[['1__100']]$train] == "early"))
  expect_true(all(d$batch[p[['1__100']]$test] == "late"))
  d$batch[41:50] <- "late"
  balanced <- ssv_splits(d,n=1,batch_time=TRUE,early_batch_id="early",batch_balance=TRUE)
  expect_equal(length(balanced[['1__100']]$train),40)
  unbalanced <- ssv_splits(d,n=1,batch_time=TRUE,early_batch_id="early",batch_balance=FALSE)
  expect_equal(length(unbalanced[['1__50']]$train),50)
  expect_equal(length(unbalanced[['1__100']]$train),40)
  expect_error(ssv_splits(d,n=1,split_combination=101),"50 through 100")
  expect_error(ssv_splits(d,n=1,batch_time=TRUE,early_batch_id=c('early','late')),"proper subset")
  d$class <- factor(ifelse(d$batch=='early','case','control'))
  expect_error(ssv_splits(d,n=1,batch_time=TRUE,early_batch_id='early'),"Infeasible")
})

test_that("class imbalance is not silently balanced", {
  d <- small_data(); d$class <- factor(rep(c(rep('control',40),rep('case',10)),2))
  p <- ssv_splits(d,n=1,split_combination=100,batch_time=TRUE,early_batch_id='early')[[1]]
  expect_equal(as.integer(table(d$class[p$train])),c(10,40))
})
