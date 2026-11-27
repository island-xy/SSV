test_that("all six classifiers work without project globals", {
  for (p in c('caret','glmnet','pamr','e1071','ranger','xgboost')) skip_if_not_installed(p)
  d <- small_data()
  plans <- ssv_splits(d,n=1,split_combination=c(50,100),batch_time=TRUE,early_batch_id='early')
  z <- suppressMessages(ml_sum(n=1,data=d,split_combination=c(50,100),normalization_methods='non',
    predefined_splits=plans,collect_predictions=TRUE,threads=1))
  r <- ssv_results(z)
  expect_equal(nrow(r),12)
  expect_true(all(r$status=='complete'))
  expect_true(all(r$error>=0 & r$error<=1))
  expect_true(all(r$balanced_error>=0 & r$balanced_error<=1))
  expect_true(all(z$predictions$predicted %in% d$class))
  for (i in seq_len(nrow(r))) {
    pr <- subset(z$predictions,model==r$model[i] & split==r$split[i])
    expect_equal(r$error[i],mean(pr$predicted!=pr$observed))
  }
  d$data <- d$data[,100:1]
  expect_error(ml_sum(n=1,data=d,ml='knn',normalization_methods='non',predefined_splits=plans),'column order')
})

test_that("raw error is not folded, including systematic label reversal", {
  skip_if_not_installed('caret');skip_if_not_installed('ggplot2')
  d <- small_data(n=80,p=8)
  signal <- ifelse(d$class=='case',3,-3)*ifelse(d$batch=='early',1,-1)
  d$data <- sweep(d$data/20,2,signal,'+')
  z <- suppressMessages(ml_sum(n=1,data=d,batch_time=TRUE,early_batch_id='early',batch_balance=TRUE,
    ml='knn',split_combination=100,normalization_methods='non',collect_predictions=TRUE))
  expect_gt(ssv_results(z)$error,.9)
  expect_lt(ssv_results(z,folded=TRUE)$error,.1)
  expect_gt(result_plot2(z)$data$mean_error,90)
  expect_equal(SSV:::tabulate.ext.err.func(rep('case',8),factor(rep(c('case','control'),4))),.5)
})

test_that("missing dependencies and tuning failures are actionable", {
  expect_error(SSV:::required.packages('SSVnonexistentDependencyForTest'),'Missing required package')
  skip_if_not_installed('caret')
  d <- small_data()
  local_mocked_bindings(knn.intcv=function(...)stop('deliberate tuning failure'),.package='SSV')
  expect_error(ml_sum(n=1,data=d,ml='knn',split_combination=50,normalization_methods='non'),'deliberate tuning failure')
  z <- suppressMessages(ml_sum(n=1,data=d,ml='knn',split_combination=50,normalization_methods='non',error_action='record'))
  expect_identical(ssv_results(z)$status,'failed')
  expect_equal(ssv_results(z,summarize=TRUE)$n_complete,0)
  expect_true(is.na(ssv_results(z,summarize=TRUE)$mean_error))
})

test_that("small inner training samples and imputation are checked", {
  skip_if_not_installed('caret');skip_if_not_installed('e1071')
  d <- small_data(n=20,p=8)
  expect_error(ml_sum(n=1,data=d,ml='knn',split_combination=100,normalization_methods='non',batch_time=TRUE,early_batch_id='early'),'KNN grid')
  d <- small_data(); d$data[1,1] <- NA; d$data[2,] <- NA
  z <- suppressMessages(ml_sum(n=1,data=d,ml='svm',split_combination=50,normalization_methods='non',impute_training_median=TRUE))
  expect_true(is.finite(ssv_results(z)$error))
  expect_equal(z$preprocessing_summary$dropped_all_nonfinite_training_n,1)
})
