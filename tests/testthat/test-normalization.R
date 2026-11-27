test_that("training quantile targets are frozen and ties have an explicit legacy mode", {
  skip_if_not_installed('preprocessCore')
  a <- matrix(c(1,2,5,9,2,4,6,10),4,2,dimnames=list(letters[1:4],c('a','b')))
  b <- matrix(c(1,1,7,9,1,3,3,9),4,2,dimnames=list(letters[1:4],c('c','d')))
  fixed <- ssv_normalize(a,b,'qn')
  one <- ssv_normalize(a,b[,1,drop=FALSE],'qn')
  expect_equal(fixed$test[,1],one$test[,1])
  legacy <- ssv_normalize(a,b,'qn',tie_method='legacy')
  target <- sort(legacy$train[,1])
  expect_equal(unname(legacy$test[,1]),unname(target[rank(b[,1])]))
  expect_false(isTRUE(all.equal(fixed$test,legacy$test)))
  expect_identical(dimnames(one$test),dimnames(b[,1,drop=FALSE]))
})

test_that("count normalization and prospective protocols are distinguished", {
  skip_if_not_installed('edgeR')
  d <- small_data(counts=TRUE); a <- d$data[,1:50]; b <- d$data[,51:55]
  z <- ssv_normalize(a,b,'TMM',assay='counts')
  revz <- ssv_normalize(a[,50:1],b[,5:1],'TMM',assay='counts')
  expect_equal(z$train,revz$train[,50:1],tolerance=1e-12)
  expect_equal(z$test,revz$test[,5:1],tolerance=1e-12)
  frozen <- ssv_normalize(a,b,'TMM.frozen',assay='counts')
  one <- ssv_normalize(a,b[,1,drop=FALSE],'TMM.frozen',assay='counts')
  expect_identical(frozen$protocol,'test-pool dependent')
  expect_gt(max(abs(frozen$test[,1]-one$test[,1])),1e-8)
  expect_error(ssv_normalize(a,b,'TMM',assay='continuous'),'Incompatible')
  expect_error(ssv_normalize(a+.1,b,'DESeq',assay='counts'),'integer')
  expect_error(ssv_normalize(a[1:20,],b[1:20,],'vsn'),'42 features')
  b[,1] <- 0
  expect_error(ssv_normalize(a,b,'TMM',assay='counts'),'nonzero library')
})

test_that("normalization preserves sample IDs and requires no test outcomes", {
  skip_if_not_installed('DESeq2')
  d <- small_data(counts=TRUE)
  z <- ssv_normalize(d$data[,1:50],d$data[,51:60],'DESeq',assay='counts')
  expect_identical(colnames(z$test),d$sample_ids[51:60])
  expect_true(all(is.finite(z$test)))
})
