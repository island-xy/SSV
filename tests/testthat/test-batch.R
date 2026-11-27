test_that("metadata groups are aligned by sample ID", {
  d <- small_data()
  md <- data.frame(id = rev(d$sample_ids), site = rev(d$batch), unused = 1)
  b <- ssv_batch(metadata = md, batch_variable = "site", sample_ids = d$sample_ids,
                 sample_id_column = "id")
  expect_identical(as.character(b), d$batch)
  expect_identical(names(b), d$sample_ids)
  z <- ssv_data(d$data, d$class, b)
  expect_identical(z$batch, d$batch)
  expect_identical(z$batch_info$variable, "site")
  expect_identical(ssv_splits(z, n = 1), ssv_splits(d, n = 1))
  rownames(md) <- md$id
  expect_identical(as.character(ssv_batch(metadata = md, batch_variable = "site",
    sample_ids = d$sample_ids)), d$batch)
  md$id[2] <- md$id[1]
  expect_error(ssv_batch(metadata = md, batch_variable = "site", sample_ids = d$sample_ids,
    sample_id_column = "id"), "unique")
  expect_error(ssv_batch(metadata = md, batch_variable = "absent", sample_ids = d$sample_ids),
    "metadata column")
  expect_error(ssv_batch(metadata = md, batch_variable = "site", sample_ids = "unknown"),
    "sample IDs")
})

test_that("chosen controls define reproducible groups without changing the caller RNG", {
  x <- rbind(g1 = c(1, 1.2, 1.4, 8, 8.2, 8.4),
             g2 = c(2, 2.2, 2.4, 9, 9.2, 9.4), constant = rep(1, 6),
             outcome = c(100, 0, 100, 0, 100, 0))
  colnames(x) <- paste0("s", 1:6)
  set.seed(82); before <- .Random.seed
  b <- ssv_batch(x, negative_controls = c("g1", "g2", "constant"), seed = 17)
  expect_identical(.Random.seed, before)
  expect_identical(b, ssv_batch(x, negative_controls = c("g1", "g2", "constant"), seed = 17))
  expect_length(unique(b[1:3]), 1)
  expect_length(unique(b[4:6]), 1)
  expect_false(b[1] == b[4])
  expect_identical(attr(b, "batch_info")$controls_constant, "constant")
  x["outcome", ] <- rev(x["outcome", ])
  expect_identical(b, ssv_batch(x, negative_controls = c("g1", "g2", "constant"), seed = 17))
  h <- ssv_batch(x, negative_controls = c("g1", "g2"), method = "hclust")
  expect_length(unique(h[1:3]), 1)
  expect_length(unique(h[4:6]), 1)
  expect_false(h[1] == h[4])
  expect_error(ssv_batch(x, negative_controls = "missing"), "feature IDs")
  expect_error(ssv_batch(x, negative_controls = "constant"), "constant")
  expect_error(ssv_batch(x, negative_controls = c("g1", "g1")), "unique")
  expect_error(ssv_batch(x, negative_controls = "g1", n_batches = 6), "n_batches")
  expect_error(ssv_batch(x, negative_controls = "g1", seed = NA), "seed")
  expect_error(ssv_batch(x, negative_controls = "g1", batch_variable = "site"), "either")
  x[1, 1] <- NA
  expect_error(ssv_batch(x, negative_controls = "g1"), "finite")
  x[1, 1] <- -1
  expect_error(ssv_batch(x, negative_controls = "g1", transform = "log2"), "nonnegative")
})
