aligned.labels <- function(x, ids, what) {
  if (length(x) != length(ids) || anyNA(x))
    stop(what, " must have one nonmissing value per sample", call. = FALSE)
  if (!is.null(names(x))) {
    if (anyDuplicated(names(x)) || !setequal(names(x), ids))
      stop(what, " names must match sample IDs", call. = FALSE)
    x <- x[match(ids, names(x))]
  }
  unname(x)
}

required.packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing))
    stop("Missing required package(s): ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

normalization.check <- function(methods, assay, data) {
  allowed <- if (assay == "counts")
    c("non", "TC", "UQ", "med", "TMM", "TMM.frozen", "DESeq", "QN", "QN.frozen") else
    c("non", "qn", "mn", if (assay == "log_expression") "vsn")
  if (!length(methods) || anyNA(methods) || anyDuplicated(methods) || any(!methods %in%
    allowed)) {
    stop("Incompatible normalization for assay '", assay, "'. Allowed: ", paste(allowed,
      collapse = ", "), call. = FALSE)
  }
  if ("DESeq" %in% methods && any(data[is.finite(data)] != round(data[is.finite(data)])))
    stop("DESeq requires integer counts; processed abundances must not be rounded", call. = FALSE)
  if ("vsn" %in% methods && nrow(data) < 42L)
    stop("The original VSN protocol requires at least 42 features", call. = FALSE)
  packages <- character()
  if (any(methods %in% c("TC", "UQ", "med", "TMM", "TMM.frozen")))
    packages <- c(packages, "edgeR")
  if ("DESeq" %in% methods)
    packages <- c(packages, "DESeq2")
  if (any(methods %in% c("QN", "QN.frozen", "qn")))
    packages <- c(packages, "preprocessCore")
  if ("vsn" %in% methods)
    packages <- c(packages, "vsn")
  required.packages(packages)
}

#' Align expression, outcome and source information
#'
#' @param data Numeric matrix, features in rows and samples in columns.
#' @param class Binary outcome vector. Named vectors are aligned to matrix columns.
#' @param batch Source labels, supplied in column order or named by sample ID.
#'   Use [ssv_batch()] to select a metadata variable or cluster chosen controls.
#' @param assay Input scale: `log_expression`, `counts`, or `continuous`.
#' @param sample_ids Unique sample IDs. Defaults to matrix column names.
#' @param allow_missing Allow nonfinite expression for later training-median imputation.
#' @return An `ssv_data` list with aligned matrix, class, batch and assay.
#' @export
#' @examples
#' set.seed(12)
#' x <- matrix(rnorm(20 * 80), 20, 80,
#'             dimnames = list(paste0('g', 1:20), paste0('s', 1:80)))
#' d <- ssv_data(x, rep(c('control', 'case'), 40), rep(c('A', 'B'), each = 40))
ssv_data <- function(data, class, batch, assay = c("log_expression", "counts", "continuous"),
  sample_ids = colnames(data), allow_missing = FALSE) {
  assay <- match.arg(assay)
  data <- as.matrix(data)
  if (!is.numeric(data) || nrow(data) < 2L || ncol(data) < 2L)
    stop("data must be a numeric feature-by-sample matrix", call. = FALSE)
  if (is.null(sample_ids) || length(sample_ids) != ncol(data) || anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
    anyDuplicated(sample_ids))
    stop("Supply unique, nonmissing sample IDs", call. = FALSE)
  sample_ids <- as.character(sample_ids)
  if (!is.null(colnames(data)) && !identical(colnames(data), sample_ids))
    stop("sample_ids must match matrix column order", call. = FALSE)
  colnames(data) <- sample_ids
  if (is.null(rownames(data)))
    rownames(data) <- paste0("feature_", seq_len(nrow(data)))
  if (anyNA(rownames(data)) || any(!nzchar(rownames(data))) || anyDuplicated(rownames(data)))
    stop("Feature IDs must be unique and nonmissing", call. = FALSE)
  if (!isTRUE(allow_missing) && any(!is.finite(data)))
    stop("Expression contains missing/nonfinite values; request training-median imputation explicitly",
      call. = FALSE)
  if (assay == "counts" && any(data[is.finite(data)] < 0))
    stop("Counts must be nonnegative", call. = FALSE)
  class <- droplevels(factor(aligned.labels(class, sample_ids, "class")))
  if (nlevels(class) != 2L || any(!nzchar(as.character(class))))
    stop("class must contain exactly two nonempty observed levels", call. = FALSE)
  batch_info <- attr(batch, "batch_info", exact = TRUE)
  batch <- as.character(aligned.labels(batch, sample_ids, "batch"))
  if (any(!nzchar(batch)) || length(unique(batch)) < 2L)
    stop("Supply at least two nonempty source labels", call. = FALSE)
  structure(list(data = data, class = class, batch = batch, assay = assay, sample_ids = sample_ids,
    batch_info = batch_info),
    class = "ssv_data")
}

#' Generate SSV training/test partitions
#'
#' @param data An object returned by [ssv_data()].
#' @param n Number of repetitions.
#' @param split_combination Requested source fractions, from 50 through 100.
#' @param batch_time Use an explicitly specified first source group.
#' @param early_batch_id Source labels assigned to the first group when `batch_time=TRUE`.
#' @param batch_balance Subsample the larger source group to the smaller size.
#' @param repeat_ids Unique positive repetition IDs; seed is `repeat_id + 2024`.
#' @details Training uses `floor(n1*p/100)` and `floor(n2*(100-p)/100)`
#'   observations from the two groups; testing is the complement. Class sizes
#'   are not balanced. Without explicit groups, distinct source labels are
#'   partitioned into ceiling(K/2) and floor(K/2) groups each repeat.
#'
#'   Plans are generated before fitting. In [ml_sum()], automatic partitions also
#'   depend on the RNG state left by model fitting. Supply these plans to compare
#'   methods on the same samples.
#' @return A named list of integer `train`/`test` indices and source assignments.
#' @export
ssv_splits <- function(data, n = 20, split_combination = c(50, 70, 80, 90, 100), batch_time = FALSE,
  early_batch_id = NULL, batch_balance = FALSE, repeat_ids = seq_len(n)) {
  if (!inherits(data, "ssv_data"))
    stop("data must be an ssv_data object", call. = FALSE)
  if (length(n) != 1L || !is.finite(n) || n < 1 || n != as.integer(n) || length(repeat_ids) !=
    n || anyNA(repeat_ids) || any(repeat_ids < 1 | repeat_ids != as.integer(repeat_ids)) ||
    anyDuplicated(repeat_ids))
    stop("Invalid repetition count or IDs", call. = FALSE)
  if (!length(split_combination) || any(!is.finite(split_combination)) || anyDuplicated(split_combination) ||
    any(split_combination < 50 | split_combination > 100))
    stop("Source fractions must be unique values from 50 through 100", call. = FALSE)
  batch <- data$batch
  if (batch_time && (!length(early_batch_id) || !all(early_batch_id %in% batch) || !any(batch %in%
    early_batch_id) || all(batch %in% early_batch_id)))
    stop("early_batch_id must select a nonempty proper subset of source labels", call. = FALSE)
  take <- function(x, n) if (n > 0L)
    x[sample.int(length(x), n)] else
    integer()
  plans <- list()
  for (k in repeat_ids) {
    set.seed(k + 2024L)
    groups <- if (batch_time)
      early_batch_id else
      utils::head(sample(unique(batch)), ceiling(length(unique(batch))/2))
    batch1 <- which(batch %in% groups)
    batch2 <- which(!batch %in% groups)
    for (p in split_combination) {
      a <- batch1
      b <- batch2
      if (batch_balance) {
        difference <- abs(length(a) - length(b))
        if (difference > 0L) {
          if (length(a) > length(b))
            a <- a[-sample.int(length(a), difference)] else
            b <- b[-sample.int(length(b), difference)]
        }
      }
      tr2 <- take(b, floor(length(b) * (100 - p)/100))
      tr1 <- take(a, floor(length(a) * p/100))
      tr <- sort(c(tr2, tr1))
      te <- sort(setdiff(c(a, b), tr))
      if (any(table(data$class[tr]) < 5L) || any(table(data$class[te]) < 1L))
        stop("Infeasible split ", p, " in repeat ", k, ": need five training and one test observation per class",
          call. = FALSE)
      plans[[paste(k, p, sep = "__")]] <- list(train = tr, test = te, group1 = groups,
        group2 = setdiff(unique(batch), groups), repeat_id = k, split = p, seed = k +
          2024L)
    }
  }
  structure(plans, class = c("ssv_splits", "list"), sample_ids = data$sample_ids)
}

#' Normalize training and test expression
#'
#' @param train,test Numeric matrices with the same features in the same order.
#' @param method Normalization name. `QN` and `qn` use different test references.
#' @param assay Actual input scale, as in [ssv_data()].
#' @param tie_method Quantile mapping for ties: `average`, or `legacy` to use
#'   fractional ranks as indices as in the earlier SSV script.
#' @param tmm_reference Use edgeR's automatic reference or the first sample.
#' @details Count `QN`, TMM and DESeq estimate separate training/test-pool factors.
#'   `TMM.frozen` fixes a training anchor but still recenters over the test pool.
#'   Continuous `qn` and count `QN.frozen` map to a training quantile target;
#'   `mn` uses an additive training median reference. `vsn` follows the original
#'   `2^x`, training-reference fit and log2 output conversion.
#' @return A list containing normalized `train`, `test`, method and protocol.
#' @export
ssv_normalize <- function(train, test, method = "non", assay = c("log_expression", "counts",
  "continuous"), tie_method = c("average", "legacy"), tmm_reference = c("auto", "first")) {
  assay <- match.arg(assay)
  tie_method <- match.arg(tie_method)
  tmm_reference <- match.arg(tmm_reference)
  if (length(method) != 1L || is.na(method))
    stop("Choose one normalization method", call. = FALSE)
  train <- as.matrix(train)
  test <- as.matrix(test)
  if (!is.numeric(train) || !is.numeric(test) || nrow(train) < 2L || ncol(train) < 1L ||
    ncol(test) < 1L || nrow(train) != nrow(test) || !identical(rownames(train), rownames(test)) ||
    any(!is.finite(train)) || any(!is.finite(test)))
    stop("Normalization requires finite, feature-aligned train/test matrices", call. = FALSE)
  if (assay == "counts" && (any(train < 0) || any(test < 0)))
    stop("Counts must be nonnegative", call. = FALSE)
  normalization.check(method, assay, cbind(train, test))
  if (assay == "counts" && method %in% c("TC", "UQ", "med", "TMM", "TMM.frozen", "DESeq") &&
    (any(colSums(train) == 0) || any(colSums(test) == 0)))
    stop("Count scaling requires nonzero library sums", call. = FALSE)
  a <- train
  b <- test
  if (method %in% c("qn", "mn", "vsn")) {
    x <- cbind(train, test)
    tr <- seq_len(ncol(train))
    te <- ncol(train) + seq_len(ncol(test))
    if (method == "qn") {
      z <- quant.norm(x, tr, te, tie_method = tie_method)
      a <- z$train.qn
      b <- z$test.fqn
    }
    if (method == "mn") {
      z <- med.norm(x, tr, te)
      a <- z$train.mn
      b <- z$test.fmn
    }
    if (method == "vsn") {
      z <- vs.norm(x, tr, te)
      a <- z$train.vsn
      b <- z$test.fvsn
    }
  } else if (method != "non") {
    object <- create_precision.classification(train, test, rep(0, ncol(train)), rep(0,
      ncol(test)))
    fun <- get(paste0("harmon.", method), mode = "function")
    if (method %in% c("TMM", "TMM.frozen"))
      object <- fun(object, reference = tmm_reference) else if (method == "QN.frozen")
      object <- fun(object, tie_method = tie_method) else
      object <- fun(object)
    a <- object@harmon.train.data[[method]]$dat.harmonized
    b <- object@harmon.test.data[[method]]$dat.harmonized
  }
  dimnames(a) <- dimnames(train)
  dimnames(b) <- dimnames(test)
  if (any(!is.finite(a)) || any(!is.finite(b)))
    stop("Normalization produced nonfinite values", call. = FALSE)
  protocol <- if (method %in% c("TMM", "TMM.frozen", "DESeq", "QN"))
    "test-pool dependent" else if (method %in% c("qn", "QN.frozen", "mn", "vsn"))
    "training reference" else "samplewise / unchanged"
  list(train = a, test = b, method = method, protocol = protocol)
}

#' Run repeated SSV experiments
#'
#' @inheritParams ssv_data
#' @inheritParams ssv_splits
#' @inheritParams ssv_normalize
#' @param ml Classifiers: `knn`, `lasso`, `svm`, `pam`, `rf`, `xgb`.
#' @param data_type_rnaseq Historical count-branch flag. Prefer explicit `assay`.
#' @param file Optional prefix for the original per-classifier tab-separated files.
#'   No files are written when `NULL`.
#' @param norm_custom Historical alias for `normalization_methods`.
#' @param normalization_methods Methods to run; defaults to those available for the assay.
#' @param result_name_suffix Optional suffix for legacy output filenames.
#' @param predefined_splits Named train/test plans from [ssv_splits()] or an
#'   equivalent list keyed by `repeat__fraction`.
#' @param predefined_features Optional named feature-ID lists using the same keys.
#' @param top_n_features Select this many features by training mean `log2(x+1)`.
#' @param drop_training_zero_variance Remove predictors constant in training after normalization.
#' @param impute_training_median Replace nonfinite values using training medians;
#'   discard predictors with no finite training value.
#' @param collect_predictions Save sample-level predictions and positive-class scores.
#'   The second factor level is the positive class; `class_levels` records the order.
#' @param knn_repeats,knn_tune_length Repeated CV count and caret grid length.
#'   Defaults are 3 and 9, giving k=5,7,...,21 in caret 7.0-1.
#' @param threads Threads per RF/XGBoost fit. Default 1; caret parallelism is disabled.
#' @param error_action Stop on a model failure, or record it and continue.
#' @details Without predefined plans, later splits depend on the RNG state left
#'   by model fitting. Normalization and feature selection precede inner model
#'   tuning; they are not refitted within every CV fold. Treatment of test samples
#'   is described in [ssv_normalize()].
#'   See `validation/CHANGES.txt` for corrections to the earlier scripts.
#' @return An `ssv_result` list containing error arrays, split assignments,
#'   optional predictions, feature/preprocessing records, failures and settings.
#' @export
ml_sum <- function(n = 20, data, class = NULL, batch = NULL, batch_time = FALSE, early_batch_id = NULL,
  batch_balance = FALSE, ml = c("knn", "lasso", "svm", "pam", "rf", "xgb"), split_combination = c(50,
    70, 80, 90, 100), data_type_rnaseq = NULL, file = NULL, norm_custom = NULL, normalization_methods = NULL,
  result_name_suffix = NULL, predefined_splits = NULL, predefined_features = NULL, top_n_features = NULL,
  drop_training_zero_variance = FALSE, impute_training_median = FALSE, repeat_ids = NULL,
  collect_predictions = FALSE, sample_ids = if (inherits(data, "ssv_data")) data$sample_ids else colnames(data),
  assay = NULL, tie_method = c("average", "legacy"), tmm_reference = c("auto", "first"),
  knn_repeats = 3L, knn_tune_length = 9L, threads = 1L, error_action = c("stop", "record")) {
  tie_method <- match.arg(tie_method)
  tmm_reference <- match.arg(tmm_reference)
  error_action <- match.arg(error_action)
  if (inherits(data, "ssv_data")) {
    if (!is.null(class) || !is.null(batch))
      stop("Supply class and batch in the ssv_data object", call. = FALSE)
    if (!is.null(assay) && assay != data$assay)
      stop("assay disagrees with ssv_data", call. = FALSE)
    d <- ssv_data(data$data, data$class, data$batch, data$assay, sample_ids, impute_training_median)
    d$batch_info <- data$batch_info
  } else {
    if (is.null(assay))
      assay <- if (isTRUE(data_type_rnaseq))
        "counts" else "log_expression"
    d <- ssv_data(data, class, batch, assay, sample_ids, impute_training_median)
  }
  if (!is.null(data_type_rnaseq) && isTRUE(data_type_rnaseq) != (d$assay == "counts"))
    stop("data_type_rnaseq disagrees with assay", call. = FALSE)
  for (v in list(knn_repeats, knn_tune_length, threads))
    if (length(v) != 1L || !is.finite(v) || v < 1 || v != as.integer(v))
      stop("CV/grid/thread settings must be positive integers", call. = FALSE)
  if (!is.null(top_n_features) && (length(top_n_features) != 1L || !is.finite(top_n_features) ||
    top_n_features != as.integer(top_n_features)))
    stop("top_n_features must be an integer", call. = FALSE)
  norms <- if (!is.null(normalization_methods))
    normalization_methods else if (!is.null(norm_custom))
    norm_custom else if (d$assay == "counts")
    c("non", "TC", "UQ", "med", "TMM", "TMM.frozen", "DESeq", "QN", "QN.frozen") else
    c("non", "qn", "mn", if (d$assay == "log_expression") "vsn")
  normalization.check(norms, d$assay, d$data)
  packages <- c(knn = "caret", lasso = "glmnet", svm = "e1071", pam = "pamr", rf = "ranger",
    xgb = "xgboost")
  if (!length(ml) || anyNA(ml) || anyDuplicated(ml) || any(!ml %in% names(packages)))
    stop("Unknown or duplicated classifier", call. = FALSE)
  required.packages(unique(c(unname(packages[ml]), if ("rf" %in% ml) "caret")))
  if (!is.null(predefined_splits) && !is.null(attr(predefined_splits, "sample_ids")) &&
    !identical(attr(predefined_splits, "sample_ids"), d$sample_ids))
    stop("Saved split sample IDs do not match current matrix column order", call. = FALSE)
  levels_original <- levels(d$class)
  internal_class <- factor(as.integer(d$class) - 1L, levels = 0:1)
  result <- ml_sum.core(n = n, data = d$data, class = internal_class, batch = d$batch,
    batch_time = batch_time, early_batch_id = early_batch_id, batch_balance = batch_balance,
    ml = ml, split_combination = split_combination, data_type_rnaseq = d$assay == "counts",
    file = file, normalization_methods = norms, result_name_suffix = result_name_suffix,
    predefined_splits = predefined_splits, predefined_features = predefined_features,
    top_n_features = top_n_features, drop_training_zero_variance = drop_training_zero_variance,
    impute_training_median = impute_training_median, repeat_ids = repeat_ids, collect_predictions = collect_predictions,
    sample_ids = d$sample_ids, tie_method = tie_method, tmm_reference = tmm_reference,
    knn_repeats = knn_repeats, knn_tune_length = knn_tune_length, threads = threads,
    error_action = error_action)
  decode <- function(x) levels_original[as.integer(as.character(x)) + 1L]
  result$splits$class <- decode(result$splits$class)
  if (nrow(result$predictions)) {
    result$predictions$observed <- decode(result$predictions$observed)
    result$predictions$predicted <- decode(result$predictions$predicted)
  }
  result$class_levels <- levels_original
  result$settings <- list(assay = d$assay, ml = ml, normalization_methods = norms, split_combination = split_combination,
    repeat_ids = if (is.null(repeat_ids)) seq_len(n) else repeat_ids, batch_balance = batch_balance,
    batch_time = batch_time, early_batch_id = early_batch_id, tie_method = tie_method,
    tmm_reference = tmm_reference, knn_repeats = knn_repeats, knn_tune_length = knn_tune_length,
    threads = threads, splitting = if (is.null(predefined_splits)) "original RNG-coupled sampler" else "supplied saved partitions",
    package_version = as.character(utils::packageVersion("SSV")), batch_definition = d$batch_info)
  class(result) <- "ssv_result"
  result
}

#' Extract per-run errors or repeated-run summaries
#' @param object Result returned by [ml_sum()].
#' @param summarize Return means, medians, SDs and completed/failed counts.
#' @param folded Return `min(error,1-error)` rather than raw misclassification error.
#' @return A data frame. Errors are proportions, not percentage points.
#' @export
ssv_results <- function(object, summarize = FALSE, folded = FALSE) {
  if (!inherits(object, "ssv_result"))
    stop("object must be an ssv_result", call. = FALSE)
  rows <- lapply(names(object$result_arrays), function(m) {
    z <- as.data.frame.table(object$result_arrays[[m]], responseName = "error", stringsAsFactors = FALSE)
    names(z)[1:3] <- c("split", "normalization", "repeat_id")
    z$split <- as.numeric(z$split)
    z$repeat_id <- as.integer(z$repeat_id)
    z$model <- m
    z
  })
  ans <- do.call(rbind, rows)
  rownames(ans) <- NULL
  ans$raw_error <- ans$error
  ans$folded_error <- pmin(ans$error, 1 - ans$error)
  if (folded)
    ans$error <- ans$folded_error
  ans$status <- ifelse(is.finite(ans$error), "complete", "failed")
  ans$reason <- ""
  ans$balanced_error <- NA_real_
  key <- function(x) paste(x$repeat_id, x$split, x$normalization, x$model, sep = "__")
  if (nrow(object$failures)) {
    i <- match(key(ans), key(object$failures))
    ans$reason[!is.na(i)] <- object$failures$reason[i[!is.na(i)]]
  }
  if (nrow(object$predictions)) {
    groups <- split(object$predictions, key(object$predictions))
    ber <- vapply(groups, function(z) mean(vapply(object$class_levels, function(cl) mean(z$predicted[z$observed ==
      cl] != cl), numeric(1))), numeric(1))
    ans$balanced_error <- unname(ber[key(ans)])
  }
  if (!summarize)
    return(ans)
  groups <- split(ans, interaction(ans$model, ans$normalization, ans$split, drop = TRUE))
  out <- lapply(groups, function(z) {
    e <- z$error[is.finite(z$error)]
    data.frame(model = z$model[1], normalization = z$normalization[1], split = z$split[1],
      n = nrow(z), n_complete = length(e), n_failed = sum(!is.finite(z$error)), mean_error = if (length(e))
        mean(e) else NA_real_, median_error = if (length(e))
        stats::median(e) else NA_real_, sd_error = if (length(e) > 1L)
        stats::sd(e) else NA_real_, mean_balanced_error = if (any(is.finite(z$balanced_error)))
        mean(z$balanced_error, na.rm = TRUE) else NA_real_)
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans[order(ans$model, ans$normalization, ans$split), ]
}

#' Plot SSV error curves
#' @inheritParams ssv_results
#' @return A ggplot object. Vertical bars show one SD across repeated splits.
#' @export
result_plot2 <- function(object, folded = FALSE) {
  required.packages("ggplot2")
  z <- ssv_results(object, summarize = TRUE, folded = folded)
  z$mean_error <- 100 * z$mean_error
  z$sd_error <- 100 * z$sd_error
  z$lower <- pmax(0, z$mean_error - z$sd_error)
  z$upper <- pmin(if (folded)
    50 else 100, z$mean_error + z$sd_error)
  split <- mean_error <- model <- lower <- upper <- normalization <- NULL
  ggplot2::ggplot(z, ggplot2::aes(split, mean_error, colour = model, group = model)) +
    ggplot2::geom_line() + ggplot2::geom_point() + ggplot2::geom_errorbar(ggplot2::aes(ymin = lower,
    ymax = upper), width = 0.6, na.rm = TRUE) + ggplot2::facet_wrap(ggplot2::vars(normalization)) +
    ggplot2::theme_bw() + ggplot2::labs(x = "Source fraction p (%)", y = if (folded)
    "Folded error (%)" else "Misclassification error (%)", colour = "Classifier")
}
