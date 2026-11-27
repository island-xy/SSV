# SSV experiment loop.

ml_sum.core <- function(n = 20, data, class, batch, batch_time = FALSE, early_batch_id, batch_balance = FALSE, ml, split_combination, data_type_rnaseq = FALSE, file, norm_custom = NULL, normalization_methods = NULL, result_name_suffix = NULL, predefined_splits = NULL, predefined_features = NULL, top_n_features = NULL, drop_training_zero_variance = FALSE, impute_training_median = FALSE, repeat_ids = NULL, collect_predictions = FALSE, sample_ids = colnames(data), tie_method = "average", tmm_reference = "auto", knn_repeats = 3L, knn_tune_length = 9L, threads = 1L, error_action = "stop") {
    data <- as.matrix(data)
    class <- droplevels(factor(unlist(class)))
    batch <- as.character(batch)
    stopifnot(is.numeric(data), nrow(data) >= 2L, all(is.finite(data)) || impute_training_median,
              length(class) == ncol(data), !anyNA(class), nlevels(class) == 2L,
              length(batch) == ncol(data), !anyNA(batch), all(nzchar(batch)),
              length(unique(batch)) >= 2L, length(n) == 1L, n >= 1L, n == as.integer(n),
              length(ml) > 0L, !anyDuplicated(ml),
              all(ml %in% c("knn", "lasso", "svm", "pam", "rf", "xgb")),
              length(split_combination) > 0L, !anyDuplicated(split_combination),
              all(is.finite(split_combination)),
              all(split_combination >= 50 & split_combination <= 100))
    if (batch_time && (missing(early_batch_id) ||
        !any(batch %in% early_batch_id) || all(batch %in% early_batch_id))) {
        stop("early_batch_id must select a nonempty proper subset of samples")
    }
    if (data_type_rnaseq && any(data[is.finite(data)] < 0)) stop("Count input must be non-negative")
    if (is.null(sample_ids)) sample_ids <- paste0("sample_", seq_len(ncol(data)))
    if (!is.null(file)) dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    dim1 <- as.character(split_combination)
    all_norm_methods <- if (data_type_rnaseq == TRUE) {
        c("non", "TC", "UQ", "med", "TMM", "TMM.frozen", "DESeq", "QN", "QN.frozen")
    }
    else {
        c("non", "qn", "mn", "vsn")
    }
    dim2 <- all_norm_methods
    if (!is.null(norm_custom)) {
        dim2 <- norm_custom
    }
    if (!is.null(normalization_methods)) {
        dim2 <- normalization_methods
    }
    if (!length(dim2) || anyNA(dim2) || anyDuplicated(dim2)) stop("Choose unique normalization methods")
    finite_data <- data[is.finite(data)]
    if (data_type_rnaseq && "DESeq" %in% dim2 && any(finite_data != round(finite_data))) {
        stop("DESeq requires integer counts; do not round processed abundances")
    }
    invalid_norm <- setdiff(dim2, all_norm_methods)
    if (length(invalid_norm) > 0) {
        stop("Unsupported normalization method(s): ", paste(invalid_norm, collapse = ", "), ". Available methods: ", paste(all_norm_methods, collapse = ", "))
    }
    if (is.null(repeat_ids)) 
        repeat_ids <- seq_len(n)
    repeat_ids <- as.integer(repeat_ids)
    if (length(repeat_ids) != n || anyNA(repeat_ids) || anyDuplicated(repeat_ids) || any(repeat_ids < 1L)) {
        stop("repeat_ids must contain n unique positive integers")
    }
    dim3 <- as.character(repeat_ids)
    for (ml_method in ml) {
        eval(parse(text = paste0(ml_method, "_result = array(NA, dim = c(length(dim1), length(dim2), length(dim3)), dimnames = list(dim1, dim2, dim3))")))
    }
    class <- unlist(class)
    if (length(sample_ids) != ncol(data) || anyDuplicated(sample_ids)) {
        stop("sample_ids must be unique and have one entry per data column")
    }
    if (!is.null(top_n_features) && (length(top_n_features) != 1L || !is.finite(top_n_features) || top_n_features < 1L || top_n_features > nrow(data))) {
        stop("top_n_features must be NULL or an integer between 1 and nrow(data)")
    }
    if (!is.null(predefined_features) && !is.null(top_n_features)) {
        stop("Use either predefined_features or top_n_features, not both")
    }
    split_records <- list()
    prediction_records <- list()
    feature_records <- list()
    preprocessing_records <- list()
    prediction_counter <- 0L
    feature_counter <- 0L
    preprocessing_counter <- 0L
    result_arrays <- list()
    failure_records <- list()
    for (k_index in seq_along(repeat_ids)) {
        k <- repeat_ids[k_index]
        set.seed(k + 2024)
        unique_batch <- unique(batch)
        if (batch_time) {
            batch1 <- which(batch %in% early_batch_id)
            batch2 <- which(!batch %in% early_batch_id)
        }
        else {
            unique_chars <- unique(batch)
            shuffled_unique_chars <- sample(unique_chars)
            half_length <- ceiling(length(shuffled_unique_chars)/2)
            group1_chars <- shuffled_unique_chars[1:half_length]
            group2_chars <- shuffled_unique_chars[(half_length + 1):length(shuffled_unique_chars)]
            batch1 <- which(batch %in% group1_chars)
            batch2 <- which(batch %in% group2_chars)
        }
        for (split in split_combination) {
            i <- which(split == split_combination)
            if (is.null(predefined_splits)) {
                if (batch_balance == TRUE) {
                  length_diff <- abs(length(batch1) - length(batch2))
                  if (length(batch1) > length(batch2)) {
                    batch1_id <- if (length_diff > 0L) batch1[-sample.int(length(batch1), length_diff)] else batch1
                    batch2_id <- batch2
                  }
                  else {
                    batch1_id <- batch1
                    batch2_id <- if (length_diff > 0L) batch2[-sample.int(length(batch2), length_diff)] else batch2
                  }
                }
                else {
                  batch1_id <- batch1
                  batch2_id <- batch2
                }
                train_2 <- sample(batch2_id, length(batch2_id) * (100 - split)/100)
                train_1 <- sample(batch1_id, length(batch1_id) * split/100)
                train_id <- sort(c(train_2, train_1))
                test_2 <- batch2_id[!(batch2_id %in% train_2)]
                test_1 <- batch1_id[!(batch1_id %in% train_1)]
                test_id <- sort(c(test_2, test_1))
            }
            else {
                split_key <- paste(k, split, sep = "__")
                planned_split <- predefined_splits[[split_key]]
                if (is.null(planned_split) || !all(c("train", "test") %in% names(planned_split))) {
                  stop("Missing predefined split: ", split_key)
                }
                train_id <- sort(as.integer(planned_split$train))
                test_id <- sort(as.integer(planned_split$test))
                all_ids <- c(train_id, test_id)
                if (length(train_id) == 0L || length(test_id) == 0L || anyNA(all_ids) || any(all_ids < 1L | all_ids > ncol(data)) || anyDuplicated(train_id) || anyDuplicated(test_id) || length(intersect(train_id, test_id)) > 0L) {
                  stop("Invalid predefined split: ", split_key)
                }
            }
            train_label <- class[train_id]
            test_label <- class[test_id]
            if (min(table(train_label)) < 5L || min(table(test_label)) < 1L) {
                stop("Each split needs at least five training and one test sample per class")
            }
            batch1_record <- if (!is.null(predefined_splits) && length(planned_split$group1)) which(batch %in% planned_split$group1) else batch1
            split_records[[length(split_records) + 1L]] <- data.frame(
                repeat_id = k, split = split, sample_id = sample_ids,
                class = as.character(class), batch = batch,
                group = ifelse(seq_len(ncol(data)) %in% batch1_record, "group1", "group2"),
                role = ifelse(seq_len(ncol(data)) %in% train_id, "train",
                              ifelse(seq_len(ncol(data)) %in% test_id, "test", "unused")),
                stringsAsFactors = FALSE)
            message("Repeat ", k_index, "/", n, "; group1 = ", split, "%")
            analysis_data <- data
            selected_feature_ids <- rownames(data)
            if (!is.null(predefined_features)) {
                split_key <- paste(k, split, sep = "__")
                selected_feature_ids <- as.character(predefined_features[[split_key]])
                if (length(selected_feature_ids) == 0L || anyNA(selected_feature_ids) || anyDuplicated(selected_feature_ids) || !all(selected_feature_ids %in% rownames(data))) {
                  stop("Invalid predefined feature set: ", split_key)
                }
                analysis_data <- data[selected_feature_ids, , drop = FALSE]
                feature_counter <- feature_counter + 1L
                feature_records[[feature_counter]] <- data.frame(repeat_id = k, split_seed = k + 2024L, split = split, rank = seq_along(selected_feature_ids), gene_id = selected_feature_ids, training_mean_log2_count = NA_real_, selection_scope = "predefined_training_only", stringsAsFactors = FALSE)
            }
            else if (!is.null(top_n_features)) {
                training_data_for_ranking <- data[, train_id, drop = FALSE]
                if (anyNA(training_data_for_ranking) || any(!is.finite(training_data_for_ranking)) || any(training_data_for_ranking < 0)) {
                  stop("top_n_features requires finite, non-negative training data")
                }
                training_mean_log2_count <- rowMeans(log2(training_data_for_ranking + 1))
                feature_order <- order(-training_mean_log2_count, rownames(data))
                selected_feature_index <- utils::head(feature_order, as.integer(top_n_features))
                selected_feature_ids <- rownames(data)[selected_feature_index]
                analysis_data <- data[selected_feature_ids, , drop = FALSE]
                feature_counter <- feature_counter + 1L
                feature_records[[feature_counter]] <- data.frame(repeat_id = k, split_seed = k + 2024L, split = split, rank = seq_along(selected_feature_ids), gene_id = selected_feature_ids, training_mean_log2_count = training_mean_log2_count[selected_feature_index], selection_scope = "training_samples_only", stringsAsFactors = FALSE)
            }
            if (impute_training_median) {
                training_view <- analysis_data[, train_id, drop = FALSE]
                test_view <- analysis_data[, test_id, drop = FALSE]
                training_finite_n <- rowSums(is.finite(training_view))
                keep_imputable <- training_finite_n > 0L
                if (sum(keep_imputable) < 2L) {
                  stop("Fewer than two predictors have a finite training value")
                }
                preprocessing_counter <- preprocessing_counter + 1L
                preprocessing_records[[preprocessing_counter]] <- data.frame(repeat_id = k, split_seed = k + 2024L, split = split, requested_feature_n = nrow(analysis_data), usable_feature_n = sum(keep_imputable), dropped_all_nonfinite_training_n = sum(!keep_imputable), imputed_training_cell_n = sum(!is.finite(training_view[keep_imputable, , drop = FALSE])), imputed_test_cell_n = sum(!is.finite(test_view[keep_imputable, , drop = FALSE])), stringsAsFactors = FALSE)
                analysis_data <- analysis_data[keep_imputable, , drop = FALSE]
                training_view <- training_view[keep_imputable, , drop = FALSE]
                training_medians <- apply(training_view, 1L, function(value) stats::median(value[is.finite(value)]))
                for (feature_index in seq_len(nrow(analysis_data))) {
                  missing_index <- !is.finite(analysis_data[feature_index, ])
                  if (any(missing_index)) {
                    analysis_data[feature_index, missing_index] <- training_medians[feature_index]
                  }
                }
            }
            if (data_type_rnaseq == TRUE) {
                object <- create_precision.classification(traindata = analysis_data[, train_id, drop = FALSE], testdata = analysis_data[, test_id, drop = FALSE], train_label, test_label)
                if ("TC" %in% dim2) 
                  object <- harmon.TC(object)
                if ("UQ" %in% dim2) 
                  object <- harmon.UQ(object)
                if ("med" %in% dim2) 
                  object <- harmon.med(object)
                if ("TMM" %in% dim2) 
                  object <- harmon.TMM(object, reference = tmm_reference)
                if ("TMM.frozen" %in% dim2) 
                  object <- harmon.TMM.frozen(object, reference = tmm_reference)
                if ("DESeq" %in% dim2) 
                  object <- harmon.DESeq(object)
                if ("QN" %in% dim2) 
                  object <- harmon.QN(object)
                if ("QN.frozen" %in% dim2) 
                  object <- harmon.QN.frozen(object, tie_method = tie_method)
            }
            for (norm in dim2) {
                if (data_type_rnaseq == TRUE) {
                  j <- match(norm, dim2)
                  if (norm == "non") {
                    train <- object@raw.train.data$data
                    test <- object@raw.test.data$data
                  }
                  else {
                    eval(parse(text = paste0("train <- object@harmon.train.data$", norm, "$dat.harmonized")))
                    eval(parse(text = paste0("test <- object@harmon.test.data$", norm, "$dat.harmonized")))
                  }
                  train_label <- object@raw.train.data$label
                  test_label <- object@raw.test.data$label
                }
                else {
                  j <- match(norm, dim2)
                  if (norm == "non") {
                    test <- analysis_data[, test_id, drop = FALSE]
                    train <- analysis_data[, train_id, drop = FALSE]
                  }
                  if (norm == "qn") {
                    qn_result <- quant.norm(analysis_data, train_id, test_id, tie_method = tie_method)
                    test <- qn_result$test.fqn
                    train <- qn_result$train.qn
                  }
                  if (norm == "mn") {
                    mn_result <- med.norm(analysis_data, train_id, test_id)
                    test <- mn_result$test.fmn
                    train <- mn_result$train.mn
                  }
                  if (norm == "vsn") {
                    vsn_result <- vs.norm(analysis_data, train_id, test_id)
                    test <- vsn_result$test.fvsn
                    train <- vsn_result$train.vsn
                  }
                }
                if (drop_training_zero_variance) {
                  finite_predictor <- rowSums(!is.finite(train)) == 0L & rowSums(!is.finite(test)) == 0L
                  variable_predictor <- apply(train, 1L, function(value) {
                    stats::var(value) > 1e-12
                  })
                  keep_predictor <- finite_predictor & variable_predictor
                  if (sum(keep_predictor) < 2L) {
                    stop("Fewer than two finite non-zero-variance training predictors")
                  }
                  train <- train[keep_predictor, , drop = FALSE]
                  test <- test[keep_predictor, , drop = FALSE]
                }
                for (ml_method in ml) {
                  tryCatch({
                  predicted <- NULL
                  positive_score <- NULL
                  if (ml_method == "knn") {
                    if (ncol(train) - sum(ceiling(table(train_label)/5)) < 2L*knn_tune_length + 3L) stop("KNN grid exceeds the smallest inner training sample; reduce knn_tune_length or increase training size")
                    knn.intcv.model <- knn.intcv(kfold = 5, X = train, y = train_label, seed = k, cv_repeats = knn_repeats, tuneLength = knn_tune_length)
                    pred.obj <- test
                    pred <- stats::predict(knn.intcv.model$model, newdata = data.matrix(t(pred.obj)))
                    error <- mean(pred != test_label)
                    predicted <- as.character(pred)
                    if (collect_predictions) {
                      probability <- stats::predict(knn.intcv.model$model, newdata = data.matrix(t(pred.obj)), type = "prob")
                      positive_column <- if ("1" %in% colnames(probability)) 
                        "1"
                      else ncol(probability)
                      positive_score <- as.numeric(probability[, positive_column])
                    }
                  }
                  if (ml_method == "lasso") {
                    lasso.intcv.model <- lasso.intcv(X = train, y = train_label, seed = k)
                    lasso_prediction <- stats::predict(lasso.intcv.model$model, newx = t(test), s = lasso.intcv.model$model$lambda.1se, type = "class")
                    error <- mean(lasso_prediction != test_label)
                    predicted <- as.character(lasso_prediction)
                    if (collect_predictions) {
                      positive_score <- as.numeric(stats::predict(lasso.intcv.model$model, newx = t(test), s = lasso.intcv.model$model$lambda.1se, type = "response"))
                    }
                  }
                  if (ml_method == "pam") {
                    pam.intcv.model <- pam.intcv(kfold = 5, X = as.matrix(train), y = train_label, seed = k)
                    pam_prediction <- pamr::pamr.predict(pam.intcv.model$model, newx = test, threshold = pam.intcv.model$model$threshold, type = "class")
                    error <- mean(pam_prediction != test_label)
                    predicted <- as.character(pam_prediction)
                    if (collect_predictions) {
                      posterior <- pamr::pamr.predict(pam.intcv.model$model, newx = test, threshold = pam.intcv.model$model$threshold, type = "posterior")
                      positive_column <- if ("1" %in% colnames(posterior)) 
                        "1"
                      else ncol(posterior)
                      positive_score <- as.numeric(posterior[, positive_column])
                    }
                  }
                  if (ml_method == "rf") {
                    ranfor.intcv.model <- ranfor.intcv(kfold = 5, X = train, y = train_label, seed = k, threads = threads)
                    pred.obj <- test
                    pred <- stats::predict(ranfor.intcv.model$model, newdata = t(pred.obj))
                    error <- mean(pred != test_label)
                    predicted <- as.character(pred)
                    if (collect_predictions) {
                      rf_newdata <- as.data.frame(t(pred.obj))
                      if (!is.null(ranfor.intcv.model$model$preProcess)) {
                        rf_newdata <- stats::predict(ranfor.intcv.model$model$preProcess, rf_newdata)
                      }
                      rf_prediction_all <- stats::predict(ranfor.intcv.model$model$finalModel, data = rf_newdata, predict.all = TRUE)$predictions
                      positive_index <- match("1", ranfor.intcv.model$model$finalModel$forest$levels)
                      positive_score <- rowMeans(rf_prediction_all == positive_index)
                    }
                  }
                  if (ml_method == "svm") {
                    svm.intcv.model <- svm.intcv(kfold = 5, X = t(train), y = train_label, seed = k)
                    pred.obj <- test
                    svm_prediction <- stats::predict(svm.intcv.model$model, newdata = t(pred.obj), decision.values = collect_predictions)
                    error <- mean(svm_prediction != test_label)
                    predicted <- as.character(svm_prediction)
                    if (collect_predictions) {
                      positive_score <- as.numeric(attr(svm_prediction, "decision.values"))
                      svm_train_prediction <- stats::predict(svm.intcv.model$model, newdata = t(train), decision.values = TRUE)
                      train_score <- as.numeric(attr(svm_train_prediction, "decision.values"))
                      if (mean(train_score[as.character(train_label) == "1"]) < mean(train_score[as.character(train_label) == "0"])) {
                        positive_score <- -positive_score
                      }
                    }
                  }
                  if (ml_method == "xgb") {
                    xgboost.intcv.model <- xgboost.intcv(X = train, y = as.numeric(train_label) - 1, seed = k, threads = threads)
                    pred <- stats::predict(xgboost.intcv.model$model, t(test))
                    prediction <- as.numeric(pred > 0.5)
                    # Decode the original class labels.
                    stopifnot(is.factor(train_label), length(levels(train_label)) == 2L)
                    pred_class <- levels(train_label)[prediction + 1L]
                    error <- mean(pred_class != test_label)
                    predicted <- as.character(pred_class)
                    if (collect_predictions) 
                      positive_score <- as.numeric(pred)
                  }
                  eval(parse(text = paste0(ml_method, "_result[i, j, k_index] = error")))
                  if (collect_predictions) {
                    if (is.null(predicted) || is.null(positive_score) || length(predicted) != length(test_id) || length(positive_score) != length(test_id)) {
                      stop("Could not collect predictions for ", ml_method)
                    }
                    prediction_counter <- prediction_counter + 1L
                    prediction_records[[prediction_counter]] <- data.frame(repeat_id = k, split_seed = k + 2024L, split = split, normalization = norm, model = ml_method, sample_id = sample_ids[test_id], observed = as.character(test_label), predicted = predicted, positive_class_score = as.numeric(positive_score), stringsAsFactors = FALSE)
                  }
                  }, error = function(e) {
                    context <- paste("repeat", k, "split", split, norm, ml_method, sep = ":")
                    if (error_action == "stop") stop(context, ": ", conditionMessage(e), call. = FALSE)
                    failure_records[[length(failure_records) + 1L]] <<- data.frame(repeat_id = k, split = split, normalization = norm, model = ml_method, reason = conditionMessage(e))
                  })
                }
            }
        }
    }
    for (ml_method in ml) {
        result <- get(paste0(ml_method, "_result"))
        suffix_part <- if (!is.null(result_name_suffix) && nzchar(result_name_suffix)) {
            paste0("_", result_name_suffix)
        }
        else {
            ""
        }
        filename <- paste(file, n, ml_method, "batch_balance", batch_balance, paste0("result", suffix_part, ".csv"), sep = "_")
        if (!is.null(file)) utils::write.table(result, file = filename, sep = "\t", col.names = NA, quote = FALSE)
        result_arrays[[ml_method]] <- result
    }
    invisible(list(failures = if (length(failure_records)) do.call(rbind, failure_records) else data.frame(), result_arrays = result_arrays, splits = do.call(rbind, split_records), predictions = if (length(prediction_records) > 0L) {
        do.call(rbind, prediction_records)
    } else {
        data.frame()
    }, selected_features = if (length(feature_records) > 0L) {
        do.call(rbind, feature_records)
    } else {
        data.frame()
    }, preprocessing_summary = if (length(preprocessing_records) > 0L) {
        do.call(rbind, preprocessing_records)
    } else {
        data.frame()
    }))
}
