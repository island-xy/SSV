library(SSV)
set.seed(41)
x <- matrix(rnorm(60 * 120, 6), 60, 120,
            dimnames = list(paste0("g", 1:60), paste0("s", 1:120)))
y <- factor(rep(c("control", "case"), 60), levels = c("control", "case"))
batch <- rep(c("A", "B"), each = 60)
x[1:8, y == "case"] <- x[1:8, y == "case"] + 1.5
x[20:40, batch == "B"] <- x[20:40, batch == "B"] + 0.7
metadata <- data.frame(sample_id = colnames(x), site = batch)
batch <- ssv_batch(metadata = metadata, batch_variable = "site",
                   sample_id_column = "sample_id", sample_ids = colnames(x))
d <- ssv_data(x, y, batch, assay = "log_expression")
plans <- ssv_splits(d, n = 1, split_combination = c(50, 100),
                   batch_time = TRUE, early_batch_id = "A", batch_balance = TRUE)
fit <- ml_sum(n = 1, data = d, ml = c("knn", "svm"),
              split_combination = c(50, 100), normalization_methods = c("non", "qn"),
              predefined_splits = plans, collect_predictions = TRUE)
print(ssv_results(fit, summarize = TRUE))
stopifnot(all(ssv_results(fit)$status == "complete"))
stopifnot(fit$settings$batch_definition$variable == "site")
plot <- result_plot2(fit)
print(plot)

# These simulated features have a source effect and no added class effect.
inferred <- ssv_batch(x, negative_controls = paste0("g", 20:40), seed = 41)
control_data <- ssv_data(x, y, inferred, assay = "log_expression")
print(attr(inferred, "batch_info")$sizes)
stopifnot(identical(control_data$batch_info, attr(inferred, "batch_info")))
