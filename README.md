# SSV

SSV implements source-aware split-sample validation with KNN, LASSO, PAM, SVM,
Random Forest and XGBoost. Function names and default settings follow the SSV
analysis scripts.

## Installation

```r
install.packages(c("caret", "glmnet", "e1071", "pamr", "ranger", "xgboost",
                   "ggplot2", "BiocManager"))
BiocManager::install(c("edgeR", "DESeq2", "preprocessCore", "vsn"),
                    ask = FALSE, update = FALSE)
install.packages("SSV_0.1.2.tar.gz", repos = NULL, type = "source")
```

Alternatively, run `R CMD INSTALL SSV_package`. Only dependencies for the selected
methods are required. Tested versions are listed in `inst/validation/package_versions.csv`.

## Example

Rows are features and columns are samples. Named class and batch vectors are
matched to column IDs.

```r
library(SSV)
set.seed(41)
x <- matrix(rnorm(60 * 120, 6), 60, 120,
            dimnames = list(paste0("g", 1:60), paste0("s", 1:120)))
y <- factor(rep(c("control", "case"), 60), levels = c("control", "case"))
batch <- rep(c("A", "B"), each = 60)
x[1:8, y == "case"] <- x[1:8, y == "case"] + 1.5
x[20:40, batch == "B"] <- x[20:40, batch == "B"] + 0.7

d <- ssv_data(x, y, batch, assay = "log_expression")
plans <- ssv_splits(d, n = 1, split_combination = c(50, 100),
                   batch_time = TRUE, early_batch_id = "A", batch_balance = TRUE)
fit <- ml_sum(n = 1, data = d, ml = c("knn", "svm"),
              split_combination = c(50, 100),
              normalization_methods = c("non", "qn"),
              predefined_splits = plans, collect_predictions = TRUE)
ssv_results(fit)
ssv_results(fit, summarize = TRUE)
result_plot2(fit)
saveRDS(list(plans = plans, result = fit), "ssv_example.rds")
```

The installed `examples/example.R` runs this example in a clean R session.
Use `assay="counts"` for genuine counts and `"continuous"` for other numerical
measurements. Count normalization is rejected for continuous inputs; DESeq
requires integers. Distinct IDs
are not sufficient to establish that samples come from different patients.

## Choosing source groups

Existing batch vectors still work. To select a metadata variable, align rows by
sample ID and name the variable explicitly:

```r
batch <- ssv_batch(metadata = metadata, batch_variable = "sequencing_batch",
                   sample_id_column = "sample_id", sample_ids = colnames(x))
d <- ssv_data(x, y, batch, assay = "log_expression")
```

Alternatively, supply your own negative-control feature IDs. K-means and
hierarchical clustering are available; the number of groups is a user choice.

```r
batch <- ssv_batch(x, negative_controls = control_genes, n_batches = 2,
                   method = "kmeans", transform = "none", scale = TRUE, seed = 41)
d <- ssv_data(x, y, batch, assay = "log_expression")
attr(batch, "batch_info")
```

Use `transform="log2"` for `log2(x+1)` on nonnegative control measurements.
Controls must be present, finite and variable. Constant controls are excluded and
listed in `batch_info`; they are not silently replaced by other genes. Outcome
labels are not supplied to clustering. The function uses all supplied samples to
define the evaluation groups, and does not assign batches to future samples.
Inferred groups are source proxies: their technical meaning and the suitability
of the selected controls require independent evidence. Construction settings are
retained in `d$batch_info` and `fit$settings$batch_definition`.

## Splits and defaults

At fraction p, training takes `floor(n1*p/100)` and `floor(n2*(100-p)/100)` samples
from the two retained source groups. Testing uses the complement. Group balancing
equalizes source sizes, not class sizes. At 100%, sources are disjoint.

Without saved plans, later splits depend on the RNG state left by model fitting,
as in the original loop. Save plans with `ssv_splits()` for paired comparisons.
Use `repeat_ids` to run additional blocks of repetitions.

| Classifier | Default tuning |
|---|---|
| KNN | Five-fold CV, three repeats, nine k values: 5, 7, ..., 21 |
| LASSO | Five-fold binomial classification loss; `lambda.1se` |
| PAM | Thirty thresholds; largest threshold among minimum-error ties |
| SVM | Default radial e1071 model; five-fold evaluation |
| RF | Five-fold CV, five random candidates, 500 trees; center/scale |
| XGBoost | Five-fold CV; min-child-weight 1/5/9; up to 100 rounds |

`knn_repeats=2, knn_tune_length=5` and `tmm_reference="first"` select the parameter
alternatives studied in the report. TMM otherwise uses automatic reference
selection. `tie_method="legacy"` reproduces the older quantile rank indexing.
Raw error is the default; `folded=TRUE` returns `min(error,1-error)`.

Standard TMM, DESeq, count QN and TMM.frozen depend on the test pool. Lowercase qn
and QN.frozen use a training quantile target; mn uses a training median reference.
VSN expects log-expression input and at least 42 features. See `?ssv_normalize`.
Preprocessing precedes inner model tuning. Optional feature selection and imputation
are described in `?ml_sum`; they do not refit all preprocessing within every CV fold.
Failed models can be retained with `error_action="record"` and are excluded from
completed-run summaries.

## Validation

Version 0.1.2 was run on 66 local task/scenario inputs, covering all 39 primary
analysis tasks. All 2,637 paired configurations and 1,191,869 sample predictions
matched the final original helper; score differences were at floating-point precision.
The replay uses one repeat, all six classifiers and all feasible original fractions.
Four inputs additionally cover their full compatible normalization grids.
Twelve additional configurations on saved historical partitions matched another
4,234 predictions; differences from older nested fitting engines are recorded separately.

A separate real-data example using 93 user-selected control features matched all
18 configurations and 7,134 predictions. Metadata tests check alignment by sample
ID. The installed example runs from a clean R session. `R CMD check` passes with
111 assertions and no errors, warnings or notes.

Historical curves are compared separately because some archived analyses used
different fitting engines or unavailable splits. Five additional raw inputs lack
a valid source/task design, and eight report-only scenarios cannot be replayed
exactly. Coverage, exclusions, warning checks and numerical comparisons are in
[the validation record](inst/validation/package012_validation.txt) and accompanying
CSV files. These checks establish reproducibility of the implementation; they do
not certify all upstream feature choices or inferred groups as leakage-free.

The 45 existing computational functions are unchanged from 0.1.1; two interface
functions retain batch provenance. Original method names and defaults remain.
Earlier release checks (1,020 initial configurations, 48 legacy-compatibility
configurations and 72 readability-revision configurations) are retained.
Documented method repairs are in `inst/validation/CHANGES.txt`.

Authorship and a public redistribution license remain unassigned; DESCRIPTION uses
a maintainer placeholder.
