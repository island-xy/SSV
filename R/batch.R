#' Define source groups from metadata or selected control features
#'
#' @param data Feature-by-sample matrix. Required for control-based grouping.
#' @param metadata Sample metadata, with IDs in row names or `sample_id_column`.
#' @param batch_variable Name of the metadata column defining source groups.
#' @param sample_ids Sample IDs in the required order; defaults to `colnames(data)`.
#' @param sample_id_column Metadata column containing sample IDs. If `NULL`, use
#'   explicit row names. Extra metadata rows are allowed.
#' @param negative_controls Feature IDs selected by the user, without outcome labels.
#' @param n_batches Number of inferred groups, at least two.
#' @param method Clustering method: `kmeans` or hierarchical clustering (`hclust`).
#' @param transform Use the supplied scale or `log2(x + 1)` for nonnegative input.
#' @param scale Standardize each retained control feature before clustering.
#' @param seed Random seed for k-means. The caller's random state is restored.
#' @param nstart Number of k-means starts.
#' @param linkage Linkage for hierarchical clustering on Euclidean distances.
#' @details Supply either `batch_variable` with metadata or `negative_controls`
#'   with expression. Outcome labels are not used. Constant controls are excluded
#'   and recorded. Clusters are inferred source proxies, not verified technical
#'   batches. Feature selection and the number of groups require scientific
#'   justification. Grouping uses all supplied samples before SSV splitting;
#'   this is an evaluation design, not a prospective batch-assignment model.
#' @return A character vector named by sample ID. The `batch_info` attribute
#'   records construction settings and is retained by [ssv_data()] and [ml_sum()].
#' @export
#' @examples
#' md <- data.frame(sample = paste0("s", 1:6), site = rep(c("A", "B"), each = 3))
#' ssv_batch(metadata = md, batch_variable = "site", sample_ids = rev(md$sample),
#'           sample_id_column = "sample")
#' x <- rbind(control1 = c(1, 2, 1, 8, 9, 8), control2 = c(2, 1, 2, 9, 8, 9))
#' colnames(x) <- md$sample
#' ssv_batch(x, negative_controls = rownames(x), seed = 12)
ssv_batch <- function(data = NULL, metadata = NULL, batch_variable = NULL,
  sample_ids = colnames(data), sample_id_column = NULL, negative_controls = NULL,
  n_batches = 2L, method = c("kmeans", "hclust"), transform = c("none", "log2"),
  scale = TRUE, seed = 1L, nstart = 25L, linkage = "ward.D2") {
  if (is.null(batch_variable) == is.null(negative_controls))
    stop("Supply either batch_variable or negative_controls", call. = FALSE)
  if (is.null(sample_ids) || anyNA(sample_ids) || any(!nzchar(sample_ids)) ||
    anyDuplicated(sample_ids) || length(sample_ids) < 2L)
    stop("Supply unique, nonmissing sample IDs", call. = FALSE)
  sample_ids <- as.character(sample_ids)
  if (!is.null(batch_variable)) {
    if (!is.data.frame(metadata) || length(batch_variable) != 1L ||
      is.na(batch_variable) || !batch_variable %in% names(metadata))
      stop("batch_variable must name a metadata column", call. = FALSE)
    if (is.null(sample_id_column)) {
      if (.row_names_info(metadata, 1L) < 0L)
        stop("Supply sample_id_column or explicit metadata row names", call. = FALSE)
      ids <- rownames(metadata)
    } else {
      if (length(sample_id_column) != 1L || is.na(sample_id_column) ||
        !sample_id_column %in% names(metadata))
        stop("sample_id_column must name a metadata column", call. = FALSE)
      ids <- as.character(metadata[[sample_id_column]])
    }
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      !all(sample_ids %in% ids))
      stop("Metadata IDs must be unique and include every sample ID", call. = FALSE)
    batch <- as.character(metadata[[batch_variable]][match(sample_ids, ids)])
    info <- list(method = "metadata", variable = batch_variable,
      sample_id_column = sample_id_column)
  } else {
    method <- match.arg(method)
    transform <- match.arg(transform)
    data <- as.matrix(data)
    if (!is.numeric(data) || is.null(colnames(data)) || anyDuplicated(colnames(data)) ||
      !all(sample_ids %in% colnames(data)))
      stop("data must be numeric with unique column IDs matching samples", call. = FALSE)
    if (!is.character(negative_controls) || !length(negative_controls) ||
      anyNA(negative_controls) || any(!nzchar(negative_controls)) ||
      anyDuplicated(negative_controls) || is.null(rownames(data)) ||
      anyDuplicated(rownames(data)) || !all(negative_controls %in% rownames(data)))
      stop("negative_controls must be unique feature IDs present in data", call. = FALSE)
    if (length(n_batches) != 1L || !is.finite(n_batches) || n_batches < 2L ||
      n_batches != as.integer(n_batches) || n_batches >= length(sample_ids))
      stop("n_batches must be an integer from 2 to n_samples - 1", call. = FALSE)
    if (length(scale) != 1L || !is.logical(scale) || is.na(scale))
      stop("scale must be TRUE or FALSE", call. = FALSE)
    x <- data[negative_controls, sample_ids, drop = FALSE]
    if (any(!is.finite(x)))
      stop("Control features must contain only finite values", call. = FALSE)
    if (transform == "log2") {
      if (any(x < 0)) stop("log2 transformation requires nonnegative values", call. = FALSE)
      x <- log2(x + 1)
    }
    keep <- apply(x, 1L, stats::sd) > 0
    if (!any(keep)) stop("All control features are constant", call. = FALSE)
    dropped <- rownames(x)[!keep]
    x <- t(x[keep, , drop = FALSE])
    if (scale) x <- base::scale(x)
    if (nrow(unique(x)) < n_batches)
      stop("Too few distinct control profiles for n_batches", call. = FALSE)
    if (method == "kmeans") {
      if (length(seed) != 1L || !is.finite(seed) || seed < 0 ||
        seed > .Machine$integer.max || seed != as.integer(seed))
        stop("seed must be a nonnegative integer", call. = FALSE)
      if (length(nstart) != 1L || !is.finite(nstart) || nstart < 1L ||
        nstart != as.integer(nstart)) stop("nstart must be a positive integer", call. = FALSE)
      old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        get(".Random.seed", envir = .GlobalEnv) else NULL
      on.exit(if (is.null(old_seed)) {
        if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
          rm(".Random.seed", envir = .GlobalEnv)
      } else assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
      set.seed(seed)
      fit <- stats::kmeans(x, centers = n_batches, nstart = nstart, iter.max = 100L)
      if (!is.null(fit$ifault) && fit$ifault != 0L)
        stop("Control-feature k-means did not converge", call. = FALSE)
      group <- fit$cluster
    } else {
      linkage <- match.arg(linkage, c("ward.D2", "complete", "average", "single",
        "ward.D", "mcquitty", "median", "centroid"))
      group <- stats::cutree(stats::hclust(stats::dist(x), method = linkage), k = n_batches)
    }
    batch <- paste0("group", group)
    info <- list(method = method, inferred = TRUE, negative_controls = negative_controls,
      controls_used = colnames(x), controls_constant = dropped, n_batches = n_batches,
      transform = transform, scale = scale, seed = if (method == "kmeans") seed else NULL,
      nstart = if (method == "kmeans") nstart else NULL,
      linkage = if (method == "hclust") linkage else NULL,
      scope = "all supplied samples; outcome labels not used")
  }
  if (anyNA(batch) || any(!nzchar(trimws(batch))) || length(unique(batch)) < 2L)
    stop("Supply at least two nonmissing, nonempty source labels", call. = FALSE)
  names(batch) <- sample_ids
  info$sizes <- table(batch)
  attr(batch, "batch_info") <- info
  batch
}
