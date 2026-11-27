# Count and continuous-expression normalization.

quantile_target <- function(test, ref.dis, tie_method) {
  if (tie_method == "legacy") {
    out <- vapply(seq_len(ncol(test)), function(j) ref.dis[rank(test[, j])], numeric(nrow(test)))
    out <- matrix(out, nrow = nrow(test), ncol = ncol(test))
  } else {
    out <- preprocessCore::normalize.quantiles.use.target(test, ref.dis)
  }
  dimnames(out) <- dimnames(test)
  out
}
quant.norm <- function(data = NULL, train = NULL, test = NULL, ref.dis = NULL, tie_method = "average") {
    train <- as.matrix(data[, train, drop = FALSE])
    test <- as.matrix(data[, test, drop = FALSE])
    if (!is.null(train) && !is.null(test)) 
        stopifnot(nrow(train) == nrow(test))
    if (is.null(train)) 
        stopifnot(!is.null(ref.dis))
    if (!is.null(train)) {
        train.qn <- preprocessCore::normalize.quantiles(train, copy = TRUE)
        dimnames(train.qn) <- dimnames(train)
        ref.dis <- as.numeric(sort(train.qn[, 1]))
    }
    else {
        train.qn <- NULL
    }
    if (is.null(test)) {
        test.fqn <- NULL
    }
    else {
        test.fqn <- quantile_target(test, ref.dis, tie_method)
        dimnames(test.fqn) <- dimnames(test)
    }
    return(list(train.qn = train.qn, test.fqn = test.fqn, ref.dis = ref.dis))
}

med.norm <- function(data = NULL, train = NULL, test = NULL, ref.dis = NULL) {
    train <- as.matrix(data[, train, drop = FALSE])
    test <- as.matrix(data[, test, drop = FALSE])
    if (!is.null(train) && !is.null(test)) 
        stopifnot(nrow(train) == nrow(test))
    if (is.null(train)) 
        stopifnot(!is.null(ref.dis))
    if (!is.null(train)) {
        ref.dis <- stats::median(train)
        temp <- apply(train, 2, median) - ref.dis
        shifts.train <- matrix(rep(temp, each = nrow(train)), ncol = ncol(train))
        train.mn <- train - shifts.train
    }
    else {
        train.mn <- NULL
    }
    if (is.null(test)) {
        test.fmn <- NULL
    }
    else {
        temp <- apply(test, 2, median) - ref.dis
        shifts.test <- matrix(rep(temp, each = nrow(test)), ncol = ncol(test))
        test.fmn <- test - shifts.test
    }
    return(list(train.mn = train.mn, test.fmn = test.fmn, ref.dis = ref.dis))
}

vs.norm <- function(data = NULL, train = NULL, test = NULL, ref.dis = NULL) {
    train <- as.matrix(data[, train, drop = FALSE])
    test <- as.matrix(data[, test, drop = FALSE])
    if (!is.null(train) && !is.null(test)) 
        stopifnot(nrow(train) == nrow(test))
    if (is.null(train)) 
        stopifnot(!is.null(ref.dis))
    if (!is.null(train)) {
        train0 <- 2^train
        ref.dis <- vsn::vsn2(train0)
        train.vsn <- as.matrix(ref.dis) / log(2)
    }
    else {
        train.vsn <- NULL
    }
    if (is.null(test)) {
        test.fvsn <- NULL
    }
    else {
        test0 <- 2^test
        test.fvsn0 <- vsn::vsn2(test0, ref.dis)
        test.fvsn <- as.matrix(test.fvsn0) / log(2)
    }
    return(list(train.vsn = train.vsn, test.fvsn = test.fvsn, ref.dis = ref.dis))
}

methods::setClass("ssv_precision", slots = c(raw.train.data = "ANY", raw.test.data = "ANY", harmon.train.data = "list", harmon.test.data = "list", classification.result = "list", cluster.result = "list"))

create_precision.classification <- function(traindata, testdata, trainlabel, testlabel) {
  object <- methods::new(
    Class = "ssv_precision",
    raw.train.data = list(data = traindata, label = trainlabel),
    raw.test.data = list(data = testdata, label = testlabel)
  )
  return(object)
}

harmon.method.TMM <- function(raw, groups, reference = "auto") {
  dat.DGE <- edgeR::DGEList(counts = raw, group = factor(groups), genes = rownames(raw))
  d <- edgeR::calcNormFactors(dat.DGE, method = "TMM", refColumn = if (reference == "first") 1 else NULL)
  scaling.factor <- d$samples$norm.factors * d$samples$lib.size / 1e6
  dat.harmonized <- edgeR::cpm(d)
  res <- list(dat.harmonized = dat.harmonized, scaling.factor = scaling.factor)
  return(res)
}

harmon.TMM <- function(object, reference = "auto") {
  object@harmon.train.data$TMM <- harmon.method.TMM(
    raw = object@raw.train.data$data,
    groups = object@raw.train.data$label, reference = reference
  )
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$TMM <- harmon.method.TMM(
      raw = object@raw.test.data$data,
      groups = object@raw.test.data$label, reference = reference
    )
  }
  return(object)
}

harmon.method.TMM.frozen <- function(rawtrain, train_groups, rawtest, test_groups) {
  dat.DGE <- edgeR::DGEList(
    counts = cbind(rawtrain[, 1, drop = FALSE], rawtest),
    group = factor(c(train_groups[1], test_groups)),
    genes = rownames(rawtest)
  )
  d <- edgeR::calcNormFactors(dat.DGE, method = "TMM", refColumn = 1)
  scaling.factor <- (d$samples$norm.factors * d$samples$lib.size / 1e6)[-1]
  dat.harmonized <- edgeR::cpm(d)[, -1, drop = FALSE]
  res <- list(dat.harmonized = dat.harmonized, scaling.factor = scaling.factor)
  return(res)
}

harmon.TMM.frozen <- function(object, reference = "auto") {
  object@harmon.train.data$TMM.frozen <- harmon.method.TMM(
    raw = object@raw.train.data$data,
    groups = object@raw.train.data$label, reference = reference
  )
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$TMM.frozen <- harmon.method.TMM.frozen(
      rawtrain = object@raw.train.data$data,
      train_groups = object@raw.train.data$label,
      rawtest = object@raw.test.data$data,
      test_groups = object@raw.test.data$label
    )
  }
  return(object)
}

harmon.method.TC <- function(raw, groups) {
  dat.DGE <- edgeR::DGEList(counts = raw, group = factor(groups), genes = rownames(raw))
  scaling.factor <- dat.DGE$samples$lib.size / 1e6
  dat.harmonized <- edgeR::cpm(dat.DGE, normalized.lib.sizes = FALSE)
  res <- list(dat.harmonized = dat.harmonized, scaling.factor = scaling.factor)
  return(res)
}

harmon.TC <- function(object) {
  object@harmon.train.data$TC <- harmon.method.TC(
    raw = object@raw.train.data$data,
    groups = object@raw.train.data$label
  )
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$TC <- harmon.method.TC(
      raw = object@raw.test.data$data,
      groups = object@raw.test.data$label
    )
  }
  return(object)
}

harmon.method.UQ <- function(raw, groups) {
  dat.DGE <- edgeR::DGEList(counts = raw, group = factor(groups), genes = rownames(raw))
  q.factor <- apply(dat.DGE$counts, 2, function(x) quantile(x[x != 0], probs = 0.75))
  scaling.factor <- q.factor / 1e6
  dat.harmonized <- t(t(raw) / scaling.factor)
  res <- list(dat.harmonized = dat.harmonized, scaling.factor = scaling.factor)
  return(res)
}

harmon.UQ <- function(object) {
  object@harmon.train.data$UQ <- harmon.method.UQ(
    raw = object@raw.train.data$data,
    groups = object@raw.train.data$label
  )
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$UQ <- harmon.method.UQ(
      raw = object@raw.test.data$data,
      groups = object@raw.test.data$label
    )
  }
  return(object)
}

harmon.method.med <- function(raw, groups) {
  dat.DGE <- edgeR::DGEList(counts = raw, group = factor(groups), genes = rownames(raw))
  m.factor <- apply(dat.DGE$counts, 2, function(x) stats::median(x[x != 0]))
  scaling.factor <- m.factor / 1e6
  dat.harmonized <- t(t(raw) / scaling.factor)
  res <- list(dat.harmonized = dat.harmonized, scaling.factor = scaling.factor)
  return(res)
}

harmon.med <- function(object) {
  object@harmon.train.data$med <- harmon.method.med(
    raw = object@raw.train.data$data,
    groups = object@raw.train.data$label
  )
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$med <- harmon.method.med(
      raw = object@raw.test.data$data,
      groups = object@raw.test.data$label
    )
  }
  return(object)
}

harmon.method.DESeq <- function(raw, groups) {
  original_names <- dimnames(raw)
  colnames(raw) <- paste0("V", 1:ncol(raw))
  condition <- data.frame(SampleName = colnames(raw), Condition = factor(groups))
  rownames(condition) <- colnames(raw)
  dat.DGE <- DESeq2::DESeqDataSetFromMatrix(countData = raw, colData = condition, design = ~ 1)
  dat.DGE <- DESeq2::estimateSizeFactors(dat.DGE)
  scaling.factor <- DESeq2::sizeFactors(dat.DGE)
  dat.harmonized <- DESeq2::counts(dat.DGE, normalized = TRUE)
  dimnames(dat.harmonized) <- original_names
  res <- list(dat.harmonized = dat.harmonized, scaling.factor = scaling.factor)
  return(res)
}

harmon.DESeq <- function(object) {
  object@harmon.train.data$DESeq <- harmon.method.DESeq(
    raw = object@raw.train.data$data,
    groups = object@raw.train.data$label
  )
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$DESeq <- harmon.method.DESeq(
      raw = object@raw.test.data$data,
      groups = object@raw.test.data$label
    )
  }
  return(object)
}

harmon.method.QN <- function(raw) {
  dat.harmonized <- preprocessCore::normalize.quantiles(as.matrix(raw))
  colnames(dat.harmonized) <- colnames(raw)
  rownames(dat.harmonized) <- rownames(raw)
  res <- list(dat.harmonized = dat.harmonized)
  return(res)
}

harmon.QN <- function(object) {
  object@harmon.train.data$QN <- harmon.method.QN(raw = object@raw.train.data$data)
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$QN <- harmon.method.QN(raw = object@raw.test.data$data)
  }
  return(object)
}

harmon.method.QN.frozen <- function(rawtrain, rawtest, tie_method = "average") {
    dat.harmonized <- preprocessCore::normalize.quantiles(as.matrix(rawtrain))
    colnames(dat.harmonized) <- colnames(rawtrain)
    rownames(dat.harmonized) <- rownames(rawtrain)
    ref.dis <- as.numeric(sort(dat.harmonized[, 1]))
    dat.harmonized.test <- quantile_target(as.matrix(rawtest), ref.dis, tie_method)
    dimnames(dat.harmonized.test) <- dimnames(rawtest)
    res <- list(dat.harmonized = dat.harmonized.test)
    return(res)
}

harmon.QN.frozen <- function(object, tie_method = "average") {
  object@harmon.train.data$QN.frozen <- harmon.method.QN(raw = object@raw.train.data$data)
  if (!is.null(object@raw.test.data)) {
    object@harmon.test.data$QN.frozen <- harmon.method.QN.frozen(
      rawtrain = object@raw.train.data$data,
      rawtest = object@raw.test.data$data, tie_method = tie_method
    )
  }
  return(object)
}
