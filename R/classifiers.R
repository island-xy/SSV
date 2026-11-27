# Classifier fitting and prediction.

pam.intcv <- function(X, y, vt.k = NULL, n.k = 30, kfold = 5, folds = NULL, seed) {
  ptm <- proc.time()
  set.seed(seed)
  
  data.pam <- list(x = X, y = factor(y), geneids = rownames(X), genenames = rownames(X))
  fit.pam <- pamr::pamr.train(data.pam, threshold = vt.k, n.threshold = n.k)
  fit.cv <- new.pamr.cv(fit = fit.pam, data = data.pam, nfold = kfold)
  best.threshold <- fit.cv$threshold[max(which(fit.cv$error == min(fit.cv$error)))]
  
  mc <- fit.cv$error[which.min(fit.cv$error)]
  model <- pamr::pamr.train(data.pam, threshold = best.threshold, n.threshold = n.k)
  
  coefs <- trycatch.func(pamr::pamr.listgenes(model, data.pam, threshold = best.threshold))
  
  time <- proc.time() - ptm
  return(list(mc = mc, time = time, model = model, cfs = coefs))
}

new.pamr.cv <- function(fit, data, nfold = 5, ...) {
  x <- data$x[fit$gene.subset, fit$sample.subset]
  
  if (is.null(fit$newy)) {
    y <- factor(data$y[fit$sample.subset])
  } else {
    y <- factor(data$newy[fit$sample.subset])
  }
  
  this.call <- match.call()
  nsccv2 <- get("nsccv", envir = asNamespace("pamr"))
  balanced.folds <- get("balanced.folds", envir = asNamespace("pamr"))
  folds <- balanced.folds(y, nfolds = nfold)
  
  junk <- nsccv2(
    x, y,
    object = fit,
    folds = folds,
    survival.time = data$survival.time,
    censoring.status = data$censoring.status,
    ngroup.survival = fit$ngroup.survival,
    problem.type = fit$problem.type,
    ...
  )
  
  junk$call <- this.call
  junk$newy <- fit$newy
  junk$sample.subset <- fit$sample.subset
  return(junk)
}

trycatch.func <- function(expr, msg = "") {
  out <- tryCatch(
    {
      expr
    },
    warning = function(cond) {
      message("warning: ")
      message(conditionMessage(cond))
      return(NULL)
    },
    error = function(cond) {
      message("error: ")
      message(conditionMessage(cond))
      return(NA)
    },
    finally = {
      message(msg)
    }
  )
  return(out)
}

pam.predict <- function(pam.intcv.model, pred.obj, pred.obj.group.id) {
  pred <- pamr::pamr.predict(
    pam.intcv.model$model,
    newx = pred.obj,
    threshold = pam.intcv.model$model$threshold,
    type = "class"
  )
  
  mc <- tabulate.ext.err.func(pred, pred.obj.group.id)
  
  prob <- pamr::pamr.predict(
    pam.intcv.model$model,
    newx = pred.obj,
    threshold = pam.intcv.model$model$threshold,
    type = "posterior"
  )
  
  return(list(pred = pred, mc = mc, prob = prob))
}

svm.intcv <- function(kfold = 5, X, y, seed) {
  ptm <- proc.time()
  set.seed(seed)
  
  svm_tune <- e1071::tune.svm(
    x = data.matrix(X),
    y = factor(y),
    tunecontrol = e1071::tune.control(cross = kfold)
  )
  
  time <- proc.time() - ptm
  return(list(mc = svm_tune$best.performance, time = time, model = svm_tune$best.model))
}

svm.predict <- function(svm.intcv.model, pred.obj, pred.obj.group.id) {
  pred <- stats::predict(svm.intcv.model$model, newdata = t(pred.obj))
  mc <- tabulate.ext.err.func(pred, pred.obj.group.id)
  return(list(pred = pred, mc = mc))
}

lasso.intcv <- function(kfold = 5, X, y, seed, alp = 1) {
  ptm <- proc.time()
  set.seed(seed)
  
  cv.fit <- glmnet::cv.glmnet(
    x = data.matrix(t(X)),
    y = factor(y),
    family = "binomial",
    type.measure = "class",
    alpha = alp,
    nfold = kfold
  )
  
  #mc <- cv.fit$cvm[which(cv.fit$lambda == cv.fit$lambda.1se)]
  #coefs <- trycatch.func(stats::coef(cv.fit, s = "lambda.1se"))
  
  #consistent with the PRECISION package’s CV threshold method
  mc <- cv.fit$cvm[which(cv.fit$lambda == cv.fit$lambda.min)]
  coefs <- trycatch.func(stats::coef(cv.fit, s = "lambda.min"))
  
  time <- proc.time() - ptm
  
  return(list(mc = mc, time = time, model = cv.fit, cfs = coefs))
}

lasso.predict <- function(lasso.intcv.model, pred.obj, pred.obj.group.id) {
  pred <- stats::predict(
    lasso.intcv.model$model,
    newx = t(pred.obj),
    s = lasso.intcv.model$model$lambda.1se,
    type = "class"
  )
  
  mc <- tabulate.ext.err.func(pred, pred.obj.group.id)
  
  prob <- stats::predict(
    lasso.intcv.model$model,
    newx = t(pred.obj),
    s = lasso.intcv.model$model$lambda.1se
  )
  
  return(list(pred = pred, mc = mc, prob = prob))
}

cvxgb <- function(datacv, fold, threads = 1L) {
    minerror <- Inf
    for (min_child_weightvalue in seq(1, 9, 4)) {
        param <- list(min_child_weight = min_child_weightvalue, nthread = threads)
        cvout <- xgboost::xgb.cv(data = datacv, nrounds = 100, nfold = fold, params = param, metrics = list("error"), maximize = FALSE, objective = "binary:logistic", verbose = FALSE, early_stopping_rounds = 20)
        if (min(cvout$evaluation_log$test_error_mean) < minerror) {
            minerror <- min(cvout$evaluation_log$test_error_mean)
            best_param <- param
            index <- which.min(cvout$evaluation_log$test_error_mean)
        }
    }
    return(list(param = best_param, nround = index, cverror = minerror))
}

xgboost.intcv <- function(kfold = 5, X, y, seed, threads = 1L) {
    ptm <- proc.time()
    set.seed(seed)
    id <- y
    dtrain <- xgboost::xgb.DMatrix(data = t(X), label = id)
    cvresult <- cvxgb(datacv = dtrain, fold = kfold, threads = threads)
    bestparam <- cvresult$param
    nround <- cvresult$nround
    trainresult <- xgboost::xgb.train(data = dtrain, nrounds = nround, params = c(bestparam, list(eval_metric = "error", objective = "binary:logistic")), verbose = 0)
    time <- proc.time() - ptm
    return(list(mc = cvresult$cverror, time = time, model = trainresult))
}

xgboost.predict <- function(xgboost.intcv.model, pred.obj, pred.obj.group.id) {
    pred <- stats::predict(xgboost.intcv.model$model, t(pred.obj))
    pred_class <- levels(factor(pred.obj.group.id))[as.integer(pred > 0.5) + 1L]
    mc <- mean(pred_class != pred.obj.group.id)
    return(list(pred = pred_class, mc = mc))
}

knn.intcv <- function(kfold = 5, X, y, seed, cv_repeats = 3L, tuneLength = 9L) {
    ptm <- proc.time()
    set.seed(seed)
    ctrl <- caret::trainControl(method = "repeatedcv", repeats = cv_repeats, number = kfold, allowParallel = FALSE)
    knn <- caret::train(x = data.matrix(t(X)), y = factor(y), method = "knn", tuneLength = tuneLength, trControl = ctrl)
    time <- proc.time() - ptm
    return(list(mc = 1 - max(knn$results$Accuracy), time = time, model = knn, cfs = NULL))
}

knn.predict <- function(knn.intcv.model, pred.obj, pred.obj.group.id) {
  pred <- stats::predict(knn.intcv.model$model, newdata = data.matrix(t(pred.obj)))
  mc <- tabulate.ext.err.func(pred, pred.obj.group.id)
  return(list(pred = pred, mc = mc))
}

ranfor.intcv <- function(kfold = 5, X, y, seed, threads = 1L) {
    ptm <- proc.time()
    set.seed(seed)
    control <- caret::trainControl(method = "cv", number = 5, search = "random", classProbs = FALSE, allowParallel = FALSE)
    rf <- caret::train(x = data.matrix(t(X)), y = factor(y), method = "ranger", metric = "Accuracy", tuneLength = 5, preProcess = c("center", "scale"), trControl = control, num.threads = threads)
    time <- proc.time() - ptm
    return(list(mc = 1 - max(rf$results$Accuracy), time = time, model = rf, cfs = NULL))
}

ranfor.predict <- function(ranfor.intcv.model, pred.obj, pred.obj.group.id) {
  pred <- stats::predict(ranfor.intcv.model$model, newdata = t(pred.obj))
  mc <- tabulate.ext.err.func(pred, pred.obj.group.id)
  return(list(pred = pred, mc = mc))
}

tabulate.ext.err.func <- function(pred.obj, obs.grp) {
  mean(as.character(pred.obj) != as.character(obs.grp))
}
