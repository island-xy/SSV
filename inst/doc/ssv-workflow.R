## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", message=FALSE, warning=FALSE,
  eval=requireNamespace('caret',quietly=TRUE) && requireNamespace('e1071',quietly=TRUE) && requireNamespace('preprocessCore',quietly=TRUE) && requireNamespace('ggplot2',quietly=TRUE))

## ----input--------------------------------------------------------------------
library(SSV)
set.seed(41)
x <- matrix(rnorm(60*120,6),60,120,
            dimnames=list(paste0('g',1:60),paste0('s',1:120)))
y <- factor(rep(c('control','case'),60),levels=c('control','case'))
batch <- rep(c('A','B'),each=60)
x[1:8,y=='case'] <- x[1:8,y=='case']+1.5
x[20:40,batch=='B'] <- x[20:40,batch=='B']+0.7
d <- ssv_data(x,y,batch,assay='log_expression')
plans <- ssv_splits(d,n=1,split_combination=c(50,100),
                   batch_time=TRUE,early_batch_id='A',batch_balance=TRUE)

## ----fit----------------------------------------------------------------------
fit <- ml_sum(n=1,data=d,ml=c('knn','svm'),split_combination=c(50,100),
              normalization_methods=c('non','qn'),predefined_splits=plans,
              collect_predictions=TRUE)
ssv_results(fit,summarize=TRUE)

## ----curves, fig.width=7, fig.height=3.5--------------------------------------
result_plot2(fit)

