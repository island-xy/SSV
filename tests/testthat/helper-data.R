small_data <- function(n = 100, p = 50, counts = FALSE) {
  set.seed(18)
  x <- if (counts) matrix(rpois(n*p, 30), p, n) else matrix(rnorm(n*p, 6), p, n)
  dimnames(x) <- list(paste0("g", seq_len(p)), paste0("s", seq_len(n)))
  y <- factor(rep(c("control", "case"), length.out = n), levels = c("control", "case"))
  b <- rep(c("early", "late"), each = n/2)
  x[1:5,y == "case"] <- x[1:5,y == "case"] + if (counts) 20 else 2
  ssv_data(x, y, b, assay = if (counts) "counts" else "log_expression")
}
