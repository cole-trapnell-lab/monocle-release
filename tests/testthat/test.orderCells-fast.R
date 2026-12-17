library(monocle)
context("orderCells fast projected-cell tree")

# A DDRTree object built by hand: two parallel arms of centroids joined at
# x = 0, cells beside the arms. `jitter` moves the cells off the regular grid,
# `copies` repeats every cell (cells projected onto one point).
make_ddrtree_cds <- function(jitter, copies = 1) {
  set.seed(1)
  xs <- 0:10
  K <- cbind(rbind(xs, 0), rbind(xs, 1))
  colnames(K) <- paste0("Y_", seq_len(ncol(K)))
  rownames(K) <- NULL
  el <- rbind(cbind(1:10, 2:11), cbind(12:21, 13:22), c(1, 12))
  g <- igraph::graph_from_edgelist(matrix(colnames(K)[el], ncol = 2), directed = FALSE)
  g <- igraph::permute(g, match(igraph::V(g)$name, colnames(K)))
  igraph::E(g)$weight <- apply(igraph::ends(g, igraph::E(g)), 1,
                               function(e) sqrt(sum((K[, e[1]] - K[, e[2]])^2)))
  cx <- seq(0.25, 9.75, by = 0.5)
  Z <- cbind(rbind(cx, 0.2), rbind(cx, 0.8))
  Z <- Z + jitter * matrix(stats::runif(length(Z), -1, 1), nrow = 2)
  Z <- Z[, rep(seq_len(ncol(Z)), each = copies), drop = FALSE]
  n <- ncol(Z)
  colnames(Z) <- paste0("cell", seq_len(n))
  rownames(Z) <- NULL
  expr <- matrix(1, nrow = 5, ncol = n, dimnames = list(paste0("g", 1:5), colnames(Z)))
  cds <- newCellDataSet(as(expr, "sparseMatrix"),
                        phenoData = new("AnnotatedDataFrame", data = data.frame(row.names = colnames(Z))),
                        featureData = new("AnnotatedDataFrame",
                                          data = data.frame(gene_short_name = rownames(expr),
                                                            row.names = rownames(expr))),
                        expressionFamily = VGAM::negbinomial.size())
  cds@reducedDimS <- Z
  cds@reducedDimK <- K
  cds@reducedDimW <- matrix(0, 5, 2)
  cds@reducedDimA <- Z
  cds@minSpanningTree <- g
  cds@cellPairwiseDistances <- as.matrix(dist(t(K)))
  cds@dim_reduce_type <- "DDRTree"
  cds
}

order_both <- function(cds, ...) {
  old <- options(monocle.fast = FALSE)
  on.exit(options(old))
  original <- suppressWarnings(orderCells(cds, ...))
  options(monocle.fast = TRUE)
  fast <- suppressWarnings(orderCells(cds, ...))
  list(original = original, fast = fast)
}

expect_same_ordering <- function(r) {
  expect_identical(pData(r$fast)$Pseudotime, pData(r$original)$Pseudotime)
  expect_identical(pData(r$fast)$State, pData(r$original)$State)
  expect_identical(r$fast@auxOrderingData$DDRTree$pr_graph_cell_proj_dist,
                   r$original@auxOrderingData$DDRTree$pr_graph_cell_proj_dist)
  expect_identical(igraph::as_data_frame(r$fast@auxOrderingData$DDRTree$pr_graph_cell_proj_tree),
                   igraph::as_data_frame(r$original@auxOrderingData$DDRTree$pr_graph_cell_proj_tree))
}

test_that("distinct projected cells give the original ordering", {
  cds <- make_ddrtree_cds(jitter = 0.1)
  expect_same_ordering(order_both(cds))
  expect_same_ordering(order_both(cds, reverse = TRUE))
})

test_that("tied distances fall back to the original code", {
  expect_same_ordering(order_both(make_ddrtree_cds(jitter = 0)))
  expect_same_ordering(order_both(make_ddrtree_cds(jitter = 0, copies = 3)))
})
