# Faster project2MST() and extract_ddrtree_ordering() for orderCells() on DDRTree
# reductions. This file is collated last, so these definitions replace the ones in
# order_cells.R; the originals are kept as .upstream_* and used as fallbacks.
#
# project2MST builds a dense N x N distance matrix and a complete graph over the
# projected cells, which costs O(N^2) time and memory. Here the exact Euclidean
# minimum spanning tree is computed with a k-d tree (src/monocle2_order_cells.cpp).
# Pseudotime depends on which minimum spanning tree is walked, so two inputs run the
# original project2MST: ties between distinct positions, which leave several trees,
# and cells sharing positions in numbers that could move Pseudotime by more than
# .mc2_coincident_limit of the tree's weight. Below that limit, cells at one position
# join their group's first cell, and Pseudotime can differ by multiples of the
# smallest distance. The tree's edges are kept in the original edge order, and the
# choice between a cell's candidate projections compares distances as dist()
# computes them.
#
# extract_ddrtree_ordering walks the projected tree through numeric arrays instead
# of one igraph call per cell.
#
# Other reduction types run the original extract_ddrtree_ordering;
# options(monocle.fast = FALSE) runs the original code for both functions. On
# igraph >= 2.1, where graph.dfs(neimode=) and nei() are defunct, every call into
# the original code runs the same code with those two calls replaced (dfs(mode=),
# and neighbors() sorted by vertex id); on older igraph the originals are called
# directly.

.upstream_project2MST              <- project2MST
.upstream_extract_ddrtree_ordering <- extract_ddrtree_ordering

.mc2_find_nearest <- findNearestPointOnMST
.mc2_project_line <- projPointOnLine
.mc2_coincident_limit <- 1e-3

.mc2_use_fast <- function() isTRUE(getOption("monocle.fast", TRUE))

.mc2_modern_igraph <- function() utils::packageVersion("igraph") >= "2.1.0"

.mc2_traverse <- function(tree, root_cell) {
  if (.mc2_modern_igraph()) {
    igraph::dfs(tree, root = root_cell, mode = "all", unreachable = FALSE, father = TRUE)
  } else {
    suppressWarnings(igraph::graph.dfs(tree, root = root_cell, neimode = "all",
                                       unreachable = FALSE, father = TRUE))
  }
}

# Upstream's extract_ddrtree_ordering. On igraph >= 2.1 its graph.dfs(neimode=)
# call is defunct, so the same body runs with that one call replaced by dfs(mode=).
.mc2_fallback_extract_ddrtree_ordering <- function(cds, root_cell, verbose = T) {
  if (!.mc2_modern_igraph()) {
    return(.upstream_extract_ddrtree_ordering(cds, root_cell, verbose))
  }
  dp <- cellPairwiseDistances(cds)
  dp_mst <- minSpanningTree(cds)

  curr_state <- 1

  states = rep(1, ncol(dp))
  names(states) <- V(dp_mst)$name

  pseudotimes = rep(0, ncol(dp))
  names(pseudotimes) <- V(dp_mst)$name

  parents = rep(NA, ncol(dp))
  names(parents) <- V(dp_mst)$name

  mst_traversal <- .mc2_traverse(dp_mst, root_cell)
  mst_traversal$father <- as.numeric(mst_traversal$father)
  curr_state <- 1

  for (i in 1:length(mst_traversal$order)){
    curr_node = mst_traversal$order[i]
    curr_node_name = V(dp_mst)[curr_node]$name

    if (is.na(mst_traversal$father[curr_node]) == FALSE){
      parent_node = mst_traversal$father[curr_node]
      parent_node_name = V(dp_mst)[parent_node]$name
      parent_node_pseudotime = pseudotimes[parent_node_name]
      parent_node_state = states[parent_node_name]
      curr_node_pseudotime = parent_node_pseudotime + dp[curr_node_name, parent_node_name]
      if (degree(dp_mst, v=parent_node_name) > 2){
        curr_state <- curr_state + 1
      }
    }else{
      parent_node = NA
      parent_node_name = NA
      curr_node_pseudotime = 0
    }

    curr_node_state = curr_state
    pseudotimes[curr_node_name] <- curr_node_pseudotime
    states[curr_node_name] <- curr_node_state
    parents[curr_node_name] <- parent_node_name
  }

  ordering_df <- data.frame(sample_name = names(states),
                            cell_state = factor(states),
                            pseudo_time = as.vector(pseudotimes),
                            parent = parents)
  row.names(ordering_df) <- ordering_df$sample_name
  return(ordering_df)
}

extract_ddrtree_ordering <- function(cds, root_cell, verbose = T) {
  if (!.mc2_use_fast() || !identical(cds@dim_reduce_type, "DDRTree")) {
    return(.mc2_fallback_extract_ddrtree_ordering(cds, root_cell, verbose))
  }
  dp <- cellPairwiseDistances(cds)
  dp_mst <- minSpanningTree(cds)
  vertex_names <- igraph::V(dp_mst)$name

  use_dp_matrix <- is.matrix(dp) &&
    nrow(dp) == length(vertex_names) &&
    ncol(dp) == length(vertex_names) &&
    all(vertex_names %in% rownames(dp)) &&
    all(vertex_names %in% colnames(dp))

  n_vertices <- length(vertex_names)
  states <- rep(1L, n_vertices)
  pseudotimes <- numeric(n_vertices)
  parents <- rep(NA_integer_, n_vertices)

  traversal <- .mc2_traverse(dp_mst, root_cell)
  traversal_father <- as.numeric(traversal$father)
  traversal_order <- as.numeric(traversal$order)
  vertex_degree <- igraph::degree(dp_mst)
  edge_weight_by_vertex <- NULL
  if (!use_dp_matrix) {
    edge_df <- igraph::as_data_frame(dp_mst, what = "edges")
    edge_from <- match(edge_df$from, vertex_names)
    edge_to <- match(edge_df$to, vertex_names)
    edge_key <- pmin(edge_from, edge_to) +
      as.double(n_vertices) * (pmax(edge_from, edge_to) - 1)

    has_parent <- !is.na(traversal_father)
    child_idx <- seq_along(traversal_father)[has_parent]
    child_key <- pmin(child_idx, traversal_father[has_parent]) +
      as.double(n_vertices) * (pmax(child_idx, traversal_father[has_parent]) - 1)

    edge_weight_by_vertex <- rep(NA_real_, n_vertices)
    edge_weight_by_vertex[has_parent] <- edge_df$weight[match(child_key, edge_key)]
    if (anyNA(edge_weight_by_vertex[has_parent])) {
      stop("Projected MST edge weights could not be aligned to DFS parents")
    }
  }

  curr_state <- 1
  for (i in seq_along(traversal_order)) {
    curr_node <- traversal_order[i]
    parent_node <- traversal_father[curr_node]
    if (!is.na(parent_node)) {
      edge_dist <- if (use_dp_matrix) {
        dp[vertex_names[curr_node], vertex_names[parent_node]]
      } else {
        edge_weight_by_vertex[curr_node]
      }
      curr_pseudotime <- pseudotimes[parent_node] + edge_dist
      if (vertex_degree[[parent_node]] > 2) curr_state <- curr_state + 1
    } else {
      parent_node <- NA_integer_
      curr_pseudotime <- 0
    }
    pseudotimes[curr_node] <- curr_pseudotime
    states[curr_node] <- curr_state
    parents[curr_node] <- parent_node
  }

  parent_names <- rep(NA_character_, n_vertices)
  has_parent_name <- !is.na(parents)
  parent_names[has_parent_name] <- vertex_names[parents[has_parent_name]]

  ordering_df <- data.frame(sample_name = vertex_names,
                            cell_state = factor(states),
                            pseudo_time = pseudotimes,
                            parent = parent_names)
  row.names(ordering_df) <- ordering_df$sample_name
  ordering_df
}

# The minimum spanning tree of the projected cells, with upstream's edge weights,
# or NULL when upstream's own choice among trees could matter. Rows of `coords`
# are cells.
.mc2_cell_tree <- function(coords) {
  if (nrow(coords) < 3L) return(NULL)
  exact <- monocle2_emst_cpp(coords)
  if (!is.finite(exact$shortest) || !exact$unique) return(NULL)
  coincident <- sum(exact$length == 0)
  if (coincident * exact$shortest > .mc2_coincident_limit * sum(exact$length)) return(NULL)
  list(from = exact$from, to = exact$to, weight = exact$length + exact$shortest)
}

# Upstream's project2MST. On igraph >= 2.1 its nei() call is defunct, so the same
# body runs with that one lookup replaced: V(dp_mst)[nei(v, mode = "all")] lists
# the neighbours in ascending vertex id, as sort(neighbors()) does.
.mc2_fallback_project2MST <- function(cds, Projection_Method) {
  if (!.mc2_modern_igraph()) {
    return(.upstream_project2MST(cds, Projection_Method))
  }
  dp_mst <- minSpanningTree(cds)
  Z <- reducedDimS(cds)
  Y <- reducedDimK(cds)

  cds <- findNearestPointOnMST(cds)
  closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex

  closest_vertex_names <- colnames(Y)[closest_vertex]
  closest_vertex_df <- as.matrix(closest_vertex)
  row.names(closest_vertex_df) <- row.names(closest_vertex)

  tip_leaves <- names(which(degree(dp_mst) == 1))
  vertex_names <- igraph::V(dp_mst)$name

  if(!is.function(Projection_Method)) {
    P <- Y[, closest_vertex]
  }
  else{
    P <- matrix(rep(0, length(Z)), nrow = nrow(Z)) #Y
    for(i in 1:length(closest_vertex)) {
      neighbors <- vertex_names[sort(unique(as.integer(
        igraph::neighbors(dp_mst, closest_vertex_names[i], mode = "all"))))]
      projection <- NULL
      distance <- NULL
      Z_i <- Z[, i]

      for(neighbor in neighbors) {
        if(closest_vertex_names[i] %in% tip_leaves) {
          tmp <- projPointOnLine(Z_i, Y[, c(closest_vertex_names[i], neighbor)])
        }
        else {
          tmp <- Projection_Method(Z_i, Y[, c(closest_vertex_names[i], neighbor)])
        }
        projection <- rbind(projection, tmp)
        distance <- c(distance, dist(rbind(Z_i, tmp)))
      }
      if(!is(projection, 'matrix'))
        projection <- as.matrix(projection)
      P[, i] <- projection[which(distance == min(distance))[1], ]
    }
  }

  colnames(P) <- colnames(Z)

  dp <- as.matrix(dist(t(P)))

  min_dist = min(dp[dp!=0])
  dp <- dp + min_dist
  diag(dp) <- 0

  cellPairwiseDistances(cds) <- dp
  gp <- suppressWarnings(graph.adjacency(dp, mode = "undirected", weighted = TRUE))
  dp_mst <- suppressWarnings(minimum.spanning.tree(gp))

  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_tree <- dp_mst
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_dist <- P
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex <- closest_vertex_df

  cds
}

# dist(rbind(a, b)): squared differences added left to right in double, then sqrt.
.mc2_dist2 <- function(a, b) sqrt(Reduce(`+`, (b - a) * (b - a), 0))

project2MST <- function(cds, Projection_Method) {
  if (!.mc2_use_fast() || !is.function(Projection_Method)) {
    return(.mc2_fallback_project2MST(cds, Projection_Method))
  }
  dp_mst <- minSpanningTree(cds)
  Z <- reducedDimS(cds)
  Y <- reducedDimK(cds)

  cds <- .mc2_find_nearest(cds)
  closest_vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex

  closest_vertex_names <- colnames(Y)[closest_vertex]
  closest_vertex_df <- as.matrix(closest_vertex)
  row.names(closest_vertex_df) <- row.names(closest_vertex)

  graph_vertex_names <- igraph::V(dp_mst)$name
  neighbour_names <- igraph::as_adj_list(dp_mst, mode = "all")
  neighbour_names <- lapply(neighbour_names, function(v) graph_vertex_names[as.integer(v)])
  names(neighbour_names) <- graph_vertex_names
  is_tip_leaf <- stats::setNames(igraph::degree(dp_mst) == 1, graph_vertex_names)

  P <- matrix(0, nrow = nrow(Z), ncol = ncol(Z))
  for (i in seq_along(closest_vertex)) {
    center_name <- closest_vertex_names[i]
    neighbours <- neighbour_names[[center_name]]
    projection <- matrix(0, nrow = length(neighbours), ncol = nrow(Z))
    distance <- numeric(length(neighbours))
    Z_i <- Z[, i]
    project <- if (is_tip_leaf[[center_name]]) .mc2_project_line else Projection_Method

    for (j in seq_along(neighbours)) {
      point <- project(Z_i, Y[, c(center_name, neighbours[j])])
      projection[j, ] <- point
      distance[j] <- .mc2_dist2(Z_i, point)
    }
    P[, i] <- projection[which(distance == min(distance))[1], ]
  }

  cell_names <- colnames(Z)
  colnames(P) <- cell_names
  tree <- .mc2_cell_tree(t(P))
  if (is.null(tree)) return(.mc2_fallback_project2MST(cds, Projection_Method))
  from <- pmin(tree$from, tree$to)
  to <- pmax(tree$from, tree$to)
  ord <- order(from, to)
  tree <- list(from = from[ord], to = to[ord], weight = tree$weight[ord])

  projected_tree <- igraph::make_empty_graph(n = length(cell_names), directed = FALSE)
  igraph::V(projected_tree)$name <- cell_names
  projected_tree <- igraph::add_edges(projected_tree,
                                      as.vector(rbind(tree$from, tree$to)),
                                      attr = list(weight = tree$weight))

  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_tree <- projected_tree
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_dist <- P
  cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex <- closest_vertex_df
  cds
}
