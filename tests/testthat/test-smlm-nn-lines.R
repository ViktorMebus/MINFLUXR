# NN-line overlay (build_nn_segments, .nn_pairs_scoped in R/smlm_nn.R): options come
# from smlm_nn_options(), never from Shiny's input directly.

.nn_df <- function() {
  set.seed(5)
  df <- sim_smlm_traces(grid_molecules(6, 70), blink_mean = 1, sigma = 5,
                        dcr = rep(c(0.3, 0.62), 18))
  df <- apply_clustering_pipeline(df, smlm_settings(enable_clustering = TRUE, enable_two_color = TRUE))
  df <- attach_channel_colors(df)
  df$color <- df$channel_color
  df
}

test_that("NN options are read once with defaults", {
  o <- smlm_nn_options(list())
  expect_equal(o$nn_k, 4); expect_identical(o$nn_mplex_scope, "within")
  expect_false(o$deblinked); expect_equal(o$distance_range, c(0, Inf))
  expect_false(o$within_cluster2); expect_equal(o$label_offset, 5)
  o2 <- smlm_nn_options(list(nn_within_cluster2 = TRUE))   # needs median clustering on too
  expect_false(o2$within_cluster2)
  rv <- shiny::reactiveValues(nn_k = 2, enable_clustering = TRUE)
  expect_equal(shiny::isolate(smlm_nn_options(rv))[c("nn_k", "deblinked")], list(nn_k = 2, deblinked = TRUE))
})

test_that("NN lines honour the channel scope and the distance range", {
  df <- .nn_df()
  base <- list(nn_k = 2, deblinked = TRUE, distance_range = c(0, Inf), label_offset = 5)
  within <- build_nn_segments(df, modifyList(base, list(nn_mplex_scope = "within")))$edges
  across <- build_nn_segments(df, modifyList(base, list(nn_mplex_scope = "across")))$edges
  expect_true(all(within$ch1 == within$ch2))
  expect_true(all(across$ch1 != across$ch2))
  # molecules sit 70 nm apart (99 nm on the diagonal, reached with 6 neighbours):
  # an 85 nm limit keeps the first and drops the second
  full  <- build_nn_segments(df, modifyList(base, list(nn_k = 6, nn_mplex_scope = "all")))$edges
  short <- build_nn_segments(df, modifyList(base, list(nn_k = 6, nn_mplex_scope = "all", distance_range = c(0, 85))))$edges
  expect_true(any(full$dist > 85))
  expect_gt(nrow(short), 0)
  expect_true(all(short$dist <= 85))
  # molecules (de-blinked) give fewer endpoints than traces
  per_mol <- build_nn_segments(df, modifyList(base, list(nn_mplex_scope = "all")))
  per_tid <- build_nn_segments(df, modifyList(base, list(deblinked = FALSE, nn_mplex_scope = "all")))
  expect_lt(nrow(per_mol$edges), nrow(per_tid$edges))
})

# ── Minimum spanning tree (emst_edges, .mst_pairs_scoped) ─────────────────────

# Brute-force reference: Prim on the full distance matrix.
.ref_mst_length <- function(P) {
  D <- unname(as.matrix(stats::dist(P))); n <- nrow(P)
  in_t <- c(TRUE, rep(FALSE, n - 1L)); best <- D[1, ]; tot <- 0
  for (it in seq_len(n - 1L)) {
    best[in_t] <- Inf; j <- which.min(best); tot <- tot + best[j]
    in_t[j] <- TRUE; best <- pmin(best, D[j, ])
  }
  tot
}
# A tree on n points has n - 1 edges and connects everything.
.is_spanning <- function(E, n) {
  if (nrow(E) != n - 1L) return(FALSE)
  par <- seq_len(n)
  f <- function(i) { while (par[i] != i) i <- par[i]; i }
  for (r in seq_len(nrow(E))) par[f(E[r, 1])] <- f(E[r, 2])
  length(unique(vapply(seq_len(n), f, numeric(1)))) == 1L
}

test_that("the spanning tree is the exact minimum, by Prim and by Delaunay", {
  set.seed(11)
  for (d in 2:3) {
    small <- matrix(runif(300 * d, 0, 2000), ncol = d)       # Prim path
    E <- emst_edges(small)
    expect_true(.is_spanning(E, nrow(small)))
    expect_equal(sum(E[, 3]), .ref_mst_length(small), tolerance = 1e-9)
    big <- matrix(runif(2500 * d, 0, 5000), ncol = d)        # Delaunay + Kruskal path
    E <- emst_edges(big)
    expect_true(.is_spanning(E, nrow(big)))
    expect_equal(sum(E[, 3]), .ref_mst_length(big), tolerance = 1e-9)
  }
})

test_that("3D data gives a 3D tree; a flat z gives the 2D tree", {
  set.seed(12)
  xy <- matrix(runif(400, 0, 1000), ncol = 2)
  z  <- runif(200, 0, 600)
  E3 <- emst_edges(cbind(xy, z))
  expect_equal(sum(E3[, 3]), .ref_mst_length(cbind(xy, z)), tolerance = 1e-9)
  expect_gt(sum(E3[, 3]), .ref_mst_length(xy))               # z adds length
  E0 <- emst_edges(cbind(xy, 0))                              # 2D data stored with z = 0
  expect_equal(sum(E0[, 3]), .ref_mst_length(xy), tolerance = 1e-9)
})

test_that("degenerate inputs still give a spanning tree", {
  set.seed(13)
  xy <- matrix(runif(4000, 0, 3000), ncol = 2)
  # duplicates are joined by 0 nm edges, every row stays in the tree
  dupd <- rbind(xy, xy[1:30, ])
  E <- emst_edges(dupd)
  expect_true(.is_spanning(E, nrow(dupd)))
  expect_equal(sum(E[, 3] == 0), 30)
  expect_equal(sum(E[, 3]), .ref_mst_length(xy), tolerance = 1e-9)
  # collinear in 2D and coplanar (tilted) in 3D, above the Prim size limit
  t <- runif(2000, 0, 5000)
  E <- emst_edges(cbind(t, 2 * t))
  expect_true(.is_spanning(E, 2000))
  expect_equal(sum(E[, 3]), sqrt(5) * diff(range(t)), tolerance = 1e-9)
  pl <- cbind(xy, xy[, 1] * 0.3 + xy[, 2] * 0.2)
  E <- emst_edges(pl)
  expect_true(.is_spanning(E, nrow(pl)))
  expect_equal(sum(E[, 3]), .ref_mst_length(pl), tolerance = 1e-9)
  # tiny sets
  expect_equal(nrow(emst_edges(matrix(c(0, 0, 0, 3, 4, 0), 2, byrow = TRUE))), 1L)
  expect_equal(emst_edges(matrix(c(0, 0, 0, 3, 4, 0), 2, byrow = TRUE))[1, 3], 5)
  expect_equal(nrow(emst_edges(matrix(1, 1, 3))), 0L)
})

test_that("MST lines: one tree per channel for Within, one tree for All", {
  df <- .nn_df()
  base <- list(connect = "mst", deblinked = TRUE, distance_range = c(0, Inf), label_offset = 5)
  n_mol <- length(unique(df$cluster[df$cluster > 0]))
  n_ch  <- length(unique(df$channel))
  within <- build_nn_segments(df, modifyList(base, list(nn_mplex_scope = "within")))$edges
  all    <- build_nn_segments(df, modifyList(base, list(nn_mplex_scope = "all")))$edges
  expect_true(all(within$ch1 == within$ch2))
  expect_equal(nrow(within), n_mol - n_ch)                   # a forest of n_ch trees
  expect_equal(nrow(all), n_mol - 1L)                        # one tree
  # Between has no tree form and draws as Within
  across <- build_nn_segments(df, modifyList(base, list(nn_mplex_scope = "across")))$edges
  expect_equal(nrow(across), nrow(within))
})

test_that("Within Median Cluster only searches inside each cluster2 and skips id 0", {
  # two tight clusters 40 nm apart (uneven spacing, so no ties), plus unclustered points
  a  <- cbind(c(0, 10, 22, 30), 0)
  b  <- cbind(c(70, 78, 90, 100), 0)
  u  <- cbind(c(35, 200, 400), c(0, 0, 0))
  xy <- rbind(a, b, u)
  df <- data.frame(tid = seq_len(nrow(xy)), x = xy[, 1], y = xy[, 2], z = 0,
                   color = "black", cluster2 = c(rep(1L, 4), rep(2L, 4), rep(0L, 3)))
  for (mode in c("knn", "mst")) {
    o <- list(connect = mode, nn_k = 1, deblinked = FALSE, distance_range = c(0, Inf),
              within_cluster2 = TRUE, label_offset = 5)
    ed <- build_nn_segments(df, o)$edges
    c2 <- function(x) df$cluster2[match(x, df$x)]
    expect_true(all(c2(ed$x1) == c2(ed$x2)))                 # never across clusters
    expect_false(any(c2(ed$x1) == 0 | c2(ed$x2) == 0))       # never to unclustered points
    # the end point at x = 30 has the unclustered point at 35 as its global NN;
    # inside its cluster its neighbour is x = 22, which must still be drawn
    expect_true(any((ed$x1 == 30 & ed$x2 == 22) | (ed$x1 == 22 & ed$x2 == 30)))
    # k = 1: two mutual pairs per cluster; tree: 3 edges per cluster
    expect_equal(nrow(ed), if (mode == "mst") 6L else 4L)
  }
})

test_that("the NN table between Median Clusters uses 3D distances", {
  # cluster medians: 2 is nearest to 1 in XY (30 nm) but 400 nm away in z; 3 is nearest in 3D
  df <- data.frame(x = c(0, 30, 100, 5), y = 0, z = c(0, 400, 0, 0), cluster2 = c(1L, 2L, 3L, 0L))
  tb <- cluster2_nn_table(df, k = 1)
  expect_equal(tb$target_cluster2[tb$source_cluster2 == 1], 3L)
  expect_equal(tb$distance[tb$source_cluster2 == 1], 100)
  expect_false(any(c(tb$source_cluster2, tb$target_cluster2) == 0))
  expect_equal(tb$target_z[tb$source_cluster2 == 1], 0)
  # no z column: XY distances; k above the cluster count is clamped; range filters
  flat <- cluster2_nn_table(df[, c("x", "y", "cluster2")], k = 9)
  expect_equal(nrow(flat), 6L)
  expect_equal(min(flat$distance), 30)
  expect_true(all(cluster2_nn_table(df, k = 2, range = c(0, 150))$distance <= 150))
  # nothing to report: an empty table with the same columns
  expect_equal(nrow(cluster2_nn_table(df[1, ], k = 1)), 0L)
  expect_named(cluster2_nn_table(df[1, ], k = 1), names(tb))
})
