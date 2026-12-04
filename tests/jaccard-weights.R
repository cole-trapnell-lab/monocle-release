# Regression tests for Jaccard weights. Assisted-by: OpenAI Codex.
library(monocle)

neighbors <- rbind(c(2, 3, 4), c(1, 5, 6), c(1, 2, 4),
                   c(1, 3, 5), c(1, 2, 6), c(2, 4, 5))
weighted <- monocle:::jaccard_coeff(neighbors, TRUE)
unweighted <- monocle:::jaccard_coeff(neighbors, FALSE)

# The three targets of cell 1 share 0, 2 and 1 neighbors with it.
# Their Jaccard coefficients are 0, 1/2 and 1/5. The maximum is 1/2.
stopifnot(isTRUE(all.equal(weighted[1:3, 3], c(0, 1, 0.4))),
          all(weighted[, 1] == rep(seq_len(nrow(neighbors)), each = ncol(neighbors))),
          all(weighted[, 2] == as.vector(t(neighbors))),
          identical(weighted[, 1:2], unweighted[, 1:2]),
          all(unweighted[, 3] == 1))

# All adjacent pairs on a four-cell cycle have disjoint neighbor sets.
cycle <- rbind(c(2, 3), c(1, 4), c(4, 1), c(3, 2))
zero <- monocle:::jaccard_coeff(cycle, TRUE)
stopifnot(nrow(zero) == length(cycle), all(zero[, 3] == 0))
