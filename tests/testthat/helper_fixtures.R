

# ---------------------------------------------------------------------------
# Synthetic microdata
# ---------------------------------------------------------------------------

# Deterministic microdata: two hierarchical geographic levels (REG > DEP),
# a rare age group and a rare department so that small counts appear in the
# detailed tables.
make_microdata <- function(n = 600, seed = 2024) {
  withr::with_seed(seed, {
    geo <- data.frame(
      REG = c("R1", "R1", "R2", "R2", "R2"),
      DEP = c("D11", "D12", "D21", "D22", "D23"),
      w   = c(40, 25, 20, 10, 5)
    )
    idx <- sample(nrow(geo), n, replace = TRUE, prob = geo$w)
    data.frame(
      SEXE = sample(c("F", "H"), n, replace = TRUE),
      AGE  = sample(c("A1", "A2", "A3", "A4"), n, replace = TRUE,
                    prob = c(0.55, 0.30, 0.12, 0.03)),
      REG  = geo$REG[idx],
      DEP  = geo$DEP[idx],
      VAL  = round(stats::runif(n, 0, 100), 2),
      stringsAsFactors = FALSE
    )
  })
}

# Same microdata with individual record keys (column rkey).
make_keyed_microdata <- function(n = 600, seed = 2024) {
  withr::with_seed(seed + 1, build_individual_keys(make_microdata(n, seed)))
}

# Five records with known keys: every cell of SEXE x AGE can be computed by hand.
mini_microdata <- function() {
  data.frame(
    SEXE = c("F", "F", "H", "H", "H"),
    AGE  = c("A", "B", "A", "A", "B"),
    rkey = c(0.10, 0.20, 0.30, 0.40, 0.45),
    VAL  = c(10, 20, 30, 40, 50),
    stringsAsFactors = FALSE
  )
}

# Four records with a REG > DEP hierarchy; some SEXE x GEO cells are empty.
mini_hrc_microdata <- function() {
  data.frame(
    REG  = c("R1", "R1", "R1", "R2"),
    DEP  = c("D11", "D11", "D12", "D21"),
    SEXE = c("F", "H", "F", "H"),
    rkey = c(0.1, 0.2, 0.3, 0.4),
    stringsAsFactors = FALSE
  )
}

# Frequency table in the format returned by compute_frequencies().
make_freq <- function(i, N) {
  data.frame(i = i, N = N, p_hat = N / sum(N))
}

# Transition table (data.frame) as used by the ratio-precision functions.
make_ptab_df <- function(D, V, js = 0) {
  as.data.frame(ptable::create_cnt_ptable(D = D, V = V, js = js)@pTable)
}

# ---------------------------------------------------------------------------
# Utilities
# ---------------------------------------------------------------------------

# Evaluates `expr` while silencing what chatty functions print with
# cat()/print() and emit with message(); returns the value of `expr`.
quietly <- function(expr) {
  value <- NULL
  utils::capture.output(value <- suppressMessages(expr))
  value
}

# ---------------------------------------------------------------------------
# Reference implementations (oracles) written independently of the package
# ---------------------------------------------------------------------------

# Perturbed value of a cell: the row of the transition matrix is the original
# count (capped at the last row), and the cell key selects the deviation whose
# cumulative probability interval contains it.
ckm_lookup <- function(count, ckey, ptab) {
  pt <- as.data.frame(ptab@pTable)
  row_i <- min(count, max(pt$i))
  hit <- pt[pt$i == row_i & pt$p_int_lb <= ckey & ckey <= pt$p_int_ub, ]
  count + hit$v[1]
}

# P(X' = j | X = k); counts above the last row use its deviations.
transition_prob <- function(ptab, k, j) {
  pt <- as.data.frame(ptab@pTable)
  top <- max(pt$i)
  p <- if (k <= top) {
    pt$p[pt$i == k & pt$j == j]
  } else {
    pt$p[pt$i == top & pt$v == j - k]
  }
  if (length(p) == 0) 0 else p
}

# P(X = i | X' = j) by the Bayes formula, with p_hat as the prior.
# Count values absent from `freq` have a prior probability of zero.
posterior_prob <- function(ptab, freq, i, j) {
  joint <- vapply(
    seq_len(nrow(freq)),
    function(r) freq$p_hat[r] * transition_prob(ptab, freq$i[r], j),
    numeric(1)
  )
  sum(joint[freq$i == i]) / sum(joint)
}

# A priori P(|R - R'| >= beta) for R = fun(A, B), by direct enumeration of the
# joint perturbations of A and B (independent cell keys).
ratio_precision_prior <- function(A, B, ptab, beta,
                                  fun = function(a, b) a / b * 100) {
  top <- max(ptab$i)
  ra <- ptab[ptab$i == min(A, top), c("v", "p")]
  rb <- ptab[ptab$i == min(B, top), c("v", "p")]
  g <- expand.grid(a = seq_len(nrow(ra)), b = seq_len(nrow(rb)))
  w <- ra$p[g$a] * rb$p[g$b]
  R <- fun(A, B)
  Rp <- fun(A + ra$v[g$a], B + rb$v[g$b])
  delta <- ifelse(is.nan(Rp) | is.infinite(Rp), R, abs(R - Rp))
  sum(w[delta >= beta]) / sum(w)
}
