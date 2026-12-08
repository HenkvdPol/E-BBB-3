# File with additional functions
#
# The e-value test of framework.tex (Additional_files/framework.pdf) with Bayesian borrowing.
#   Part 1. The e-value: priors on (p0, 1], block factors, futility.
#   Part 2. Borrowing models: none, one-way EXNEX and two-way EXNEX.
#   Part 3. Simulation of the trial in calendar time.
#   Part 4. Summaries and figures.
#
# Under the conditional null response bound p <= p0, Part 1 gives the type I error guarantee:
# every prior must lie on (p0, 1], sum to 1, be chosen before the block and stay fixed during
# it. Part 2 only decides which prior that is, so it changes power, never validity.

# Necessary libraries (ggplot2 is loaded in the figure functions only)
library(Matrix)


################################################################################
################################################################################
# Part 1. The e-value
################################################################################
################################################################################

################################################################################
# Grid of theta = logit(p) on which all priors and posteriors live
################################################################################
theta_grid <- function(p0, h = 0.05, range = c(-10, 6)){
  # p0 = null response rate. logit(p0) is put on a cell boundary, so that every
  #      cell lies entirely below or entirely above p0.
  # h = width of the cells on the logit scale
  # range = smallest and largest theta

  # Cell numbers g: the cell (logit(p0) + (g - 1) h, logit(p0) + g h)
  g <- seq(ceiling((range[1] - qlogis(p0)) / h + 0.5),
           floor((range[2] - qlogis(p0)) / h + 0.5))
  theta <- qlogis(p0) + (g - 0.5) * h
  p <- plogis(theta)

  # The cells above p0 form the support of the priors of the e-value.
  above <- g >= 1

  grid <- list(theta = theta, lower = theta - h / 2, upper = theta + h / 2,
               p = p, h = h, p0 = p0, range = range, above = above,
               support = p[above])

  # Log likelihood ratio against p0 of one response (l1) and one non-response (l0)
  grid$l1 <- log(p[above] / p0)
  grid$l0 <- log((1 - p[above]) / (1 - p0))

  return(grid)
}

################################################################################
# Probability of every grid cell under a normal distribution
################################################################################
norm_cells <- function(grid, mean, sd){
  # grid = theta grid (theta_grid)
  # mean, sd = mean(s) and standard deviation(s) of the normal distribution(s)
  # Returns a (cells x distributions) matrix; every column sums to 1 over the grid.
  G <- length(grid$theta)
  M <- max(length(mean), length(sd))
  mean <- rep(rep_len(mean, M), each = G)
  sd <- rep(rep_len(sd, M), each = G)

  # Standardised cell boundaries
  a <- (rep(grid$lower, M) - mean) / sd
  b <- (rep(grid$upper, M) - mean) / sd

  # For cells in the upper tail we use upper-tail probabilities (more accurate).
  P <- ifelse(a > 0,
              pnorm(a, lower.tail = FALSE) - pnorm(b, lower.tail = FALSE),
              pnorm(b) - pnorm(a))
  P <- matrix(P, G, M)

  return(sweep(P, 2, colSums(P), "/"))
}

################################################################################
# Largest value in every row of a matrix
################################################################################
row_max <- function(x){
  return(x[cbind(seq_len(nrow(x)), max.col(x, ties.method = "first"))])
}

################################################################################
# Check that priors meet the conditions of the e-value
################################################################################
check_priors <- function(w, grid, tol = 1e-9){
  # w = matrix of prior weights, one row per basket, one column per support point
  # grid = theta grid
  # The only requirements of the type I error guarantee: support in (p0, 1] and
  # finite weights >= 0 that sum to 1.
  if(!all(grid$support > grid$p0 & grid$support <= 1)){
    stop("prior support must lie in (p0, 1]")
  }
  if(!is.matrix(w) || ncol(w) != length(grid$support)){
    stop("prior weights must be a matrix with one column per support point")
  }
  if(any(!is.finite(w)) || any(w < 0)){
    stop("prior weights must be finite and >= 0")
  }
  if(any(abs(rowSums(w) - 1) > tol)){
    stop("prior weights must sum to 1")
  }
  invisible(TRUE)
}

################################################################################
# The prior of framework.tex eq. (8): the posterior restricted to (p0, 1]
################################################################################
restrict <- function(logpost, grid){
  # logpost = (baskets x cells) log posterior on the grid, up to a constant per row
  # grid = theta grid
  lw <- logpost[, grid$above, drop = FALSE]

  # Normalise the weights on the cells above p0
  w <- exp(lw - row_max(lw))
  w <- w / rowSums(w)

  check_priors(w, grid)
  return(w)
}

################################################################################
# Log block factor of the e-value
################################################################################
log_factor <- function(w, y, n, grid){
  # w = prior weights, one row per block
  # y, n = responses and patients in the block (n = 0 gives factor 1)
  # grid = theta grid, or the futility side (futility_side) for the futility e-value
  # The factor is sum_g w_g (p_g / p0)^y ((1 - p_g) / (1 - p0))^(n - y).
  # 0 log 0 = 0: a support point at p = 1 (or q = 0 for futility, e.g. the oracle at a
  # true rate of 1 or 0) has factor 1 for zero non-responses (or zero responses).
  t1 <- outer(y, grid$l1)
  t0 <- outer(n - y, grid$l0)
  t1[y == 0, ] <- 0
  t0[n - y == 0, ] <- 0
  lr <- t1 + t0
  m <- row_max(lr)
  return(m + log(rowSums(w * exp(lr - m))))
}

################################################################################
# Scaled Beta with the same mean and variance as the restricted posterior
################################################################################
scaled_beta <- function(w, grid){
  # w = restricted posterior weights (one row per basket)
  # grid = theta grid
  # Benchmark (decision D4): p = p0 + (1 - p0) u with u ~ Beta(a, b), put on the same
  # cells. It is another prior on (p0, 1], so the validity is unaffected.
  p0 <- grid$p0

  # Mean and variance of u = (p - p0) / (1 - p0)
  m <- as.vector(w %*% grid$support)
  s2 <- as.vector(w %*% grid$support^2)
  u <- (m - p0) / (1 - p0)
  uv <- (s2 - m^2) / (1 - p0)^2
  u <- pmin(pmax(u, 1e-6), 1 - 1e-6)
  uv <- pmin(pmax(uv, 1e-12), u * (1 - u) * (1 - 1e-6))

  # Beta parameters with this mean and variance
  sz <- u * (1 - u) / uv - 1
  a <- u * sz
  b <- (1 - u) * sz

  # Probability of every cell: differences of the Beta distribution function
  ub <- c((plogis(grid$lower[grid$above]) - p0) / (1 - p0), 1)
  out <- t(vapply(seq_along(a), function(i){diff(pbeta(ub, a[i], b[i]))},
                  numeric(length(grid$support))))
  out <- pmax(out, 0)
  out <- out / rowSums(out)

  check_priors(out, grid)
  return(out)
}

################################################################################
# Futility: support of the futility e-value (testing p >= p1)
################################################################################
futility_side <- function(grid, p1){
  # grid = theta grid
  # p1 = reference alternative. The futility e-value tests H1: P(Y = 1 | past) >= p1
  #      with priors on [0, p1); stop for futility when it reaches 1/beta. Then
  #      P(futility stop) <= beta whenever H1 holds (framework.tex, Proposition 2).
  # The grid is aligned at logit(p0), so the support is the cell midpoints below p1.
  if(p1 <= grid$p0){
    stop("futility needs p1 > p0")
  }
  keep <- grid$p < p1
  q <- grid$p[keep]

  return(list(p1 = p1, keep = keep, support = q,
              l1 = log(q / p1), l0 = log((1 - q) / (1 - p1))))
}

################################################################################
# Futility: check the futility priors
################################################################################
check_priors_below <- function(w, fut, tol = 1e-9){
  # w = futility prior weights; fut = futility side (futility_side)
  if(!all(fut$support >= 0 & fut$support < fut$p1)){
    stop("futility prior support must lie in [0, p1)")
  }
  if(!is.matrix(w) || ncol(w) != length(fut$support)){
    stop("futility prior weights must have one column per support point")
  }
  if(any(!is.finite(w)) || any(w < 0)){
    stop("futility prior weights must be finite and >= 0")
  }
  if(any(abs(rowSums(w) - 1) > tol)){
    stop("futility prior weights must sum to 1")
  }
  invisible(TRUE)
}

################################################################################
# Futility: the posterior restricted to [0, p1)
################################################################################
restrict_below <- function(logpost, fut){
  # logpost = (baskets x cells) log posterior on the grid
  # fut = futility side. The futility block factor is log_factor(w, y, n, fut).
  lw <- logpost[, fut$keep, drop = FALSE]
  w <- exp(lw - row_max(lw))
  w <- w / rowSums(w)

  check_priors_below(w, fut)
  return(w)
}


################################################################################
################################################################################
# Part 2. Borrowing models
#
# Every model ("engine") is a list with a function posterior(Y, N, need, seed):
#   Y, N = (data states x baskets) responses and patients;
#   need = (data states x baskets) TRUE where the posterior is needed.
# It returns logpost[state, basket, cell], the log posterior of theta given ALL data
# of the state (NA where need is FALSE), and pex = P(basket exchangeable | data).
################################################################################
################################################################################

################################################################################
# Log likelihood of data states on the grid
################################################################################
loglik_grid <- function(y, n, grid){
  # y, n = responses and patients (vectors); returns (states x cells), without
  # the binomial coefficient.
  return(outer(y, log(grid$p)) + outer(n - y, log(1 - grid$p)))
}

################################################################################
# NEX prior: theta ~ N(logit pbar, 1/pbar + 1/(1 - pbar)) on the grid
################################################################################
nex_prior <- function(grid, pbar){
  # pbar = (p0 + p1) / 2: unit-information prior centred between p0 and p1
  return(as.vector(norm_cells(grid, qlogis(pbar), sqrt(1 / pbar + 1 / (1 - pbar)))))
}

################################################################################
# Table with one row per data state (n, y) of a basket, growing when needed
################################################################################
state_table <- function(compute, n_max){
  # compute = function(y, n) returning a named list of matrices (one row per state)
  #           or vectors (one element per state); they become fields of the table.
  # n_max = rows for all n <= n_max are built at once. Rows for larger n are added
  #         the first time they are needed, so there is no maximum sample size.
  # tab$row_of(y, n) returns the row of every state. Call it BEFORE reading a field:
  # in tab$LE[tab$row_of(y, n), ] R reads the old LE before the new rows are added.
  tab <- new.env()

  # Unique number of the state (n, y)
  key <- function(y, n){
    return(n * (n + 1) / 2 + y + 1)
  }

  # All states with n <= n_max
  nn <- rep(0:n_max, times = 1:(n_max + 1))
  yy <- sequence(1:(n_max + 1)) - 1
  first <- compute(yy, nn)
  for(nm in names(first)){
    tab[[nm]] <- first[[nm]]
  }
  tab$fields <- names(first)
  tab$pos <- seq_along(yy)   # key -> row

  tab$row_of <- function(y, n){
    if(any(y < 0 | y > n)){
      stop("impossible data state (y > n or y < 0)")
    }
    k <- key(as.vector(y), as.vector(n))
    if(length(k) && max(k) > length(tab$pos)){
      tab$pos[max(k)] <- NA
    }

    # States that are not in the table yet: compute and add them.
    new <- which(is.na(tab$pos[k]) & !duplicated(k))
    if(length(new)){
      add <- compute(as.vector(y)[new], as.vector(n)[new])
      r0 <- NROW(tab[[tab$fields[1]]])
      for(nm in tab$fields){
        if(is.matrix(tab[[nm]])){
          tab[[nm]] <- rbind(tab[[nm]], add[[nm]])
        }else{
          tab[[nm]] <- c(tab[[nm]], add[[nm]])
        }
      }
      tab$pos[k[new]] <- r0 + seq_along(new)
    }
    return(tab$pos[k])
  }

  return(tab)
}

################################################################################
# Borrowing model 'none': the NEX prior and the basket's own data only
################################################################################
engine_none <- function(grid, pbar){
  # grid = theta grid; pbar = centre of the NEX prior
  logV <- log(nex_prior(grid, pbar))

  posterior <- function(Y, N, need = NULL, seed = NULL){
    lp <- array(NA_real_, c(nrow(Y), ncol(Y), length(grid$theta)))
    for(k in seq_len(ncol(Y))){
      lp[, k, ] <- loglik_grid(Y[, k], N[, k], grid) + rep(logV, each = nrow(Y))
    }
    return(list(logpost = lp, pex = matrix(NA_real_, nrow(Y), ncol(Y))))
  }

  return(list(name = "none", grid = grid, posterior = posterior))
}

################################################################################
# One-way EXNEX: grid of the hyperparameters (mu, tau) and their prior
################################################################################
oneway_hyper <- function(p0, mu_sd = 10, tau_scale = 1){
  # Deterministic quadrature of normal / half-normal prior densities on a finite grid:
  # mu in [-8, 4] (step 0.15), tau in [0.05, 3.95] (step 0.10). These supports truncate
  # the continuous priors; the resulting grid model is an approximation, not an exact fit.
  h <- expand.grid(mu = seq(-8, 4, by = 0.15), tau = seq(0.05, 3.95, by = 0.10))
  h$logprior <- dnorm(h$mu, qlogis(p0), mu_sd, log = TRUE) +
    dnorm(h$tau, 0, tau_scale, log = TRUE)
  return(h)
}

################################################################################
# Borrowing model 'one-way EXNEX' (Neuenschwander et al. 2016)
################################################################################
engine_oneway <- function(grid, pbar, n_max, w_ex = 0.5, hyper = oneway_hyper(grid$p0),
                          kernel = "cell"){
  # grid = theta grid; pbar = centre of the NEX prior
  # n_max = the (n, y) table is built up to n_max at once and grows beyond it
  # w_ex = prior probability that a basket is exchangeable (EX)
  # hyper = grid of (mu, tau) with log prior
  # kernel = "cell": EX prior as cell probabilities (default); "density": normal
  #          density at the cell midpoints (the legacy choice; regression test only)
  # Model: EX theta_c ~ N(mu, tau^2), NEX theta_c ~ N(logit pbar, 1/pbar + 1/(1 - pbar)).
  # Given (mu, tau) the baskets are independent, so the posterior is a sum over the
  # (mu, tau) grid of one-dimensional sums on the theta grid (no sampling).

  # EX prior of theta for every (mu, tau): (cells x hyperparameters)
  if(kernel == "cell"){
    W <- norm_cells(grid, hyper$mu, hyper$tau)
    V <- nex_prior(grid, pbar)
  }else{
    D <- dnorm(outer(grid$theta, hyper$mu, "-") / rep(hyper$tau, each = length(grid$theta)))
    W <- sweep(D, 2, colSums(D), "/")
    v <- dnorm(grid$theta, qlogis(pbar), sqrt(1 / pbar + 1 / (1 - pbar)))
    V <- v / sum(v)
  }

  # Marginal likelihood of every data state under EX (per (mu, tau)) and under NEX
  tab <- state_table(function(y, n){
    Lik <- exp(loglik_grid(y, n, grid))
    return(list(LE = Lik %*% W, LN = as.vector(Lik %*% V)))
  }, n_max)

  posterior <- function(Y, N, need = NULL, seed = NULL){
    S <- nrow(Y)
    K <- ncol(Y)
    G <- length(grid$theta)
    if(is.null(need)){
      need <- matrix(TRUE, S, K)
    }
    r <- matrix(tab$row_of(Y, N), S, K)
    LE <- tab$LE
    LN <- tab$LN

    # Likelihood of basket k given (mu, tau): D_kh = w LE + (1 - w) LN
    D <- lapply(seq_len(K), function(k){
      w_ex * LE[r[, k], , drop = FALSE] + (1 - w_ex) * LN[r[, k]]
    })

    # Posterior of (mu, tau) given all baskets
    lw <- matrix(hyper$logprior, S, nrow(hyper), byrow = TRUE) + Reduce(`+`, lapply(D, log))
    w <- exp(lw - row_max(lw))
    w <- w / rowSums(w)

    lp <- array(NA_real_, c(S, K, G))
    pex <- matrix(NA_real_, S, K)
    for(k in seq_len(K)){
      i <- which(need[, k])
      if(!length(i)){
        next
      }
      # Prior of theta_k given the other baskets: (mu, tau) weights w_h / D_kh
      u <- w[i, , drop = FALSE] / D[[k]][i, , drop = FALSE]
      mix <- w_ex * (u %*% t(W)) + (1 - w_ex) * outer(rowSums(u), V)

      # Posterior = own likelihood x that prior
      lp[i, k, ] <- loglik_grid(Y[i, k], N[i, k], grid) + log(mix)
      pex[i, k] <- w_ex * rowSums(u * LE[r[i, k], , drop = FALSE])
    }
    return(list(logpost = lp, pex = pex))
  }

  return(list(name = "one-way EXNEX", grid = grid, W = W, V = V, hyper = hyper, tab = tab,
              posterior = posterior))
}

################################################################################
# A borrowing model fitted separately within groups of baskets (e.g. per therapy)
################################################################################
engine_by_group <- function(engine, group, name = NULL){
  # engine = borrowing model (e.g. engine_oneway) that works for any number of baskets
  # group = group of every basket, e.g. layout$col: in the platform every column is one
  #         targeted therapy given to several cancer types (a basket trial), so EXNEX
  #         borrows between the cancer types of the same therapy only
  # name = name of the model
  # The groups are independent given the data: the posterior of a basket only depends on
  # the data of its own group. The fit is done per group, only for the data states where
  # a basket of that group needs a posterior.
  posterior <- function(Y, N, need = NULL, seed = NULL){
    S <- nrow(Y)
    K <- ncol(Y)
    G <- length(engine$grid$theta)
    if(length(group) != K){
      stop("one group per basket is needed")
    }
    if(is.null(need)){
      need <- matrix(TRUE, S, K)
    }
    lp <- array(NA_real_, c(S, K, G))
    pex <- matrix(NA_real_, S, K)
    for(g in unique(group)){
      k <- which(group == g)
      i <- which(rowSums(need[, k, drop = FALSE]) > 0)
      if(!length(i)){
        next
      }
      po <- engine$posterior(Y[i, k, drop = FALSE], N[i, k, drop = FALSE], need[i, k, drop = FALSE], seed)
      lp[i, k, ] <- po$logpost
      pex[i, k] <- po$pex
    }
    return(list(logpost = lp, pex = pex))
  }

  return(list(name = if(is.null(name)) paste(engine$name, "per group") else name, grid = engine$grid,
              engine = engine, group = group, posterior = posterior))
}

################################################################################
# eBBB priors: log probability of every grid cell under Beta distributions
################################################################################
logspace_add <- function(a, b){
  # In particular, (-Inf) + (-Inf) in probability space is log(0), not NaN.
  out <- pmax(a, b)
  finite <- is.finite(out)
  out[finite] <- out[finite] + log1p(exp(-abs(a[finite] - b[finite])))
  return(out)
}

beta_cells <- function(grid, a, b){
  # a, b = Beta parameters, one pair per row (vectors)
  # Returns (rows x cells): log density at the cell midpoint + log cell width (in p),
  # i.e. the Beta prior put on the cells of the grid; the Beta mass beyond the ends of
  # the grid goes into the first and the last cell. Block factors then agree with the
  # closed form of eBBB within 3e-4 (Additional_files/docs/ebbb-alignment.md).
  G <- length(grid$p)
  width <- plogis(grid$upper) - plogis(grid$lower)
  out <- outer(a - 1, log(grid$p)) + outer(b - 1, log(1 - grid$p)) - lbeta(a, b) +
    rep(log(width), each = length(a))
  out[, 1] <- logspace_add(out[, 1], pbeta(plogis(grid$lower[1]), a, b, log.p = TRUE))
  out[, G] <- logspace_add(out[, G], pbeta(plogis(grid$upper[G]), a, b, lower.tail = FALSE, log.p = TRUE))
  return(out)
}

################################################################################
# eBBB priors: grid with extra support points (for the oracle)
################################################################################
add_points <- function(grid, q){
  # grid = theta grid; q = response rates to add as points (cells of width 0)
  # The oracle puts its prior mass exactly on q, so its factors are exact.
  q <- setdiff(unique(q), grid$p)
  if(!length(q)){
    return(grid)
  }
  th <- c(grid$theta, qlogis(q))
  o <- order(th)
  out <- grid
  out$theta <- th[o]
  out$lower <- c(grid$lower, qlogis(q))[o]
  out$upper <- c(grid$upper, qlogis(q))[o]
  out$p <- c(grid$p, q)[o]
  out$above <- out$p > grid$p0
  out$support <- out$p[out$above]
  out$l1 <- log(out$support / grid$p0)
  out$l0 <- log((1 - out$support) / (1 - grid$p0))
  return(out)
}

################################################################################
# eBBB priors: Jensen-Shannon divergence between Beta distributions
################################################################################
jsd_beta <- function(a1, b1, a2, b2, grid_size = 200){
  # a1, b1, a2, b2 = Beta parameters (vectors of equal length)
  # JSD with base 2, in [0, 1], by the midpoint rule on a grid over (0, 1), as in eBBB.
  p <- (seq_len(grid_size) - 0.5) / grid_size
  dens <- function(a, b){
    # densities at the grid points, computed once per distinct (a, b)
    key <- paste(a, b)
    u <- which(!duplicated(key))
    f <- matrix(vapply(u, function(i){dbeta(p, a[i], b[i])}, numeric(grid_size)), ncol = length(u))
    return(t(f)[match(key, key[u]), , drop = FALSE])
  }
  f1 <- dens(a1, b1)
  f2 <- dens(a2, b2)
  m <- (f1 + f2) / 2
  kl <- function(f){
    return(rowSums(ifelse(f > 0, f * log2(f / m), 0)) / grid_size)
  }
  return(pmin(1, pmax(0, 0.5 * kl(f1) + 0.5 * kl(f2))))
}

################################################################################
# Borrowing models of eBBB (LR_evalue_multiple): conjugate Beta priors and the oracle
################################################################################
engine_ebbb <- function(grid, layout, method, a0 = 1, b0 = 1, w_row = 0, w_col = 0, p_ex = 0.5,
                        epsilon = 2, tau = 0.3, q = NULL){
  # grid = theta grid; layout = grid_layout
  # method = 'no borrowing': Beta(a0, b0) updated with the basket's own data;
  #          'power':        plus the data of the same row (weight w_row) and of the
  #                          same column (weight w_col): a power prior;
  #          'EX/NEX':       mixture of EX (Beta(a0, b0) plus the borrowed data, weights
  #                          w_row, w_col) and NEX (Beta(a0, b0)), prior probability p_ex,
  #                          weights updated by the beta-binomial likelihood of the basket's
  #                          own data, both components updated with that data;
  #          'similarity':   plus the data of every other basket with data, weight
  #                          s = (1 - JSD)^epsilon (0 when s < tau), where JSD compares the
  #                          own-data posteriors Beta(a0 + y, b0 + n - y);
  #          'oracle':       point mass at q$eff (one value per basket: the true rate of an
  #                          active basket, p1 otherwise); a truth-informed benchmark,
  #                          not an upper bound on finite-horizon power or a usable design.
  #                          For the futility e-value (open design) the oracle bets on
  #                          q_f (the true rate if below p1, p0 otherwise). The points are
  #                          added to the grid (add_points), so the oracle is exact, and
  #                          its posterior summaries are the true rate.
  # a0, b0 = initial Beta prior; w_row, w_col = weights of the same row and column;
  # p_ex = prior probability of EX; epsilon, tau = similarity settings;
  # q = (oracle only) list with the true rates (true), the efficacy points (eff) and
  #     the futility points (fut), one value per basket.
  # All are fitted to the cumulative counts of all baskets at the analysis and restricted
  # to (p0, 1] by restrict(), like every other prior. On the grid the Beta is the density
  # at the cell midpoints times the cell widths.
  K <- nrow(layout)
  if(method == "oracle"){
    grid <- add_points(grid, q$eff)
    grid <- add_points(grid, q$fut)
  }
  same_row <- outer(layout$row, layout$row, "==") & !diag(K)
  same_col <- outer(layout$col, layout$col, "==") & !diag(K)

  posterior <- function(Y, N, need = NULL, seed = NULL){
    S <- nrow(Y)
    G <- length(grid$theta)
    if(is.null(need)){
      need <- matrix(TRUE, S, K)
    }
    lp <- array(NA_real_, c(S, K, G))
    pex <- matrix(NA_real_, S, K)

    for(k in seq_len(K)){
      i <- which(need[, k])
      if(!length(i)){
        next
      }
      y <- Y[i, k]
      n <- N[i, k]

      if(method == "oracle"){
        # Mass on q_eff (the only point above p0) and on q_fut (the only point below p1);
        # the true rate, one of the two, has almost all of the mass for the summaries.
        out <- matrix(-Inf, length(i), G)
        out[, match(q$fut[k], grid$p)] <- -1e6
        out[, match(q$eff[k], grid$p)] <- -1e6
        out[, match(q$true[k], grid$p)] <- 0
        lp[i, k, ] <- out
        next
      }

      # Weighted responses and non-responses of the neighbours (power prior and EX)
      resp <- as.vector(w_row * (Y[i, , drop = FALSE] %*% same_row[k, ]) +
                          w_col * (Y[i, , drop = FALSE] %*% same_col[k, ]))
      tot <- as.vector(w_row * (N[i, , drop = FALSE] %*% same_row[k, ]) +
                         w_col * (N[i, , drop = FALSE] %*% same_col[k, ]))

      if(method == "no borrowing"){
        lp[i, k, ] <- beta_cells(grid, a0 + y, b0 + n - y)
      }

      if(method == "power"){
        lp[i, k, ] <- beta_cells(grid, a0 + y + resp, b0 + (n - y) + (tot - resp))
      }

      if(method == "EX/NEX"){
        aE <- a0 + resp
        bE <- b0 + tot - resp
        # Posterior probability of EX: beta-binomial likelihood of the own data
        lwE <- log(p_ex) + lbeta(aE + y, bE + n - y) - lbeta(aE, bE)
        lwN <- log(1 - p_ex) + lbeta(a0 + y, b0 + n - y) - lbeta(a0, b0)
        wE <- 1 / (1 + exp(lwN - lwE))
        lE <- log(wE) + beta_cells(grid, aE + y, bE + n - y)
        lN <- log(1 - wE) + beta_cells(grid, a0 + y, b0 + n - y)
        lp[i, k, ] <- logspace_add(lE, lN)
        pex[i, k] <- wE
      }

      if(method == "similarity"){
        a_c <- a0 + y
        b_c <- b0 + n - y
        a <- a_c
        b <- b_c
        for(j in setdiff(seq_len(K), k)){
          yj <- Y[i, j]
          nj <- N[i, j]
          sim <- (1 - jsd_beta(a_c, b_c, a0 + yj, b0 + nj - yj))^epsilon
          sim[nj == 0 | sim < tau] <- 0
          a <- a + sim * yj
          b <- b + sim * (nj - yj)
        }
        lp[i, k, ] <- beta_cells(grid, a, b)
      }
    }
    return(list(logpost = lp, pex = pex))
  }

  return(list(name = method, grid = grid, posterior = posterior))
}

################################################################################
# Two-way EXNEX: layout of the baskets in the J x L grid
################################################################################
grid_layout <- function(J, L, missing = NULL){
  # J = number of tumour types (rows); L = number of biomarker groups (columns)
  # missing = list of cells c(j, l) that are not in the trial
  lay <- expand.grid(row = seq_len(J), col = seq_len(L))
  lay <- lay[order(lay$row, lay$col), ]
  lay <- lay[!paste(lay$row, lay$col) %in% vapply(missing, paste, "", collapse = " "), ]
  lay$basket <- sprintf("T%d-B%d", lay$row, lay$col)   # tumour type - biomarker, as in eBBB
  rownames(lay) <- NULL
  return(lay)
}

################################################################################
# Two-way EXNEX: half-normal prior of a standard deviation on a grid
################################################################################
hn_grid <- function(scale, sigma = seq(0.05, max(2.45, ceiling(40 * scale) / 10 - 0.05), by = 0.1)){
  # scale = scale of the half-normal prior; the grid reaches at least 4 x scale
  lp <- dnorm(sigma, 0, scale, log = TRUE)
  return(list(value = sigma, logprior = lp - log(sum(exp(lp)))))
}

################################################################################
# Two-way EXNEX: the prior (framework.tex eq. 9)
################################################################################
twoway_prior <- function(p0, pbar, w_ex = 0.5, mu_sd = 10, mu_range = c(-8, 4), scale = 1 / sqrt(3),
                         scale_a = scale, scale_b = scale, scale_e = scale,
                         nex_mean = qlogis(pbar), nex_sd = sqrt(1 / pbar + 1 / (1 - pbar)),
                         sig_a = hn_grid(scale_a), sig_b = hn_grid(scale_b), sig_e = hn_grid(scale_e)){
  # Basket c = (j, l), tumour type j and biomarker group l:
  #   delta_c ~ Bernoulli(w_ex), independent across baskets
  #   EX  (delta_c = 1): theta_c ~ N(mu + a_j + b_l, sigma_e^2)
  #   NEX (delta_c = 0): theta_c ~ N(nex_mean, nex_sd^2)
  #   mu ~ N(logit p0, mu_sd^2) on mu_range; a_j ~ N(0, sigma_a^2); b_l ~ N(0, sigma_b^2)
  #   sigma_a ~ HN(scale_a), sigma_b ~ HN(scale_b), sigma_e ~ HN(scale_e), on grids
  # No sum-to-zero constraint. The study uses the hyperparameters of eBBB (exnex.stan),
  # set in setting.R: mu_sd = 2, scales 1, 1 and 0.5, NEX N(logit p0, 2^2).
  # The defaults here are the earlier choice matched to the one-way benchmark (D2):
  # all scales 1/sqrt(3) and NEX N(logit pbar, 1/pbar + 1/(1 - pbar)).
  return(list(w_ex = w_ex, mu_mean = qlogis(p0), mu_sd = mu_sd, mu_range = mu_range,
              scale = c(a = scale_a, b = scale_b, e = scale_e), nex_mean = nex_mean, nex_sd = nex_sd,
              sig_a = sig_a, sig_b = sig_b, sig_e = sig_e, pbar = pbar))
}

################################################################################
# Two-way EXNEX: fixed standard deviations (for the reference comparisons)
################################################################################
fix_sigmas <- function(prior, a, b, e){
  point <- function(v){
    return(list(value = v, logprior = 0))
  }
  return(modifyList(prior, list(sig_a = point(a), sig_b = point(b), sig_e = point(e),
                                fixed = c(a = a, b = b, e = e))))
}

################################################################################
# Two-way EXNEX: tables of the one-dimensional integrals
################################################################################
twoway_tables <- function(grid, prior, n_max, m_step = 0.05, rb_step = 0.1){
  # Given the EX mean m = mu + a_j + b_l and sigma_e, theta_c and delta_c only depend
  # on the basket's own data, so both are summed out on the theta grid:
  #   D_c(m, sigma_e) = w sum_theta L_c N(theta | m, sigma_e) + (1 - w) sum_theta L_c V.
  # Tables (one row per data state (n, y), growing when needed):
  #   logD  = log D on the m lattice (step m_step), for the sampler;
  #   DEXrb = EX part on the coarser Rao-Blackwell lattice (step rb_step);
  # and KexT = EX prior of theta given (m, sigma_e) on the Rao-Blackwell lattice.
  m <- seq(grid$range[1], grid$range[2], by = m_step)
  Gm <- length(m)
  rb <- seq(1, Gm, by = round(rb_step / m_step))
  Grb <- length(rb)
  se <- prior$sig_e$value
  Gs <- length(se)

  # EX prior of theta for every (sigma_e, m): cells x (Gs * Gm)
  P <- do.call(cbind, lapply(se, function(s){norm_cells(grid, m, s)}))
  V <- as.vector(norm_cells(grid, prior$nex_mean, prior$nex_sd))

  # Columns of P that belong to the Rao-Blackwell lattice, in the order (sigma_e, m)
  rbcol <- as.vector(outer(rb, (seq_len(Gs) - 1) * Gm, "+"))

  tab <- state_table(function(y, n){
    Lik <- exp(loglik_grid(y, n, grid))
    DEX <- Lik %*% P
    DN <- as.vector(Lik %*% V)
    return(list(logD = log(prior$w_ex * DEX + (1 - prior$w_ex) * DN),
                DEXrb = DEX[, rbcol, drop = FALSE], DN = DN))
  }, n_max)

  fixed <- list(m = m, m_step = m_step, Gm = Gm, rb_m = m[rb], rb_step = rb_step, Grb = Grb,
                Gs = Gs, n_max = n_max, KexT = t(P[, rbcol, drop = FALSE]), V = V)
  for(nm in names(fixed)){
    tab[[nm]] <- fixed[[nm]]
  }
  return(tab)
}

################################################################################
# Two-way EXNEX: log D_c(m, sigma_e) by linear interpolation in m
################################################################################
lookup_logD <- function(tab, rho, s, m){
  # rho = table rows (data states); s = index of sigma_e; m = EX means (clamped to the lattice)
  pos <- (pmin(pmax(m, tab$m[1]), tab$m[tab$Gm]) - tab$m[1]) / tab$m_step
  i0 <- pmin(floor(pos), tab$Gm - 2)
  f <- pos - i0
  col <- (s - 1) * tab$Gm + i0 + 1
  rho <- as.vector(rho)
  col <- as.vector(col)
  return((1 - f) * tab$logD[cbind(rho, col)] + f * tab$logD[cbind(rho, col + 1)])
}

################################################################################
# Two-way EXNEX: entries of a sparse matrix
################################################################################
triplets <- function(Q){
  t <- methods::as(Q, "TsparseMatrix")
  return(list(i = t@i + 1L, j = t@j + 1L, x = t@x))
}

################################################################################
# Two-way EXNEX: posterior of theta from the distribution of (m, sigma_e)
################################################################################
theta_from_q <- function(Q, y, n, tab, grid, w_ex){
  # Q = sparse (pairs x (Gs * Grb)) matrix: distribution of (m_c, sigma_e) of every
  #     pair (state, basket) on the Rao-Blackwell lattice; rows sum to 1
  # y, n = data of the basket of every pair
  # Rao-Blackwellisation: p(theta | y) = E[L {w N(theta | m, s) + (1 - w) V} / D(m, s)].
  tq <- triplets(Q)
  rho <- tab$row_of(y, n)[tq$i]
  dex <- tab$DEXrb[cbind(rho, tq$j)]
  d <- w_ex * dex + (1 - w_ex) * tab$DN[rho]

  U <- Matrix::sparseMatrix(tq$i, tq$j, x = tq$x / d, dims = dim(Q))
  mix <- w_ex * as.matrix(U %*% tab$KexT) + (1 - w_ex) * outer(Matrix::rowSums(U), tab$V)
  pex <- as.vector(tapply(tq$x * w_ex * dex / d, factor(tq$i, seq_len(nrow(Q))), sum))

  return(list(logpost = loglik_grid(y, n, grid) + log(mix), pex = pex))
}

################################################################################
# Two-way EXNEX: put draws of (m, sigma_e) on the Rao-Blackwell lattice
################################################################################
deposit <- function(pair, m, s, tab, n_pairs){
  # pair = pair number of every draw; m = draws of m; s = draws of the sigma_e index
  # Every draw is split over the two nearest lattice points (cloud-in-cell).
  pos <- (pmin(pmax(m, tab$rb_m[1]), tab$rb_m[tab$Grb]) - tab$rb_m[1]) / tab$rb_step
  i0 <- pmin(floor(pos), tab$Grb - 2)
  f <- pos - i0
  cell <- (s - 1) * tab$Grb + i0 + 1
  Q <- Matrix::sparseMatrix(c(pair, pair), c(cell, cell + 1), x = c(1 - f, f),
                            dims = c(n_pairs, tab$Gs * tab$Grb))
  return(Matrix::Diagonal(x = 1 / Matrix::rowSums(Q)) %*% Q)
}

################################################################################
# Two-way EXNEX: distribution of (m, sigma_e) without any data
################################################################################
empty_q <- function(tab, prior){
  # Prior predictive by deterministic quadrature: m = mu + a + b with mu ~ TN and
  # a + b ~ N(0, sigma_a^2 + sigma_b^2); mu on a 0.02 grid, m in bins of the lattice.
  mu <- seq(prior$mu_range[1], prior$mu_range[2], by = 0.02)
  wmu <- dnorm(mu, prior$mu_mean, prior$mu_sd)
  wmu <- wmu / sum(wmu)

  # Distinct variances of a + b and their prior probabilities
  v <- outer(prior$sig_a$value^2, prior$sig_b$value^2, "+")
  pv <- exp(outer(prior$sig_a$logprior, prior$sig_b$logprior, "+"))
  pv <- tapply(pv, round(v, 10), sum)
  v <- as.numeric(names(pv))

  # Probability of every bin of the lattice
  edges <- c(-Inf, tab$rb_m[-1] - tab$rb_step / 2, Inf)
  qm <- numeric(tab$Grb)
  for(i in seq_along(v)){
    qm <- qm + pv[[i]] * as.vector(diff(pnorm(outer(edges, mu, "-") / sqrt(v[i]))) %*% wmu)
  }

  # Column order (sigma_e, m)
  return(as.vector(outer(qm, exp(prior$sig_e$logprior))))
}

################################################################################
# Two-way EXNEX: Metropolis-within-Gibbs sampler of (mu, a, b, sigmas)
################################################################################
twoway_mcmc <- function(Y, N, layout, tab, prior, burn = 500, keep = 1000, chains = 2){
  # Y, N = (data states x baskets); layout = grid_layout; tab = twoway_tables
  # burn, keep, chains = burn-in, kept draws and chains per data state
  # All states and chains are sampled at once (vectorised). Chain r belongs to
  # state ((r - 1) %% S) + 1. Returns the draws of m_c (chains x baskets x keep)
  # and of the sigma_e index (chains x keep).
  S <- nrow(Y)
  K <- ncol(Y)
  J <- max(layout$row)
  L <- max(layout$col)
  Rc <- S * chains
  st <- rep(seq_len(S), chains)
  ch <- rep(seq_len(chains), each = S)
  rho <- matrix(tab$row_of(Y, N), S, K)[st, , drop = FALSE]

  # Which basket is in which row and column
  IR <- outer(layout$row, seq_len(J), "==")
  IC <- outer(layout$col, seq_len(L), "==")

  sa <- prior$sig_a
  sb <- prior$sig_b
  se <- prior$sig_e
  Gs <- length(se$value)
  lo <- prior$mu_range[1]
  hi <- prior$mu_range[2]
  m0 <- prior$mu_mean
  s0 <- prior$mu_sd

  # Log prior of mu (truncated normal)
  lp_mu <- function(x){
    return(ifelse(x >= lo & x <= hi, -(x - m0)^2 / (2 * s0^2), -Inf))
  }
  # Categorical draws from log probabilities (one per row)
  gumbel <- function(lp){
    return(max.col(lp - log(-log(matrix(runif(length(lp)), nrow(lp))))))
  }
  # Starting index of a standard deviation: near 0.4, three steps higher in chain 2
  start <- function(g, r){
    return(pmin(length(g$value), which.min(abs(g$value - 0.4)) + (r - 1) * 3))
  }

  # Starting values: pooled rate (chain 1) and one unit higher (chain 2), random effects 0
  pooled <- qlogis((rowSums(Y) + 0.5) / (rowSums(N) + 1))[st]
  mu <- pmin(pmax(pooled + (ch - 1), lo + 0.01), hi - 0.01)
  a <- matrix(0, Rc, J)
  b <- matrix(0, Rc, L)
  ia <- start(sa, ch)
  ib <- start(sb, ch)
  ie <- start(se, ch)
  m <- mu + a[, layout$row, drop = FALSE] + b[, layout$col, drop = FALSE]
  lD <- matrix(lookup_logD(tab, rho, rep(ie, K), m), Rc, K)

  step <- matrix(0.3, Rc, 3)   # random-walk steps of mu, a and b
  acc <- matrix(0, Rc, 3)      # acceptance counts
  M <- array(NA_real_, c(Rc, K, keep))
  E <- matrix(NA_integer_, Rc, keep)

  # Random-walk update of the row effects a or the column effects b: one proposal
  # per row (column); rows (columns) are independent given the rest.
  mh_block <- function(cur, prop, inc, idx, sig){
    mp <- m + (prop - cur)[, idx, drop = FALSE]
    lDp <- matrix(lookup_logD(tab, rho, rep(ie, K), mp), Rc, K)
    lr <- (lDp - lD) %*% inc + (cur^2 - prop^2) / (2 * sig^2)
    ok <- log(matrix(runif(length(lr)), Rc)) < lr
    okk <- ok[, idx, drop = FALSE]
    return(list(x = ifelse(ok, prop, cur), m = ifelse(okk, mp, m), lD = ifelse(okk, lDp, lD),
                rate = rowMeans(ok)))
  }

  for(it in seq_len(burn + keep)){
    # 1. mu
    mup <- mu + step[, 1] * rnorm(Rc)
    mp <- m + (mup - mu)
    lDp <- matrix(lookup_logD(tab, rho, rep(ie, K), mp), Rc, K)
    ok <- log(runif(Rc)) < rowSums(lDp - lD) + lp_mu(mup) - lp_mu(mu)
    mu[ok] <- mup[ok]
    m[ok, ] <- mp[ok, ]
    lD[ok, ] <- lDp[ok, ]
    acc[, 1] <- acc[, 1] + ok

    # 2. row effects a_j
    prop <- a + step[, 2] * matrix(rnorm(Rc * J), Rc)
    upd <- mh_block(a, prop, IR, layout$row, sa$value[ia])
    a <- upd$x
    m <- upd$m
    lD <- upd$lD
    acc[, 2] <- acc[, 2] + upd$rate

    # 3. column effects b_l
    prop <- b + step[, 3] * matrix(rnorm(Rc * L), Rc)
    upd <- mh_block(b, prop, IC, layout$col, sb$value[ib])
    b <- upd$x
    m <- upd$m
    lD <- upd$lD
    acc[, 3] <- acc[, 3] + upd$rate

    # 4. Exact Gibbs moves along (mu + k, a - k), (mu + k, b - k) and (a + k, b - k).
    #    They leave every m_c unchanged, so only the priors matter.
    va <- sa$value[ia]^2
    vb <- sb$value[ib]^2
    for(dir in 1:2){
      if(dir == 1){
        n_e <- J
        s_e <- rowSums(a)
        v_e <- va
      }else{
        n_e <- L
        s_e <- rowSums(b)
        v_e <- vb
      }
      P <- 1 / s0^2 + n_e / v_e
      mk <- ((m0 - mu) / s0^2 + s_e / v_e) / P
      sk <- 1 / sqrt(P)
      u <- runif(Rc, pnorm((lo - mu - mk) / sk), pnorm((hi - mu - mk) / sk))
      k <- mk + sk * qnorm(u)
      k[!is.finite(k)] <- 0
      mu <- mu + k
      if(dir == 1){
        a <- a - k
      }else{
        b <- b - k
      }
    }
    P <- J / va + L / vb
    k <- (rowSums(b) / vb - rowSums(a) / va) / P + rnorm(Rc) / sqrt(P)
    a <- a + k
    b <- b - k

    # 5. sigma_a and sigma_b: exact draws on their grids
    ia <- gumbel(matrix(sa$logprior, Rc, length(sa$value), byrow = TRUE) -
                   outer(rep(J, Rc), log(sa$value)) - outer(rowSums(a^2), 1 / (2 * sa$value^2)))
    ib <- gumbel(matrix(sb$logprior, Rc, length(sb$value), byrow = TRUE) -
                   outer(rep(L, Rc), log(sb$value)) - outer(rowSums(b^2), 1 / (2 * sb$value^2)))

    # 6. sigma_e: random walk on its grid
    if(Gs > 1){
      iep <- ie + sample(c(-2L, -1L, 1L, 2L), Rc, TRUE)
      ok <- iep >= 1 & iep <= Gs
      iep[!ok] <- ie[!ok]
      lDp <- matrix(lookup_logD(tab, rho, rep(iep, K), m), Rc, K)
      ok <- ok & log(runif(Rc)) < rowSums(lDp - lD) + se$logprior[iep] - se$logprior[ie]
      ie[ok] <- iep[ok]
      lD[ok, ] <- lDp[ok, ]
    }

    # Adapt the random-walk steps during burn-in (target acceptance 0.35)
    if(it <= burn && it %% 50 == 0){
      step <- pmin(pmax(step * exp(2 * (acc / 50 - 0.35)), 0.01), 5)
      acc[] <- 0
    }
    # Keep the draws after burn-in
    if(it > burn){
      M[, , it - burn] <- m
      E[, it - burn] <- ie
    }
  }

  return(list(M = M, E = E, state = st, chain = ch, step = step))
}

################################################################################
# Two-way EXNEX: convergence diagnostic (Gelman-Rubin R-hat of m_c)
################################################################################
rhat_m <- function(dr, S){
  # dr = output of twoway_mcmc; S = number of data states
  K <- dim(dr$M)[2]
  C <- max(dr$chain)
  out <- matrix(NA_real_, S, K)
  if(C < 2){
    return(out)
  }
  for(k in seq_len(K)){
    x <- dr$M[, k, ]
    n <- ncol(x)
    mc <- rowMeans(x)
    vc <- rowSums((x - mc)^2) / (n - 1)
    W <- rowMeans(matrix(vc, S))
    B <- n * apply(matrix(mc, S), 1, var)
    out[, k] <- sqrt(((n - 1) / n * W + B / n) / W)
  }
  return(out)
}

################################################################################
# Borrowing model 'two-way EXNEX' (framework.tex eq. 9)
################################################################################
engine_twoway <- function(grid, layout, pbar, n_max, prior = twoway_prior(grid$p0, pbar),
                          mcmc = list(burn = 500, keep = 1000, chains = 2, chunk = 150), tab = NULL){
  # grid = theta grid; layout = grid_layout; pbar = centre of the NEX prior
  # n_max = initial size of the (n, y) tables (they grow when needed)
  # mcmc = sampler settings; chunk = data states sampled together
  # Without any data the posterior is the prior predictive (quadrature, no sampling).
  # Otherwise (mu, a, b, sigmas) are sampled and theta is Rao-Blackwellised.
  if(is.null(tab)){
    tab <- twoway_tables(grid, prior, n_max)
  }
  q0 <- empty_q(tab, prior)

  posterior <- function(Y, N, need = NULL, seed = 1){
    S <- nrow(Y)
    K <- ncol(Y)
    G <- length(grid$theta)
    if(K != nrow(layout)){
      stop("number of baskets differs from the layout")
    }
    if(is.null(need)){
      need <- matrix(TRUE, S, K)
    }
    lp <- array(NA_real_, c(S, K, G))
    pex <- matrix(NA_real_, S, K)
    rhat <- matrix(NA_real_, S, K)

    # States without any patients: the prior predictive
    empty <- rowSums(N) == 0
    for(i in which(empty & rowSums(need) > 0)){
      k <- which(need[i, ])
      Q <- Matrix::Matrix(matrix(q0, length(k), length(q0), byrow = TRUE), sparse = TRUE)
      th <- theta_from_q(Q, Y[i, k], N[i, k], tab, grid, prior$w_ex)
      lp[i, k, ] <- th$logpost
      pex[i, k] <- th$pex
    }

    # States with patients: sample, in chunks of states
    todo <- which(!empty & rowSums(need) > 0)
    if(length(todo)){
      set.seed(seed)
    }
    for(ids in split(todo, ceiling(seq_along(todo) / mcmc$chunk))){
      dr <- twoway_mcmc(Y[ids, , drop = FALSE], N[ids, , drop = FALSE], layout, tab, prior,
                        mcmc$burn, mcmc$keep, mcmc$chains)
      rhat[ids, ] <- rhat_m(dr, length(ids))

      # Number the needed pairs (state, basket)
      nd <- need[ids, , drop = FALSE]
      pid <- matrix(0L, length(ids), K)
      pid[nd] <- seq_len(sum(nd))

      # Draws of (m, sigma_e) of every needed pair, from all chains
      sel <- nd[dr$state, , drop = FALSE]
      kk <- col(sel)[sel]
      rr <- row(sel)[sel]
      pair <- rep(pid[cbind(dr$state[rr], kk)], times = mcmc$keep)
      mm <- dr$M[cbind(rep(rr, times = mcmc$keep), rep(kk, times = mcmc$keep),
                       rep(seq_len(mcmc$keep), each = length(rr)))]
      ss <- dr$E[cbind(rep(rr, times = mcmc$keep), rep(seq_len(mcmc$keep), each = length(rr)))]
      Q <- deposit(pair, mm, ss, tab, sum(nd))

      # Posterior of theta of every needed pair
      w <- which(nd, arr.ind = TRUE)
      w <- w[order(pid[w]), , drop = FALSE]
      th <- theta_from_q(Q, Y[ids, , drop = FALSE][w], N[ids, , drop = FALSE][w], tab, grid, prior$w_ex)
      for(p in seq_len(nrow(w))){
        lp[ids[w[p, 1]], w[p, 2], ] <- th$logpost[p, ]
      }
      pex[cbind(ids[w[, 1]], w[, 2])] <- th$pex
    }
    return(list(logpost = lp, pex = pex, rhat = rhat))
  }

  return(list(name = "two-way EXNEX", grid = grid, layout = layout, tab = tab, prior = prior,
              posterior = posterior))
}


################################################################################
################################################################################
# Part 3. Simulation of the trial in calendar time
################################################################################
################################################################################

################################################################################
# Number of patients of every basket at time t
################################################################################
planned_n <- function(design, t){
  # Arrivals at the closing time are included; no arrivals occur afterwards.
  limit <- if(is.null(design$n_test)) design$n_sim else design$n_test
  close <- if(is.null(design$close_time)) Inf else design$close_time
  return(pmin(limit, floor(design$rate * pmax(0, pmin(t, close) - design$entry) + 1e-9)))
}

################################################################################
# A scheduled basket (therapy group) or cohort event
################################################################################
platform_event <- function(time, action, basket, cohort = NA_integer_){
  # basket = column/therapy group; cohort = row/cancer type, NA for the whole group.
  # Hypothesis tests remain per cell, whose legacy identifier is layout$basket.
  size <- max(length(time), length(action), length(basket), length(cohort))
  if(!size || any(!c(length(time), length(action), length(basket), length(cohort)) %in% c(1L, size))){
    stop("event arguments must have length one or a common length")
  }
  return(data.frame(time = rep_len(time, size), action = rep_len(action, size),
                    col = rep_len(basket, size), row = rep_len(cohort, size),
                    stringsAsFactors = FALSE))
}

################################################################################
# Complete and check a design
################################################################################
complete_design <- function(design){
  # n_max/n_cap limit the original test. Expansion has its own additional quota.
  # Direct calls default to expansion disabled; setting.R enables the study policy.
  if(!is.list(design) || !is.data.frame(design$layout) ||
     !all(c("row", "col", "basket") %in% names(design$layout))){
    stop("design needs a layout with row, col and basket columns")
  }
  K <- nrow(design$layout)
  if(K < 1L || anyNA(design$layout[, c("row", "col", "basket")]) ||
     anyDuplicated(design$layout[, c("row", "col")]) || anyDuplicated(design$layout$basket)){
    stop("layout must contain unique, nonmissing cohorts")
  }
  for(v in c("row", "col")){
    x <- design$layout[[v]]
    if(!is.numeric(x) || any(!is.finite(x) | x < 1 | x != floor(x))) stop("layout levels must be positive integers")
  }
  vector_arg <- function(x, name, default = NULL, infinite = FALSE, minimum = 0, integer = FALSE){
    if(is.null(x)) x <- default
    if(!is.numeric(x) || !length(x) %in% c(1L, K) || anyNA(x) ||
       any(x < minimum) || any(if(infinite) x == -Inf else !is.finite(x)) ||
       (integer && any(is.finite(x) & x != floor(x)))){
      stop(name, " must have length one or the number of cohorts, with valid ",
           if(integer) "integer " else "", "values")
    }
    rep_len(x, K)
  }
  scalar_probability <- function(x, name){
    if(!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1){
      stop(name, " must be a scalar strictly between zero and one")
    }
  }
  design$n_max <- vector_arg(design$n_max, "n_max", infinite = TRUE, minimum = 1, integer = TRUE)
  design$rate <- vector_arg(design$rate, "rate", minimum = .Machine$double.xmin)
  design$entry <- vector_arg(design$entry, "entry", default = 0)
  design$close_time <- vector_arg(design$close_time, "close_time", default = Inf, infinite = TRUE)
  if(!is.numeric(design$look_every) || length(design$look_every) != 1L ||
     !is.finite(design$look_every) || design$look_every <= 0){
    stop("look_every must be one finite positive time interval")
  }
  scalar_probability(design$alpha, "alpha")
  if(is.null(design$prior_form)){
    design$prior_form <- "grid"
  }
  if(length(design$prior_form) != 1L || !design$prior_form %in% c("grid", "beta")){
    stop("prior_form must be 'grid' or 'beta'")
  }
  if(is.null(design$futility)){
    design$futility <- "unreachable"
  }
  if(length(design$futility) != 1L || !design$futility %in% c("unreachable", "evalue", "none")){
    stop("futility must be 'unreachable', 'evalue' or 'none'")
  }
  if(design$futility == "evalue"){
    scalar_probability(design$p1, "p1")
    scalar_probability(design$beta, "beta")
    if(!is.null(design$p0) && design$p1 <= design$p0) stop("futility needs p1 > p0")
  }
  if(any(is.infinite(design$n_max)) && is.null(design$n_cap)){
    stop("open-ended design (n_max = Inf): set the simulation horizon n_cap")
  }
  if(!is.null(design$n_cap)){
    design$n_cap <- vector_arg(design$n_cap, "n_cap", minimum = 1, integer = TRUE)
  }
  design$n_test <- if(is.null(design$n_cap)) design$n_max else pmin(design$n_max, design$n_cap)

  events <- design$events
  if(is.null(events)) events <- data.frame(time = numeric(), action = character(), col = integer(), row = integer())
  if(!is.data.frame(events) || !all(c("time", "action", "col", "row") %in% names(events))){
    stop("events must be a data.frame with time, action, col and row")
  }
  if(nrow(events)){
    if(!is.numeric(events$time) || anyNA(events$time) || any(!is.finite(events$time) | events$time < 0) ||
       anyNA(events$action) || any(!events$action %in% c("open", "close")) ||
       !is.numeric(events$col) || anyNA(events$col) || any(!is.finite(events$col) | events$col < 1 | events$col != floor(events$col)) ||
       !(is.numeric(events$row) || (is.logical(events$row) && all(is.na(events$row)))) ||
       any(!is.na(events$row) & (!is.finite(events$row) | events$row < 1 | events$row != floor(events$row)))){
      stop("events need finite nonnegative times, open/close actions and valid column/row levels")
    }
    key <- paste(events$action, events$col, ifelse(is.na(events$row), "all", events$row), sep = ":")
    if(anyDuplicated(key)) stop("duplicate event actions for a target are not allowed; reopening a closed cohort is not supported")
    for(i in seq_len(nrow(events))){
      target <- design$layout$col == events$col[i]
      if(!is.na(events$row[i])) target <- target & design$layout$row == events$row[i]
      if(!any(target)) stop("event targets no cohort in this design: row ", events$row[i], ", col ", events$col[i])
      if(events$action[i] == "open"){
        design$entry[target] <- pmax(design$entry[target], events$time[i])
      }else{
        design$close_time[target] <- pmin(design$close_time[target], events$time[i])
      }
    }
  }
  if(any(design$close_time <= design$entry)) stop("every cohort must close strictly after its effective opening time")
  design$events <- events

  expansion <- design$expansion
  if(is.null(expansion)) expansion <- list()
  if(!is.list(expansion) || any(!names(expansion) %in% c("enabled", "additional_n", "rate_multiplier", "borrow"))){
    stop("expansion must specify enabled, additional_n, rate_multiplier and/or borrow")
  }
  if(is.null(expansion$enabled)) expansion$enabled <- FALSE
  if(is.null(expansion$borrow)) expansion$borrow <- TRUE
  for(v in c("enabled", "borrow")){
    if(!is.logical(expansion[[v]]) || length(expansion[[v]]) != 1L || is.na(expansion[[v]])){
      stop("expansion$", v, " must be TRUE or FALSE")
    }
  }
  expansion$additional_n <- vector_arg(expansion$additional_n, "expansion$additional_n", default = 20, integer = TRUE)
  expansion$rate_multiplier <- vector_arg(expansion$rate_multiplier, "expansion$rate_multiplier", default = 2, minimum = 1)
  design$expansion <- expansion
  design$n_sim <- design$n_test + if(expansion$enabled) expansion$additional_n else 0
  if(any(!is.finite(design$n_sim) | design$n_sim > .Machine$integer.max)) stop("patient simulation limits must be finite representable integers")
  return(design)
}

################################################################################
# Preflight the complete simulation study before calibration or sampling
################################################################################
validate_simulation_design <- function(recruitment, scenarios, models, horizon){
  if(!horizon %in% c("fixed", "open") || length(horizon) != 1L) stop("invalid study horizon")
  if(length(J) != 1L || length(L) != 1L || any(!is.finite(c(J, L))) ||
     any(c(J, L) < 1 | c(J, L) != floor(c(J, L)))) stop("J and L must be positive integers")
  valid_names <- function(x){is.list(x) && length(x) > 0L && !is.null(names(x)) &&
      all(nzchar(names(x))) && !anyDuplicated(names(x))}
  if(!valid_names(recruitment) || !valid_names(scenarios)) stop("recruitment and scenarios need unique nonempty names")
  known <- c("no borrowing", "power, equal", "power, column", "EX/NEX", "EXNEX", "similarity", "two-way EX/NEX", "oracle",
             "none", "one-way EXNEX", "one-way EXNEX, scaled Beta", "two-way EXNEX",
             "frequentist: binomial test", "frequentist: Simon two-stage", "Bayesian: no borrowing", "Bayesian: EXNEX")
  if(!is.character(models) || !length(models) || anyNA(models) || anyDuplicated(models) || any(!models %in% known)){
    stop("models must be unique supported method names")
  }
  all <- grid_layout(J, L)
  if(any(models %in% c("frequentist: binomial test", "Bayesian: no borrowing", "Bayesian: EXNEX")) &&
     (!is.numeric(n_fixed) || length(n_fixed) != 1L || !is.finite(n_fixed) || n_fixed < 1 || n_fixed != floor(n_fixed))){
    stop("n_fixed must be a positive integer")
  }
  simon_plan <- if("frequentist: Simon two-stage" %in% models) simon_design(p0, p1, alpha, beta, type = simon_type) else NULL
  rows <- list()
  for(r in names(recruitment)){
    rec <- recruitment[[r]]
    if(!is.numeric(rec$rate) || length(rec$rate) != nrow(all) || !is.numeric(rec$entry) || length(rec$entry) != nrow(all)){
      stop("recruitment ", r, " must give rate and entry for every grid cell")
    }
    selected <- !is.na(rec$rate)
    if(!any(selected) || anyNA(rec$entry[selected])) stop("recruitment ", r, " has no cohorts or a missing entry time")
    for(s in names(scenarios)){
      p <- scenarios[[s]]
      if(!is.numeric(p) || length(p) != nrow(all) || anyNA(p[selected]) || any(!is.finite(p[selected]) | p[selected] < 0 | p[selected] > 1)){
        stop("scenario ", s, " must supply response probabilities in [0,1] for every included cohort")
      }
    }
    for(m in models){
      d <- complete_design(make_design(rec, m, horizon))
      max_before_close <- pmin(d$n_test, floor(d$rate * (d$close_time - d$entry) + 1e-9))
      if(m == "frequentist: Simon two-stage"){
        # Best-case capacity conditional on passing stage one, with its pause.
        t1 <- ceiling((d$entry + simon_plan$n1 / d$rate) / d$look_every - 1e-9) * d$look_every
        can_stage1 <- max_before_close >= simon_plan$n1
        max_before_close[can_stage1] <- pmin(d$n_test[can_stage1], simon_plan$n1 +
          floor(d$rate[can_stage1] * pmax(0, d$close_time[can_stage1] - t1[can_stage1]) + 1e-9))
      }
      quota <- if(m == "frequentist: Simon two-stage") simon_plan$n else
        if(comparator_type(m) != "e-value") n_fixed else d$n_test
      initial_quota <- if(m == "frequentist: Simon two-stage") simon_plan$n1 else quota
      status <- ifelse(max_before_close == 0, "NO_PATIENT_BEFORE_CLOSE",
        ifelse(max_before_close < initial_quota, "ADMIN_BEFORE_INITIAL_QUOTA",
          ifelse(max_before_close < quota, "ADMIN_BEFORE_FINAL_QUOTA", "PASS")))
      rows[[length(rows) + 1L]] <- data.frame(recruitment = r, model = m, horizon = horizon,
        cohort = d$layout$basket, basket_group = d$layout$col, row = d$layout$row,
        entry = d$entry, close_time = d$close_time, rate = d$rate,
        n_test = d$n_test, n_sim = d$n_sim, max_before_close = max_before_close,
        initial_quota = initial_quota, final_quota = quota,
        expansion_enabled = d$expansion$enabled, additional_n = d$expansion$additional_n,
        rate_multiplier = d$expansion$rate_multiplier, expansion_borrow = d$expansion$borrow,
        status = status, stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  return(out)
}

################################################################################
# Fit the borrowing model once for every distinct data state
################################################################################
priors_and_summaries <- function(engine, y, n, need, seed){
  # y, n = (trials x baskets) data; need = where a posterior is needed
  # Trials with the same data share one fit.
  rows <- which(rowSums(need) > 0)
  key <- do.call(paste, c(as.data.frame(cbind(y, n)[rows, , drop = FALSE]), sep = "."))
  u <- unique(key)
  iu <- match(key, u)
  first <- rows[match(u, key)]
  needu <- rowsum(need[rows, , drop = FALSE] * 1, iu) > 0

  po <- engine$posterior(y[first, , drop = FALSE], n[first, , drop = FALSE], needu, seed)
  state <- integer(nrow(y))
  state[rows] <- iu
  return(list(po = po, state = state))
}

################################################################################
# Log posterior of the pairs (trial, basket)
################################################################################
pairs_logpost <- function(fit, ix, S){
  # ix = linear index into the (trials x baskets) matrices; S = number of trials
  s <- (ix - 1) %% S + 1
  k <- (ix - 1) %/% S + 1
  G <- dim(fit$po$logpost)[3]
  i <- fit$state[s]
  return(matrix(fit$po$logpost[cbind(rep(i, G), rep(k, G), rep(seq_len(G), each = length(ix)))],
                length(ix), G))
}

################################################################################
# Simulate trials with the e-value of framework.tex
################################################################################
simulate_trials <- function(p_true, design, engine, n_sim, seed = 1, fit_seed = NULL, X = NULL,
                            trace = FALSE){
  # The primary test and enrollment are separate. At each scheduled look:
  # accrue only inside each window; use the previous frozen priors for primary
  # factors; latch first decisions; then refit for subsequent blocks.
  # After efficacy, freeze the original E/Ef and optionally recruit an accelerated
  # additional quota. Expansion outcomes may inform other cohorts' NEXT priors.
  design <- complete_design(design)
  if(is.null(fit_seed)) fit_seed <- seed + 10^6
  grid <- engine$grid
  K <- nrow(design$layout)
  S <- n_sim
  if(!is.numeric(S) || length(S) != 1L || !is.finite(S) || S < 1 || S != floor(S)) stop("n_sim must be a positive integer")
  if(!is.numeric(p_true) || !length(p_true) %in% c(1L, K) || anyNA(p_true) ||
     any(!is.finite(p_true) | p_true < 0 | p_true > 1)) stop("p_true must contain one probability per cohort")
  p_true <- rep_len(p_true, K)
  if(design$futility == "evalue" && design$p1 <= grid$p0) stop("futility needs p1 > p0")
  mat <- function(x) matrix(x, S, K, byrow = TRUE)
  nmx <- mat(design$n_max)
  ncap <- mat(design$n_test)
  entry <- mat(design$entry)
  deadline <- mat(design$close_time)
  extra <- mat(design$expansion$additional_n)
  fast_rate <- mat(design$rate * design$expansion$rate_multiplier)

  # Generate all potential outcomes before any fitting draws. The array's patient
  # prefix is common to every method with the same S, K and outcome seed.
  if(is.null(X)){
    set.seed(seed)
    X <- array(runif(S * K * max(design$n_sim)) < rep(p_true, each = S),
               c(S, K, max(design$n_sim)))
  }
  if(length(dim(X)) != 3L || any(dim(X)[1:2] != c(S, K)) || dim(X)[3] < max(design$n_sim) ||
     anyNA(X) || any(!X %in% c(0, 1))) stop("X must supply binary outcomes for all trials, cohorts and required patients")
  CY <- array(0L, c(S, K, dim(X)[3] + 1L))
  for(i in seq_len(dim(X)[3])) CY[, , i + 1L] <- CY[, , i] + X[, , i]
  observed_y <- function(N){
    matrix(CY[cbind(rep(seq_len(S), K), rep(seq_len(K), each = S), as.vector(N) + 1L)], S, K)
  }

  thr <- log(1 / design$alpha)
  lmax <- log(1 / grid$p0)
  efut <- design$futility == "evalue"
  if(efut){
    fut <- futility_side(grid, design$p1)
    thr_f <- log(1 / design$beta)
  }
  test_end <- pmin(design$close_time, design$entry + design$n_test / design$rate)
  last_test <- max(ceiling(test_end / design$look_every - 1e-9) * design$look_every)
  duration_extra <- if(design$expansion$enabled) max(design$expansion$additional_n /
                         (design$rate * design$expansion$rate_multiplier)) else 0
  final_time <- last_test + duration_extra + 2 * design$look_every
  if(!is.finite(final_time)) stop("calendar horizon is not finite")
  times <- seq(design$look_every, final_time, by = design$look_every)

  # status describes the ORIGINAL test: 0 undecided, 1 efficacy, 2 futility,
  # 3 testing cap, 4 computational cap, 5 scheduled closure without rejection.
  n <- y <- matrix(0L, S, K)
  logE <- logEf <- matrix(0, S, K)
  status <- matrix(0L, S, K)
  expanding <- expansion_triggered <- closed_scheduled <- matrix(FALSE, S, K)
  n_decision <- y_decision <- matrix(NA_real_, S, K)
  time_close <- matrix(NA_real_, S, K)
  decision_reason <- closure_reason <- matrix(NA_character_, S, K)
  res <- list(time = matrix(NA_real_, S, K), post_mean = matrix(NA_real_, S, K),
              p_above = matrix(NA_real_, S, K), ci_lo = matrix(NA_real_, S, K),
              ci_hi = matrix(NA_real_, S, K), pex = matrix(NA_real_, S, K),
              prior_mean = matrix(NA_real_, S, K), rhat = matrix(NA_real_, S, K))

  make_prior <- function(lp){
    w <- restrict(lp, grid)
    if(design$prior_form == "beta") w <- scaled_beta(w, grid)
    return(w)
  }
  fit <- priors_and_summaries(engine, n, n, matrix(TRUE, S, K), fit_seed)
  lp_first <- pairs_logpost(fit, (seq_len(K) - 1L) * S + 1L, S)
  W <- make_prior(lp_first)[rep(seq_len(K), each = S), , drop = FALSE]
  check_priors(W, grid)
  if(efut){
    Wf <- restrict_below(lp_first, fut)[rep(seq_len(K), each = S), , drop = FALSE]
    check_priors_below(Wf, fut)
  }

  tr <- list()
  for(a in seq_along(times)){
    t <- times[a]
    act <- status == 0L
    if(!any(act | expanding)) break

    # Recruitment during testing follows its compiled window and testing cap.
    n_new <- n
    n_new[act] <- mat(planned_n(design, t))[act]
    # The expansion clock starts at the efficacy decision; there is no catch-up
    # for patients who could not have enrolled before that decision.
    if(any(expanding)){
      ex_n <- n_decision[expanding] + pmin(extra[expanding],
        floor(fast_rate[expanding] * pmax(0, pmin(t, deadline[expanding]) -
                                           res$time[expanding]) + 1e-9))
      n_new[expanding] <- ex_n
    }
    y_new <- observed_y(n_new)

    # Factors use priors frozen before this block, and only undecided tests update.
    upd <- which(act & n_new > n)
    if(length(upd)){
      dy <- (y_new - y)[upd]
      dn <- (n_new - n)[upd]
      logE[upd] <- logE[upd] + log_factor(W[upd, , drop = FALSE], dy, dn, grid)
      if(efut) logEf[upd] <- logEf[upd] + log_factor(Wf[upd, , drop = FALSE], dy, dn, fut)
      if(anyNA(logE[upd]) || anyNA(logEf[upd])) stop("an e-value is NaN: check the priors and their support")
    }
    n <- n_new
    y <- y_new

    # A final analysis can use outcomes accrued up to an off-grid deadline.
    # Efficacy/futility decisions concern those data; the deadline still prevents
    # every postdeadline arrival and takes priority over expansion recruitment.
    eligible <- act & t >= entry
    status[eligible & logE >= thr] <- 1L
    if(efut) status[eligible & status == 0L & logEf >= thr_f] <- 2L
    status[eligible & status == 0L & t >= deadline] <- 5L
    status[eligible & status == 0L & n >= nmx] <- 3L
    if(design$futility == "unreachable"){
      status[eligible & status == 0L & is.finite(nmx) & logE + (nmx - n) * lmax < thr] <- 2L
    }
    status[eligible & status == 0L & n >= ncap] <- 4L
    now <- act & status != 0L
    if(any(now)){
      res$time[now] <- t
      n_decision[now] <- n[now]
      y_decision[now] <- y[now]
      res$prior_mean[now] <- (W %*% grid$support)[now]
      labels <- c("efficacy", "futility", "sample_cap", "simulation_cap", "scheduled_close")
      decision_reason[now] <- labels[status[now]]
      trigger <- now & status == 1L & design$expansion$enabled & extra > 0
      expansion_triggered[trigger] <- TRUE
      expanding[trigger & t < deadline] <- TRUE
      close_now <- now & !expanding
      time_close[close_now] <- pmin(t, deadline[close_now])
      closure_reason[close_now] <- decision_reason[close_now]
      scheduled <- close_now & t >= deadline
      closed_scheduled[scheduled] <- TRUE
      closure_reason[scheduled] <- "scheduled_close"
    }

    # Expansion can end between analyses when its quota or deadline is reached.
    finished <- expanding & (n >= n_decision + extra | t >= deadline)
    if(any(finished)){
      quota_time <- res$time[finished] + extra[finished] / fast_rate[finished]
      scheduled <- deadline[finished] <= quota_time
      time_close[finished] <- pmin(quota_time, deadline[finished])
      closed_scheduled[finished] <- scheduled
      closure_reason[finished] <- ifelse(scheduled, "scheduled_close", "expansion_complete")
      expanding[finished] <- FALSE
    }

    # All available expansion outcomes are optional donors, never same-block priors.
    fit_n <- n
    fit_y <- y
    if(!design$expansion$borrow){
      decided_eff <- status == 1L
      fit_n[decided_eff] <- n_decision[decided_eff]
      fit_y[decided_eff] <- y_decision[decided_eff]
    }
    if(trace){
      tr[[length(tr) + 1L]] <- list(time = t, n = n, y = y, logE = logE, logEf = logEf,
        prior_mean = matrix(W %*% grid$support, S, K), status = status, expanding = expanding,
        n_borrow = fit_n, y_borrow = fit_y)
    }
    need <- status == 0L | now
    if(!any(need)) next
    fit <- priors_and_summaries(engine, fit_y, fit_n, need, fit_seed + a)

    ix <- which(status == 0L)
    if(length(ix)){
      lp <- pairs_logpost(fit, ix, S)
      W[ix, ] <- make_prior(lp)
      if(efut) Wf[ix, ] <- restrict_below(lp, fut)
    }
    # Posterior summaries describe the ORIGINAL decision, not a later expanded N.
    ix <- which(now)
    if(length(ix)){
      lp <- pairs_logpost(fit, ix, S)
      pr <- exp(lp - row_max(lp))
      pr <- pr / rowSums(pr)
      cp <- t(apply(pr, 1, cumsum))
      res$post_mean[ix] <- pr %*% grid$p
      res$p_above[ix] <- rowSums(pr[, grid$above, drop = FALSE])
      res$ci_lo[ix] <- grid$p[max.col(cp >= 0.05, "first")]
      res$ci_hi[ix] <- grid$p[max.col(cp >= 0.95, "first")]
      s <- (ix - 1) %% S + 1
      k <- (ix - 1) %/% S + 1
      res$pex[ix] <- fit$po$pex[cbind(fit$state[s], k)]
      if(!is.null(fit$po$rhat)) res$rhat[ix] <- fit$po$rhat[cbind(fit$state[s], k)]
    }
  }
  if(any(status == 0L | expanding) || anyNA(time_close) || anyNA(n_decision)){
    stop("simulation ended before every testing and recruitment phase was recorded")
  }

  out <- data.frame(trial = rep(seq_len(S), K), basket = rep(design$layout$basket, each = S),
    row = rep(design$layout$row, each = S), col = rep(design$layout$col, each = S),
    entry = rep(design$entry, each = S), p_true = rep(p_true, each = S),
    null = rep(p_true <= grid$p0 + 1e-12, each = S),
    reject = as.vector(status == 1L), stopped = as.vector(status == 2L),
    open = as.vector(status == 4L), n = as.vector(n), y = as.vector(y),
    logE = as.vector(logE), logEf = as.vector(logEf), lapply(res, as.vector))
  out$n_decision <- as.vector(n_decision)
  out$y_decision <- as.vector(y_decision)
  out$time_close <- as.vector(time_close)
  out$n_expansion <- out$n - out$n_decision
  out$expanded <- out$n_expansion > 0
  out$expansion_triggered <- as.vector(expansion_triggered)
  out$closed_scheduled <- as.vector(closed_scheduled)
  out$decision_reason <- as.vector(decision_reason)
  out$closure_reason <- as.vector(closure_reason)
  out$cover <- out$ci_lo <= out$p_true & out$p_true <= out$ci_hi
  if(trace) attr(out, "trace") <- tr
  return(out)
}

################################################################################
################################################################################
# Comparators: a frequentist and two Bayesian tests at a fixed sample size
#
# These are NOT e-value methods. Every basket is analysed once, with exactly n_fix
# patients (no interim analyses, no early stopping):
#   'frequentist: binomial test'  one-sided exact binomial test of H0: p <= p0 at level
#                                 alpha, per basket (no borrowing);
#   'Bayesian: no borrowing'      posterior P(p > p0 | data) under a Beta(a0, b0) prior,
#                                 per basket;
#   'Bayesian: EXNEX'             posterior P(p > p0 | data) under the EXNEX model of
#                                 Neuenschwander et al. (2016), fitted to all baskets at
#                                 once, as compared in Zhou and Ji (2021, RoBoT).
# A Bayesian test rejects when that probability exceeds a threshold gamma. With a Beta
# prior and no borrowing, exact calibration gives the binomial test's rejection rule and
# per-basket type I error control in every configuration of the other baskets. EXNEX uses
# simulation to target alpha under the global null (every p = p0); this empirical
# calibration is not an exact population guarantee and does not control mixed scenarios.
################################################################################
################################################################################

################################################################################
# Type of a model: e-value, frequentist or Bayesian comparator
################################################################################
comparator_type <- function(model){
  # model = names in Models (setting.R); returns 'e-value', 'frequentist' or 'Bayesian'
  return(ifelse(grepl("^frequentist", model), "frequentist",
                ifelse(grepl("^Bayesian", model), "Bayesian", "e-value")))
}

################################################################################
# Critical value of the one-sided exact binomial test
################################################################################
binomial_critical <- function(n, p0, alpha){
  # Smallest number of responses c with P(Y >= c | p0) <= alpha, Y ~ Binomial(n, p0)
  cc <- 0:(n + 1)
  return(min(cc[pbinom(cc - 1, n, p0, lower.tail = FALSE) <= alpha]))
}

################################################################################
# Posterior summaries of the Bayesian comparators
################################################################################
bayes_summaries <- function(Y, N, p0, model, a0 = 1, b0 = 1, engine = NULL, chunk = 500){
  # Y, N = (trials x baskets) responses and patients
  # model = 'beta' (no borrowing, Beta(a0, b0) prior) or 'exnex' (engine = engine_oneway)
  # chunk = data states fitted together by the EXNEX engine (memory)
  # Returns (trials x baskets) matrices: p_above = P(p > p0 | data), post_mean,
  # ci_lo and ci_hi (90% interval) and pex (posterior probability of EX).
  if(model == "beta"){
    a <- a0 + Y
    b <- b0 + N - Y
    return(list(p_above = pbeta(p0, a, b, lower.tail = FALSE), post_mean = a / (a + b),
                ci_lo = qbeta(0.05, a, b), ci_hi = qbeta(0.95, a, b), pex = Y * NA_real_))
  }
  grid <- engine$grid
  S <- nrow(Y)
  K <- ncol(Y)
  out <- list(p_above = matrix(NA_real_, S, K), post_mean = matrix(NA_real_, S, K),
              ci_lo = matrix(NA_real_, S, K), ci_hi = matrix(NA_real_, S, K),
              pex = matrix(NA_real_, S, K))
  for(start in seq(1, S, by = chunk)){
    i <- start:min(S, start + chunk - 1)
    po <- engine$posterior(Y[i, , drop = FALSE], N[i, , drop = FALSE])
    for(k in seq_len(K)){
      lp <- matrix(po$logpost[, k, ], length(i))
      pr <- exp(lp - row_max(lp))
      pr <- pr / rowSums(pr)
      cp <- pr
      for(g in 2:ncol(cp)){
        cp[, g] <- cp[, g - 1] + cp[, g]
      }
      out$p_above[i, k] <- rowSums(pr[, grid$above, drop = FALSE])
      out$post_mean[i, k] <- pr %*% grid$p
      out$ci_lo[i, k] <- grid$p[max.col(cp >= 0.05, "first")]
      out$ci_hi[i, k] <- grid$p[max.col(cp >= 0.95, "first")]
    }
    out$pex[i, ] <- po$pex
  }
  return(out)
}

################################################################################
# Threshold of a Bayesian comparator, calibrated under the global null
################################################################################
calibrate_threshold <- function(p_above, K, n, p0, alpha, n_cal = 10000, seed = 1, chunk = 2000,
                                 eligible = rep(TRUE, K), per_basket = FALSE){
  # p_above = function(Y, N) giving P(p > p0 | data) as a (trials x baskets) matrix
  # K = number of baskets; n = scalar or vector of actual patients; n_cal = simulated trials
  # Returns gamma: rejecting when P(p > p0 | data) > gamma rejects at most a share alpha
  # of the null baskets in n_cal trials under the global null (baskets pooled: they are
  # exchangeable there). This is a calibration-sample property; assess population error
  # in independent trials, allowing for Monte Carlo uncertainty and within-trial dependence.
  # With heterogeneous scheduled sample sizes, per_basket=TRUE takes the maximum of
  # each eligible basket's empirical cutoff. Incomplete baskets cannot reject.
  if(!length(n) || !length(eligible) || !(length(n) %in% c(1L, K)) || length(eligible) != K){
    stop("calibration sample sizes and eligibility must match the layout")
  }
  n <- rep_len(n, K)
  if(any(!is.finite(n)) || any(n < 0 | n != floor(n)) || anyNA(eligible)){
    stop("invalid calibration sample sizes or eligibility")
  }
  if(!any(eligible)) return(1)
  if(length(n_cal) != 1L || !is.finite(n_cal) || n_cal < 1 || n_cal != floor(n_cal)){
    stop("n_cal must be a positive integer")
  }
  set.seed(seed)
  v <- if(per_basket) matrix(numeric(0), 0, sum(eligible)) else NULL
  for(start in seq(1, n_cal, by = chunk)){
    m <- min(chunk, n_cal - start + 1)
    Y <- matrix(rbinom(m * K, rep(n, each = m), p0), m, K)
    prob <- p_above(Y, matrix(n, m, K, byrow = TRUE))
    if(!is.matrix(prob) || !identical(dim(prob), c(as.integer(m), as.integer(K))) || any(!is.finite(prob))){
      stop("calibration posterior must return finite probabilities with dimensions trials x baskets")
    }
    if(per_basket){
      v <- rbind(v, prob[, eligible, drop = FALSE])
    }else{
      v <- c(v, as.vector(prob[, eligible, drop = FALSE]))
    }
  }
  if(per_basket){
    cutoff <- apply(v, 2, function(x) sort(x, decreasing = TRUE)[floor(alpha * length(x)) + 1L])
    return(max(cutoff))
  }
  v <- sort(v, decreasing = TRUE)
  return(v[floor(alpha * length(v)) + 1])
}

calibrate_beta <- function(n, p0, alpha, a0 = 1, b0 = 1){
  # Exact calibration for 'Bayesian: no borrowing': P(p > p0 | y) increases with y, so
  # the threshold is P(p > p0 | c - 1 responses), with c the binomial critical value.
  # Keep full precision and the strict > rule: rounding gamma can include c - 1 responses.
  cc <- binomial_critical(n, p0, alpha)
  return(pbeta(p0, a0 + cc - 1, b0 + n - cc + 1, lower.tail = FALSE))
}

################################################################################
# Simon's two-stage design: operating characteristics
################################################################################
simon_oc <- function(n1, r1, n, r, p){
  # Simon (1989): stop for futility after n1 patients with at most r1 responses; otherwise
  # continue to n patients and reject H0: p <= p0 with more than r responses in total.
  # There is no early stop for efficacy.
  # p = true response rate(s)
  # Returns per p: reject = P(reject H0), pet = probability of early termination after
  # stage 1 and EN = expected number of patients.
  x1 <- (r1 + 1):n1
  reject <- vapply(p, function(q){
    sum(dbinom(x1, n1, q) * pbinom(r - x1, n - n1, q, lower.tail = FALSE))
  }, numeric(1))
  pet <- pbinom(r1, n1, p)
  return(data.frame(p = p, reject = reject, pet = pet, EN = n1 + (1 - pet) * (n - n1)))
}

################################################################################
# Simon's two-stage design: all designs with n patients in total
################################################################################
simon_candidates <- function(n, p0, p1, alpha){
  # n = total number of patients; p0, p1 = response rates of H0 and of the alternative
  # For every stage-1 size n1 and futility bound r1, the smallest critical value r with
  # type I error <= alpha (the most powerful r for that n1 and r1).
  # Returns a data frame (n1, r1, n, r, typeI, power, EN0), or NULL if there is none.
  r <- 0:(n - 1)
  out <- list()
  for(n1 in seq_len(n - 1)){
    x1 <- 0:n1
    # P(X1 > r1 and X1 + X2 > r): rows r1 = 0, ..., n1 - 1; columns r = 0, ..., n - 1
    reject_prob <- function(p){
      joint <- dbinom(x1, n1, p) * outer(x1, r, function(x, rr){pbinom(rr - x, n - n1, p, lower.tail = FALSE)})
      at_least <- apply(joint, 2, function(v){rev(cumsum(rev(v)))})   # P(X1 >= x1, total > r)
      return(at_least[-1, , drop = FALSE])
    }
    typeI <- reject_prob(p0)
    typeI[outer(0:(n1 - 1), r, ">")] <- Inf   # the final bound r is at least r1
    ok <- typeI <= alpha + 1e-12
    has <- which(rowSums(ok) > 0)
    if(!length(has)){
      next
    }
    first <- max.col(ok[has, , drop = FALSE], ties.method = "first")
    r1 <- has - 1
    out[[length(out) + 1]] <- data.frame(n1 = n1, r1 = r1, n = n, r = r[first],
                                         typeI = typeI[cbind(has, first)],
                                         power = reject_prob(p1)[cbind(has, first)],
                                         EN0 = n1 + (n - n1) * pbinom(r1, n1, p0, lower.tail = FALSE))
  }
  if(!length(out)){
    return(NULL)
  }
  return(do.call(rbind, out))
}

################################################################################
# Simon's two-stage design: the optimal or minimax design
################################################################################
simon_design <- function(p0, p1, alpha, beta, type = "optimal", n_limit = 60){
  # p0, p1 = response rates of H0 and of the alternative; alpha, beta = error rates
  # type = 'optimal': the smallest expected sample size under p0, EN(p0), among all designs
  #        with type I error <= alpha and power >= 1 - beta (Simon 1989);
  #        'minimax': the smallest maximum sample size n, then the smallest EN(p0)
  # n_limit = largest total sample size that is searched (all n = 2, ..., n_limit)
  # Returns a list: n1, r1, n, r, typeI, power, EN0, PET0 (early termination under p0).
  # Checked against Simon's (1989) table: Additional_files/validation/simon_checks.R.
  if(length(type) != 1L || is.na(type) || !type %in% c("optimal", "minimax")) stop("Simon type must be 'optimal' or 'minimax'")
  pars <- c(p0, p1, alpha, beta)
  if(length(pars) != 4L || any(!is.finite(pars) | pars <= 0 | pars >= 1) || p0 >= p1){
    stop("Simon needs 0 < p0 < p1 < 1 and alpha, beta in (0,1)")
  }
  if(length(n_limit) != 1L || !is.finite(n_limit) || n_limit < 2 || n_limit != floor(n_limit)){
    stop("Simon n_limit must be an integer of at least two")
  }
  best <- NULL
  for(n in 2:n_limit){
    cand <- simon_candidates(n, p0, p1, alpha)
    if(is.null(cand)){
      next
    }
    cand <- cand[cand$power >= 1 - beta - 1e-12, , drop = FALSE]
    if(!nrow(cand)){
      next
    }
    b <- cand[which.min(cand$EN0), ]
    if(type == "minimax"){
      best <- b
      break
    }
    if(is.null(best) || b$EN0 < best$EN0 - 1e-9){
      best <- b
    }
  }
  if(is.null(best)){
    stop("no Simon design with n <= n_limit")
  }
  out <- as.list(best)
  out$PET0 <- pbinom(out$r1, out$n1, p0)
  out$type <- type
  return(out)
}

################################################################################
# Simulate trials with Simon's two-stage design in every cohort
################################################################################
comparator_at_look <- function(t, interval){
  # Analyses start at interval, not at time zero.
  return(pmax(1, ceiling(t / interval - 1e-9)) * interval)
}

comparator_available <- function(start, end, rate, quota){
  # The arrival at an exact closing time is included. An unopened interval has no data.
  out <- pmin(quota, floor(rate * pmax(0, end - start) + 1e-9))
  out[!is.finite(start)] <- 0
  return(out)
}

comparator_outcomes <- function(p_true, S, K, n, seed){
  if(length(p_true) != K || any(!is.finite(p_true)) || any(p_true < 0 | p_true > 1)){
    stop("p_true must contain one probability per cohort")
  }
  if(length(S) != 1L || !is.finite(S) || S < 1 || S != floor(S)){
    stop("n_sim must be a positive integer")
  }
  set.seed(seed)
  X <- array(runif(S * K * n) < rep(p_true, each = S), c(S, K, n))
  CY <- array(0L, c(S, K, n + 1L))
  for(i in seq_len(n)) CY[, , i + 1L] <- CY[, , i] + X[, , i]
  return(CY)
}

comparator_prefix <- function(CY, N){
  S <- dim(CY)[1]; K <- dim(CY)[2]
  return(matrix(CY[cbind(rep(seq_len(S), K), rep(seq_len(K), each = S),
                         as.vector(N) + 1L)], S, K))
}

comparator_binomial_summary <- function(Y, N){
  # Descriptive fixed-N Clopper-Pearson intervals; not a sequential coverage guarantee.
  return(list(post_mean = ifelse(N > 0, Y / N, NA_real_), p_above = Y * NA_real_,
              ci_lo = ifelse(Y == 0, 0, qbeta(0.05, pmax(Y, 1), pmax(N - Y + 1, 1))),
              ci_hi = ifelse(Y == N, 1, qbeta(0.95, pmax(Y + 1, 1), pmax(N - Y, 1))),
              pex = Y * NA_real_))
}

comparator_finish <- function(p_true, design, CY, p0, N, Y, time, reject, stopped,
                              decision_reason, summaries){
  # Preserve the original decision and its posterior. Expansion affects resource totals
  # only, starts at that decision, and never catches up recruitment lost during a pause.
  S <- nrow(N); K <- ncol(N)
  mat <- function(x) matrix(x, S, K, byrow = TRUE)
  deadline <- mat(design$close_time)
  closed_scheduled <- is.finite(deadline) & deadline <= time + 1e-9
  time_close <- pmin(time, deadline)
  closure_reason <- decision_reason
  closure_reason[closed_scheduled] <- "scheduled_close"
  extra <- mat(design$expansion$additional_n)
  expansion_rate <- mat(design$rate * design$expansion$rate_multiplier)
  expansion_triggered <- reject & design$expansion$enabled & extra > 0
  n_expansion <- matrix(0L, S, K)
  if(any(expansion_triggered)){
    available <- comparator_available(time, deadline, expansion_rate, extra)
    n_expansion[expansion_triggered] <- available[expansion_triggered]
    quota_time <- time + extra / expansion_rate
    time_close[expansion_triggered] <- pmin(deadline, quota_time)[expansion_triggered]
    # When a deadline already passed before the decision, no expansion is possible.
    closed_scheduled[expansion_triggered] <-
      (is.finite(deadline) & deadline <= quota_time + 1e-9)[expansion_triggered]
    closure_reason[expansion_triggered] <- "expansion_complete"
    closure_reason[expansion_triggered & closed_scheduled] <- "scheduled_close"
  }
  N_total <- N + n_expansion
  Y_total <- comparator_prefix(CY, N_total)
  out <- data.frame(trial = rep(seq_len(S), K), basket = rep(design$layout$basket, each = S),
                    row = rep(design$layout$row, each = S), col = rep(design$layout$col, each = S),
                    entry = rep(design$entry, each = S),
                    p_true = rep(p_true, each = S), null = rep(p_true <= p0 + 1e-12, each = S),
                    reject = as.vector(reject), stopped = as.vector(stopped),
                    open = as.vector(decision_reason == "simulation_cap" & !closed_scheduled),
                    n = as.vector(N_total), y = as.vector(Y_total),
                    n_decision = as.vector(N), y_decision = as.vector(Y),
                    time = as.vector(time), time_close = as.vector(time_close),
                    n_expansion = as.vector(n_expansion), expanded = as.vector(n_expansion > 0),
                    expansion_triggered = as.vector(expansion_triggered),
                    closed_scheduled = as.vector(closed_scheduled),
                    decision_reason = as.vector(decision_reason), closure_reason = as.vector(closure_reason),
                    logE = NA_real_, logEf = NA_real_,
                    post_mean = as.vector(summaries$post_mean), p_above = as.vector(summaries$p_above),
                    ci_lo = as.vector(summaries$ci_lo), ci_hi = as.vector(summaries$ci_hi),
                    pex = as.vector(summaries$pex), prior_mean = NA_real_, rhat = NA_real_)
  out$cover <- out$ci_lo <= out$p_true & out$p_true <= out$ci_hi
  return(out)
}

simulate_simon <- function(p_true, design, n_sim, simon, p0, seed = 1){
  # Each cohort pauses at exactly n1 until its stage-1 look. If it passes, its accrual
  # clock restarts at that look. Incomplete stage quotas never permit efficacy rejection.
  # The common patient stream is indexed by (trial, cohort, enrolled patient), independent
  # of the cohort's calendar pauses. Post-rejection expansion retains the original test.
  pars <- unlist(simon[c("n1", "r1", "n", "r")], use.names = FALSE)
  if(length(pars) != 4L || any(!is.finite(pars)) || any(pars != floor(pars)) ||
     simon$n1 < 1 || simon$n <= simon$n1 || simon$r1 < 0 || simon$r1 >= simon$n1 ||
     simon$r < simon$r1 || simon$r >= simon$n){
    stop("invalid Simon stage sizes or response cutoffs")
  }
  design <- complete_design(design)
  K <- nrow(design$layout); S <- n_sim
  mat <- function(x) matrix(x, S, K, byrow = TRUE)
  budget <- pmin(simon$n, design$n_test)
  extra <- if(design$expansion$enabled) design$expansion$additional_n else rep(0, K)
  CY <- comparator_outcomes(p_true, S, K, max(budget + extra), seed)
  first_target <- pmin(simon$n1, budget)
  first_n <- comparator_available(design$entry, design$close_time, design$rate, first_target)
  first_event <- pmin(design$close_time, design$entry + first_target / design$rate)
  first_time <- comparator_at_look(first_event, design$look_every)
  N1 <- mat(first_n)
  Y1 <- comparator_prefix(CY, N1)
  full_first <- mat(first_n == simon$n1)
  stop1 <- full_first & Y1 <= simon$r1
  continues <- full_first & !stop1

  second_target <- pmax(0, budget - simon$n1)
  second_n <- comparator_available(first_time, design$close_time, design$rate, second_target)
  second_event <- pmax(first_time, pmin(design$close_time, first_time + second_target / design$rate))
  second_time <- comparator_at_look(second_event, design$look_every)
  N <- N1
  N[continues] <- mat(simon$n1 + second_n)[continues]
  Y <- comparator_prefix(CY, N)
  time <- mat(first_time)
  time[continues] <- mat(second_time)[continues]
  reject <- continues & N == simon$n & Y > simon$r

  reason <- matrix("not_rejected", S, K)
  incomplete <- !stop1 & N < simon$n
  reason[incomplete] <- "sample_cap"
  reason[incomplete & mat(design$n_test < design$n_max)] <- "simulation_cap"
  reason[incomplete & mat(is.finite(design$close_time)) & mat(design$close_time) <= time + 1e-9] <- "scheduled_close"
  reason[stop1] <- "futility"
  reason[reject] <- "efficacy"
  return(comparator_finish(p_true, design, CY, p0, N, Y, time, reject, stop1, reason,
                           comparator_binomial_summary(Y, N)))
}

################################################################################
# Simulate trials with a comparator
################################################################################
simulate_comparator <- function(p_true, design, model, n_sim, n_fix, p0, alpha, seed = 1,
                                threshold = NULL, post = NULL){
  # Fixed comparators require their full quota to reject. No-borrowing decisions occur
  # at each cohort's next look; pooled EXNEX retains one common final analysis. Closed
  # incomplete cohorts receive an administrative nonrejection at their own next look.
  # Every posterior uses only the platform data available at its recorded decision time.
  if(model == "frequentist: Simon two-stage"){
    stop("Simon's two-stage design is simulated with simulate_simon()")
  }
  if(length(n_fix) != 1L || !is.finite(n_fix) || n_fix < 1 || n_fix != floor(n_fix)){
    stop("n_fix must be a positive integer")
  }
  if(!model %in% c("frequentist: binomial test", "Bayesian: no borrowing", "Bayesian: EXNEX")){
    stop("unknown fixed comparator")
  }
  design <- complete_design(design)
  K <- nrow(design$layout); S <- n_sim
  mat <- function(x) matrix(x, S, K, byrow = TRUE)
  target <- pmin(n_fix, design$n_test)
  available <- comparator_available(design$entry, design$close_time, design$rate, target)
  own_time <- comparator_at_look(pmin(design$close_time, design$entry + target / design$rate),
                                 design$look_every)
  decision_time <- own_time
  eligible <- available >= n_fix
  if(model == "Bayesian: EXNEX") decision_time[eligible] <- max(own_time)
  extra <- if(design$expansion$enabled) design$expansion$additional_n else rep(0, K)
  CY <- comparator_outcomes(p_true, S, K, max(target + extra), seed)
  N <- mat(available)
  Y <- comparator_prefix(CY, N)
  time <- mat(decision_time)
  type <- comparator_type(model)
  if(type == "frequentist"){
    reject <- mat(eligible) & Y >= binomial_critical(n_fix, p0, alpha)
    s <- comparator_binomial_summary(Y, N)
  }else{
    if(!is.function(post) || length(threshold) != 1L || !is.finite(threshold) ||
       threshold < 0 || threshold > 1){
      stop("Bayesian comparators need a posterior function and threshold in [0, 1]")
    }
    s <- setNames(replicate(5, matrix(NA_real_, S, K), simplify = FALSE),
                  c("post_mean", "p_above", "ci_lo", "ci_hi", "pex"))
    for(t in sort(unique(decision_time))){
      cols <- which(decision_time == t)
      nt <- comparator_available(design$entry, pmin(t, design$close_time), design$rate, target)
      Nt <- mat(nt)
      st <- post(comparator_prefix(CY, Nt), Nt)
      for(v in names(s)) s[[v]][, cols] <- st[[v]][, cols, drop = FALSE]
    }
    reject <- mat(eligible) & s$p_above > threshold
  }
  reason <- matrix("not_rejected", S, K)
  reason[, !eligible] <- "sample_cap"
  reason[mat(!eligible & design$n_test < design$n_max)] <- "simulation_cap"
  reason[mat(!eligible & is.finite(design$close_time) & design$close_time <= own_time + 1e-9)] <- "scheduled_close"
  reason[reject] <- "efficacy"
  return(comparator_finish(p_true, design, CY, p0, N, Y, time, reject, matrix(FALSE, S, K), reason, s))
}

################################################################################
# Comparator of one recruitment design (from the settings)
################################################################################
make_comparator <- function(model, layout, seed, design = NULL){
  # model = 'Bayesian: no borrowing' or 'Bayesian: EXNEX'; layout = layout of the trial
  # seed = seed of the calibration; optional design supplies calendar closing windows
  # Uses the settings p0, p1, alpha, n_fixed, bayes_threshold, n_calibration, bayes_a0,
  # bayes_b0 and bayes_exnex. The common EXNEX analysis uses actual predecision counts;
  # expansion starts after that analysis and therefore is not part of calibration.
  K <- nrow(layout)
  actual_n <- rep(n_fixed, K)
  if(!is.null(design)){
    design <- complete_design(design)
    if(!identical(as.character(layout$basket), as.character(design$layout$basket))){
      stop("calibration design and layout must contain the same ordered cohorts")
    }
    actual_n <- comparator_available(design$entry, design$close_time, design$rate,
                                      pmin(n_fixed, design$n_test))
  }
  eligible <- actual_n >= n_fixed
  scheduled <- any(actual_n != n_fixed)
  if(!model %in% c("Bayesian: no borrowing", "Bayesian: EXNEX")) stop("unknown Bayesian comparator")
  calibration <- "exact"
  if(model == "Bayesian: no borrowing"){
    post <- function(Y, N){
      return(bayes_summaries(Y, N, p0, "beta", a0 = bayes_a0, b0 = bayes_b0))
    }
    calibrate <- function(){
      return(calibrate_beta(n_fixed, p0, alpha, bayes_a0, bayes_b0))
    }
  }
  if(model == "Bayesian: EXNEX"){
    engine <- engine_oneway(theta_grid(p0), bayes_exnex$nex_p, n_max = n_fixed, w_ex = bayes_exnex$p_ex,
                            hyper = oneway_hyper(p0, bayes_exnex$mu_sd, bayes_exnex$tau_scale))
    post <- function(Y, N){
      return(bayes_summaries(Y, N, p0, "exnex", engine = engine))
    }
    calibrate <- function(){
      return(calibrate_threshold(function(Y, N){post(Y, N)$p_above}, K, actual_n, p0, alpha,
                                 n_calibration, seed, eligible = eligible, per_basket = scheduled))
    }
    calibration <- if(scheduled) "scheduled_global_null_mc_max_basket" else "global_null_mc"
  }
  if(is.numeric(bayes_threshold)){
    if(length(bayes_threshold) != 1L || !is.finite(bayes_threshold) || bayes_threshold < 0 || bayes_threshold > 1){
      stop("bayes_threshold must be one probability or 'calibrate'")
    }
    return(list(post = post, threshold = bayes_threshold, calibrated = FALSE,
                calibration = "fixed", actual_n = actual_n, eligible = eligible, calibration_trials = 0L))
  }
  if(!identical(bayes_threshold, "calibrate")) stop("bayes_threshold must be one probability or 'calibrate'")
  if(!any(eligible)){
    return(list(post = post, threshold = 1, calibrated = TRUE,
                calibration = "scheduled_no_eligible_cohort", actual_n = actual_n,
                eligible = eligible, calibration_trials = 0L))
  }
  return(list(post = post, threshold = calibrate(), calibrated = TRUE,
              calibration = calibration, actual_n = actual_n, eligible = eligible,
              calibration_trials = if(model == "Bayesian: EXNEX") n_calibration else 0L))
}

################################################################################
# All Bayesian comparators of a run: posterior and threshold per recruitment design
################################################################################
make_comparators <- function(recruitment, models, horizon, seed, separate_process = FALSE){
  # recruitment = Recruitment and models = Models (setting.R); horizon = 'fixed' or 'open'
  # seed = start seed of the run (each calibration has its own seed derived from it)
  # separate_process = TRUE: calibrate in a separate (forked) process. The calibration does
  #   large matrix products. In the main process these would start the threads of an
  #   OpenMP BLAS (e.g. OpenBLAS in EasyBuild R modules), and the workers forked afterwards
  #   (doParallel) then hang for ever. The results are the same either way.
  # Returns list(comparators = [[recruitment]][[model]] of make_comparator, thresholds).
  calibrate_all <- function(){
    comparators <- list()
    thresholds <- NULL
    for(r in names(recruitment)){
      design_r <- complete_design(make_design(recruitment[[r]], models[1], horizon))
      layout_r <- design_r$layout
      for(m in models[comparator_type(models) == "Bayesian"]){
        seed_cal <- seed + 3 * 10^6 + 100 * match(m, models) + match(r, names(recruitment))
        comparators[[r]][[m]] <- make_comparator(m, layout_r, seed_cal, design = design_r)
        calibrated <- comparators[[r]][[m]]$calibrated
        empirical <- calibrated && m == "Bayesian: EXNEX" && comparators[[r]][[m]]$calibration_trials > 0
        thresholds <- rbind(thresholds, data.frame(recruitment = r, model = m, baskets = nrow(layout_r),
                                                   threshold = comparators[[r]][[m]]$threshold,
                                                   calibrated = calibrated,
                                                   calibration = comparators[[r]][[m]]$calibration,
                                                   n_calibration = if(empirical) n_calibration else NA,
                                                   seed = if(empirical) seed_cal else NA,
                                                   eligible_baskets = sum(comparators[[r]][[m]]$eligible),
                                                   actual_n = paste(comparators[[r]][[m]]$actual_n, collapse = ";")))
      }
    }
    return(list(comparators = comparators, thresholds = thresholds))
  }
  if(separate_process && .Platform$OS.type == "unix"){
    out <- parallel::mccollect(parallel::mcparallel(calibrate_all()))[[1]]
    if(is.null(out)) stop("The calibration process of the comparators ended without a result.")
    if(inherits(out, "try-error")) stop("Calibration of the comparators failed: ", out)
    return(out)
  }
  return(calibrate_all())
}


################################################################################
# Design of one simulation cell (from the settings)
################################################################################
make_design <- function(recruitment, model, horizon){
  # recruitment = element of Recruitment (setting.R); model = one of Models
  # horizon = 'fixed' (efficacy, futility or n_max) or 'open' (no maximum, e-value futility)
  # Uses the settings p0, p1, alpha, beta, J, L, n_max, n_cap, look_every and futility_rule.
  # The opening time (entry) of every cohort comes from Recruitment: cohorts that open later
  # are the treatment arms added to the platform (t_add in setting.R).
  in_trial <- !is.na(recruitment$rate)
  all_cells <- grid_layout(J, L)
  missing <- lapply(which(!in_trial), function(i){c(all_cells$row[i], all_cells$col[i])})

  # Fixed horizon: stop at efficacy (E >= 1/alpha), at futility (futility_rule = 'evalue':
  # the futility e-value reaches 1/beta) or at n_max. futility_rule = 'none' is the rule
  # of eBBB (efficacy or n_max only).
  if(!futility_rule %in% c("evalue", "none")){
    stop("futility_rule must be 'evalue' or 'none'")
  }
  design <- list(layout = grid_layout(J, L, missing = missing), n_max = n_max,
                 rate = recruitment$rate[in_trial], entry = recruitment$entry[in_trial],
                 look_every = look_every, alpha = alpha, futility = futility_rule, p0 = p0, p1 = p1, beta = beta)
  if(exists("Platform", inherits = TRUE)){
    design$events <- Platform$events
    design$expansion <- Platform$expansion
  }
  if(model == "one-way EXNEX, scaled Beta"){
    design$prior_form <- "beta"
  }
  if(horizon == "open"){
    # No maximum: the open-ended design always needs the futility e-value.
    design$n_max <- Inf
    design$n_cap <- n_cap
    design$futility <- "evalue"
  }
  return(design)
}

################################################################################
# Borrowing model of one simulation cell (from the settings)
################################################################################
make_engine <- function(model, layout, p_true){
  # model = one of Models (setting.R); layout = layout of the trial
  # p_true = true response rates (only used by the oracle)
  # Uses the settings p0, p1, a0, b0, w_equal, w_col, p_ex, epsilon, tau, twoway_hyper, mcmc
  # and bayes_exnex (for 'EXNEX').
  grid <- theta_grid(p0)
  pbar <- (p0 + p1) / 2

  # Priors of eBBB (LR_evalue_multiple/lr_evalue.R)
  if(model == "no borrowing"){
    return(engine_ebbb(grid, layout, "no borrowing", a0, b0))
  }
  if(model == "power, equal"){
    return(engine_ebbb(grid, layout, "power", a0, b0, w_row = w_equal[["row"]], w_col = w_equal[["col"]]))
  }
  if(model == "power, column"){
    return(engine_ebbb(grid, layout, "power", a0, b0, w_row = w_col[["row"]], w_col = w_col[["col"]]))
  }
  if(model == "EX/NEX"){
    return(engine_ebbb(grid, layout, "EX/NEX", a0, b0, w_row = w_col[["row"]], w_col = w_col[["col"]],
                       p_ex = p_ex))
  }
  if(model == "similarity"){
    return(engine_ebbb(grid, layout, "similarity", a0, b0, epsilon = epsilon, tau = tau))
  }

  # EXNEX of Neuenschwander et al. (2016), the hierarchical model, one basket trial per
  # therapy (column): the cancer types of the same therapy are exchangeable (EX) or not
  # (NEX). Same hyperparameters as 'Bayesian: EXNEX' (bayes_exnex). The posterior is
  # computed at every analysis by numerical integration over (mu, tau) on a grid instead of
  # MCMC (Additional_files/docs/method-computation-2026-12-07.md).
  if(model == "EXNEX"){
    oneway <- engine_oneway(grid, bayes_exnex$nex_p, n_max = 30, w_ex = bayes_exnex$p_ex,
                            hyper = oneway_hyper(p0, bayes_exnex$mu_sd, bayes_exnex$tau_scale))
    return(engine_by_group(oneway, layout$col, name = "EXNEX per therapy"))
  }
  if(model == "oracle"){
    q <- list(true = p_true, eff = ifelse(p_true > p0 + 1e-12, p_true, p1), fut = ifelse(p_true < p1, p_true, p0))
    return(engine_ebbb(grid, layout, "oracle", q = q))
  }

  # Two-way EX/NEX with the hyperparameters of eBBB (exnex.stan); replaces its Stan fit
  if(model == "two-way EX/NEX"){
    prior <- twoway_prior(p0, pbar, w_ex = p_ex, mu_sd = twoway_hyper$mu_sd,
                          mu_range = grid$range,   # N(logit p0, 2^2) on [-10, 6]: mass outside < 1e-4
                          scale_a = twoway_hyper$scale_a, scale_b = twoway_hyper$scale_b,
                          scale_e = twoway_hyper$scale_e,
                          nex_mean = qlogis(p0), nex_sd = twoway_hyper$nex_sd)
    return(engine_twoway(grid, layout, pbar, n_max = 30, prior = prior, mcmc = mcmc))
  }

  # Earlier models, still available (add them to Models in setting.R)
  if(model == "none"){
    return(engine_none(grid, pbar))
  }
  if(model %in% c("one-way EXNEX", "one-way EXNEX, scaled Beta")){
    return(engine_oneway(grid, pbar, n_max = 30))
  }
  if(model == "two-way EXNEX"){
    return(engine_twoway(grid, layout, pbar, n_max = 30, mcmc = mcmc))
  }
  stop("unknown model")
}


################################################################################
################################################################################
# Part 4. Combining the cells and summaries (the figures are made by create_plots.R)
#
# The guarantee is per basket: P(reject) <= alpha for every basket with p <= p0.
# The platform-wide FWER (any null basket rejected) is not controlled at alpha and is
# reported separately. Open-ended designs: sample sizes are truncated at n_cap; the
# columns open / open_any report how often n_cap was reached.
################################################################################
################################################################################

################################################################################
# Separate output folder for a run; an explicit name can never overwrite a run
################################################################################
new_run_folder <- function(horizon, R, seed, run_id = NULL, root = "Result"){
  # run_id = optional short name; otherwise UTC time, R and seed, with a collision suffix.
  # root = output directory (also lets tests use a temporary folder).
  valid <- function(x) length(x) == 1 && !is.na(x) && grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x)
  if(!valid(horizon)) stop("Invalid horizon folder.")
  automatic <- is.null(run_id)
  if(automatic) run_id <- sprintf("%s-R%d-s%d", format(Sys.time(), "%Y%m%d-%H%M%S", tz = "UTC"), R, seed)
  reserved <- c("legacy", "cells", "Figures", "Tables", "latest.txt", "results.Rdata", "run.rds",
                "thresholds.csv", "baskets.csv", "platform.csv", "timing.csv", "session.txt")
  if(!valid(run_id) || run_id %in% reserved) stop("Invalid run_id.")
  parent <- file.path(root, horizon)
  dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  suffix <- 0L
  repeat{
    name <- if(suffix == 0L) run_id else paste0(run_id, "-", suffix)
    folder <- file.path(parent, name)
    if(dir.create(folder, showWarnings = FALSE)) break
    if(!file.exists(folder)) stop("Cannot create run folder: ", folder)
    if(!automatic) stop("Run already exists; choose a new run_id: ", folder)
    suffix <- suffix + 1L
  }
  if(!dir.create(file.path(folder, "cells"))) stop("Cannot create cell folder: ", folder)
  return(folder)
}

################################################################################
# Small run metadata, saved once per run rather than repeated in every result row
################################################################################
write_run_info <- function(Run, folder){
  # Run = settings, thresholds, arguments and provenance; no patient data or fitted engines.
  tmp <- tempfile("run-", tmpdir = folder)
  on.exit(unlink(tmp))
  saveRDS(Run, tmp, compress = "gzip")
  if(!file.rename(tmp, file.path(folder, "run.rds"))) stop("Cannot save run metadata: ", folder)
  invisible(folder)
}

################################################################################
# Select a completed run, or explicitly use the older unversioned output layout
################################################################################
resolve_run_folder <- function(horizon, run_id = NULL, root = "Result"){
  # Missing run_id = latest completed run; 'legacy' = Result/<horizon> before run folders.
  valid <- function(x) length(x) == 1 && !is.na(x) && grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", x)
  if(!valid(horizon)) stop("Invalid horizon folder.")
  parent <- file.path(root, horizon)
  latest <- file.path(parent, "latest.txt")
  if(is.null(run_id)) run_id <- if(file.exists(latest)) readLines(latest, warn = FALSE) else "legacy"
  if(!valid(run_id)) stop("Invalid run_id or latest.txt; select a run explicitly.")
  if(run_id == "legacy"){
    cells <- c(list.files(file.path(parent, "cells"), pattern = "^sim-.*\\.Rdata$"),
               list.files(parent, pattern = "^sim-.*\\.Rdata$"))
    if(!file.exists(file.path(parent, "results.Rdata")) && !length(cells)) stop("No results in ", parent)
    return(parent)
  }
  folder <- file.path(parent, run_id)
  info <- file.path(folder, "run.rds")
  if(!file.exists(info)) stop("No run metadata in ", folder)
  Run <- readRDS(info)
  if(!identical(Run$id, run_id) || !identical(Run$horizon, horizon)) stop("Run metadata does not match its folder.")
  if(!isTRUE(Run$complete) || !file.exists(file.path(folder, "results.Rdata"))) stop("Run is incomplete: ", folder)
  return(folder)
}


################################################################################
# All simulation cells in one data frame
################################################################################
combine_results <- function(files, scenarios = NULL, models = NULL){
  # files = the .Rdata files of the cells (each with the data frame Result)
  # scenarios, models = names in the order of setting.R (order of the factor levels)
  # Returns one data frame, one row per trial and basket. Text columns become factors,
  # which keeps the data frame small (about 3.5 million rows for 154 cells x 2000 trials).
  out <- vector("list", length(files))
  for(i in seq_along(files)){
    load(files[i])
    out[[i]] <- Result
  }
  d <- do.call(rbind, out)
  rownames(d) <- NULL
  if(is.null(scenarios)){
    scenarios <- unique(d$scenario)
  }
  if(is.null(models)){
    models <- unique(d$engine)
  }
  d$scenario <- factor(d$scenario, levels = scenarios)
  d$engine <- factor(d$engine, levels = models)
  d$recruitment <- factor(d$recruitment)
  d$basket <- factor(d$basket)
  d$horizon <- factor(d$horizon)
  return(d)
}

################################################################################
# Results per trial: false rejections, missed active baskets, sample size
################################################################################
reporting_columns <- function(d, n_stage1 = NULL){
  # n/y are total recruited observations; n_decision is the primary-test count.
  # Earlier runs stopped recruitment at the primary decision. They have no
  # recorded expansion phase: do not relabel n > Simon$n1 as expansion.
  if(is.null(d$n_decision)) d$n_decision <- d$n
  if(is.null(d$y_decision) && !is.null(d$y)) d$y_decision <- d$y
  if(is.null(d$time_close)) d$time_close <- d$time
  if(is.null(d$n_expansion)) d$n_expansion <- NA_real_
  d$expanded <- d$n_expansion > 0
  if(is.null(d$expansion_triggered)) d$expansion_triggered <- NA
  if(is.null(d$closed_scheduled)) d$closed_scheduled <- NA
  d$continued_past_stage1 <- if(is.null(n_stage1)) NA else d$n_decision > n_stage1
  return(d)
}

summarise_trials <- function(d, by = c("recruitment", "scenario", "engine")){
  # d = combined results (combine_results), one row per trial and basket
  # Returns one row per cell and trial with the number of null and active baskets,
  # false rejections (null baskets rejected), true rejections, missed active baskets
  # (not rejected), futility stops of null and active baskets, the total sample size, the
  # patients in null and in active baskets, and the duration of the trial.
  # Primary-decision, expansion and total recruitment are separate quantities.
  d <- reporting_columns(d)
  key <- interaction(d[, c(by, "trial")], drop = TRUE, lex.order = TRUE)
  first <- !duplicated(key)
  sums <- rowsum(cbind(null = d$null, active = !d$null, false_rej = d$reject & d$null,
                       true_rej = d$reject & !d$null, fut_null = d$stopped & d$null,
                       fut_active = d$stopped & !d$null, N = d$n, N_null = d$n * d$null,
                       N_active = d$n * !d$null, N_decision = d$n_decision,
                       N_decision_null = ifelse(d$null, d$n_decision, 0),
                       N_decision_active = ifelse(!d$null, d$n_decision, 0),
                       N_expansion = d$n_expansion,
                       N_expansion_null = ifelse(d$null, d$n_expansion, 0),
                       N_expansion_active = ifelse(!d$null, d$n_expansion, 0),
                       expanded_null = ifelse(d$null, d$expanded, 0),
                       expanded_active = ifelse(!d$null, d$expanded, 0),
                       expansion_triggered_null = ifelse(d$null, d$expansion_triggered, 0),
                       expansion_triggered_active = ifelse(!d$null, d$expansion_triggered, 0),
                       closed_scheduled_null = ifelse(d$null, d$closed_scheduled, 0),
                       closed_scheduled_active = ifelse(!d$null, d$closed_scheduled, 0)), key, reorder = FALSE)
  out <- d[first, c(by, "trial")]
  out$n_null <- sums[, "null"]
  out$n_active <- sums[, "active"]
  for(v in setdiff(colnames(sums), c("null", "active"))) out[[v]] <- sums[, v]
  out$missed <- out$n_active - out$true_rej
  out$decision_duration <- as.vector(tapply(d$time, key, max)[as.character(key[first])])
  out$duration <- as.vector(tapply(d$time_close, key, max)[as.character(key[first])])
  rownames(out) <- NULL
  return(out)
}

################################################################################
# Results per basket
################################################################################
summarise_baskets <- function(d, by = c("recruitment", "scenario", "engine"), n_stage1 = NULL){
  # d = output of simulate_trials with the grouping columns 'by'
  # Expansion means actual recruitment after the first efficacy rejection.
  # n_stage1 is only an optional, separately named continuation diagnostic.
  # reject = type I error (null basket) or power (active basket); type II = 1 - power.
  d <- reporting_columns(d, n_stage1)
  g <- interaction(d[, c(by, "basket")], drop = TRUE, lex.order = TRUE)

  one_basket <- function(x){
    rej <- mean(x$reject)
    out <- data.frame(x[1, c(by, "basket", "row", "col", "p_true", "null")],
                      entry = if(is.null(x$entry)) NA else x$entry[1],
                      trials = nrow(x),
                      reject = rej,
                      reject_se = sqrt(rej * (1 - rej) / nrow(x)),
                      stopped = mean(x$stopped),
                      open = if(is.null(x$open)) NA else mean(x$open),
                      expanded = mean(x$expanded),
                      expansion_triggered = mean(x$expansion_triggered),
                      closed_scheduled = mean(x$closed_scheduled),
                      continued_past_stage1 = mean(x$continued_past_stage1),
                      n_mean = mean(x$n),
                      n_se = sd(x$n) / sqrt(nrow(x)),
                      n_decision_mean = mean(x$n_decision),
                      n_decision_se = sd(x$n_decision) / sqrt(nrow(x)),
                      n_expansion_mean = mean(x$n_expansion),
                      n_expansion_se = sd(x$n_expansion) / sqrt(nrow(x)),
                      time_mean = mean(x$time),
                      time_close_mean = mean(x$time_close),
                      post_bias = mean(x$post_mean - x$p_true),
                      cover90 = mean(x$cover),
                      pex = mean(x$pex),
                      prior_mean = mean(x$prior_mean),
                      log10E = mean(x$logE) / log(10),
                      rhat_max = suppressWarnings(max(x$rhat, na.rm = TRUE)))
    return(out)
  }

  out <- do.call(rbind, lapply(split(d, g), one_basket))
  out$rhat_max[!is.finite(out$rhat_max)] <- NA
  rownames(out) <- NULL
  return(out)
}

################################################################################
# Results per platform: per-basket type I error, FWER, power and sample size
################################################################################
summarise_platform <- function(d, by = c("recruitment", "scenario", "engine"), n_stage1 = NULL){
  # d = output of simulate_trials with the grouping columns 'by'
  # n_stage1 is an optional continuation diagnostic, not an expansion definition.
  # The main statistics are the type I error per null basket, the type II error and power
  # per active basket, and primary/expansion/total sample size per cohort.
  # Monte Carlo SEs are over trial-level averages, preserving within-trial dependence.
  # The FWER is kept as a statistic.
  d <- reporting_columns(d, n_stage1)
  g <- interaction(d[, by], drop = TRUE, lex.order = TRUE)

  one_platform <- function(x){
    tr <- split(x, x$trial)
    nul <- x[x$null, ]
    alt <- x[!x$null, ]
    if(nrow(nul)){
      typeI <- tapply(nul$reject, as.character(nul$basket), mean)   # null baskets only (basket may be a factor)
    }else{
      typeI <- NA
    }
    out <- data.frame(x[1, by],
      trials = length(tr),
      baskets_null = length(unique(nul$basket)),
      typeI_basket_max = max(typeI),
      typeI_basket_mean = mean(typeI),
      FWER = if(nrow(nul)) mean(vapply(tr, function(t){any(t$reject & t$null)}, TRUE)) else NA,
      power_basket_mean = if(nrow(alt)) mean(alt$reject) else NA,
      typeII_basket_mean = if(nrow(alt)) 1 - mean(alt$reject) else NA,
      power_any = if(nrow(alt)) mean(vapply(tr, function(t){any(t$reject & !t$null)}, TRUE)) else NA,
      n_null_mean = if(nrow(nul)) mean(nul$n) else NA,
      n_active_mean = if(nrow(alt)) mean(alt$n) else NA,
      futility_null = if(nrow(nul)) mean(nul$stopped) else NA,
      futility_active = if(nrow(alt)) mean(alt$stopped) else NA,
      expanded_null = if(nrow(nul)) mean(nul$expanded) else NA,
      expanded_active = if(nrow(alt)) mean(alt$expanded) else NA,
      expansion_triggered_null = if(nrow(nul)) mean(nul$expansion_triggered) else NA,
      expansion_triggered_active = if(nrow(alt)) mean(alt$expansion_triggered) else NA,
      closed_scheduled_null = if(nrow(nul)) mean(nul$closed_scheduled) else NA,
      closed_scheduled_active = if(nrow(alt)) mean(alt$closed_scheduled) else NA,
      continued_past_stage1_null = if(nrow(nul)) mean(nul$continued_past_stage1) else NA,
      continued_past_stage1_active = if(nrow(alt)) mean(alt$continued_past_stage1) else NA,
      n_decision_null_mean = if(nrow(nul)) mean(nul$n_decision) else NA,
      n_decision_active_mean = if(nrow(alt)) mean(alt$n_decision) else NA,
      n_expansion_null_mean = if(nrow(nul)) mean(nul$n_expansion) else NA,
      n_expansion_active_mean = if(nrow(alt)) mean(alt$n_expansion) else NA,
      all_correct = mean(vapply(tr, function(t){all(t$reject == !t$null)}, TRUE)),
      open_any = if(is.null(x$open)) NA else mean(vapply(tr, function(t){any(t$open)}, TRUE)),
      N_mean = mean(vapply(tr, function(t){sum(t$n)}, 0)),
      N_decision_mean = mean(vapply(tr, function(t){sum(t$n_decision)}, 0)),
      N_expansion_mean = mean(vapply(tr, function(t){sum(t$n_expansion)}, 0)),
      decision_duration = mean(vapply(tr, function(t){max(t$time)}, 0)),
      duration = mean(vapply(tr, function(t){max(t$time_close)}, 0)),
      cover90 = mean(x$cover),
      mean_abs_error = mean(abs(x$post_mean - x$p_true)))
    # Treat platform trials as the simulation units. Shared stochastic fitting
    # uncertainty must additionally be assessed across independent whole batches.
    tt <- summarise_trials(x, by)
    se <- function(z){sd(z) / sqrt(length(z))}
    out$typeI_basket_mean_se <- if(nrow(nul)) se(tt$false_rej / tt$n_null) else NA
    out$power_basket_mean_se <- if(nrow(alt)) se(tt$true_rej / tt$n_active) else NA
    out$typeII_basket_mean_se <- out$power_basket_mean_se
    out$FWER_se <- if(nrow(nul)) se(tt$false_rej > 0) else NA
    for(phase in c("", "decision_", "expansion_")){
      for(group in c("null", "active")){
        denom <- tt[[paste0("n_", group)]]
        nm <- paste0("n_", phase, group, "_mean_se")
        out[[nm]] <- if(all(denom > 0)) se(tt[[paste0("N_", phase, group)]] / denom) else NA
      }
    }
    return(out)
  }

  out <- do.call(rbind, lapply(split(d, g), one_platform))
  rownames(out) <- NULL
  return(out)
}

