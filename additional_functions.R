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
  out[, 1] <- log(exp(out[, 1]) + pbeta(plogis(grid$lower[1]), a, b))
  out[, G] <- log(exp(out[, G]) + pbeta(plogis(grid$upper[G]), a, b, lower.tail = FALSE))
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
        mx <- pmax(lE, lN)
        lp[i, k, ] <- mx + log(exp(lE - mx) + exp(lN - mx))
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
  return(pmin(design$n_sim, floor(design$rate * pmax(0, t - design$entry) + 1e-9)))
}

################################################################################
# Complete and check a design
################################################################################
complete_design <- function(design){
  # design = list with
  #   layout = grid_layout; n_max = maximum per basket (Inf: open-ended, no maximum)
  #   rate, entry = patients per time unit and opening time per basket
  #   look_every = time between analyses; alpha = type I error per basket
  #   prior_form = "grid" (restricted posterior) or "beta" (scaled Beta benchmark)
  #   futility = "unreachable" (default): stop when 1/alpha cannot be reached by n_max
  #                                       even if all remaining patients respond;
  #              "evalue": stop when the futility e-value reaches 1/beta (needs p1, beta);
  #              "none"
  #   n_cap = simulation horizon, required when n_max = Inf. It only ends the
  #           computation: baskets still recruiting there are reported as 'open'.
  K <- nrow(design$layout)
  for(v in c("n_max", "rate", "entry")){
    design[[v]] <- rep_len(design[[v]], K)
  }
  if(is.null(design$prior_form)){
    design$prior_form <- "grid"
  }
  if(is.null(design$futility)){
    design$futility <- "unreachable"
  }
  if(!design$futility %in% c("unreachable", "evalue", "none")){
    stop("futility must be 'unreachable', 'evalue' or 'none'")
  }
  if(design$futility == "evalue" && (is.null(design$p1) || is.null(design$beta))){
    stop("e-value futility needs p1 and beta")
  }
  if(any(is.infinite(design$n_max)) && is.null(design$n_cap)){
    stop("open-ended design (n_max = Inf): set the simulation horizon n_cap")
  }

  # Patients simulated per basket
  if(is.null(design$n_cap)){
    design$n_sim <- design$n_max
  }else{
    design$n_sim <- pmin(design$n_max, design$n_cap)
  }
  return(design)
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
  # p_true = true response rate per basket
  # design = see complete_design; engine = borrowing model
  # n_sim = number of trials (simulated together)
  # seed = seed of the patient outcomes
  # fit_seed = seed of the borrowing model (default seed + 10^6); a separate stream,
  #            so the model's sampling never reuses the outcome stream
  # X = optional (trials x baskets x patients) outcomes, instead of simulating them
  # trace = keep the e-values and prior means at every analysis
  #
  # Global analyses at look_every, 2 look_every, ... At every analysis:
  #   1. every recruiting basket multiplies E (and E^f) by the factor of the patients
  #      since the previous analysis, with the prior frozen at the previous analysis;
  #   2. decisions: reject if E >= 1/alpha; futility; complete at a finite n_max;
  #      'open' at the simulation horizon n_cap;
  #   3. the borrowing model is fitted to ALL platform data (stopped baskets included)
  #      and gives the priors of the next block.
  # So every prior depends on the data before its block only, and is frozen during it.
  design <- complete_design(design)
  if(is.null(fit_seed)){
    fit_seed <- seed + 10^6
  }
  grid <- engine$grid
  K <- nrow(design$layout)
  S <- n_sim
  nmx <- matrix(design$n_max, S, K, byrow = TRUE)
  ncap <- matrix(design$n_sim, S, K, byrow = TRUE)

  # Outcomes of patient i of basket k in trial s, and their cumulative sums
  if(is.null(X)){
    set.seed(seed)
    X <- array(runif(S * K * max(design$n_sim)) < rep(p_true, each = S),
               c(S, K, max(design$n_sim)))
  }
  CY <- array(0L, c(S, K, dim(X)[3] + 1))
  for(i in seq_len(dim(X)[3])){
    CY[, , i + 1] <- CY[, , i] + X[, , i]
  }

  # Thresholds and analysis times
  thr <- log(1 / design$alpha)
  lmax <- log(1 / grid$p0)   # largest log factor per patient (all respond)
  efut <- design$futility == "evalue"
  if(efut){
    fut <- futility_side(grid, design$p1)
    thr_f <- log(1 / design$beta)
  }
  times <- seq(design$look_every,
               max(design$entry + design$n_sim / design$rate) + design$look_every,
               by = design$look_every)

  # State of every basket. status: 0 recruiting, 1 rejected, 2 stopped for futility,
  # 3 complete at n_max, 4 open at the simulation horizon
  n <- matrix(0L, S, K)
  y <- matrix(0L, S, K)
  logE <- matrix(0, S, K)
  logEf <- matrix(0, S, K)
  status <- matrix(0L, S, K)
  res <- list(time = matrix(NA_real_, S, K), post_mean = matrix(NA_real_, S, K),
              p_above = matrix(NA_real_, S, K), ci_lo = matrix(NA_real_, S, K),
              ci_hi = matrix(NA_real_, S, K), pex = matrix(NA_real_, S, K),
              prior_mean = matrix(NA_real_, S, K), rhat = matrix(NA_real_, S, K))

  make_prior <- function(lp){
    w <- restrict(lp, grid)
    if(design$prior_form == "beta"){
      w <- scaled_beta(w, grid)
    }
    return(w)
  }

  # Priors of the first block: fitted to the empty platform (the same for all trials).
  # W has one row per (trial, basket): row s + (k - 1) S.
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
    act <- status == 0

    # New patients since the previous analysis
    n_new <- n
    n_new[act] <- matrix(planned_n(design, times[a]), S, K, byrow = TRUE)[act]
    y_new <- matrix(CY[cbind(rep(seq_len(S), K), rep(seq_len(K), each = S), as.vector(n_new) + 1)], S, K)

    # 1. Block factors with the frozen priors
    upd <- which(act & n_new > n)
    if(length(upd)){
      dy <- (y_new - y)[upd]
      dn <- (n_new - n)[upd]
      logE[upd] <- logE[upd] + log_factor(W[upd, , drop = FALSE], dy, dn, grid)
      if(efut){
        logEf[upd] <- logEf[upd] + log_factor(Wf[upd, , drop = FALSE], dy, dn, fut)
      }
      # A NaN e-value would leave the basket undecided and be reported as 'open'.
      if(anyNA(logE[upd]) || anyNA(logEf[upd])){
        stop("an e-value is NaN: check the priors and their support")
      }
    }
    n <- n_new
    y <- y_new

    # 2. Decisions
    status[act & logE >= thr] <- 1L
    if(efut){
      status[act & status == 0 & logEf >= thr_f] <- 2L
    }
    status[act & status == 0 & n >= nmx] <- 3L
    if(design$futility == "unreachable"){
      status[act & status == 0 & logE + (nmx - n) * lmax < thr] <- 2L
    }
    status[act & status == 0 & n >= ncap] <- 4L
    now <- act & status != 0
    res$time[now] <- times[a]
    res$prior_mean[now] <- (W %*% grid$support)[now]

    need <- status == 0 | now
    if(trace){
      tr[[a]] <- list(time = times[a], n = n, y = y, logE = logE, logEf = logEf,
                      prior_mean = matrix(W %*% grid$support, S, K))
    }
    if(!any(need)){
      break
    }

    # 3. Fit the borrowing model to all data now
    fit <- priors_and_summaries(engine, y, n, need, fit_seed + a)

    # New frozen priors for the next block of every recruiting basket
    ix <- which(status == 0)
    if(length(ix)){
      lp <- pairs_logpost(fit, ix, S)
      W[ix, ] <- make_prior(lp)
      if(efut){
        Wf[ix, ] <- restrict_below(lp, fut)
      }
    }

    # Posterior summaries of the baskets decided now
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
      if(!is.null(fit$po$rhat)){
        res$rhat[ix] <- fit$po$rhat[cbind(fit$state[s], k)]
      }
    }
  }

  # One row per (trial, basket)
  out <- data.frame(trial = rep(seq_len(S), K), basket = rep(design$layout$basket, each = S),
                    row = rep(design$layout$row, each = S), col = rep(design$layout$col, each = S),
                    entry = rep(design$entry, each = S),
                    p_true = rep(p_true, each = S), null = rep(p_true <= grid$p0 + 1e-12, each = S),   # tolerance for rounding
                    reject = as.vector(status == 1), stopped = as.vector(status == 2),
                    open = as.vector(status == 4), n = as.vector(n), y = as.vector(y),
                    logE = as.vector(logE), logEf = as.vector(logEf), lapply(res, as.vector))
  out$cover <- out$ci_lo <= out$p_true & out$p_true <= out$ci_hi
  if(trace){
    attr(out, "trace") <- tr
  }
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
calibrate_threshold <- function(p_above, K, n, p0, alpha, n_cal = 10000, seed = 1, chunk = 2000){
  # p_above = function(Y, N) giving P(p > p0 | data) as a (trials x baskets) matrix
  # K = number of baskets; n = patients per basket; n_cal = simulated trials
  # Returns gamma: rejecting when P(p > p0 | data) > gamma rejects at most a share alpha
  # of the null baskets in n_cal trials under the global null (baskets pooled: they are
  # exchangeable there). This is a calibration-sample property; assess population error
  # in independent trials, allowing for Monte Carlo uncertainty and within-trial dependence.
  set.seed(seed)
  v <- NULL
  for(start in seq(1, n_cal, by = chunk)){
    m <- min(chunk, n_cal - start + 1)
    Y <- matrix(rbinom(m * K, n, p0), m, K)
    v <- c(v, as.vector(p_above(Y, matrix(n, m, K))))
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
simulate_simon <- function(p_true, design, n_sim, simon, p0, seed = 1){
  # p_true = true response rates; design = make_design (layout, rate, entry, look_every)
  # n_sim = number of trials; simon = simon_design (n1, r1, n, r); p0 = null response rate
  # seed = seed of the outcomes: the same patients as simulate_trials with this seed
  # Every cohort (basket) uses the same Simon design, without borrowing. It is checked only
  # when its sample size is sufficient: at the first analysis at which the cohort has n1
  # patients (stage 1: stop for futility with <= r1 responses) and, if it continues, at the
  # first analysis with n patients (reject H0 with > r responses). The decisions use exactly
  # the first n1 and n patients: the cohort pauses recruitment until the stage-1 decision.
  # Returns the columns of simulate_trials; logE, logEf, prior_mean and rhat are NA.
  design <- complete_design(design)
  K <- nrow(design$layout)
  S <- n_sim
  set.seed(seed)
  X <- array(runif(S * K * simon$n) < rep(p_true, each = S), c(S, K, simon$n))
  y1 <- matrix(as.integer(rowSums(X[, , seq_len(simon$n1), drop = FALSE], dims = 2)), S, K)
  y_all <- matrix(as.integer(rowSums(X, dims = 2)), S, K)

  # Stage 1 and stage 2 decisions
  stop1 <- y1 <= simon$r1
  reject <- !stop1 & y_all > simon$r
  N <- ifelse(stop1, simon$n1, simon$n)
  Y <- ifelse(stop1, y1, y_all)

  # Decision time: the first analysis at or after the arrival of the n1-th (n-th) patient
  look_at <- function(m){
    t <- design$entry + m / design$rate
    return(ceiling(t / design$look_every - 1e-9) * design$look_every)
  }
  time <- ifelse(stop1, matrix(look_at(simon$n1), S, K, byrow = TRUE), matrix(look_at(simon$n), S, K, byrow = TRUE))

  out <- data.frame(trial = rep(seq_len(S), K), basket = rep(design$layout$basket, each = S),
                    row = rep(design$layout$row, each = S), col = rep(design$layout$col, each = S),
                    entry = rep(design$entry, each = S),
                    p_true = rep(p_true, each = S), null = rep(p_true <= p0 + 1e-12, each = S),
                    reject = as.vector(reject), stopped = as.vector(stop1), open = FALSE,
                    n = as.vector(N), y = as.vector(Y), logE = NA_real_, logEf = NA_real_,
                    time = as.vector(time), post_mean = as.vector(Y / N), p_above = NA_real_,
                    ci_lo = as.vector(ifelse(Y == 0, 0, qbeta(0.05, Y, N - Y + 1))),   # 90% Clopper-Pearson
                    ci_hi = as.vector(ifelse(Y == N, 1, qbeta(0.95, Y + 1, N - Y))),
                    pex = NA_real_, prior_mean = NA_real_, rhat = NA_real_)
  out$cover <- out$ci_lo <= out$p_true & out$p_true <= out$ci_hi
  return(out)
}

################################################################################
# Simulate trials with a comparator
################################################################################
simulate_comparator <- function(p_true, design, model, n_sim, n_fix, p0, alpha, seed = 1,
                                threshold = NULL, post = NULL){
  # p_true = true response rates; design = make_design (layout, rate, entry)
  # model = a comparator ('frequentist: binomial test', 'Bayesian: ...')
  # n_sim = number of trials; n_fix = patients per basket; p0, alpha = hypotheses, level
  # threshold = gamma of a Bayesian comparator; post = function(Y, N) giving its
  #             posterior summaries (bayes_summaries)
  # The outcomes are those of simulate_trials with the same seed (its first n_fix
  # patients of every basket), so all models see the same patients.
  # Returns the columns of simulate_trials; logE, logEf, prior_mean and rhat are NA.
  if(model == "frequentist: Simon two-stage"){
    stop("Simon's two-stage design is simulated with simulate_simon()")
  }
  design <- complete_design(design)
  K <- nrow(design$layout)
  S <- n_sim
  set.seed(seed)
  X <- array(runif(S * K * n_fix) < rep(p_true, each = S), c(S, K, n_fix))
  Y <- matrix(as.integer(rowSums(X, dims = 2)), S, K)
  N <- matrix(as.integer(n_fix), S, K)

  # No-borrowing tests decide at each basket's n_fix-th patient. EXNEX uses all baskets
  # together and decides when the last basket has n_fix patients.
  t_basket <- design$entry + n_fix / design$rate

  type <- comparator_type(model)
  if(type == "frequentist"){
    reject <- Y >= binomial_critical(n_fix, p0, alpha)
    s <- list(p_above = Y * NA_real_, post_mean = Y / N,
              ci_lo = ifelse(Y == 0, 0, qbeta(0.05, Y, N - Y + 1)),    # 90% Clopper-Pearson
              ci_hi = ifelse(Y == N, 1, qbeta(0.95, Y + 1, N - Y)), pex = Y * NA_real_)
    time <- matrix(t_basket, S, K, byrow = TRUE)
  }else{
    s <- post(Y, N)
    reject <- s$p_above > threshold
    time <- if(model == "Bayesian: no borrowing"){
      matrix(t_basket, S, K, byrow = TRUE)
    }else{
      matrix(max(t_basket), S, K)
    }
  }
  out <- data.frame(trial = rep(seq_len(S), K), basket = rep(design$layout$basket, each = S),
                    row = rep(design$layout$row, each = S), col = rep(design$layout$col, each = S),
                    entry = rep(design$entry, each = S),
                    p_true = rep(p_true, each = S), null = rep(p_true <= p0 + 1e-12, each = S),
                    reject = as.vector(reject), stopped = FALSE, open = FALSE,
                    n = as.vector(N), y = as.vector(Y), logE = NA_real_, logEf = NA_real_,
                    time = as.vector(time), post_mean = as.vector(s$post_mean),
                    p_above = as.vector(s$p_above), ci_lo = as.vector(s$ci_lo), ci_hi = as.vector(s$ci_hi),
                    pex = as.vector(s$pex), prior_mean = NA_real_, rhat = NA_real_)
  out$cover <- out$ci_lo <= out$p_true & out$p_true <= out$ci_hi
  return(out)
}

################################################################################
# Comparator of one recruitment design (from the settings)
################################################################################
make_comparator <- function(model, layout, seed){
  # model = 'Bayesian: no borrowing' or 'Bayesian: EXNEX'; layout = layout of the trial
  # seed = seed of the calibration
  # Uses the settings p0, p1, alpha, n_fixed, bayes_threshold, n_calibration, bayes_a0,
  # bayes_b0 and bayes_exnex. Returns list(post, threshold, calibrated).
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
      return(calibrate_threshold(function(Y, N){post(Y, N)$p_above}, nrow(layout), n_fixed, p0, alpha,
                                 n_calibration, seed))
    }
  }
  if(is.numeric(bayes_threshold)){
    return(list(post = post, threshold = bayes_threshold, calibrated = FALSE))
  }
  return(list(post = post, threshold = calibrate(), calibrated = TRUE))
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
      layout_r <- make_design(recruitment[[r]], models[1], horizon)$layout
      for(m in models[comparator_type(models) == "Bayesian"]){
        seed_cal <- seed + 3 * 10^6 + 100 * match(m, models) + match(r, names(recruitment))
        comparators[[r]][[m]] <- make_comparator(m, layout_r, seed_cal)
        calibrated <- comparators[[r]][[m]]$calibrated
        empirical <- calibrated && m == "Bayesian: EXNEX"
        thresholds <- rbind(thresholds, data.frame(recruitment = r, model = m, baskets = nrow(layout_r),
                                                   threshold = comparators[[r]][[m]]$threshold,
                                                   calibrated = calibrated,
                                                   calibration = if(!calibrated) "fixed" else if(empirical) "global_null_mc" else "exact",
                                                   n_calibration = if(empirical) n_calibration else NA,
                                                   seed = if(empirical) seed_cal else NA))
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
                 look_every = look_every, alpha = alpha, futility = futility_rule, p1 = p1, beta = beta)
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
summarise_trials <- function(d, by = c("recruitment", "scenario", "engine")){
  # d = combined results (combine_results), one row per trial and basket
  # Returns one row per cell and trial with the number of null and active baskets,
  # false rejections (null baskets rejected), true rejections, missed active baskets
  # (not rejected), futility stops of null and active baskets, the total sample size, the
  # patients in null and in active baskets, and the duration of the trial.
  key <- interaction(d[, c(by, "trial")], drop = TRUE, lex.order = TRUE)
  first <- !duplicated(key)
  sums <- rowsum(cbind(null = d$null, active = !d$null, false_rej = d$reject & d$null,
                       true_rej = d$reject & !d$null, fut_null = d$stopped & d$null,
                       fut_active = d$stopped & !d$null, N = d$n, N_null = d$n * d$null,
                       N_active = d$n * !d$null), key, reorder = FALSE)
  out <- d[first, c(by, "trial")]
  out$n_null <- sums[, "null"]
  out$n_active <- sums[, "active"]
  out$false_rej <- sums[, "false_rej"]
  out$true_rej <- sums[, "true_rej"]
  out$missed <- out$n_active - out$true_rej
  out$fut_null <- sums[, "fut_null"]
  out$fut_active <- sums[, "fut_active"]
  out$N <- sums[, "N"]
  out$N_null <- sums[, "N_null"]
  out$N_active <- sums[, "N_active"]
  out$duration <- as.vector(tapply(d$time, key, max)[as.character(key[first])])
  rownames(out) <- NULL
  return(out)
}

################################################################################
# Results per basket
################################################################################
summarise_baskets <- function(d, by = c("recruitment", "scenario", "engine"), n_stage1 = NULL){
  # d = output of simulate_trials with the grouping columns 'by'
  # n_stage1 = stage-1 cohort size (n1 of Simon's design): 'expanded' is the share of trials
  #            in which the cohort enrolled more than n_stage1 patients (NA without it)
  # reject = type I error (null basket) or power (active basket); type II = 1 - power.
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
                      expanded = if(is.null(n_stage1)) NA else mean(x$n > n_stage1),
                      n_mean = mean(x$n),
                      n_se = sd(x$n) / sqrt(nrow(x)),
                      time_mean = mean(x$time),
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
  # n_stage1 = stage-1 cohort size for the share of expanded cohorts (NA without it)
  # The main statistics are the type I error per null basket, the type II error and power
  # per active basket, and the sample size per cohort. The FWER is kept as a statistic.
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
      expanded_null = if(nrow(nul) && !is.null(n_stage1)) mean(nul$n > n_stage1) else NA,
      expanded_active = if(nrow(alt) && !is.null(n_stage1)) mean(alt$n > n_stage1) else NA,
      all_correct = mean(vapply(tr, function(t){all(t$reject == !t$null)}, TRUE)),
      open_any = if(is.null(x$open)) NA else mean(vapply(tr, function(t){any(t$open)}, TRUE)),
      N_mean = mean(vapply(tr, function(t){sum(t$n)}, 0)),
      duration = mean(vapply(tr, function(t){max(t$time)}, 0)),
      cover90 = mean(x$cover),
      mean_abs_error = mean(abs(x$post_mean - x$p_true)))
    return(out)
  }

  out <- do.call(rbind, lapply(split(d, g), one_platform))
  rownames(out) <- NULL
  return(out)
}

