# Hello, world!
#
# This is an example function named 'hello'
# which prints 'Hello, world!'.
#
# You can learn more about package authoring with RStudio at:
#
#   https://r-pkgs.org
#
# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Ctrl + Shift + B'
#   Check Package:             'Ctrl + Shift + E'
#   Test Package:              'Ctrl + Shift + T'


#' @importFrom stats runif rnorm dexp dunif dgamma dlnorm median quantile complete.cases
#' @importFrom stats setNames
#' @importFrom ape reorder.phylo getMRCA
#' @importFrom expm expm
#' @importFrom phangorn Descendants
NULL

#' Example phylogenetic tree
#'
#' A small phylogenetic tree for demonstrating rphylo analyses.
#'
#' @format An object of class `phylo`.
#' @source Simulated data.
"ttree"

#' Example phylogenetic trees (500 trees)
#'
#' 500 phylogenetic trees for demonstrating rphylo analyses.
#'
#' @format An object of class `multiPhylo` containing 500 trees.
#' @source Simulated data.
"ttree2"

#' Example trait dataset
#'
#' Binary trait data corresponding to `ttree`.
#'
#' @format A data frame with taxa as row names and 2 binary trait columns.
#' @source Simulated data.
"tdata"

#' Example trait dataset (60 taxa)
#'
#' Binary trait data corresponding to `ttree2`.
#'
#' @format A data frame with taxa as row names and two binary trait columns.
#' @source Simulated data.
"tdata2"



make_compound_states <- function(charfile) {
  states <- charfile[, 1] * 2 + charfile[, 2]
  setNames(as.integer(states), rownames(charfile))
}




#' Scale branch lengths of phylogenetic trees
#'
#' Rescales all branch lengths in a `multiPhylo` object so that the mean branch
#' length across all trees equals `target_mean_bl`.
#'
#' @param multiphylo An object of class `multiPhylo`.
#' @param target_mean_bl target mean branch length. Default: 0.1.
#' @return A list with:
#' \describe{
#'   \item{trees}{A `multiPhylo` object with rescaled branch lengths.}
#'   \item{scalar}{The scalar multiplier applied to all branch lengths.}
#' }
#'
#' @export
#' @examples
#' scale_trees(ttree2)
scale_trees <- function(multiphylo, target_mean_bl = 0.1) {
  all_bls <- unlist(lapply(multiphylo, function(t) t$edge.length))
  scalar  <- target_mean_bl / mean(all_bls)
  scaled  <- lapply(multiphylo, function(t) {
    t$edge.length <- t$edge.length * scalar
    t
  })
  class(scaled) <- "multiPhylo"
  list(trees = scaled, scalar = scalar)
}


#' Derive empirical frequencies of states
#'
#' Compute empirical frequencies of compound states
#'
#' @param charfile data.frame with taxa as rownames, two binary trait columns
#' @return A numeric vector of length 4 giving the relative frequencies of
#'   compound states `00`, `01`, `10`, and `11`.
#'
#' @export
#' @examples
#' get_emp_freq(tdata2)
get_emp_freq <- function(charfile) {
  cs <- make_compound_states(charfile)
  tab <- tabulate(cs + 1, nbins = 4)
  tab / sum(tab)
}


make_Q_dep <- function(rates) {
  Q <- matrix(0, 4, 4,
              dimnames = list(c("00","01","10","11"),
                              c("00","01","10","11")))
  Q[1,2] <- rates[1]; Q[1,3] <- rates[2]  # 00->01, 00->10
  Q[2,1] <- rates[3]; Q[2,4] <- rates[4]  # 01->00, 01->11
  Q[3,1] <- rates[5]; Q[3,4] <- rates[6]  # 10->00, 10->11
  Q[4,2] <- rates[7]; Q[4,3] <- rates[8]  # 11->01, 11->10
  diag(Q) <- -rowSums(Q)
  Q
}


make_P <- function(Q, t) {
  if (t < 1e-10) return(diag(4))

  if (max(abs(Q)) < 1e-12) return(diag(4))


  if (requireNamespace("expm", quietly = TRUE)) {
    P <- expm::expm(Q * t)
    P <- Re(P)
  } else {

    eig <- eigen(Q)

    if (rcond(eig$vectors) < 1e-12) {
      diag(Q) <- diag(Q) - 1e-10  # Regularize
      eig <- eigen(Q)
    }
    P <- Re(eig$vectors %*% diag(exp(eig$values * t)) %*% solve(eig$vectors))
  }

  P[P < 0] <- 0
  P / rowSums(P)
}



get_stationary_distribution <- function(Q, tol = 1e-12) {

  if (!is.matrix(Q))
    stop("Q must be a matrix")

  if (nrow(Q) != ncol(Q))
    stop("Q must be square")

  k <- nrow(Q)

  if (any(abs(rowSums(Q)) > tol))
    warning("Rows of Q do not sum to zero")

  A <- rbind(t(Q), rep(1, k))
  b <- c(rep(0, k), 1)

  pi <- as.numeric(qr.solve(A, b))


  pi[abs(pi) < tol] <- 0


  if (any(pi < -tol))
    warning(
      "Computed stationary distribution contains negative entries. ",
      "The chain may be reducible or numerically ill-conditioned."
    )


  pi <- pi / sum(pi)

  names(pi) <- rownames(Q)

  pi
}


pruning_lh <- function(tree, compound_states, Q, tree_order,
                       pis_vec = rep(1, 4)) {

  if (length(pis_vec) == 1 &&pis_vec=="stationary") {
    pis_vec <- get_stationary_distribution(Q)
  }



  n_tips  <- length(tree$tip.label)
  n_total <- n_tips + tree$Nnode
  n_states<-ncol(Q)
  partial <- matrix(0.0, n_total, n_states)


  states_ordered <- compound_states[tree$tip.label]
  for (i in seq_len(n_tips)) {
    s <- states_ordered[i]
    partial[i, s + 1] <- 1.0
  }


  for (node in tree_order) {
    child_rows <- which(tree$edge[, 1] == node)
    children   <- tree$edge[child_rows, 2]
    bls        <- tree$edge.length[child_rows]

    partial[node, ] <- 1.0
    for (ci in seq_along(children)) {
      P <- make_P(Q, bls[ci])

      partial[node, ] <- partial[node, ] *
        as.vector(P %*% partial[children[ci], ])
    }
  }


  root   <- n_tips + 1L
  lh_val <- sum(pis_vec * partial[root, ])

  list(log_lh = if (lh_val > 0) log(lh_val) else -Inf,
       partial = partial)
}


map_rates <- function(mapping_vec, rates_vec, zero_rate = 1e-7) {
  sapply(mapping_vec, function(m) {
    if (m == -1L) zero_rate else rates_vec[m + 1L]
  })
}


get_groups <- function(mapping_vec) {
  valid <- mapping_vec[mapping_vec != -1L]
  ids   <- sort(unique(valid))
  groups <- lapply(ids, function(id)
    which(mapping_vec == id) - 1L)   # 0-based positions
  setNames(groups, as.character(ids))
}




rj_split <- function(mapping_vec, rates_vec) {
  groups     <- get_groups(mapping_vec)
  n_groups   <- length(groups)
  splittable <- groups[sapply(groups, length) > 1]
  n_split  <- length(splittable)

  if (length(splittable) == 0) return(NULL)



  g_name   <- sample(names(splittable), 1)
  g_id     <- as.integer(g_name)
  g_members <- splittable[[g_name]]
  g_size   <- length(g_members)
  old_r    <- rates_vec[g_id + 1L]


  repeat {
    mask <- sample(0:1, g_size, replace = TRUE)
    if (any(mask == 0) && any(mask == 1)) break
  }
  G0 <- sum(mask == 0L)
  G1 <- sum(mask == 1L)


  mue    <- runif(1, -G0 * old_r, G1 * old_r)
  new_r0 <- old_r + mue / G0
  new_r1 <- old_r - mue / G1

  if (new_r0 <= 0 || new_r1 <= 0) return(NULL)


  new_id      <- max(mapping_vec[mapping_vec != -1L]) + 1L
  new_mapping <- mapping_vec
  for (i in seq_along(g_members))
    if (mask[i] == 1L)
      new_mapping[g_members[i] + 1L] <- new_id

  new_rates              <- c(rates_vec, new_r1)
  new_rates[g_id + 1L]  <- new_r0

  log_jacobian <- log((G0 + G1) / (G0 * G1))


  p_split_f  <- if (n_groups == 1L) 1.0 else 0.5
  p_merge_r  <- if (n_split==1 & length(splittable[[1]]==2)) 1.0 else 0.5

  kc2_rev  <- (n_groups + 1L) * n_groups / 2



  log_hastings <- log(p_merge_r) - log(kc2_rev) -
    (log(p_split_f) - log(n_split) + log(1 / (old_r * (G0 + G1)))) +
    log_jacobian

  list(mapping      = new_mapping,
       rates        = new_rates,
       log_hastings = log_hastings)
}



rj_merge <- function(mapping_vec, rates_vec) {
  groups   <- get_groups(mapping_vec)
  n_groups <- length(groups)
  splittable <- groups[sapply(groups, length) > 1]
  n_split  <- length(splittable)


  if (n_groups < 2L) return(NULL)


  pair <- sample(names(groups), 2)
  g0   <- as.integer(pair[1]); g1 <- as.integer(pair[2])
  if (g0 > g1) { tmp <- g0; g0 <- g1; g1 <- tmp }

  s0 <- length(groups[[as.character(g0)]])
  s1 <- length(groups[[as.character(g1)]])
  r0 <- rates_vec[g0 + 1L]
  r1 <- rates_vec[g1 + 1L]


  merged_r <- (r0 * s0 + r1 * s1) / (s0 + s1)


  new_mapping <- mapping_vec
  new_mapping[new_mapping == g1] <- g0
  new_mapping[new_mapping > g1 & new_mapping != -1L]<-
    new_mapping[new_mapping > g1 & new_mapping != -1L] - 1L

  new_rates             <- rates_vec[-(g1 + 1L)]
  new_rates[g0 + 1L]   <- merged_r


  log_jacobian <- log((s0 * s1) / (s0 + s1))


  p_merge_f  <- if (n_split == 0L) 1.0 else 0.5
  p_split_r  <- if (n_groups - 1L == 1L) 1.0 else 0.5
  kc2_curr <- n_groups * (n_groups - 1L) / 2
  new_groups    <- get_groups(new_mapping)
  n_split_new   <- sum(sapply(new_groups, length) > 1L)

  log_hastings <- (log(p_split_r) - log(n_split_new) +
                     log(1 / (merged_r * (s0 + s1)))) -
    (log(p_merge_f) - log(kc2_curr)) +
    log_jacobian

  list(mapping      = new_mapping,
       rates        = new_rates,
       log_hastings = log_hastings)
}




rj_reduce <- function(mapping_vec,rates_vec) {
  groups     <- get_groups(mapping_vec)
  n_groups   <- length(groups)


  reducible  <- groups[sapply(groups, length) > 1L]
  n_reducible <- length(reducible)
  if (n_reducible == 0L) return(NULL)


  n_zero <- sum(mapping_vec == -1L)


  g_name   <- sample(names(reducible), 1L)
  g_size   <- length(reducible[[g_name]])


  the_one  <- sample(g_size, 1L)
  pos      <- reducible[[g_name]][the_one] + 1L

  new_mapping      <- mapping_vec
  new_mapping[pos] <- -1L


  p_reduce_f<- if ( n_zero==0L) 1.0 else 0.5
  p_augment_r<- if (n_reducible ==1L & length(reducible[[1]])==2L) 1.0 else 0.5

  top    <- p_augment_r*(1.0 / (n_zero + 1.0)) * (1.0 / n_groups)
  bottom <- p_reduce_f*(1.0 / n_reducible)    * (1.0 / g_size)

  log_hastings <- log(top / bottom)


  list(mapping = new_mapping, rates = rates_vec, log_hastings = log_hastings)
}





rj_augment <- function(mapping_vec,rates_vec) {
  groups  <- get_groups(mapping_vec)
  n_groups <- length(groups)
  n_zero  <- sum(mapping_vec == -1L)

  if (n_zero == 0L) return(NULL)


  zero_positions <- which(mapping_vec == -1L)
  zero_pos       <- zero_positions[sample(length(zero_positions), 1L)]


  g_name   <- sample(names(groups), 1L)
  g_id     <- as.integer(g_name)
  g_size   <- length(groups[[g_name]])

  new_mapping          <- mapping_vec
  new_mapping[zero_pos] <- g_id


  n_reducible_before <- sum(sapply(groups, length) > 1L)
  n_reducible_after  <- n_reducible_before + if (g_size == 1L) 1L else 0L

  p_augment_f<-if (n_reducible_before==0 ) 1.0 else 0.5
  p_reduce_r<- if (n_zero==1L) 1.0 else 0.5


  top    <- p_reduce_r*(1.0 / n_reducible_after) * (1.0 / (g_size + 1.0))
  bottom <- p_augment_f*(1.0 / n_zero)            * (1.0 / n_groups)

  log_hastings <- log(top / bottom)


  list(mapping = new_mapping, rates = rates_vec, log_hastings = log_hastings)
}


propose_rate <- function(rate, dev) {
  u <- runif(1, -dev / 2, dev / 2)
  list(rate = rate * exp(u), log_hastings = u)
}



AT_MIN_VALID_ACC <- 0.2
AT_MAX_VALID_ACC <- 0.4
AT_MAX_DEV_DISC  <- 5.0
AT_HSIZE         <- 128L
AT_MIN_TRIED     <- 10L
MCMC_SCHEDULE_UPDATE <- 1000L


make_autotune <- function(init_dev = runif(1, 0, 10),
                          max_dev  = AT_MAX_DEV_DISC) {
  target <- (AT_MIN_VALID_ACC + AT_MAX_VALID_ACC) / 2   # 0.3
  list(
    CDev     = init_dev,
    max_dev  = max_dev,
    Min      = AT_MIN_VALID_ACC,
    Max      = AT_MAX_VALID_ACC,
    Target   = target,
    No       = 0L,
    Last     = -1.0,
    RateAcc  = numeric(AT_HSIZE),
    RateDev  = numeric(AT_HSIZE),
    NoTried  = 0L,
    NoAcc    = 0L
  )
}


at_blind_update <- function(at, acc) {

  if (acc < at$Target) {
    scale <- runif(1, 0.5, 1.0)   # shrink
  } else {
    scale <- runif(1, 1.0, 2.0)   # grow
  }
  at$CDev <- at$CDev * scale
  if (at$CDev > at$max_dev) at$CDev <- at$max_dev
  at
}



at_add_history <- function(at, acc) {
  if (at$Last != at$CDev) {
    pos            <- (at$No %% AT_HSIZE) + 1L
    at$RateAcc[pos] <- acc
    at$RateDev[pos] <- at$CDev
    at$No          <- at$No + 1L
  }
  at$Last <- at$CDev
  at
}



at_predict_dev <- function(acc_hist, dev_hist, target) {
  n <- length(acc_hist)
  if (n < 2) return(NA_real_)

  mx <- mean(acc_hist); my <- mean(dev_hist)
  ss_xy <- sum((acc_hist - mx) * (dev_hist - my))
  ss_xx <- sum((acc_hist - mx)^2)
  if (ss_xx < 1e-12) return(NA_real_)
  slope     <- ss_xy / ss_xx
  intercept <- my - slope * mx
  intercept + slope * target
}





at_update_one <- function(at) {
  if (at$NoTried < AT_MIN_TRIED) return(at)

  acc    <- at$NoAcc / at$NoTried


  at <- at_add_history(at, acc)

  in_range <- (acc >= at$Min && acc <= at$Max)


  if (at$No > AT_HSIZE) {

    if (!in_range) {
      at <- at_blind_update(at, acc)
      return(at)
    }

    new_dev <- at_predict_dev(at$RateAcc, at$RateDev, at$Target)

    if (is.na(new_dev) || new_dev <= 0) {
      at <- at_blind_update(at, acc)
    } else {
      at$CDev <- new_dev
      if (at$CDev > at$max_dev) at$CDev <- at$max_dev
    }
  } else {

    if (!in_range) at <- at_blind_update(at, acc)
  }

  at
}


at_reset_counts <- function(at) {
  at$NoTried <- 0L
  at$NoAcc   <- 0L
  at
}



at_update_all <- function(at_list) {
  lapply(lapply(at_list, at_update_one), at_reset_counts)
}


log_prior_rate <- function(rate, prior) {
  if (rate <= 0) return(-Inf)
  switch(prior$type,
         exponential = dexp(rate, rate = 1 / prior$mean, log = TRUE),
         uniform     = dunif(rate, prior$min, prior$max, log = TRUE),
         gamma= dgamma(rate, shape = prior$shape, scale = prior$scale, log = TRUE),
         lognormal=dlnorm(rate, meanlog = prior$location, sdlog = prior$scale, log = TRUE),
         stop("prior$type must be 'exponential', 'uniform', 'gamma', or 'lognormal'")
  )
}


log_prior_all <- function(rates_vec, prior) {
  sum(sapply(rates_vec, log_prior_rate, prior = prior))
}



#   `hp` argument is a list with one element per prior parameter:
#     For exponential: list(mean = c(min, max))
#     For uniform:     list(min  = c(min, max), max = c(min, max))
#     For gamma:       list(shape = c(min, max), scale = c(min, max))
#     For lognormal:   list(location = c(min, max), scale = c(min, max))


HP_DEV_DEFAULT <- 1.0


hp_init_prior <- function(prior, hp) {
  for (param in names(hp)) {
    bounds <- hp[[param]]
    mid    <- bounds[1] + (bounds[2] - bounds[1]) * 0.5
    prior[[param]] <- mid
  }
  prior
}


hp_mutate_prior <- function(prior, hp, hp_dev = HP_DEV_DEFAULT) {
  new_prior <- prior
  for (param in names(hp)) {
    bounds  <- hp[[param]]
    cur_val <- prior[[param]]
    repeat {
      proposed <- rnorm(1, mean = cur_val, sd = hp_dev)
      if (proposed >= bounds[1] && proposed <= bounds[2]) {
        new_prior[[param]] <- proposed
        break
      }
    }
  }
  new_prior
}


#uniform
log_hyperprior <- function(prior, hp) {
  0.0
}


resolve_tags <- function(trees, tags) {
  if (is.null(tags)) return(NULL)
  lapply(tags, function(taxa) {
    sapply(trees, function(tree) {
      if (length(taxa) == 1L) {
        which(tree$tip.label == taxa)
      } else {
        ape::getMRCA(tree, taxa)
      }
    })
  })
}


is_strict_mrca <- function(tree, node, taxa) {
  n_tips <- length(tree$tip.label)
  if (node <= n_tips) {

    return(length(taxa) == 1L && tree$tip.label[node] == taxa)
  }

  desc_tips <- tree$tip.label[
    unlist(phangorn::Descendants(tree, node, type = "tips"))
  ]
  setequal(desc_tips, taxa)
}



get_node_posteriors <- function(partial, node,
                                pis_vec = rep(1, 4),
                                use_pis_in_anc = T) {
  p <- partial[node, ]
  if (use_pis_in_anc) p <- p * pis_vec
  tot <- sum(p)
  if (tot <= 0) return(setNames(rep(NA_real_, 4),
                                c("P(00)","P(01)","P(10)","P(11)")))
  setNames(p / tot, c("P(00)","P(01)","P(10)","P(11)"))
}


#' Run a dependent discrete-character model
#'
#' Performs Bayesian inference of correlated evolution between two binary traits,
#' on one or more phylogenetic trees using MCMC or RJMCMC.
#'
#' @param trees multiPhylo object (trees should already be scaled if desired)
#' @param charfile data.frame with taxa as rownames, two binary trait columns
#' @param burnin integer number of iterations to discard before sampling
#' @param iterations integer number of post-burnin iterations
#' @param sample_freq integer record one sample every sample_freq iterations
#' @param tags named list of character vectors defining nodes by their
#'   descendant taxa.
#'   Example: list(root_node = c("Taxon1","Taxon2","Taxon3"))
#' @param recon_nodes character vector of tag names to reconstruct ancestral
#'   states for. Must be names present in tags. Set to NULL to skip ASR.
#' @param revjump     logical: use RJMCMC (default FALSE)
#' @param hp          hyperprior bounds list or NULL.
#'   If non-NULL, the parameters of `prior` are themselves estimated.
#'   Format depends on prior type:
#'
#'     exponential:  list(mean     = c(min, max));
#'
#'     uniform:      list(min      = c(min, max), max = c(min, max));
#'
#'     gamma:        list(shape    = c(min, max), scale = c(min, max));
#'
#'     lognormal:    list(location = c(min, max), scale = c(min, max)).
#' @param hp_dev      numeric: proposal SD for hyperprior moves (default 1.0)
#' @param prior list specifying prior on rate values.
#'   Supported forms include:
#'   list(type="exponential", mean=10);
#'   list(type="uniform", min=0, max=100)
#' @param pis numeric vector of length 4 giving root state prior weights for
#'   states 00, 01, 10, 11; or "stationary".
#'
#'   Weights need not sum to 1 (they are normalised internally).
#'
#'   Default: c(1,1,1,1) matches 'pis none' in BayesTraits.
#'
#'   Use uniform distribution: c(0.25,0.25,0.25,0.25).
#'
#'   Use empirical distribution: get_emp_freq(charfile).
#'
#'   Use stationary distribution: "stationary".
#' @param seed integer random seed (NULL = random)
#' @param verbose logical print progress (default TRUE)
#'
#' @return object of class "dep_model" containing:
#'   $log_lh     numeric vector of sampled log-likelihoods;
#'
#'   $rates      data.frame of sampled full rate vectors (8 columns);
#'
#'   $n_classes  integer vector of sampled rate class counts;
#'
#'   $mapping    list of sampled mapping vectors (mapping between rate values and rate classes);
#'
#'   $prior_samples  data.frame of sampled prior parameters (NULL if no hp);
#'
#'   $anc        named list of ASR matrices [n_samples x 4] per recon node,
#'               or NULL if recon_nodes = NULL.
#'
#'               NA rows indicate the node was not monophyletic on that tree.
#'
#'   $settings   list of run settings.
#'
#' @export
#' @examples
#' tree <- ttree2
#' chars <- tdata2
#'
#' fit <- run_dep_model(ttree2,
#'                    charfile    = tdata2,
#'                    burnin      = 10,
#'                    iterations  = 30,
#'                    sample_freq = 10,
#'                    prior       = list(type = "exponential", mean=10),
#'                    hp          = NULL,
#'                    revjump     = TRUE,
#'                    recon_nodes = c("root_node"),
#'                    tags        =list(root_node = ttree2[[1]]$tip.label),
#'                    pis         = get_emp_freq(tdata2),
#'                    seed        = 42
#'                    )
#'
run_dep_model <- function(
    trees,
    charfile,
    burnin,
    iterations,
    sample_freq    = 1000L,
    tags           = NULL,
    recon_nodes    = NULL,
    revjump        = FALSE,
    hp             = NULL,
    hp_dev         = HP_DEV_DEFAULT,
    prior          = list(type = "exponential", mean = 10),
    pis            = c(1, 1, 1, 1),
    seed           = NULL,
    verbose        = TRUE
) {

  # ── validate and setup ────────────────────────────────────────────────────
  if (!is.null(seed)) set.seed(seed)
  stopifnot(is.list(trees) || inherits(trees, "multiPhylo"))
  stopifnot(ncol(charfile) >= 2)
  stopifnot(all(unlist(charfile[, 1:2]) %in% c(0, 1)))
  stopifnot(length(pis) == 4)

  pis_vec <- pis / sum(pis)

  total_iter <- burnin + iterations
  n_samples  <- floor(iterations / sample_freq)



  freq_rates <- 0.5
  freq_jump  <- if (revjump) 0.1 else 0
  freq_prior <- if (!is.null(hp)) 0.1 else 0
  freq_tree  <- if (length(trees) > 1) 0.1 else 0
  freq_total <- freq_rates + freq_jump + freq_prior + freq_tree

  p_rates <- freq_rates / freq_total
  p_jump  <- freq_jump  / freq_total
  p_prior <- freq_prior / freq_total
  p_tree <- freq_tree / freq_total




  # ── prepare data ──────────────────────────────────────────────────────────
  compound <- make_compound_states(charfile)


  tree_taxa <- trees[[1]]$tip.label
  missing   <- setdiff(tree_taxa, names(compound))
  if (length(missing) > 0)
    stop("Taxa in trees but not in charfile: ", paste(missing, collapse=", "))


  postorders <- lapply(trees, function(x) {
    unique(ape::reorder.phylo(x, "postorder")$edge[, 1])
  })


  resolved_tags <- resolve_tags(trees, tags)


  if (!is.null(recon_nodes)) {
    bad <- setdiff(recon_nodes, names(tags))
    if (length(bad) > 0)
      stop("recon_nodes contains names not in tags: ", paste(bad, collapse=", "))
  }



  if (!is.null(hp)) {
    prior <- hp_init_prior(prior, hp)
    if (verbose)
      cat(sprintf("Hyperprior active. Initial prior params: %s\n",
                  paste(names(prior[names(hp)]),
                        round(unlist(prior[names(hp)]), 4),
                        sep = "=", collapse=", ")))
  }



  init_rate   <- 0.1
  rates_vec   <- rep(init_rate, 8)
  mapping_vec <- 0:7L




  at_rates <- make_autotune(init_dev = runif(1, 0, 10),
                            max_dev  = AT_MAX_DEV_DISC)



  tree_idx   <- sample(length(trees), 1L)
  full_rates <- map_rates(mapping_vec, rates_vec)
  Q          <- make_Q_dep(full_rates)
  cur_result <- pruning_lh(trees[[tree_idx]], compound, Q,
                           postorders[[tree_idx]], pis_vec)
  cur_lh     <- cur_result$log_lh
  cur_prior  <- log_prior_all(rates_vec, prior)

  if (!is.finite(cur_lh))
    stop("Initial log-likelihood is not finite. Check data and tree.")



  out_lh       <- numeric(n_samples)
  out_n_class  <- integer(n_samples)
  out_rates    <- matrix(NA_real_, n_samples, 8,
                         dimnames = list(NULL,
                                         c("q(00->01)","q(00->10)","q(01->00)","q(01->11)",
                                           "q(10->00)","q(10->11)","q(11->01)","q(11->10)")))
  out_mapping  <- vector("list", n_samples)


  if (!is.null(hp)) {
    hp_params     <- names(hp)
    out_prior_params <- matrix(NA_real_, n_samples, length(hp_params),
                               dimnames = list(NULL, hp_params))
  } else {
    out_prior_params <- NULL
  }


  if (!is.null(recon_nodes)) {
    out_anc <- setNames(
      lapply(recon_nodes, function(x)
        matrix(NA_real_, n_samples, 4,
               dimnames = list(NULL, c("P(00)","P(01)","P(10)","P(11)")))),
      recon_nodes
    )
  } else {
    out_anc <- NULL
  }


  n_rates_try  <- 0L; n_rates_acc  <- 0L
  n_tree_try  <- 0L; n_tree_acc  <- 0L
  n_rj_try      <- 0L; n_rj_acc      <- 0L
  n_prior_try <- 0L; n_prior_acc <- 0L
  sample_idx    <- 0L

  if (verbose) {
    cat(sprintf(
      "Starting MCMC: burnin=%d  iterations=%d  sample_freq=%d\n",
      burnin, iterations, sample_freq))
    cat(sprintf("Trees: %d  Taxa: %d  Root pis: %s\n",
                length(trees), length(compound),
                paste(pis_vec, collapse=", ")))
    cat(sprintf("Prior: %s(mean=%s)  HP: %s\n",
                prior$type,
                if (!is.null(prior$mean)) prior$mean else
                  paste0(prior$min,",",prior$max), if (is.null(hp)) "none" else "active"))
    cat("------------------------------------------------------\n")
  }


  # ── main MCMC loop ────────────────────────────────────────────────────────
  for (iter in seq_len(total_iter)) {

    cur_tree  <- trees[[tree_idx]]
    cur_order <- postorders[[tree_idx]]

    #cat(sprintf("iteration: %d\n",iter))




    uu <- runif(1)
    move_type <- if (uu < p_rates)  "rates" else if (uu < p_rates + p_tree & p_tree>0)  "tree" else if (uu < p_rates + p_tree + p_prior & p_prior >0) "prior" else "jump"


    accepted <- FALSE


    if (move_type == "tree") {
      n_tree_try <- n_tree_try + 1L


      tree_idx_new <- sample(length(trees), 1L)
      tree_new  <- trees[[tree_idx_new]]
      order_new <- postorders[[tree_idx_new]]


      new_full   <- map_rates(mapping_vec, rates_vec)
      new_result <- pruning_lh(tree_new, compound, make_Q_dep(new_full),
                               order_new, pis_vec)


      new_lh <- new_result$log_lh

      log_accept <- new_lh - cur_lh

      if (is.finite(log_accept) && log(runif(1)) < log_accept) {

        tree_idx<-tree_idx_new
        cur_tree <- tree_new
        cur_order <- order_new
        cur_lh <- new_lh
        n_tree_acc <- n_tree_acc + 1L
        accepted <- TRUE
      }
    }




    if (move_type=="rates") {

      n_rates_try <- n_rates_try + 1L

      active_ids  <- sort(unique(mapping_vec[mapping_vec != -1L]))


      cur_dev <- at_rates$CDev


      new_rates <- rates_vec

      ratechange_log_hastings <- 0

      for (id in active_ids) {
        prop <- propose_rate(rates_vec[id + 1L], cur_dev)
        new_rates[id + 1L] <- prop$rate
        ratechange_log_hastings <- ratechange_log_hastings + prop$log_hastings
      }



      new_full   <- map_rates(mapping_vec, new_rates)
      new_result <- pruning_lh(cur_tree, compound, make_Q_dep(new_full),
                               cur_order, pis_vec)
      new_lh    <- new_result$log_lh
      new_prior <- log_prior_all(new_rates, prior)

      log_accept <- (new_lh    - cur_lh) +
        (new_prior - cur_prior) +
        ratechange_log_hastings

      move_accepted <- is.finite(log_accept) && log(runif(1)) < log_accept


      at_rates$NoTried <- at_rates$NoTried + 1L

      if (move_accepted) {
        rates_vec <- new_rates
        cur_lh    <- new_lh
        cur_prior <- new_prior
        n_rates_acc <- n_rates_acc + 1L
        at_rates$NoAcc <- at_rates$NoAcc + 1L
        accepted     <- TRUE
      }

    }



    if (move_type == "prior") {
      n_prior_try <- n_prior_try + 1L

      new_prior_params <- hp_mutate_prior(prior, hp, hp_dev)


      new_lhprior <- log_prior_all(rates_vec, new_prior_params)

      log_accept <- new_lhprior - cur_prior

      if (is.finite(log_accept) && log(runif(1)) < log_accept) {
        prior     <- new_prior_params
        cur_prior <- new_lhprior
        n_prior_acc <- n_prior_acc + 1L
        accepted    <- TRUE
      }

    }





    if (move_type=="jump"){

      n_rj_try <- n_rj_try + 1L

      groups   <- get_groups(mapping_vec)
      n_groups <- length(groups)
      reducible  <- groups[sapply(groups, length) > 1L]
      n_reducible <- length(reducible)
      n_zero<-sum(mapping_vec == -1L)


      move <- NULL
      while (is.null(move)) {
        if (runif(1) < 0.75) {

          do_split <- if (n_groups == 1L) TRUE else
            if (n_reducible == 0L) FALSE else
              runif(1) < 0.5

          move <- if (do_split) rj_split(mapping_vec, rates_vec) else
            rj_merge(mapping_vec, rates_vec)

        } else {

          do_reduce <- if (n_zero == 0L) TRUE else
            if (n_reducible == 0L) FALSE else
              runif(1) < 0.5


          move <- if (do_reduce) rj_reduce(mapping_vec,rates_vec) else
            rj_augment(mapping_vec,rates_vec)
        }
      }


      if (!is.null(move)) {
        new_full   <- map_rates(move$mapping, move$rates)
        new_result <- pruning_lh(cur_tree, compound, make_Q_dep(new_full),
                                 cur_order, pis_vec)
        new_lh    <- new_result$log_lh
        new_prior <- log_prior_all(move$rates, prior)

        log_accept <- (new_lh    - cur_lh) +
          (new_prior - cur_prior) +
          move$log_hastings

        if (is.finite(log_accept) && log(runif(1)) < log_accept) {
          mapping_vec <- move$mapping
          rates_vec   <- move$rates
          cur_lh      <- new_lh
          cur_prior   <- new_prior
          n_rj_acc    <- n_rj_acc + 1L
          accepted     <- TRUE
        }
      }
    }

    if (iter %% MCMC_SCHEDULE_UPDATE == 0L) {
      at_rates <- at_update_one(at_rates)
      at_rates <- at_reset_counts(at_rates)
    }



    if (iter > burnin && (iter - burnin) %% sample_freq == 0L) {
      sample_idx <- sample_idx + 1L

      full_rates <- map_rates(mapping_vec, rates_vec)
      out_lh[sample_idx]          <- cur_lh
      out_n_class[sample_idx]     <- length(unique(mapping_vec[mapping_vec != -1L]))
      out_rates[sample_idx, ]     <- round(full_rates,6)
      out_mapping[[sample_idx]]   <- mapping_vec


      if (!is.null(hp)) {
        for (param in hp_params)
          out_prior_params[sample_idx, param] <- prior[[param]]
      }




      if (!is.null(recon_nodes)) {

        full_result <- pruning_lh(cur_tree, compound,
                                  make_Q_dep(full_rates),
                                  cur_order, pis_vec)

        for (tag in recon_nodes) {
          node <- resolved_tags[[tag]][tree_idx]


          is_mono <- is_strict_mrca(cur_tree, node, tags[[tag]])

          if (!is_mono || is.null(node) || is.na(node)) {

            out_anc[[tag]][sample_idx, ] <- NA_real_
          } else {
            out_anc[[tag]][sample_idx, ] <-
              get_node_posteriors(full_result$partial, node, pis_vec,
                                  use_pis_in_anc = T)
          }
        }
      }


      if (verbose && iter %% sample_freq == 0L) {
        #cat("\n")
        cat(sprintf(
          "Iter %7d | LogLh %8.3f | RateAcc %.2f | tree_Acc %.2f | RJ_Acc %.2f | HPAcc %.2f \n",
          iter, cur_lh,
          if (n_rates_try > 0) n_rates_acc / n_rates_try else NA,
          if (n_tree_try > 0) n_tree_acc / n_tree_try else NA,
          if (n_rj_try    > 0) n_rj_acc    / n_rj_try    else NA,
          if (n_prior_try > 0) n_prior_acc / n_prior_try  else NA_real_))
      }
    }
  }



  # ── final summary ─────────────────────────────────────────────────────────
  if (verbose) {
    cat("------------------------------------------------------\n")
    cat(sprintf("Rate change acceptance: %.3f \n",
                n_rates_acc / n_rates_try))
    cat(sprintf("Tree change acceptance: %.3f \n",
                n_tree_acc / n_tree_try))
    cat(sprintf("RJMCMC acceptance:      %.3f \n",
                n_rj_acc / n_rj_try))
    cat(sprintf("Hyperprior acceptance:  %.3f \n",
                if (n_prior_try > 0) n_prior_acc / n_prior_try  else NA))
    cat(sprintf("Samples recorded:        %d\n", sample_idx))

    if (!is.null(hp)) {
      cat("Final prior parameters:\n")
      for (param in names(hp))
        cat(sprintf("  %s = %.4f  [%.4f, %.4f]\n",
                    param, prior[[param]], hp[[param]][1], hp[[param]][2]))
    }
  }

  # ── return ────────────────────────────────────────────────────────────────
  structure(
    list(
      log_lh    = out_lh,
      rates     = as.data.frame(out_rates),
      n_classes = out_n_class,
      mapping   = out_mapping,
      prior_samples= if (!is.null(hp)) as.data.frame(out_prior_params) else NULL,
      anc       = out_anc,
      settings  = list(
        burnin      = burnin,
        iterations  = iterations,
        sample_freq = sample_freq,
        pis         = pis_vec,
        prior       = prior,
        hp          = hp,
        hp_dev      = hp_dev,
        seed        = seed,
        final_CDev  = at_rates$CDev
      )
    ),
    class = "dep_model"
  )
}

#' Print method for dep_model objects
#'
#' Nicely formats MCMC output for dep_model objects.
#'
#' @param x An object of class `dep_model`.
#' @param ... additional arguments (ignored)
#'
#' @return The object `x`, invisibly.
#' @export
#' @examples
#'
#' fit <- run_dep_model(
#'   ttree2,
#'   charfile = tdata2,
#'   burnin      = 5,
#'   iterations  = 50,
#'   sample_freq = 10,
#'   prior       = list(type = "exponential", mean=10),
#'   hp          = NULL,
#'   revjump     = FALSE,
#'   recon_nodes = NULL,
#'   tags        = NULL,
#'   pis         = c(1,1,1,1),
#'   seed        = 42
#'  )
#'
#' fit   # triggers print.dep_model()
#'
print.dep_model <- function(x, ...) {
  cat("Dependent Discrete Model\n")
  cat(rep("-", 45), "\n", sep="")
  cat("Samples:          ", nrow(x$rates), "\n")
  cat("Mean log-lh:      ", round(mean(x$log_lh), 3), "\n")

  cat("\nPosterior rate summaries (mean, median, 95% CI):\n")
  summ <- apply(x$rates, 2, function(r) {
    c(mean   = mean(r, na.rm=TRUE),
      median = median(r, na.rm=TRUE),
      lower  = quantile(r, 0.025, na.rm=TRUE),
      upper  = quantile(r, 0.975, na.rm=TRUE))
  })
  print(round(t(summ), 4))

  if (!is.null(x$prior_samples)) {
    cat("\nPosterior prior parameter summaries:\n")
    summ_hp <- apply(x$prior_samples, 2, function(r) {
      c(mean   = mean(r, na.rm=TRUE),
        median = median(r, na.rm=TRUE),
        lower  = quantile(r, 0.025, na.rm=TRUE),
        upper  = quantile(r, 0.975, na.rm=TRUE))
    })
    print(round(t(summ_hp), 4))
  }

  if (!is.null(x$anc)) {
    cat("\nAncestral state posteriors (mean over valid samples):\n")
    for (tag in names(x$anc)) {
      cat(" ", tag, ":\n")
      valid <- x$anc[[tag]][complete.cases(x$anc[[tag]]), , drop=FALSE]
      cat("  Valid samples:", nrow(valid), "/", nrow(x$anc[[tag]]), "\n")
      print(round(colMeans(valid), 4))
    }
  }
  invisible(x)
}


