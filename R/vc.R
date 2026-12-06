#' Variance components and reliability of peer contribution scores
#'
#' Estimates, from round-robin peer ratings pooled over teams, the variance
#' of target contribution, rater leniency, rater-by-target relationship and
#' criterion-level error, following the social relations model and
#' generalizability theory. Also reports the reliability of the
#' contribution scores in the observed design and a halo index.
#'
#' Within each team, the pair means are fitted with additive rater and
#' target effects. The variance of the true (team-centered) effects is the
#' variance of the estimated effects minus their mean squared standard
#' error, rescaled by n/(n - 1). The residual variance contains the
#' relationship variance plus the error variance divided by the number of
#' criteria; the error variance is estimated from the spread of criterion
#' scores within rater-target pairs after removing criterion means.
#'
#' @inheritParams peer_paf
#' @return Object of class \code{peervc} with \code{sigma2} (named vector),
#'   \code{n_crit}, \code{team_sizes}, \code{reliability} (mean reliability
#'   of contribution scores in the observed design) and \code{halo} (share
#'   of criterion-level variance that is shared across criteria; values
#'   near 1 mean the criteria barely differentiate).
#' @examples
#' sim <- sim_peer(n_teams = 12, team_size = 5, seed = 1)
#' vc <- peer_vc(sim$data, items = paste0("c", 1:4))
#' vc
#' @export
peer_vc <- function(data, team = "team", rater = "rater", ratee = "ratee",
                    items = NULL) {
  data <- as.data.frame(data)
  if (is.null(items)) items <- "score"
  Y <- as.matrix(data[, items, drop = FALSE])
  d <- data.frame(team = as.character(data[[team]]),
                  rater = as.character(data[[rater]]),
                  ratee = as.character(data[[ratee]]),
                  y = rowMeans(Y, na.rm = TRUE), stringsAsFactors = FALSE)
  keep <- d$rater != d$ratee & !is.na(d$y)
  d <- d[keep, ]; Y <- Y[keep, , drop = FALSE]
  k <- length(items)
  tv <- rv <- sr <- dfs <- ns <- numeric(0)
  for (tm in unique(d$team)) {
    dt <- d[d$team == tm, ]
    members <- sort(unique(c(dt$rater, dt$ratee))); n <- length(members)
    f <- .rr_fit(dt, members)
    if (is.null(f)) next
    tv <- c(tv, (stats::var(f$b) - mean(f$se_b^2)) * n / (n - 1))
    rv <- c(rv, (stats::var(f$a, na.rm = TRUE) - mean(f$se_a^2, na.rm = TRUE)) * n / (n - 1))
    sr <- c(sr, f$s2); dfs <- c(dfs, f$df); ns <- c(ns, n)
  }
  s2_res <- sum(sr * dfs) / sum(dfs)
  s_t <- max(0, sum(tv * ns) / sum(ns))
  s_r <- max(0, sum(rv * ns) / sum(ns))
  if (k > 1) {
    Yc <- sweep(Y, 2, colMeans(Y, na.rm = TRUE))
    dev <- Yc - rowMeans(Yc, na.rm = TRUE)
    s_e <- sum(dev^2, na.rm = TRUE) / ((nrow(Y) - 1) * (k - 1))
  } else s_e <- NA_real_
  s_rel <- if (k > 1) max(0, s2_res - s_e / k) else s2_res
  sig <- c(target = s_t, rater = s_r, relationship = s_rel, error = s_e)
  shared <- s_t + s_r + s_rel
  halo <- if (k > 1) shared / (shared + s_e) else NA_real_
  out <- structure(list(sigma2 = sig, n_crit = k, team_sizes = ns,
                        halo = halo), class = "peervc")
  out$reliability <- mean(sapply(ns, function(n)
    paf_dstudy(out, team_size = n, n_crit = k)$reliability))
  out
}

.rr_fit <- function(dt, members) {
  n <- length(members)
  raters <- sort(unique(as.character(dt$rater))); nr <- length(raters)
  if (nr < 3) return(NULL)
  fr <- factor(dt$rater, levels = raters)
  ft <- factor(dt$ratee, levels = members)
  X <- cbind(1, .sumcode(fr, raters), .sumcode(ft, members))
  fit <- stats::lm.fit(X, dt$y)
  df <- nrow(X) - fit$rank
  if (df < 1 || fit$rank < ncol(X)) return(NULL)
  s2 <- sum(fit$residuals^2) / df
  XtXi <- chol2inv(qr.R(fit$qr))
  piv <- order(fit$qr$pivot); XtXi <- XtXi[piv, piv]
  La <- rbind(diag(nr - 1), -1); Lb <- rbind(diag(n - 1), -1)
  ia <- 2:nr; ib <- (nr + 1):(nr + n - 1)
  beta <- fit$coefficients
  a <- stats::setNames(rep(NA_real_, n), members)
  a[raters] <- as.numeric(La %*% beta[ia])
  se_a <- stats::setNames(rep(NA_real_, n), members)
  se_a[raters] <- sqrt(pmax(diag(La %*% XtXi[ia, ia] %*% t(La)) * s2, 0))
  list(mu = unname(beta[1]), a = unname(a), se_a = unname(se_a),
       b = as.numeric(Lb %*% beta[ib]),
       se_b = sqrt(pmax(diag(Lb %*% XtXi[ib, ib] %*% t(Lb)) * s2, 0)),
       s2 = s2, df = df)
}

#' @export
print.peervc <- function(x, ...) {
  cat("Variance components of round-robin peer ratings\n")
  s <- x$sigma2; tot <- sum(s, na.rm = TRUE)
  for (nm in names(s)) cat(sprintf("  %-13s %7.4f  (%4.1f%%)\n", nm, s[nm],
                                   100 * s[nm] / tot))
  cat(sprintf("Criteria: %d | mean team size: %.1f\n", x$n_crit,
              mean(x$team_sizes)))
  cat(sprintf("Reliability of contribution scores (observed design): %.3f\n",
              x$reliability))
  if (!is.na(x$halo)) cat(sprintf("Halo index: %.3f\n", x$halo))
  invisible(x)
}

#' D-study for peer contribution scores
#'
#' Projects the reliability of team-centered contribution scores for other
#' team sizes and numbers of criteria, from variance components estimated
#' with \code{peer_vc()}. For a complete round-robin team of size n, the
#' error variance of a contribution score is the residual variance
#' (relationship plus error divided by the number of criteria) times the
#' exact sampling multiplier of the round-robin design.
#'
#' @param vc Object from \code{peer_vc()}, or a named vector with elements
#'   \code{target}, \code{relationship} and \code{error}.
#' @param team_size Vector of team sizes (at least 4).
#' @param n_crit Vector of numbers of criteria.
#' @return Data frame with \code{team_size}, \code{n_crit} and
#'   \code{reliability}.
#' @examples
#' paf_dstudy(c(target = .25, relationship = .09, error = .36),
#'            team_size = 4:7, n_crit = c(1, 3, 5))
#' @export
paf_dstudy <- function(vc, team_size = 4:8, n_crit = 1:6) {
  s <- if (inherits(vc, "peervc")) vc$sigma2 else vc
  s_e <- if (is.na(s["error"])) 0 else s["error"]
  g <- expand.grid(team_size = team_size, n_crit = n_crit)
  g$reliability <- mapply(function(n, k) {
    if (n < 4) return(NA_real_)
    c_n <- .rr_multiplier(n)
    true <- s["target"] * (n - 1) / n
    err <- c_n * (s["relationship"] + s_e / k)
    as.numeric(true / (true + err))
  }, g$team_size, g$n_crit)
  g
}

.rr_multiplier <- function(n) {
  members <- as.character(seq_len(n))
  pr <- expand.grid(rater = members, ratee = members,
                    stringsAsFactors = FALSE)
  pr <- pr[pr$rater != pr$ratee, ]
  X <- cbind(1, .sumcode(factor(pr$rater, levels = members), members),
             .sumcode(factor(pr$ratee, levels = members), members))
  XtXi <- solve(crossprod(X))
  L <- rbind(diag(n - 1), -1); ib <- (n + 1):(2 * n - 1)
  mean(diag(L %*% XtXi[ib, ib] %*% t(L)))
}
