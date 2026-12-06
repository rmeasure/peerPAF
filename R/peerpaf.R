#' Reliability-weighted peer assessment factors
#'
#' Converts group project scores into individual scores from within-team
#' peer ratings of contribution. Three factors are returned for every
#' student: the classic WebPA factor, the round-robin (social relations
#' model) factor that removes rater leniency, and that factor shrunk toward 1
#' by its empirical Bayes reliability.
#'
#' Teams need at least 4 members, the minimum for separating rater and
#' target effects in a round-robin design (Kenny, 1994).
#'
#' Within each team the rating of student j by student i is modelled as
#' rating = mu + a_i + b_j + e, with rater (leniency) effects a and target
#' (contribution) effects b summing to zero. The raw factor is
#' (mu + b_j) / mu. The between-student variance of contribution, tau^2, is
#' pooled over teams, and the shrunk factor is 1 + rel_j * (raw - 1) with
#' rel_j = tau^2 / (tau^2 + se_j^2 / mu^2) on the factor scale.
#' Confidence intervals use the t distribution with the residual degrees
#' of freedom of the team model.
#'
#' @param data Long data frame, one row per rater-ratee pair (and criterion
#'   columns, if several).
#' @param group_mark Named numeric vector of group scores (names = team ids)
#'   or a data frame with columns \code{team} and \code{mark}.
#' @param team,rater,ratee Column names in \code{data}.
#' @param items Names of the criterion columns. Their row mean is used as the
#'   rating. Default: column \code{score}.
#' @param self Use self-ratings? Default \code{FALSE} (excluded).
#' @param weight Share of the group score that is adjusted (0 to 1).
#'   Individual score = mark * (weight * factor + 1 - weight).
#' @param max_mark Upper bound for individual scores.
#' @param conf Confidence level of the factor intervals.
#' @return Object of class \code{peerpaf}: \code{students}, \code{teams},
#'   \code{tau2} and the settings.
#' @examples
#' sim <- sim_peer(n_teams = 8, team_size = 5, seed = 1)
#' fit <- peer_paf(sim$data, sim$group_mark, items = paste0("c", 1:4))
#' fit
#' head(fit$students)
#' @export
peer_paf <- function(data, group_mark, team = "team", rater = "rater",
                     ratee = "ratee", items = NULL, self = FALSE,
                     weight = 1, max_mark = 100, conf = 0.95) {
  data <- as.data.frame(data)
  if (is.null(items)) items <- "score"
  miss <- setdiff(c(team, rater, ratee, items), names(data))
  if (length(miss)) stop("Columns not found: ", paste(miss, collapse = ", "))
  if (weight < 0 || weight > 1) stop("'weight' must be between 0 and 1.")
  d <- data.frame(team = as.character(data[[team]]),
                  rater = as.character(data[[rater]]),
                  ratee = as.character(data[[ratee]]),
                  y = rowMeans(as.matrix(data[, items, drop = FALSE]),
                               na.rm = TRUE),
                  stringsAsFactors = FALSE)
  d <- d[!is.na(d$y), ]
  if (is.data.frame(group_mark)) {
    gm <- stats::setNames(group_mark$mark, as.character(group_mark$team))
  } else gm <- group_mark
  if (is.null(names(gm))) stop("'group_mark' must be named by team.")

  out <- list(); tinfo <- list()
  for (tm in unique(d$team)) {
    dt <- d[d$team == tm, ]
    if (!tm %in% names(gm)) stop("No group mark for team ", tm)
    members <- sort(unique(c(dt$rater, dt$ratee)))
    n <- length(members)
    if (n < 4) stop("Team ", tm, " has fewer than 4 members; the round-robin ",
                    "model needs at least 4.")
    # WebPA factor (uses self-ratings only if self = TRUE)
    dw <- if (self) dt else dt[dt$rater != dt$ratee, ]
    tot <- tapply(dw$y, dw$rater, sum)
    frac <- dw$y / tot[dw$rater]
    recv <- tapply(frac, factor(dw$ratee, levels = members), sum)
    recv[is.na(recv)] <- 0
    webpa <- as.numeric(recv * n / length(tot))
    # round-robin model
    ds <- dt[dt$rater != dt$ratee, ]
    f <- .rr_fit(ds, members)
    if (is.null(f))
      stop("Team ", tm, ": too few ratings for the round-robin model ",
           "(at least 3 raters who submitted ratings are needed).")
    b <- f$b; se <- f$se_b; a <- f$a; mu <- f$mu; s2 <- f$s2; df <- f$df
    out[[tm]] <- data.frame(team = tm, student = members,
      n_raters = as.numeric(table(factor(ds$ratee, levels = members))),
      mean_received = as.numeric(tapply(ds$y, factor(ds$ratee, levels = members), mean)),
      webpa = webpa, effect = b, se = se, mu = unname(mu), df = df,
      leniency = a, stringsAsFactors = FALSE)
    tinfo[[tm]] <- data.frame(team = tm, n = n, mark = gm[[tm]], mu = unname(mu),
      resid_sd = sqrt(s2), var_effect = stats::var(b),
      mean_se2 = mean(se^2), var_leniency = stats::var(a, na.rm = TRUE))
  }
  st <- do.call(rbind, out); tt <- do.call(rbind, tinfo)
  rownames(st) <- NULL; rownames(tt) <- NULL
  # pooled true contribution variance on the factor scale
  fr <- st$effect / st$mu; fse <- st$se / st$mu
  tau2 <- max(0, stats::var(fr) - mean(fse^2))
  st$factor <- 1 + fr
  st$reliability <- if (tau2 > 0) tau2 / (tau2 + fse^2) else 0
  st$factor_shrunk <- 1 + st$reliability * fr
  q <- stats::qt(1 - (1 - conf) / 2, st$df)
  st$ci_low <- 1 + fr - q * fse
  st$ci_high <- 1 + fr + q * fse
  st$flag <- ifelse(st$ci_high < 1, "below", ifelse(st$ci_low > 1, "above", ""))
  mk <- gm[st$team]
  st$mark_webpa <- pmin(max_mark, mk * (weight * st$webpa + 1 - weight))
  st$mark_shrunk <- pmin(max_mark, mk * (weight * st$factor_shrunk + 1 - weight))
  tt$reliability <- tapply(st$reliability, st$team, mean)[tt$team]
  st$mu <- NULL; st$df <- NULL
  structure(list(students = st, teams = tt, tau2 = tau2, conf = conf,
                 weight = weight, self = self), class = "peerpaf")
}

.sumcode <- function(f, members) {
  n <- length(members)
  M <- matrix(0, length(f), n - 1)
  k <- as.integer(f)
  for (r in seq_along(k)) {
    if (k[r] < n) M[r, k[r]] <- 1 else M[r, ] <- -1
  }
  M
}

#' @export
print.peerpaf <- function(x, ...) {
  s <- x$students
  cat("Peer assessment factors:", nrow(s), "students in", nrow(x$teams),
      "teams\n")
  cat(sprintf("Contribution variance (factor scale) tau^2 = %.4f\n", x$tau2))
  cat(sprintf("Mean reliability of factors = %.3f\n", mean(s$reliability)))
  cat(sprintf("Factors whose %d%% interval excludes 1: %d below, %d above\n",
              round(100 * x$conf), sum(s$flag == "below"),
              sum(s$flag == "above")))
  cat(sprintf("Range of factors: WebPA %.2f-%.2f | shrunk %.2f-%.2f\n",
              min(s$webpa), max(s$webpa), min(s$factor_shrunk),
              max(s$factor_shrunk)))
  invisible(x)
}

#' Simulate within-team peer ratings
#'
#' Generates round-robin peer ratings on Likert criteria from known
#' contribution, rater leniency and rater-by-target relationship effects,
#' plus group scores.
#'
#' @param n_teams Number of teams.
#' @param team_size Members per team (single value or vector).
#' @param n_crit Number of rating criteria.
#' @param n_cat Number of response categories (1..n_cat).
#' @param contrib_sd,leniency_sd,rel_sd,error_sd Standard deviations of
#'   contribution, rater leniency, rater-by-target relationship and
#'   criterion-level error on the rating scale.
#' @param free_riders Number of free riders per team.
#' @param free_rider_effect Contribution effect of a free rider.
#' @param p_missing Probability that a rater submits no ratings.
#' @param self Include self-ratings (inflated by \code{self_bias})?
#' @param self_bias Mean inflation of self-ratings.
#' @param seed Random seed.
#' @return List with \code{data}, \code{group_mark} and \code{truth}
#'   (true contribution effect, true factor and free-rider status).
#' @examples
#' sim <- sim_peer(n_teams = 3, team_size = 4, seed = 2)
#' head(sim$data)
#' @export
sim_peer <- function(n_teams = 10, team_size = 5, n_crit = 4, n_cat = 5,
                     contrib_sd = 0.5, leniency_sd = 0.5, rel_sd = 0.3,
                     error_sd = 0.6, free_riders = 0, free_rider_effect = -1,
                     p_missing = 0, self = FALSE, self_bias = 0.5,
                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  sizes <- rep_len(team_size, n_teams)
  rows <- list(); truth <- list()
  mid <- (n_cat + 1) / 2 + 0.5
  for (t in seq_len(n_teams)) {
    n <- sizes[t]
    ids <- sprintf("T%02dS%d", t, seq_len(n))
    cvec <- stats::rnorm(n, 0, contrib_sd)
    fr <- rep(FALSE, n)
    if (free_riders > 0) {
      fr[seq_len(min(free_riders, n - 2))] <- TRUE
      cvec[fr] <- free_rider_effect
    }
    cvec <- cvec - mean(cvec)
    lvec <- stats::rnorm(n, 0, leniency_sd)
    submit <- stats::runif(n) >= p_missing
    if (sum(submit) < 3) submit[1:3] <- TRUE
    pr <- expand.grid(j = seq_len(n), i = seq_len(n))
    if (!self) pr <- pr[pr$i != pr$j, ]
    pr <- pr[submit[pr$i], ]
    lat <- mid + cvec[pr$j] + lvec[pr$i] + stats::rnorm(nrow(pr), 0, rel_sd) +
      ifelse(pr$i == pr$j, self_bias, 0)
    sc <- lat + matrix(stats::rnorm(nrow(pr) * n_crit, 0, error_sd), ncol = n_crit)
    sc[] <- pmin(n_cat, pmax(1, round(sc)))
    colnames(sc) <- paste0("c", seq_len(n_crit))
    rows[[t]] <- data.frame(team = sprintf("T%02d", t), rater = ids[pr$i],
                            ratee = ids[pr$j], sc, stringsAsFactors = FALSE)
    truth[[t]] <- data.frame(student = ids, effect = cvec,
                             factor = 1 + cvec / mid, free_rider = fr)
  }
  gm <- stats::setNames(round(stats::runif(n_teams, 65, 92)),
                        sprintf("T%02d", seq_len(n_teams)))
  list(data = do.call(rbind, rows), group_mark = gm,
       truth = do.call(rbind, truth))
}
