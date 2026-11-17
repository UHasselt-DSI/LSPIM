# Same final-revision numerical calculations; CSV outputs only.
shoulder_treatment_fit <- function(raw) {
  visits <- c("Day 1 AM", "Day 1 PM", "Day 2 AM", "Day 2 PM",
              "Day 3 AM", "Day 3 PM")
  if (!all(c("subject", "time", "group1", "resp") %in% names(raw)) ||
      anyNA(raw[c("subject", "time", "group1", "resp")]) ||
      anyDuplicated(raw[c("subject", "time")]) ||
      !setequal(raw$group1, c("N", "Y")) ||
      !setequal(raw$time, seq_along(visits)) ||
      !all(table(raw$subject, raw$time) == 1L)) {
    stop("Expected the complete six-visit nparLD shoulder dataset.")
  }
  arm <- function(group) {
    x <- raw[raw$group1 == group, ]
    x <- x[order(x$subject, x$time), ]
    if (!all(table(x$subject) == length(visits))) stop("Treatment arm changes within patient.")
    matrix(x$resp, ncol = length(visits), byrow = TRUE)
  }
  control <- arm("N")
  suction <- arm("Y")
  n_control <- nrow(control)
  n_suction <- nrow(suction)
  stopifnot(n_control == 19L, n_suction == 22L)
  pairs <- expand.grid(control = seq_len(n_control), suction = seq_len(n_suction))
  delta <- control[pairs$control, ] - suction[pairs$suction, ]
  score <- (delta > 0) + 0.5 * (delta == 0)
  n_pairs <- nrow(score)
  visit_pairs <- utils::combn(seq_along(visits), 2L)
  gap <- visit_pairs[2, ] - visit_pairs[1, ]
  temporal <- function(arm) {
    difference <- arm[, visit_pairs[1, ]] - arm[, visit_pairs[2, ]]
    as.vector((difference > 0) + 0.5 * (difference == 0))
  }
  gap_column <- function(arm) rep(gap, each = nrow(arm))
  k <- length(visits)
  X <- rbind(
    cbind(0, 0, diag(k)[rep(seq_len(k), each = n_pairs), ]),
    cbind(0, gap_column(control), matrix(0, n_control * length(gap), k)),
    cbind(gap_column(suction), 0, matrix(0, n_suction * length(gap), k))
  )
  y <- c(score, temporal(control), temporal(suction))
  beta <- numeric(ncol(X))
  for (iteration in seq_len(50L)) {
    mu <- drop(stats::plogis(X %*% beta))
    w <- mu * (1 - mu)
    phi <- sum((y - mu)^2 / w) / (length(y) - ncol(X))
    information <- colSums(X^2 * w)
    leverage <- drop(X^2 %*% (1 / information)) * w
    u <- drop(crossprod(X, y - mu + phi * leverage * (0.5 - mu)))
    if (max(abs(u / phi)) <= 1e-8) break
    beta <- beta + u / information
  }
  if (iteration == 50L) stop("Shoulder PGEE fit did not converge.")
  treatment_columns <- 2L + seq_len(k)
  pi_hat <- stats::plogis(beta[treatment_columns])
  residual <- sweep(score, 2, pi_hat)
  bread <- n_pairs * pi_hat * (1 - pi_hat)

  fw <- function(score_sums, leverage, bread) {
    weights <- 0.5 * ((1 - leverage)^(-1) + (1 - leverage)^(-2))
    weights * crossprod(sweep(score_sums, 2, bread, "/"))
  }
  covariance <- fw(rowsum(residual, pairs$control), 1 / n_control, bread) +
                fw(rowsum(residual, pairs$suction), 1 / n_suction, bread) -
                fw(residual, 1 / n_pairs, bread)

  # A within-patient comparison has the same subject in both cluster roles.
  # Its variance contribution is counted once by V1 + V2 - V3.
  # The two arms have disjoint patients, giving zero cross-arm covariance.
  temporal_variance <- function(arm, column) {
    n <- nrow(arm)
    mu_gap <- stats::plogis(gap * beta[column])
    residual <- sweep(matrix(temporal(arm), nrow = n), 2, mu_gap)
    score_sums <- residual %*% gap
    fw(score_sums, 1 / n, information[column])[1, 1]
  }
  temporal_covariance <- diag(c(temporal_variance(suction, 1L),
                                temporal_variance(control, 2L)))

  list(visits = visits, beta = beta[treatment_columns], covariance = covariance,
       temporal_beta = beta[1:2], temporal_covariance = temporal_covariance,
       df = n_control + n_suction - 1L)
}


infer_visit_effects <- function(x) {
b <- x$beta[x$treatment_terms]
V <- x$covariance[x$treatment_terms,x$treatment_terms,drop=FALSE]
se <- sqrt(diag(V)); R <- cov2cor(V); statistic <- b/se
set.seed(1988)
critical <- mvtnorm::qmvt(.95,tail='both.tails',df=x$df,corr=R,
 algorithm=mvtnorm::GenzBretz(maxpts=5e6,abseps=1e-5))$quantile
p <- vapply(abs(statistic),function(z) {
 prob <- mvtnorm::pmvt(lower=rep(-z,6),upper=rep(z,6),df=x$df,corr=R,
 algorithm=mvtnorm::GenzBretz(maxpts=5e6,abseps=1e-5),seed=1988L)
 stopifnot(is.finite(prob),attr(prob,'error')<5e-4)
 1-as.numeric(prob)
},numeric(1))
result <- data.frame(visit=c('Day 1 AM','Day 1 PM','Day 2 AM','Day 2 PM','Day 3 AM','Day 3 PM'),
 estimate=as.numeric(b),SE=se,PI=plogis(b),simultaneous_lower=plogis(b-critical*se),
 simultaneous_upper=plogis(b+critical*se),p_single_step=p,df=x$df)
  result
}

write_combined_results <- function(output_dir) {
  if (!requireNamespace("nparLD", quietly = TRUE) ||
      !requireNamespace("mvtnorm", quietly = TRUE)) {
    stop("Install nparLD and mvtnorm to generate the shoulder table, or set include_shoulder = FALSE.")
  }
  e <- new.env(parent = baseenv())
  utils::data("shoulder", package = "nparLD", envir = e)
  fit <- shoulder_treatment_fit(e$shoulder)
  write_model_coefficients(fit, output_dir)
  visits <- fit$visits
  k <- length(visits)
  pairs <- utils::combn(seq_len(k), 2L)
  I <- diag(k)
  L <- rbind(I - 1 / k, I[pairs[1, ], ] - I[pairs[2, ], ])
  est <- drop(L %*% fit$beta)
  S <- L %*% fit$covariance %*% t(L)
  se <- sqrt(diag(S))
  statistic <- est / se
  R <- stats::cov2cor(S)

  # All contrasts use the same max-|t| distribution. The correlation
  # matrix is singular by construction, so preserve its exact structure.
  p <- vapply(abs(statistic), function(z) {
    prob <- mvtnorm::pmvt(lower = rep(-z, nrow(L)), upper = rep(z, nrow(L)),
      df = fit$df, corr = R,
      algorithm = mvtnorm::GenzBretz(maxpts = 5e6, abseps = 1e-5), seed = 1988L)
    if (!is.finite(prob) || attr(prob, "error") > 5e-4) {
      stop("Single-step integration did not reach the required accuracy.")
    }
    1 - as.numeric(prob)
  }, numeric(1))

  contrasts <- c(paste(visits, "vs average"),
                 paste(visits[pairs[1, ]], "vs", visits[pairs[2, ]]))
  tab <- data.frame(contrast = contrasts, logit_PI_difference = est,
                    SE = se, t = statistic, p_single_step = p)
  utils::write.csv(tab, file.path(output_dir, "combined_contrasts.csv"),
                   row.names = FALSE)
  invisible(tab)
}

write_model_coefficients <- function(fit, output_dir) {
  temporal_labels <- c("Suction temporal coefficient", "Control temporal coefficient")
  labels <- c(temporal_labels, paste("Treatment at", fit$visits),
              "Temporal difference (suction minus control)")
  contrast <- c(1, -1)
  est <- c(fit$temporal_beta, fit$beta, sum(contrast * fit$temporal_beta))
  variance <- c(diag(fit$temporal_covariance), diag(fit$covariance),
                drop(crossprod(contrast, fit$temporal_covariance %*% contrast)))
  se <- sqrt(variance)
  t <- est / se
  p <- 2 * stats::pt(-abs(t), df = fit$df)
  tab <- data.frame(term = labels, estimate = est, SE = se, t = t,
                    df = fit$df, p_unadjusted = p)
  utils::write.csv(tab, file.path(output_dir, "model_coefficients.csv"),
                   row.names = FALSE)
  invisible(tab)
}
