# LSPIM_revision_typeI.R
# One entry point for PO or Gaussian random-intercept null simulations.
# Main plots: asymptotic original/adjusted PIM; finite GEE/PGEE with FW.
# All five tests are also stored under BOTH reference calibrations for all models.
# No score tests. Combined = a single joint maximum across both contrast families.
# Dependencies: mvtnorm, lpSolve (PO), dplyr, ggplot2, geessbin, nparLD.
# pim is used only for first-replicate implementation validation (default TRUE).
# Source this file; configure with options(lspim.*), as shown at the end.

.revision_ofiles <- vapply(sys.frames(), function(e) {
  if(is.character(e$ofile) && length(e$ofile)==1L) e$ofile else ""
},character(1))
.revision_ofiles <- .revision_ofiles[nzchar(.revision_ofiles)]
.revision_script <- if(length(.revision_ofiles)) normalizePath(tail(.revision_ofiles,1L)) else NULL

if(!requireNamespace("geessbin",quietly=TRUE)) stop("Install geessbin first.")
geessbin_adjusted = function (formula, data = parent.frame(), id = NULL, corstr = "independence", 
                              repeated = NULL, beta.method = "PGEE", SE.method = "MB", 
                              b = NULL, maxitr = 50, tol = 1e-05, scale.fix = FALSE, conf.level = 0.95) 
{
  Call <- match.call()
  mc <- match.call(expand.dots = FALSE)
  mc$corstr <- mc$beta.method <- mc$SE.method <- mc$b <- mc$maxitr <- mc$tol <- mc$scale.fix <- mc$conf.level <- NULL
  mc[[1]] <- as.name("model.frame")
  dat <- eval(mc, parent.frame())
  id <- model.extract(dat, "id")
  repeated <- model.extract(dat, "repeated")
  names(id) <- names(repeated) <- NULL
  if (is.null(id) & !is.null(repeated)) {
    stop("'id' must be specified when 'repeated' is not NULL")
  }
  if (is.null(id) & is.null(repeated)) {
    message(paste("'id' and 'repeated' are not specified", 
                  "\n", "all observations are assumed to be independent"))
    idseq <- 1:nrow(dat)
    repval <- NULL
    repseq <- rep(1, nrow(dat))
  }
  if (!is.null(id) & is.null(repeated)) {
    id <- deparse(substitute(id))
    idval <- dat[, "(id)"]
    chg <- (1:length(idval))[c(TRUE, idval[-length(idval)] != 
                                 idval[-1])]
    nidat <- c(chg[-1], length(idval) + 1) - chg
    idseq <- rep(1:length(nidat), time = nidat)
    repseq <- unlist(tapply(nidat, unique(idseq), function(x) 1:x))
    names(repseq) <- repval <- NULL
  }
  if (!is.null(id) & !is.null(repeated)) {
    dat <- dat[order(id, repeated), ]
    idseq <- as.numeric(factor(dat[, "(id)"]))
    repval <- dat[, "(repeated)"]
    repseq <- as.numeric(factor(dat[, "(repeated)"]))
  }
  n <- length(unique(repseq))
  K <- length(unique(idseq))
  ndat <- as.numeric(table(idseq))
  replst <- split(repseq, idseq)
  Terms <- attr(dat, "terms")
  y <- as.matrix(model.extract(dat, "response"))
  X <- model.matrix(Terms, dat)
  p <- ncol(X)
  if (!is.numeric(y) || anyNA(y) ||
      !all(y %in% c(0, 0.5, 1))) {
    stop("outcome vector must be numeric and take values in {0, 0.5, 1}")
  }
  for (v in c("corstr", "beta.method", "SE.method")) {
    if (eval(parse(text = paste0("length(", v, ")"))) > 1) {
      stop(paste0("'", v, "'", " has length > 1"))
    }
  }
  corstrs <- c("independence", "exchangeable", "ar1", "unstructured")
  if (is.na(match(corstr, corstrs))) {
    stop(paste(c("invalid correlation structure", "\n", "'corstr' must be specified from the following list:", 
                 "\n", paste(paste0("\"", corstrs, "\""), collapse = ", "))))
  }
  beta.methods <- c("GEE", "BCGEE", "PGEE")
  if (is.na(match(beta.method, beta.methods))) {
    stop(paste(c("invalid estimation method", "\n", "'beta.method' must be specified from the following list:", 
                 "\n", paste(paste0("\"", beta.methods, "\""), collapse = ", "))))
  }
  SE.methods <- c("SA", "MK", "KC", "MD", "FG", "PA", "GS", 
                  "MB", "WL", "WB", "FW", "FZ")
  if (is.na(match(SE.method, SE.methods))) {
    stop(paste(c("invalid SE estimator", "\n", "'SE.method' must be specified from the following list:", 
                 "\n", paste(paste0("\"", SE.methods, "\""), collapse = ", "))))
  }
  if (!is.null(b) & length(b) != p) {
    stop(paste("length of 'b' must be ncol(X) =", p))
  }
  comp <- unlist(lapply(replst, function(x) length(x) == n))
  if (sum(!comp) > 0) {
    if (!is.na(match(SE.method, c("PA", "GS", "WL", "WB")))) {
      stop(paste0("\"", SE.method, "\"", " method cannot be used for incomplete data"))
    }
  }
  if (conf.level <= 0 | conf.level >= 1) {
    stop("'conf.level' must be in interval (0,1)")
  }
  if (is.null(b)) {
    if (beta.method == "PGEE") {
      b <- numeric(p)
      del <- 100
      nitr <- 0
      while (del > 1e-05) {
        mu <- 1/(1 + exp(-X %*% b))
        I <- t(c(mu * (1 - mu)) * X) %*% X
        U <- t(X) %*% (y - mu + diag(X %*% ginv(I) %*% 
                                       t(X)) * mu * (1 - mu) * (0.5 - mu))
        del <- max(abs(U))
        if (del > 1e-05) 
          b <- b + ginv(I) %*% U
        nitr <- nitr + 1
        if (nitr == 50) 
          break
      }
    }
    else {
      b <- glm.fit(X, y, family = binomial(link = "logit"))$coefficients
    }
  }
  else {
    if (anyNA(b) | sum(is.infinite(b)) > 0) 
      stop("'b' contains Na/NaN/Inf")
    names(b) <- colnames(X)
  }
  conv <- "converged"
  nitr <- 0
  del <- 100
  while (del > tol) {
    mu <- 1/(1 + exp(-X %*% b))
    r <- (y - mu)/sqrt(mu * (1 - mu))
    if (min(mu) < 1e-04 | max(mu) > 0.9999) {
      conv <- "fitted probabilities numerically 0 or 1 occurred."
      warning(conv)
      break
    }
    if (scale.fix == TRUE) 
      phi <- 1
    if (scale.fix == FALSE) 
      phi <- sum(r^2)/(sum(ndat) - p)
    if (is.infinite(phi)) {
      conv <- "infinite scale parameter"
      warning(conv)
      break
    }
    if (corstr == "independence") 
      R <- diag(n)
    if (corstr == "exchangeable") {
      a0 <- 0
      for (i in 1:K) {
        ri <- r[idseq == i]
        pmat <- tcrossprod(ri)
        a0 <- a0 + sum(pmat[upper.tri(pmat)])
      }
      alpha <- a0/((0.5 * sum(ndat * (ndat - 1)) - p) * 
                     phi)
      R <- matrix(alpha, n, n) + diag(1 - alpha, n, n)
    }
    if (corstr == "ar1") {
      a0 <- d0 <- 0
      for (i in 1:K) {
        ti <- replst[[i]]
        ri <- numeric(n)
        ri[replst[[i]]] <- r[idseq == i]
        a0 <- a0 + sum(ri[-1] * ri[-n])
        d0 <- d0 + sum((ti[-1] - ti[-length(ti)]) == 
                         1)
      }
      alpha <- a0/((d0 - p) * phi)
      R <- alpha^abs(matrix(0:(n - 1), nrow = n, ncol = n, 
                            byrow = TRUE) - 0:(n - 1))
    }
    if (corstr == "unstructured") {
      m <- count <- matrix(0, n, n)
      for (i in 1:K) {
        ri <- ci <- numeric(n)
        ri[replst[[i]]] <- r[idseq == i]
        ci[replst[[i]]] <- 1
        m <- m + tcrossprod(ri)
        count <- count + tcrossprod(ci)
      }
      R <- m/(phi * (count - p))
      diag(R) <- 1
    }
    U <- numeric(p)
    I <- matrix(0, p, p)
    dI <- array(0, c(p, p, p))
    for (i in 1:K) {
      mat <- calc_mat(X[idseq == i, , drop = FALSE], y[idseq == 
                                                         i], b, R[replst[[i]], replst[[i]]], phi)
      U <- U + t(mat$VD) %*% mat$e
      I <- I + t(mat$D) %*% mat$VD
      if (beta.method == "PGEE") {
        dI <- dI + array(apply(X[idseq == i, , drop = FALSE], 
                               2, function(x) {
                                 t((c(1 - 2 * mat$mu) * x) * mat$D) %*% mat$VD
                               }), c(p, p, p))
      }
    }
    Iinv <- ginv(I)
    if (beta.method == "PGEE") {
      U <- U + 0.5 * apply(dI, 3, function(x) sum(diag(Iinv %*% 
                                                         x)))
    }
    del <- max(abs(U))
    if (del > tol) 
      b <- b + Iinv %*% U
    nitr <- nitr + 1
    if (nitr == maxitr) {
      if (del > tol) 
        conv <- "maximum number of iterations consumed"
      warning(conv)
      break
    }
  }
  if (conv == "converged" & del > tol) {
    conv <- "convergence failure"
    warning(conv)
  }
  if (conv == "converged") {
    if (beta.method == "BCGEE") {
      k11 <- array(0, c(p, p))
      k21 <- k3 <- array(0, c(p, p, p))
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        k11 <- k11 + t(mat$VD) %*% mat$emat %*% mat$VD
        px <- (1 - 2 * mat$mu) * X[idseq == i, ]
        dD <- array(matrix(rep(t(px), p), ncol = p, byrow = TRUE) * 
                      rep(mat$D, p), c(ndat[i], p, p))
        dDV <- array(0.5 * t(mat$D) %*% matrix((matrix(rep(t(px), 
                                                           ndat[i]), ncol = p, byrow = TRUE) - rep(px, 
                                                                                                   each = ndat[i])) * rep(mat$Vinv, p), nrow = ndat[i]), 
                     c(p, ndat[i], p))
        for (u in 1:p) {
          k21[, u, ] <- k21[, u, ] + dDV[, , u] %*% mat$emat %*% 
            mat$VD
          dDV_D <- dDV[, , u] %*% mat$D
          k3[, u, ] <- k3[, u, ] - dDV_D
          k3[, , u] <- k3[, , u] - dDV_D - t(mat$VD) %*% 
            dD[, , u]
        }
      }
      bhat0 <- numeric(p)
      for (u in 1:p) {
        bhat0 <- bhat0 + (k21[, , u] + 0.5 * k3[, , u] %*% 
                            Iinv %*% k11) %*% Iinv[, u]
      }
      b <- b - Iinv %*% bhat0
      I <- matrix(0, p, p)
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        I <- I + t(mat$D) %*% mat$VD
      }
      Iinv <- ginv(I)
    }
    J <- matrix(0, p, p)
    if (SE.method == "SA" | SE.method == "MK") {
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        J <- J + t(mat$VD) %*% mat$emat %*% mat$VD
      }
      if (SE.method == "MK") 
        J <- J * K/(K - p)
    }
    if (SE.method == "KC") {
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        HKC <- sqrtmat(ginv(diag(ndat[i]) - mat$D %*% 
                              Iinv %*% t(mat$VD)))
        J <- J + t(mat$VD) %*% HKC %*% mat$emat %*% t(HKC) %*% 
          mat$VD
      }
    }
    if (SE.method == "MD") {
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        HMD <- ginv(diag(ndat[i]) - mat$D %*% Iinv %*% 
                      t(mat$VD))
        J <- J + t(mat$VD) %*% HMD %*% mat$emat %*% t(HMD) %*% 
          mat$VD
      }
    }
    if (SE.method == "FG") {
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        Fi <- diag((1 - pmin(0.75, diag(t(mat$VD) %*% 
                                          mat$D %*% Iinv)))^(-0.5), p, p)
        J <- J + Fi %*% t(mat$VD) %*% mat$emat %*% mat$VD %*% 
          Fi
      }
    }
    if (SE.method == "PA" | SE.method == "GS") {
      M <- matrix(0, n, n)
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        M <- M + sqrt(1/mat$nu) * mat$emat * rep(sqrt(1/mat$nu), 
                                                 each = ndat[i])
      }
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        J <- J + t(mat$VD) %*% (sqrt(mat$nu) * M) %*% 
          (sqrt(mat$nu) * mat$VD)
      }
      if (SE.method == "PA") 
        J <- J/K
      if (SE.method == "GS") 
        J <- J/(K - p)
    }
    if (SE.method == "MB") {
      d <- matrix(0, K, p)
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        d[i, ] <- t(mat$VD) %*% mat$e
      }
      I1 <- (sum(ndat) - 1) * K * cov(d)/(sum(ndat) - p)
      q <- min(0.5, p/(K - p)) * max(1, sum(diag(Iinv %*% 
                                                   I1))/p)
      J <- I1 + q * I
    }
    if (SE.method == "WL") {
      M <- matrix(0, n, n)
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        HMD <- ginv(diag(ndat[i]) - mat$D %*% Iinv %*% 
                      t(mat$VD))
        M <- M + (sqrt(1/mat$nu) * HMD) %*% mat$emat %*% 
          t((sqrt(1/mat$nu) * HMD))
      }
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        J <- J + t(mat$VD) %*% (sqrt(mat$nu) * M) %*% 
          (sqrt(mat$nu) * mat$VD)/K
      }
    }
    if (SE.method == "WB") {
      M <- matrix(0, n, n)
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        HKC <- sqrtmat(ginv(diag(ndat[i]) - mat$D %*% 
                              Iinv %*% t(mat$VD)))
        M <- M + (sqrt(1/mat$nu) * HKC) %*% mat$emat %*% 
          t((sqrt(1/mat$nu) * HKC))
      }
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        J <- J + t(mat$VD) %*% (sqrt(mat$nu) * M) %*% 
          (sqrt(mat$nu) * mat$VD)/K
      }
    }
    if (SE.method == "FW") {
      for (i in 1:K) {
        mat <- calc_mat(X[idseq == i, , drop = FALSE], 
                        y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                        phi)
        Hi <- mat$D %*% Iinv %*% t(mat$VD)
        HKC <- sqrtmat(ginv(diag(ndat[i]) - Hi))
        HMD <- ginv(diag(ndat[i]) - Hi)
        J <- J + 0.5 * t(mat$VD) %*% (HKC %*% mat$emat %*% 
                                        t(HKC) + HMD %*% mat$emat %*% t(HMD)) %*% mat$VD
      }
    }
    if (SE.method == "FZ") {
      for (i in 1:K) {
        mati <- calc_mat(X[idseq == i, , drop = FALSE], 
                         y[idseq == i], b, R[replst[[i]], replst[[i]]], 
                         phi)
        HMD <- ginv(diag(ndat[i]) - mati$D %*% Iinv %*% 
                      t(mati$VD))
        M <- matrix(0, p, p)
        for (j in setdiff(1:K, i)) {
          matj <- calc_mat(X[idseq == j, , drop = FALSE], 
                           y[idseq == j], b, R[replst[[j]], replst[[j]]], 
                           phi)
          M <- M + t(matj$VD) %*% matj$emat %*% matj$VD
        }
        J <- J + t(mati$VD) %*% HMD %*% (mati$emat - 
                                           mati$D %*% Iinv %*% M %*% Iinv %*% t(mati$D)) %*% 
          t(HMD) %*% mati$VD
      }
    }
    covb <- Iinv %*% J %*% Iinv
  }
  else {
    covb <- matrix(NA, p, p)
  }
  if (!exists("phi")) 
    phi <- NA
  if (!exists("b")) 
    b <- rep(NA, p)
  if (!exists("R")) 
    R <- matrix(NA, n, n)
  lin <- c(X %*% b)
  mu <- c(1/(1 + exp(-lin)))
  resid <- c(y - mu)
  b <- as.vector(b)
  names(b) <- colnames(X)
  if (is.null(repval)) {
    colnames(R) <- rownames(R) <- NULL
  }
  else {
    rep_unique <- unique(data.frame(repseq = repseq, repval = repval))
    rep_unique <- rep_unique[order(rep_unique$repseq), ]
    colnames(R) <- rownames(R) <- rep_unique$repval
  }
  structure(class = "geessbin", list(call = Call, coefficients = b, 
                                     linear.predictors = lin, fitted.values = mu, residuals = resid, 
                                     scale = phi, covb = covb, wcorr = R, iterations = nitr, 
                                     beta.method = beta.method, SE.method = SE.method, K = K, 
                                     max.ni = n, corstr = corstr, convergence = conv, conf.level = conf.level, 
                                     model.matrix = X, data = data))
}

require(geessbin)
environment(geessbin_adjusted) <- asNamespace('geessbin')



lachin_constancy_test <- function(
    data,
    group_col,
    time_cols,
    alpha = 0.05
) {
  
  K <- length(time_cols)
  
  if (K < 2L)
    stop("At least two visits are required.")
  
  if (!all(c(group_col, time_cols) %in% names(data)))
    stop("Requested columns are missing.")
  
  group <- data[[group_col]]
  
  if (anyNA(group) || !all(group %in% c(0, 1)))
    stop("Group must contain only 0 and 1.")
  
  if (!all(vapply(data[time_cols], is.numeric, logical(1))))
    stop("Visit outcomes must be numeric.")
  
  Y <- as.matrix(data[time_cols])
  
  if (any(!is.finite(Y)))
    stop("Complete, finite outcomes are required.")
  
  Y0 <- Y[group == 0, , drop = FALSE]
  Y1 <- Y[group == 1, , drop = FALSE]
  
  n0 <- nrow(Y0)
  n1 <- nrow(Y1)
  N <- n0 + n1
  
  if (min(n0, n1) < 2L)
    stop("At least two subjects per group are required.")
  
  contribution <- function(own, other) {
    
    own_ge <- rowSums(
      outer(own, own, FUN = function(x, y) y >= x)
    )
    
    other_ge <- rowSums(
      outer(own, other, FUN = function(x, y) y >= x)
    )
    
    mu <- other_ge / N
    
    own_le <- outer(
      own, own,
      FUN = function(x, y) y <= x
    )
    
    eta <- drop(own_le %*% (mu / own_ge))
    
    mu - eta
  }
  
  H0 <- matrix(NA_real_, n0, K)
  H1 <- matrix(NA_real_, n1, K)
  theta <- numeric(K)
  
  for (k in seq_len(K)) {
    
    theta[k] <- mean(outer(
      Y1[, k],
      Y0[, k],
      FUN = function(treated, control) sign(treated - control)
    ))
    
    H0[, k] <- contribution(Y0[, k], Y1[, k])
    H1[, k] <- contribution(Y1[, k], Y0[, k])
  }
  
  sigma0 <- crossprod(H0) / n0
  sigma1 <- crossprod(H1) / n1
  
  V_theta <- N^2 * (n0 * sigma0 + n1 * sigma1) /
    (n0^2 * n1^2)
  
  V_theta <- (V_theta + t(V_theta)) / 2
  
  names(theta) <- time_cols
  dimnames(V_theta) <- list(time_cols, time_cols)
  
  L <- matrix(0, nrow = K - 1L, ncol = K)
  
  for (k in seq_len(K - 1L)) {
    L[k, k] <- 1
    L[k, k + 1L] <- -1
  }
  
  delta <- drop(L %*% theta)
  V_delta <- L %*% V_theta %*% t(L)
  V_delta <- (V_delta + t(V_delta)) / 2
  
  test <- tryCatch({
    
    eigenvalues <- eigen(
      V_delta,
      symmetric = TRUE,
      only.values = TRUE
    )$values
    
    tolerance <- 1e-10 * max(abs(eigenvalues))
    
    if (any(!is.finite(eigenvalues)) ||
        min(eigenvalues) <= tolerance) {
      stop("Interaction covariance is singular or not positive definite.")
    }
    
    R <- chol(V_delta)
    standardized <- forwardsolve(t(R), delta)
    statistic <- sum(standardized^2)
    
    data.frame(
      procedure = "Lachin_Homogeneity",
      statistic = statistic,
      df = K - 1L,
      p_value = pchisq(
        statistic,
        df = K - 1L,
        lower.tail = FALSE
      ),
      status = "ok",
      error = NA_character_
    )
    
  }, error = function(e) {
    
    data.frame(
      procedure = "Lachin_Homogeneity",
      statistic = NA_real_,
      df = K - 1L,
      p_value = NA_real_,
      status = "failed",
      error = conditionMessage(e)
    )
  })
  
  test$reject <- test$p_value < alpha
  
  list(
    theta = theta,
    PI = (theta + 1) / 2,
    vcov_theta = V_theta,
    contrasts = L,
    contrast_estimates = delta,
    vcov_contrasts = V_delta,
    global = test
  )
}



simulate_PO_PIM <- function(
    n_per_group = 30,
    n_visits = 6,
    cutpoints = c(-1.5, -0.5, 0.5, 1.5),
    treatment_PI = 0.65,
    temporal_PI = 0.60,
    time_shift_grid = seq(0.05, 2, length.out = 100),
    seed = NULL,
    tolerance = 1e-7
) {
  if (!requireNamespace("lpSolve", quietly = TRUE))
    stop("Install lpSolve first.")
  
  stopifnot(
    n_per_group >= 1,
    n_visits >= 2,
    n_visits == as.integer(n_visits),
    length(cutpoints) >= 1,
    all(is.finite(cutpoints)),
    all(diff(cutpoints) > 0),
    treatment_PI > 0, treatment_PI < 1,
    temporal_PI > 0, temporal_PI < 1,
    length(time_shift_grid) > 0,
    all(is.finite(time_shift_grid))
  )
  
  if (!is.null(seed)) set.seed(seed)
  
  visits <- seq_len(n_visits)
  time <- visits - 1
  K <- length(cutpoints) + 1L
  
  po_probs <- function(eta) {
    diff(c(0, plogis(cutpoints - eta), 1))
  }
  
  PI <- function(p0, p1) {
    below <- c(0, head(cumsum(p0), -1))
    sum(p1 * (below + 0.5 * p0))
  }
  
  calibrate_delta <- function(eta0) {
    p0 <- po_probs(eta0)
    
    if (treatment_PI <= 0.5 * p0[1] ||
        treatment_PI >= 1 - 0.5 * p0[K])
      return(NA_real_)
    
    f <- function(delta) {
      PI(p0, po_probs(eta0 + delta)) - treatment_PI
    }
    
    bound <- 1
    while (f(-bound) > 0 || f(bound) < 0) {
      bound <- 2 * bound
      if (bound > 1e6) return(NA_real_)
    }
    
    uniroot(f, c(-bound, bound), tol = 1e-12)$root
  }
  
  trajectory_grid <- rep(list(seq_len(K)), n_visits)
  names(trajectory_grid) <- paste0("visit", visits)
  
  trajectories <- as.matrix(do.call(
    expand.grid,
    c(trajectory_grid, list(
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    ))
  ))
  M <- nrow(trajectories)
  
  pairs <- t(combn(visits, 2))
  betaT <- qlogis(temporal_PI)
  
  temporal_targets <- plogis(
    betaT * (pairs[, 2] - pairs[, 1])
  )
  
  marginal_rows <- do.call(rbind, lapply(visits, function(t) {
    do.call(rbind, lapply(seq_len(K - 1L), function(k) {
      as.numeric(trajectories[, t] == k)
    }))
  }))
  
  temporal_rows <- t(vapply(seq_len(nrow(pairs)), function(j) {
    earlier <- trajectories[, pairs[j, 1]]
    later <- trajectories[, pairs[j, 2]]
    
    as.numeric(later > earlier) +
      0.5 * as.numeric(later == earlier)
  }, numeric(M)))
  
  Aeq <- rbind(rep(1, M), marginal_rows, temporal_rows)
  
  constraint_matrix <- cbind(Aeq, rowSums(Aeq))
  
  solve_joint <- function(margins) {
    rhs <- c(
      1,
      as.vector(margins[seq_len(K - 1L), , drop = FALSE]),
      temporal_targets
    )
    
    fit <- lpSolve::lp(
      direction = "max",
      objective.in = c(rep(0, M), 1),
      const.mat = constraint_matrix,
      const.dir = rep("=", nrow(Aeq)),
      const.rhs = rhs
    )
    
    if (fit$status != 0) return(NULL)
    
    z <- fit$solution[M + 1L]
    probabilities <- pmax(fit$solution[seq_len(M)] + z, 0)
    probabilities <- probabilities / sum(probabilities)
    
    if (max(abs(drop(Aeq %*% probabilities) - rhs)) > tolerance)
      return(NULL)
    
    probabilities
  }
  
  chosen <- NULL
  
  for (time_shift in time_shift_grid) {
    eta0 <- time_shift * time
    delta <- vapply(eta0, calibrate_delta, numeric(1))
    
    if (anyNA(delta)) next
    
    margins0 <- vapply(eta0, po_probs, numeric(K))
    margins1 <- vapply(eta0 + delta, po_probs, numeric(K))
    
    joint0 <- solve_joint(margins0)
    if (is.null(joint0)) next
    
    joint1 <- solve_joint(margins1)
    if (is.null(joint1)) next
    
    chosen <- list(
      time_shift = time_shift,
      delta = delta,
      margins0 = margins0,
      margins1 = margins1,
      joint0 = joint0,
      joint1 = joint1
    )
    break
  }
  
  if (is.null(chosen)) {
    stop(paste(
      "No feasible joint distribution found on this grid.",
      "Change the grid, cutpoints, or target PIs.",
      "This is not proof of infeasibility for every PO construction."
    ))
  }
  
  sample_trajectories <- function(probabilities) {
    index <- sample.int(
      M, n_per_group,
      replace = TRUE,
      prob = probabilities
    )
    trajectories[index, , drop = FALSE]
  }
  
  Y <- rbind(
    sample_trajectories(chosen$joint0),
    sample_trajectories(chosen$joint1)
  )
  
  treatment <- rep(0:1, each = n_per_group)
  
  dat <- data.frame(
    id = rep(seq_len(nrow(Y)), each = n_visits),
    treatment = rep(treatment, each = n_visits),
    visit = rep(visits, times = nrow(Y)),
    outcome = as.vector(t(Y))
  )
  
  treatment_check <- data.frame(
    visit = visits,
    target = treatment_PI,
    achieved = vapply(visits, function(t) {
      PI(chosen$margins0[, t], chosen$margins1[, t])
    }, numeric(1))
  )
  
  temporal_check <- data.frame(
    earlier_visit = pairs[, 1],
    later_visit = pairs[, 2],
    target = temporal_targets,
    control = drop(temporal_rows %*% chosen$joint0),
    treatment = drop(temporal_rows %*% chosen$joint1)
  )
  
  errors <- c(
    treatment_check$achieved - treatment_check$target,
    temporal_check$control - temporal_check$target,
    temporal_check$treatment - temporal_check$target
  )
  
  if (max(abs(errors)) > tolerance)
    stop("Population PI verification failed.")
  
  list(
    data = dat,
    truth = list(
      beta0 = 0,
      betaAt = rep(qlogis(treatment_PI), n_visits),
      betaT0 = betaT,
      betaT1 = betaT
    ),
    treatment_check = treatment_check,
    temporal_check = temporal_check,
    PO_parameters = data.frame(
      visit = visits,
      control_location = chosen$time_shift * time,
      treatment_shift = chosen$delta
    ),
    trajectories = trajectories,
    joint_probabilities = data.frame(
      control = chosen$joint0,
      treatment = chosen$joint1
    )
  )
}



sandwich.estimator<-function(U, U.diff, 
                             g1, g2, 
                             shared.factor=1, switched.factor=1,
                             self.factor=1)
{
  
  
  if(any(fullyequal <- g1==g2 ))
  {
    U<-U[!fullyequal,,drop=FALSE]
    g1<-g1[!fullyequal]
    g2<-g2[!fullyequal]
  }
  
  usum1.tmp <- rowsum(U,g1,reorder=FALSE)
  usum2.tmp <- rowsum(U,g2,reorder=FALSE)
  
  ng <- length(union(g1,g2))
  
  usum1  <- matrix(nrow = ng, ncol = ncol(usum1.tmp),0)
  usum2  <- matrix(nrow = ng, ncol = ncol(usum2.tmp),0)
  usum1[unique(g1),] <- usum1.tmp
  usum2[unique(g2),] <- usum2.tmp
  
  utushared <- crossprod(usum1) + crossprod(usum2) 
  utuswitched <- crossprod(usum1,usum2) + crossprod(usum2,usum1)
  uDiag<-crossprod(U) #Is counted twice as shared.factor, but needs to be counted as self.factor
  
  
  utu<-shared.factor*utushared  + 
    (switched.factor)*utuswitched +
    (self.factor-2*shared.factor)*(uDiag)
  
  
  mx<-ng+1
  
  uids<-g1*mx+g2
  invuids<-g2*mx+g1
  invrowperrow<-match(uids, invuids)
  rowsWithInv<-(!is.na(invrowperrow)) 
  if(any(rowsWithInv))
  {
    rowsWithInv<-which(rowsWithInv)
    tmp<-sapply(rowsWithInv, function(ri){
      res<-U[ri,] %*% t(U[invrowperrow[ri],]) 
      return(res)
    })
    if(is.null(dim(tmp)))
    {
      if(length(rowsWithInv)==1)
      {
        tmp<-matrix(tmp, ncol=1)
      }
      else
      {
        tmp<-matrix(tmp, nrow=1)
      }
    }
    
    uijji<-matrix(rowSums(tmp), ncol=ncol(usum1.tmp))
    
    utu<-utu-(2 *  switched.factor + self.factor)*uijji
  }
  
  
  
  individuals_var2 = g2
  individuals_var1 = g1
  
  if(is.null(U.diff)) return (utu)
  
  U.diff.inv<-solve(U.diff)
  
  return(U.diff.inv%*%utu%*%U.diff.inv)
}


fit_lspim_pgee_fw <- function(dat_gee, stop_rule = c("relative_step", "geessbin_score"),
                              sandwich = c("auto", "general"),
                              beta.method = c("PGEE", "GEE")) {
  beta.method <- match.arg(beta.method)
  stop_rule <- match.arg(stop_rule)
  sandwich <- match.arg(sandwich)
  max_iter <- 50L
  design_cols <- setdiff(names(dat_gee), c("y", "C1", "C2", "C3"))
  X <- as.matrix(dat_gee[, design_cols, drop = FALSE])
  storage.mode(X) <- "double"
  y <- dat_gee$y
  N <- nrow(X)
  p <- ncol(X)
  if (!is.numeric(y) || anyNA(y) || !all(y %in% c(0, 0.5, 1))) {
    stop("LSPIM: pseudo-scores must be numeric and take values in {0, 0.5, 1}.")
  }
  zero_cols <- design_cols[colSums(X != 0) == 0L]
  if (length(zero_cols) > 0L) {
    stop(
      "LSPIM: design column(s) ", paste(zero_cols, collapse = ", "),
      " are all zero (no comparable pairs)."
    )
  }
  if (N <= p) {
    stop("LSPIM: needs more pairs (", N, ") than parameters (", p, ").")
  }

  at_beta <- function(beta) {
    mu <- stats::plogis(drop(X %*% beta))
    w <- mu * (1 - mu)
    R_F <- tryCatch(chol(crossprod(X * sqrt(w))), error = function(e) NULL)
    if (is.null(R_F)) {
      return(list(mu = mu, w = w, R_inv = NULL))
    }
    R_inv <- backsolve(R_F, diag(p))
    h <- w * rowSums((X %*% R_inv)^2)
    list(mu = mu, w = w, R_inv = R_inv, h = h)
  }
  stop_if_singular <- function(s) {
    if (is.null(s$R_inv)) {
      stop("LSPIM: information matrix is numerically singular at the current coefficients.")
    }
  }
  score_step <- function(s, phi) {
    U <- drop(crossprod(X, y - s$mu + (if (beta.method == "PGEE") phi * s$h * (0.5 - s$mu) else 0))) / phi
    step <- phi * drop(s$R_inv %*% crossprod(s$R_inv, U))
    list(U = U, step = step)
  }
  is_stopped <- function(us, beta) {
    if (stop_rule == "geessbin_score") {
      max(abs(us$U)) <= 1e-5
    } else {
      max(abs(us$step) / (abs(beta) + 0.1)) <= 1e-8
    }
  }

  if (beta.method == "PGEE") {
  beta <- numeric(p)
  for (it in seq_len(max_iter)) {
    s <- at_beta(beta)
    if (is.null(s$R_inv)) break
    us <- score_step(s, phi = 1)
    if (is_stopped(us, beta)) break
    beta <- beta + us$step
  }

  } else {
    beta <- stats::glm.fit(X, y, family = stats::binomial(link = "logit"))$coefficients
    if (any(!is.finite(beta))) stop("GEE initial coefficients are non-finite.")
  }

  converged <- FALSE
  reason <- "maximum number of iterations reached"
  iterations <- 0L
  phi <- NA_real_
  for (it in seq_len(max_iter)) {
    s <- at_beta(beta)
    if (min(s$mu) < 1e-4 || max(s$mu) > 0.9999) {
      reason <- "fitted probabilities numerically 0 or 1 occurred"
      break
    }
    stop_if_singular(s)
    phi <- sum((y - s$mu)^2 / s$w) / (N - p)
    if (!is.finite(phi) || phi <= 0) {
      stop("LSPIM: Pearson scale parameter is zero; the pseudo-scores are fitted exactly (e.g. all pairs tied).")
    }
    us <- score_step(s, phi)
    iterations <- it
    if (is_stopped(us, beta)) {
      converged <- TRUE
      break
    }
    beta <- beta + us$step
  }
  if (!converged) {
    warning("LSPIM PGEE did not converge: ", reason, ".")
  }

  s <- at_beta(beta)
  stop_if_singular(s)
  e <- y - s$mu
  Xe <- X * e
  sandwich_path <- if (sandwich == "auto" && all(rowSums(X != 0) == 1L)) "diagonal" else "general"
  if (sandwich_path == "general") {
    F_inv <- tcrossprod(s$R_inv)
    XX <- X[, rep(seq_len(p), times = p), drop = FALSE] * X[, rep(seq_len(p), each = p), drop = FALSE]
    WXX <- XX * s$w
    K_map <- t(kronecker(t(s$R_inv), t(s$R_inv)))
    phi_half <- function(k) 1 / (sqrt(1 - k) * (1 + sqrt(1 - k)))
  } else {
    XXw <- X^2 * s$w
    F_diag <- colSums(XXw)
  }
  fw_covb_general <- function(clustering) {
    cl <- dat_gee[[clustering]]
    grp <- match(cl, unique(cl))
    F_cl <- rowsum(WXX, grp, reorder = FALSE)
    g_cl <- rowsum(Xe, grp, reorder = FALSE)
    K_cl <- F_cl %*% K_map
    w_ratio <- vapply(split(s$w, grp), function(wi) max(wi) / min(wi), numeric(1))
    meat <- matrix(0, p, p)
    for (i in seq_len(nrow(F_cl))) {
      ee <- eigen(matrix(K_cl[i, ], p, p), symmetric = TRUE)
      kappa <- pmax(ee$values, 0)
      if (kappa[1L] >= 1 - 1e-6 * max(1, w_ratio[[i]])) {
        stop(
          "LSPIM: FW correction undefined, a cluster has leverage 1 for some parameter ",
          "(clustering ", clustering, ")."
        )
      }
      F_i <- matrix(F_cl[i, ], p, p)
      g_i <- g_cl[i, ]
      M <- F_i %*% s$R_inv %*% ee$vectors
      q <- drop(crossprod(ee$vectors, crossprod(s$R_inv, g_i)))
      a_i <- g_i + drop(M %*% (phi_half(kappa) * q))
      b_i <- g_i + drop(M %*% (q / (1 - kappa)))
      meat <- meat + (tcrossprod(a_i) + tcrossprod(b_i)) / 2
    }
    covb <- F_inv %*% meat %*% F_inv
    dimnames(covb) <- list(design_cols, design_cols)
    covb
  }
  fw_covb_diagonal <- function(clustering) {
    cl <- dat_gee[[clustering]]
    grp <- match(cl, unique(cl))
    F_cl <- rowsum(XXw, grp, reorder = FALSE)
    g_cl <- rowsum(Xe, grp, reorder = FALSE)
    kappa <- sweep(F_cl, 2, F_diag, "/")
    o <- order(grp, s$w)
    g_o <- grp[o]
    w_min <- s$w[o][!duplicated(g_o)]
    w_max <- s$w[o][!duplicated(g_o, fromLast = TRUE)]
    kappa_max <- kappa[cbind(seq_len(nrow(kappa)), max.col(kappa, ties.method = "first"))]
    if (any(kappa_max >= 1 - 1e-6 * pmax(1, w_max / w_min))) {
      stop(
        "LSPIM: FW correction undefined, a cluster has leverage 1 for some parameter ",
        "(clustering ", clustering, ")."
      )
    }
    A <- g_cl / sqrt(1 - kappa)
    B <- g_cl / (1 - kappa)
    covb <- (crossprod(A) + crossprod(B)) / 2 / tcrossprod(F_diag)
    dimnames(covb) <- list(design_cols, design_cols)
    covb
  }
  fw_covb <- if (sandwich_path == "diagonal") fw_covb_diagonal else fw_covb_general
  fw_error <- NULL
  covb <- tryCatch(list(C1 = fw_covb("C1"), C2 = fw_covb("C2"), C3 = fw_covb("C3")),
    error=function(e) {fw_error<<-conditionMessage(e)
      setNames(rep(list(matrix(NA_real_,p,p)),3),c("C1","C2","C3"))})

  Ai <- solve(crossprod(X * sqrt(s$w)))
  sa_covb <- function(clustering) {
    g <- rowsum(Xe, match(dat_gee[[clustering]],unique(dat_gee[[clustering]])), reorder=FALSE)
    V <- Ai %*% crossprod(g) %*% Ai
    dimnames(V) <- list(design_cols,design_cols)
    V
  }
  sa_components <- lapply(c("C1","C2","C3"),sa_covb)
  names(sa_components) <- c("C1","C2","C3")
  names(beta) <- design_cols
  list(
    FW_error = fw_error,
    V_SA = sa_components$C1 + sa_components$C2 - sa_components$C3,
    covb_SA = sa_components,
    beta = beta,
    beta.method = beta.method,
    covb = covb,
    V_raw = covb$C1 + covb$C2 - covb$C3,
    phi = phi,
    iterations = iterations,
    converged = converged,
    convergence_reason = if (converged) NA_character_ else reason,
    sandwich_path = sandwich_path
  )
}



fit_fast_checked <- function(dat_GEE, method, validate = FALSE) {
  started <- proc.time()[[3L]]
  fast <- fit_lspim_pgee_fw(dat_GEE, stop_rule = "geessbin_score",
                           sandwich = "auto", beta.method = method)
  fast_seconds <- proc.time()[[3L]] - started
  if (!isTRUE(fast$converged)) stop(method, " failed: ", fast$convergence_reason)
  if (!all(is.finite(fast$beta)) || !all(is.finite(fast$V_SA)) || (is.null(fast$FW_error) && !all(is.finite(fast$V_raw)))) {
    stop(method, " returned non-finite coefficients or covariance.")
  }
  diagnostic <- data.frame(method = method, sandwich_path = fast$sandwich_path,
    fast_seconds = fast_seconds, reference_seconds = NA_real_,
    validation = "not_requested", max_beta_difference = NA_real_,
    max_component_cov_difference = NA_real_, max_combined_cov_difference = NA_real_)
  if (validate && is.null(fast$FW_error)) {
    started <- proc.time()[[3L]]
    refs <- lapply(c("C1", "C2", "C3"), function(cl) {
      z <- dat_GEE[order(dat_GEE[[cl]]), , drop = FALSE]
      z$cluster_id <- z[[cl]]
      formula <- stats::reformulate(setdiff(names(dat_GEE), c("y", "C1", "C2", "C3")),
                                    response = "y", intercept = FALSE)
      geessbin_adjusted(formula, data = z, id = cluster_id,
        corstr = "independence", beta.method = method, SE.method = "FW")
    })
    diagnostic$reference_seconds <- proc.time()[[3L]] - started
    if (!all(vapply(refs, function(x) identical(x$convergence, "converged"), logical(1)))) {
      stop("FAST_VALIDATION: reference ", method, " did not converge; inspect before continuing.")
    }
    close <- function(x, y) {
      all(is.finite(x)) && all(is.finite(y)) &&
        all(abs(as.numeric(x) - as.numeric(y)) <= 1e-6 + 1e-4 * abs(as.numeric(y)))
    }
    B <- lapply(refs, stats::coef)
    Vs <- lapply(refs, function(x) x$covb)
    combined <- Vs[[1L]] + Vs[[2L]] - Vs[[3L]]
    diagnostic$max_beta_difference <- max(vapply(B, function(b) max(abs(fast$beta - b)), numeric(1)))
    diagnostic$max_component_cov_difference <- max(vapply(seq_len(3L), function(j) {
      max(abs(fast$covb[[j]] - Vs[[j]]))
    }, numeric(1)))
    diagnostic$max_combined_cov_difference <- max(abs(fast$V_raw - combined))
    passed <- all(vapply(B, function(b) close(fast$beta, b), logical(1))) &&
      all(vapply(seq_len(3L), function(j) close(fast$covb[[j]], Vs[[j]]), logical(1))) &&
      close(fast$V_raw, combined)
    if (!passed) stop("FAST_VALIDATION: ", method,
      " disagrees with geessbin; beta difference = ", diagnostic$max_beta_difference,
      "; component covariance difference = ", diagnostic$max_component_cov_difference,
      "; combined covariance difference = ", diagnostic$max_combined_cov_difference)
    diagnostic$validation <- "passed"
  }
  list(fit = fast, diagnostic = diagnostic)
}

# ---- Configuration and population ------------------------------------------------
revision_config <- function() {
  cfg <- list(
    generator=toupper(getOption("lspim.generator","PO")),
    n_visits=getOption("lspim.n_visits",4L),
    sample_sizes=getOption("lspim.sample_sizes",c(16L,20L,24L,30L,40L,60L)),
    iterations=getOption("lspim.nr_of_iters",10000L),
    workers=getOption("lspim.workers",4L),
    batch_size=getOption("lspim.batch_size",20L),
    seed=getOption("lspim.seed",1L),
    alpha=.05,
    common_null=isTRUE(getOption("lspim.benchmark_common_null",FALSE)),
    treatment_PI=getOption("lspim.treatment_PI",.65),
    temporal_PI=getOption("lspim.temporal_PI",.60),
    cutpoints=getOption("lspim.cutpoints",c(-3,-1,1,3)),
    time_grid=getOption("lspim.time_shift_grid",unique(c(.35,seq(.05,1,by=.01)))),
    RI=list(intercept=0,time=sqrt(2)*.1,treatment=sqrt(2)*.1,
            interaction=0,residual_sd=1,random_intercept_sd=1.5),
    validate=getOption("lspim.validate",TRUE),
    maxpts=getOption("lspim.maxpts",100000L),
    abseps=getOption("lspim.abseps",1e-5),
    resume=getOption("lspim.resume",TRUE),
    output_root=getOption("lspim.output_dir","LSPIM_revision_variance_results"))
  cfg$RI <- modifyList(cfg$RI,getOption("lspim.RI",list()))
  # Common-null option allows a genuine Type I comparison with nparLD:
  # identical group distributions, while retaining the temporal trend.
  if(cfg$common_null) {cfg$treatment_PI<-.5;cfg$RI$treatment<-0}
  cfg$n_control <- getOption("lspim.n_control",floor(cfg$sample_sizes/2))
  if(length(cfg$n_control)==1L) cfg$n_control<-rep(cfg$n_control,length(cfg$sample_sizes))
  integerish<-function(x) is.numeric(x)&&all(is.finite(x))&&all(x==as.integer(x))
  stopifnot(cfg$generator %in% c("PO","RI"),integerish(cfg$n_visits),
    length(cfg$n_visits)==1L,cfg$n_visits>=2L,
    integerish(cfg$sample_sizes),!anyDuplicated(cfg$sample_sizes),
    length(cfg$n_control)==length(cfg$sample_sizes),integerish(cfg$n_control),
    all(cfg$n_control>=2),all(cfg$sample_sizes-cfg$n_control>=2),
    integerish(cfg$iterations),cfg$iterations>=2,integerish(cfg$workers),cfg$workers>=1,
    integerish(cfg$batch_size),cfg$batch_size>=1,integerish(cfg$seed),cfg$seed>=0,
    cfg$seed+cfg$iterations+100000L<.Machine$integer.max,
    cfg$maxpts>0,cfg$abseps>0,
    cfg$RI$interaction==0,cfg$RI$residual_sd>0,cfg$RI$random_intercept_sd>=0)
  cfg
}

prepare_population <- function(cfg,outdir) {
  K<-cfg$n_visits
  if(cfg$generator=="PO") {
    spec<-list(K=K,cutpoints=cfg$cutpoints,treatment_PI=cfg$treatment_PI,
      temporal_PI=cfg$temporal_PI,time_grid=cfg$time_grid,
      generator=paste(deparse(simulate_PO_PIM),collapse="\n"),
      lpSolve=as.character(utils::packageVersion("lpSolve")))
    cachepath<-file.path(outdir,"population_template.rds")
    cached<-if(file.exists(cachepath))readRDS(cachepath) else NULL
    if(!is.null(cached)&&identical(cached$spec,spec)) {
      pop<-cached$population
      message("Reusing verified PO population template")
    } else {
      message("Calibrating PO joint distribution once")
      pop<-simulate_PO_PIM(n_per_group=1,n_visits=K,cutpoints=cfg$cutpoints,
        treatment_PI=cfg$treatment_PI,temporal_PI=cfg$temporal_PI,
        time_shift_grid=cfg$time_grid,seed=123L)
      saveRDS(list(spec=spec,population=pop),cachepath)
    }
    stopifnot(ncol(pop$trajectories)==K,
      max(abs(pop$treatment_check$achieved-cfg$treatment_PI))<1e-7,
      max(abs(pop$temporal_check$control-pop$temporal_check$target))<1e-7,
      max(abs(pop$temporal_check$treatment-pop$temporal_check$target))<1e-7)
    pop$truth<-c(pop$truth$betaT1,pop$truth$betaT0,pop$truth$betaAt)
    write.csv(pop$treatment_check,file.path(outdir,"population_treatment_PI.csv"),row.names=FALSE)
    write.csv(pop$temporal_check,file.path(outdir,"population_temporal_PI.csv"),row.names=FALSE)
    return(pop)
  }
  ri<-cfg$RI
  gaps<-seq_len(K-1L);weights<-K-gaps
  # Gaussian within-subject comparisons have a probit PI. This root is the
  # population pseudo-true coefficient for our working logit time model.
  bt<-uniroot(function(b)sum(weights*gaps*(pnorm(ri$time*gaps/
      (sqrt(2)*ri$residual_sd))-plogis(b*gaps))),c(-50,50))$root
  pa<-pnorm(ri$treatment/sqrt(2*(ri$residual_sd^2+ri$random_intercept_sd^2)))
  pop<-list(truth=c(bt,bt,rep(qlogis(pa),K)))
  write.csv(data.frame(visit=seq_len(K),treatment_PI=pa),
    file.path(outdir,"population_treatment_PI.csv"),row.names=FALSE)
  write.csv(data.frame(gap=gaps,temporal_PI=pnorm(ri$time*gaps/(sqrt(2)*ri$residual_sd)),
    working_logit_PI=plogis(bt*gaps)),file.path(outdir,"population_temporal_PI.csv"),row.names=FALSE)
  pop
}

revision_generate <- function(N,n0,cfg,pop,run) {
  set.seed(as.integer(cfg$seed+run-1L))
  K<-cfg$n_visits;group<-c(rep(0,n0),rep(1,N-n0))
  if(cfg$generator=="PO") {
    tr<-pop$trajectories
    i0<-sample.int(nrow(tr),n0,TRUE,pop$joint_probabilities$control)
    i1<-sample.int(nrow(tr),N-n0,TRUE,pop$joint_probabilities$treatment)
    Y<-rbind(tr[i0,,drop=FALSE],tr[i1,,drop=FALSE])
  } else {
    ri<-cfg$RI
    # Preserve the random-number generation order in the prior RI program.
    random_effects<-mvtnorm::rmvnorm(N,c(0,0),diag(c(.8^2,ri$random_intercept_sd^2)))
    errors<-matrix(rnorm(N*K,sd=ri$residual_sd),N,K,byrow=TRUE)
    Y<-matrix(ri$intercept+ri$time*rep(seq_len(K),N)+
      ri$treatment*rep(group,each=K),N,K,byrow=TRUE)+errors+random_effects[,2L]
  }
  list(Y=Y,group=group)
}

# ---- Pairwise estimating equations and covariance --------------------------------
revision_pairs <- function(Y,group) {
  N<-nrow(Y);K<-ncol(Y);p<-K+2L
  between<-expand.grid(a=which(group==0),b=which(group==1))
  np<-nrow(between);visits<-t(combn(seq_len(K),2));nv<-nrow(visits)
  a<-c(rep(between$a,K),rep(seq_len(N),each=nv))
  b<-c(rep(between$b,K),rep(seq_len(N),each=nv))
  s<-c(rep(seq_len(K),each=np),rep(visits[,1],N))
  t<-c(rep(seq_len(K),each=np),rep(visits[,2],N))
  X<-matrix(0,length(a),p)
  ib<-seq_len(np*K);iw<-which(a==b)
  X[cbind(ib,2L+t[ib])]<-1
  X[cbind(iw,ifelse(group[a[iw]]==1,1L,2L))]<-t[iw]-s[iw]
  colnames(X)<-paste0("x",seq_len(p))
  y1<-Y[cbind(a,s)];y2<-Y[cbind(b,t)]
  y<-as.numeric(y2>y1)+.5*as.numeric(y2==y1)
  dat<-data.frame(y=y,X,C1=a,C2=b,C3=paste(a,b,sep="_"))
  list(X=X,y=y,a=a,b=b,s=s,t=t,
    obs1=(a-1L)*K+s,obs2=(b-1L)*K+t,dat=dat,N=N,K=K)
}

# Empirical score covariance for the union of endpoint subjects, no FW.
# Includes cross-role overlaps. Subject self-pairs enter a subject sum once;
# between-subject dyad sums are subtracted once to correct double counting.
revision_overlap_meat <- function(G,a,b,N) {
  S<-matrix(0,N,ncol(G));A<-rowsum(G,a,reorder=FALSE)
  S[as.integer(rownames(A)),]<-A
  different<-a!=b
  if(any(different)) {
    BB<-rowsum(G[different,,drop=FALSE],b[different],reorder=FALSE)
    ids<-as.integer(rownames(BB));S[ids,]<-S[ids,,drop=FALSE]+BB
    key<-paste(pmin(a[different],b[different]),pmax(a[different],b[different]),sep="_")
    D<-rowsum(G[different,,drop=FALSE],key,reorder=FALSE)
    out<-crossprod(S)-crossprod(D)
  } else out<-crossprod(S)
  (out+t(out))/2
}

revision_fit_models <- function(pair,cfg,pop,validate=FALSE) {
  X<-pair$X;y<-pair$y
  # Original PIM and clustered PIM have identical working-independence scores;
  # only their covariance estimates differ. Solve once without namespace edits.
  unpen<-tryCatch({
    fit<-glm.fit(X,y,family=quasibinomial("logit"),
      control=glm.control(epsilon=1e-10,maxit=100))
    if(!isTRUE(fit$converged)||any(!is.finite(fit$coefficients))) stop("Unpenalized PIM fit failed")
    b<-fit$coefficients;mu<-plogis(drop(X%*%b))
    if(min(mu)<1e-4||max(mu)>.9999) stop("Unpenalized fit at numerical boundary")
    A<-crossprod(X*sqrt(mu*(1-mu)));Ai<-solve(A);G<-X*as.numeric(y-mu)
    Vpim<-sandwich.estimator(G,A,pair$obs1,pair$obs2)
    Vadj<-Ai%*%revision_overlap_meat(G,pair$a,pair$b,pair$N)%*%Ai
    list(b=b,Vpim=Vpim,Vadj=Vadj)
  },error=function(e)e)
  if(inherits(unpen,"error")) {
    models<-list(PIM=list(error=conditionMessage(unpen)),PIM_adj=list(error=conditionMessage(unpen)))
  } else {
    b<-unpen$b;Vpim<-unpen$Vpim
    models<-list(PIM=list(b=b,V=Vpim),PIM_adj=list(b=b,V=unpen$Vadj))
  }
  diagnostics<-list()
  for(method in c("GEE","PGEE")) {
    f<-tryCatch(fit_fast_checked(pair$dat,method,validate=validate),error=function(e)e)
    if(inherits(f,"error")) {
      if(startsWith(conditionMessage(f),"FAST_VALIDATION:")) stop(f)
      models[[method]]<-models[[paste0(method,"_SA")]]<-list(error=conditionMessage(f))
    } else {
      models[[method]]<-if(is.null(f$fit$FW_error))list(b=f$fit$beta,V=f$fit$V_raw) else
        list(error=f$fit$FW_error)
      models[[paste0(method,"_SA")]]<-list(b=f$fit$beta,V=f$fit$V_SA)
      if(validate) {
        refs<-lapply(c("C1","C2","C3"),function(cl) {
          z<-pair$dat[order(pair$dat[[cl]]),,drop=FALSE];z$cluster_id<-z[[cl]]
          geessbin_adjusted(stats::reformulate(colnames(X),response="y",intercept=FALSE),
            data=z,id=cluster_id,corstr="independence",beta.method=method,SE.method="SA")
        })
        # Native validation of each ordinary sandwich component.
        for(ii in seq_along(refs)) {
          vv<-refs[[ii]]$covb
          if(max(abs(vv-f$fit$covb_SA[[ii]]))>1e-6)
            stop("FAST_VALIDATION: SA covariance disagrees with geessbin")
        }
      }
      diagnostics[[method]]<-f$diagnostic
    }
  }
  if(validate && !inherits(unpen,"error")) {
    suppressPackageStartupMessages(require("pim",character.only=TRUE,quietly=TRUE))
    # Compare the direct working-independence representation to pim::pim.
    N<-pair$N;K<-pair$K
    # Build groups from the between-pair endpoint roles.
    subject_group<-integer(N);subject_group[unique(pair$b[pair$a!=pair$b])]<-1L
    design<-data.frame(id=rep(seq_len(N),each=K),time=rep(seq_len(K),N),
      group=rep(subject_group,each=K),Y=as.vector(t(attr(pair,"Y"))))
    terms<-c("I((R(time)-L(time))*R(group)*L(group))",
      "I((R(time)-L(time))*(1-R(group))*(1-L(group)))",
      vapply(seq_len(K),function(tt)sprintf(
        "I((R(group)-L(group))*(R(time)==%d)*(L(time)==%d))",tt,tt),character(1)))
    formula<-as.formula(paste("Y ~",paste(terms,collapse=" + ")))
    # Namespace loading supports pim's formula specials without library(pim).
    mod<-pim::pim(formula,data=design,
      compare=data.frame(Var1=pair$obs1,Var2=pair$obs2),link="logit",start=pop$truth)
    B<-as.numeric(coef(mod));V<-as.matrix(vcov(mod))
    XX<-as.matrix(model.matrix(mod))
    if(!identical(dim(XX),dim(X))||max(abs(XX-X))>1e-10||
       max(abs(B-b))>1e-4||max(abs(V-Vpim))>1e-5+1e-3*max(abs(V))) {
      stop("PIM_VALIDATION: direct PIM coefficients/design/covariance disagree with pim::pim")
    }
    if(!is.null(models$GEE$b)&&max(abs(models$GEE$b-b))>1e-4)
      stop("PIM_VALIDATION: unpenalized GEE and PIM scores disagree")
    diagnostics[["PIM"]]<-data.frame(method="PIM",validation="passed",
      max_beta_difference=max(abs(B-b)),max_component_cov_difference=NA_real_,
      max_combined_cov_difference=max(abs(V-Vpim)))
  }
  if(validate && !is.null(models$GEE_SA$V) && !is.null(models$PIM_adj$V) &&
      max(abs(models$GEE_SA$V-models$PIM_adj$V))>1e-6)
    stop("FAST_VALIDATION: three-fit SA and subject-overlap covariance disagree")
  list(models=models,diagnostics=dplyr::bind_rows(diagnostics))
}

# ---- Contrasts and Wald-type tests ------------------------------------------------
revision_contrasts <- function(K) {
  meanL<-cbind(matrix(0,K,2),diag(K)-matrix(1/K,K,K))
  vp<-combn(seq_len(K),2);pairL<-matrix(0,ncol(vp),K+2L)
  for(j in seq_len(ncol(vp))) {pairL[j,2L+vp[1,j]]<-1;pairL[j,2L+vp[2,j]]<- -1}
  rownames(meanL)<-paste0("Visit ",seq_len(K)," - coefficient mean")
  rownames(pairL)<-paste0("Visit ",vp[1,]," - Visit ",vp[2,])
  # Full-rank global basis. The maximum families retain ALL redundant rows.
  globalL<-cbind(matrix(0,K-1L,2),cbind(diag(K-1L),-1))
  list(treatment=list(Global=globalL,Holm=meanL,Single_step=meanL,
                      Tukey=pairL,Combined=rbind(meanL,pairL)),
       time=list(Global=matrix(c(1,-1,rep(0,K)),1),
                 Holm=matrix(c(1,-1,rep(0,K)),1),
                 Single_step=matrix(c(1,-1,rep(0,K)),1)))
}

revision_max_p <- function(z,R,df,cfg,seed) {
  m<-length(z);mx<-max(abs(z))
  if(m==1L)return(list(p=if(df==0)2*pnorm(-mx) else 2*pt(-mx,df),
    integration_error=0,integration_message="",warning=""))
  if(min(eigen(R,symmetric=TRUE,only.values=TRUE)$values)< -1e-8)
    stop("Indefinite contrast correlation; no covariance repair applied")
  old<-get(".Random.seed",envir=.GlobalEnv)
  on.exit(assign(".Random.seed",old,envir=.GlobalEnv),add=TRUE)
  set.seed(seed);warnings<-character()
  val<-withCallingHandlers({
    alg<-mvtnorm::GenzBretz(maxpts=cfg$maxpts,abseps=cfg$abseps,releps=0)
    if(df==0)mvtnorm::pmvnorm(lower=rep(-mx,m),upper=rep(mx,m),corr=R,algorithm=alg) else
      mvtnorm::pmvt(lower=rep(-mx,m),upper=rep(mx,m),df=df,corr=R,algorithm=alg)
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  err<-attr(val,"error");if(is.null(err))err<-NA_real_
  msg<-paste(attr(val,"msg"),collapse="; ")
  if(is.finite(err)&&err>cfg$abseps)warnings<-c(warnings,"Integration error exceeds abseps")
  if(nzchar(msg)&&msg!="Normal Completion")warnings<-c(warnings,msg)
  p<-1-as.numeric(val)
  if(length(p)!=1||!is.finite(p)||p< -1e-10||p>1+1e-10)stop("Invalid integrated p-value")
  list(p=min(1,max(0,p)),integration_error=err,integration_message=msg,
       warning=paste(unique(warnings),collapse="; "))
}

revision_test <- function(model,L,procedure,reference,N,cfg,seed) {
  tryCatch({
    if(!is.null(model$error))stop(model$error)
    b<-as.numeric(model$b);V<-(model$V+t(model$V))/2
    stopifnot(length(b)==ncol(L),all(is.finite(b)),all(is.finite(V)))
    delta<-drop(L%*%b);S<-L%*%V%*%t(L);S<-(S+t(S))/2
    if(any(diag(S)<=0)||any(!is.finite(S)))stop("Invalid contrast covariance")
    df<-if(reference=="Asymptotic")0 else N-1L
    z<-delta/sqrt(diag(S));ierr<-NA_real_;imsg<-warn<-""
    if(procedure=="Global") {
      e<-eigen(S,symmetric=TRUE,only.values=TRUE)$values
      if(min(e)<=1e-10*max(abs(e)))stop("Global contrast covariance not positive definite")
      Q<-sum(forwardsolve(t(chol(S)),delta)^2);r<-nrow(L)
      p<-if(df==0)pchisq(Q,r,lower.tail=FALSE) else pf(Q/r,r,df,lower.tail=FALSE)
      statistic<-if(df==0)Q else Q/r
    } else if(procedure=="Holm") {
      raw<-if(df==0)2*pnorm(-abs(z)) else 2*pt(-abs(z),df)
      p<-min(p.adjust(raw,"holm"));statistic<-max(abs(z))
    } else {
      ans<-revision_max_p(z,cov2cor(S),df,cfg,seed)
      p<-ans$p;ierr<-ans$integration_error;imsg<-ans$integration_message;warn<-ans$warning
      statistic<-max(abs(z))
    }
    data.frame(statistic=statistic,p_value=p,reject=p<cfg$alpha,
      df=if(df==0)Inf else df,status=if(nzchar(warn))"warning" else "ok",
      error=NA_character_,warning=warn,integration_error=ierr,integration_message=imsg)
  },error=function(e)data.frame(statistic=NA_real_,p_value=NA_real_,reject=NA,
    df=if(reference=="Asymptotic")Inf else N-1L,status="failed",error=conditionMessage(e),
    warning="",integration_error=NA_real_,integration_message=""))
}

# nparLD uses subjects as repeated-measure units, not as an extra model factor.
revision_nparld <- function(dat,cfg) {
  N<-nrow(dat$Y);K<-ncol(dat$Y);ww<-character()
  fit<-tryCatch(withCallingHandlers({
    if("f1.ld.f1" %in% getNamespaceExports("nparLD")) {
      invisible(capture.output(z<-nparLD::f1.ld.f1(y=as.vector(t(dat$Y)),
        time=rep(seq_len(K),N),group=rep(dat$group,each=K),
        subject=rep(seq_len(N),each=K),time.name="Visit",group.name="Treatment",
        time.order=seq_len(K),group.order=c(0,1),description=FALSE,
        plot.RTE=FALSE,order.warning=FALSE)))
    } else {
      long<-data.frame(y=as.vector(t(dat$Y)),Visit=factor(rep(seq_len(K),N)),
        Treatment=factor(rep(dat$group,each=K)),Subject=rep(seq_len(N),each=K))
      z<-nparLD::nparLD(y~Treatment*Visit,data=long,subject="Subject",
        hypothesis="H0p",effect="unweighted",cell.weights="subjects",perm.test=FALSE)
      z$Wald.test<-z$WTS;z$ANOVA.test<-z$ATS
    }
    z
  },warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)e)
  dplyr::bind_rows(lapply(c("Wald.test","ANOVA.test"),function(component) {
    tryCatch({
      if(inherits(fit,"error"))stop(fit)
      tab<-fit[[component]];ii<-which(grepl(":",rownames(tab),fixed=TRUE))
      if(length(ii)!=1L)stop("Cannot uniquely identify nparLD interaction row")
      stat<-as.numeric(tab[ii,"Statistic"]);df<-as.numeric(tab[ii,"df"])
      pv<-as.numeric(tab[ii,"p-value"])
      if(!is.finite(stat)||!is.finite(pv)||pv<0||pv>1)stop("Invalid nparLD interaction result")
      data.frame(statistic=stat,p_value=pv,reject=pv<cfg$alpha,df=df,
        status=if(length(ww))"warning" else "ok",error=NA_character_,
        warning=paste(unique(ww),collapse="; "),integration_error=NA_real_,integration_message="")
    },error=function(e)data.frame(statistic=NA_real_,p_value=NA_real_,reject=NA,df=NA_real_,
      status="failed",error=conditionMessage(e),warning=paste(unique(ww),collapse="; "),
      integration_error=NA_real_,integration_message=""))
  }))
}

# Classical nparLD effects use H = pooled marginal distribution with sample weights.
# Test the population rank-effect interaction BEFORE calling a rate 'Type I error'.
revision_nparld_population <- function(cfg,pop) {
  K<-cfg$n_visits
  dplyr::bind_rows(lapply(seq_along(cfg$sample_sizes),function(i) {
    N<-cfg$sample_sizes[i];n0<-cfg$n_control[i]
    legacy<-"f1.ld.f1" %in% getNamespaceExports("nparLD")
    weights<-if(legacy)rep(c(n0/N,(N-n0)/N),each=K)/K else rep(1/(2*K),2*K)
    if(cfg$generator=="PO") {
      cats<-sort(unique(as.vector(pop$trajectories)))
      margins<-do.call(cbind,lapply(c("control","treatment"),function(g)
        vapply(seq_len(K),function(t)vapply(cats,function(y)
          sum(pop$joint_probabilities[[g]][pop$trajectories[,t]==y]),numeric(1)),numeric(length(cats)))))
      H<-drop(margins%*%weights)
      midH<-cumsum(H)-H/2
      effects<-drop(crossprod(margins,midH))
    } else {
      ri<-cfg$RI
      mu<-rep(ri$intercept+ri$time*seq_len(K),2)+rep(c(0,ri$treatment),each=K)
      sd_diff<-sqrt(2*(ri$residual_sd^2+ri$random_intercept_sd^2))
      effects<-vapply(mu,function(m)sum(weights*pnorm((m-mu)/sd_diff)),numeric(1))
    }
    delta<-effects[K+seq_len(K)]-effects[seq_len(K)]
    interaction<-delta-mean(delta)
    data.frame(N=N,n_control=n0,nparLD_version=as.character(utils::packageVersion("nparLD")),
      effect_definition=if(legacy)"Legacy ordinary ranks: sample-weighted RTE" else "H0p: unweighted RTE",
      visit=seq_len(K),RTE_control=effects[seq_len(K)],
      RTE_treated=effects[K+seq_len(K)],RTE_difference=delta,
      centered_RTE_difference=interaction,max_abs_interaction=max(abs(interaction)),
      null_true=max(abs(interaction))<1e-8)
  }))
}

revision_benchmark_plot <- function(summary,cfg,uncertainty=c("MC","Null_band")) {
  uncertainty<-match.arg(uncertainty)
  z<-subset(summary,model %in% c("Lachin","nparLD"))
  z$procedure<-factor(z$procedure,levels=c("Lachin","nparLD_WTS","nparLD_ATS"),
    labels=c("Lachin: PI homogeneity","nparLD: interaction WTS","nparLD: interaction ATS"))
  line<-z[duplicated(z$procedure)|duplicated(z$procedure,fromLast=TRUE),,drop=FALSE]
  band<-revision_null_band(z,cfg$alpha)
  ggplot2::ggplot(z,ggplot2::aes(N,rejection_rate,group=procedure))+
    (if(uncertainty=="Null_band")ggplot2::geom_rect(data=band,inherit.aes=FALSE,
      ggplot2::aes(xmin=xmin,xmax=xmax,ymin=band_lower,ymax=band_upper),fill="grey90",colour=NA))+
    ggplot2::geom_hline(yintercept=cfg$alpha,linetype="dashed",colour="grey45")+
    ggplot2::geom_line(data=line,na.rm=TRUE)+
    (if(uncertainty=="MC")ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),width=.4,na.rm=TRUE))+
    ggplot2::geom_point(na.rm=TRUE)+ggplot2::facet_wrap(~procedure,nrow=1)+
    ggplot2::scale_x_continuous(breaks=sort(unique(z$N)))+
    ggplot2::scale_y_continuous(limits=c(0,NA),labels=function(x)paste0(100*x,"%"))+
    ggplot2::labs(title=paste(cfg$generator,"- benchmark rejection rates"),
      x="Total number of subjects",y="Empirical rejection rate",
      caption=paste("Different null hypotheses: nparLD pooled-rank interaction versus Lachin direct PI constancy.",
        "Inspect nparLD_population_null_check.csv; nparLD rejection is Type I error only if null_true=TRUE.\n",
        "Subjects identify repeated-measure clusters.\n",revision_uncertainty_caption(uncertainty)))+
    ggplot2::theme_bw(base_size=10)+ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),
      plot.caption=ggplot2::element_text(size=7,hjust=0),axis.text.x=ggplot2::element_text(angle=45,hjust=1))
}

# ---- One replicate: failures remain in every planned test denominator --------------
revision_replicate <- function(job,cfg,pop) {
  N<-job$N;n0<-job$n0;run<-job$run;K<-cfg$n_visits
  dat<-revision_generate(N,n0,cfg,pop,run)
  pair<-revision_pairs(dat$Y,dat$group);attr(pair,"Y")<-dat$Y
  fitted<-tryCatch(revision_fit_models(pair,cfg,pop,validate=cfg$validate&&run==1L),error=function(e)e)
  if(inherits(fitted,"error")&&grepl("^(FAST_VALIDATION|PIM_VALIDATION):",conditionMessage(fitted)))stop(fitted)
  models<-if(inherits(fitted,"error"))setNames(rep(list(list(error=conditionMessage(fitted))),6),
    c("PIM","PIM_adj","GEE","PGEE","GEE_SA","PGEE_SA")) else fitted$models
  contrasts<-revision_contrasts(K);rows<-list();j<-0L
  for(model in names(models))for(hypothesis in names(contrasts)) {
    for(procedure in names(contrasts[[hypothesis]]))for(reference in c("Asymptotic","Finite")) {
      j<-j+1L
      ans<-revision_test(models[[model]],contrasts[[hypothesis]][[procedure]],
        procedure,reference,N,cfg,seed=as.integer(100000L+cfg$seed+run))
      rows[[j]]<-cbind(data.frame(generator=cfg$generator,N=N,n_control=n0,
        n_treated=N-n0,run=run,model=model,hypothesis=hypothesis,
        procedure=procedure,reference=reference),ans)
    }
  }
  # Same direct PI-homogeneity benchmark used in the earlier scripts.
  benchmark<-tryCatch({
    wide<-data.frame(group=dat$group,dat$Y);names(wide)[-1]<-paste0("visit",seq_len(K))
    z<-lachin_constancy_test(wide,"group",paste0("visit",seq_len(K)),cfg$alpha)$global
    data.frame(statistic=z$statistic,p_value=z$p_value,reject=z$reject,df=z$df,
      status=z$status,error=z$error,warning="",integration_error=NA_real_,integration_message="")
  },error=function(e)data.frame(statistic=NA_real_,p_value=NA_real_,reject=NA,df=K-1L,
    status="failed",error=conditionMessage(e),warning="",integration_error=NA_real_,integration_message=""))
  rows[[j+1L]]<-cbind(data.frame(generator=cfg$generator,N=N,n_control=n0,n_treated=N-n0,
    run=run,model="Lachin",hypothesis="treatment",procedure="Lachin",reference="Asymptotic"),benchmark)
  np<-revision_nparld(dat,cfg)
  for(ii in seq_len(nrow(np))) {
    rows[[length(rows)+1L]]<-cbind(data.frame(generator=cfg$generator,N=N,n_control=n0,
      n_treated=N-n0,run=run,model="nparLD",hypothesis="interaction",
      procedure=c("nparLD_WTS","nparLD_ATS")[ii],reference="Asymptotic"),np[ii,,drop=FALSE])
  }
  diagnostic<-if(inherits(fitted,"error"))data.frame() else fitted$diagnostics
  if(nrow(diagnostic)){diagnostic$N<-N;diagnostic$run<-run}
  list(tests=dplyr::bind_rows(rows),diagnostics=diagnostic,
    variance_records=revision_variance_records(models,K,N,run,cfg,pop$truth))
}

revision_job <- function(job,cfg,pop) {
  lapply(job$runs,function(i)revision_replicate(list(N=job$N,n0=job$n0,run=i),cfg,pop))
}

# ---- Summaries: every denominator is the actual retained run count -----------------
revision_summarise <- function(runs,alpha=.05) {
  keys<-c("generator","N","n_control","n_treated","model","hypothesis","procedure","reference")
  if(anyDuplicated(runs[c(keys,"run")]))stop("Duplicate test records: refusing to average duplicates")
  z<-qnorm(.975)
  dplyr::as_tibble(runs) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::summarise(n_total=dplyr::n(),
      n_valid=sum(is.finite(p_value)&!is.na(reject)),
      n_failed=sum(!is.finite(p_value)|is.na(reject)),
      n_warning=sum(status=="warning"),
      n_rejected=sum(reject,na.rm=TRUE),.groups="drop") |>
    dplyr::mutate(failure_rate=n_failed/n_total,
      rejection_rate=n_rejected/dplyr::na_if(n_valid,0L),
      MCSE=sqrt(rejection_rate*(1-rejection_rate)/dplyr::na_if(n_valid,0L)),
      center=(rejection_rate+z^2/(2*n_valid))/(1+z^2/n_valid),
      half=z*sqrt(rejection_rate*(1-rejection_rate)/n_valid+z^2/(4*n_valid^2))/(1+z^2/n_valid),
      lower=pmax(0,center-half),upper=pmin(1,center+half)) |>
    dplyr::select(-center,-half)
}

# Exact pointwise null reference ranges for a nominal rejection probability alpha.
# A single grey band is the outer envelope over methods shown in each panel/N.
# It is not a simultaneous band or a confidence interval for alpha itself.
revision_null_band <- function(dat,alpha=.05) {
  z<-dat[is.finite(dat$n_valid)&dat$n_valid>0,,drop=FALSE]
  if(!nrow(z))return(data.frame(N=numeric(),procedure=factor(levels=levels(dat$procedure)),
    band_lower=numeric(),band_upper=numeric(),xmin=numeric(),xmax=numeric()))
  z$lo<-qbinom(.025,z$n_valid,alpha)/z$n_valid
  z$hi<-qbinom(.975,z$n_valid,alpha)/z$n_valid
  z<-z |> dplyr::group_by(procedure,N) |>
    dplyr::summarise(band_lower=min(lo),band_upper=max(hi),.groups="drop")
  xs<-sort(unique(dat$N));h<-if(length(xs)>1)min(diff(xs))/2 else .5
  edges<-if(length(xs)>1)c(xs[1]-h,(head(xs,-1)+tail(xs,-1))/2,tail(xs,1)+h) else c(xs-h,xs+h)
  z$xmin<-edges[match(z$N,xs)];z$xmax<-edges[match(z$N,xs)+1L]
  z
}
revision_uncertainty_caption <- function(uncertainty) {
  if(uncertainty=="MC")"Bars: pointwise 95% Wilson Monte Carlo confidence intervals using each estimate's valid runs."
  else paste0("Grey: envelope of pointwise central 95% binomial reference ranges under a true 5% rejection probability,\n",
    "computed from the displayed methods' actual retained counts in each panel/N. Not a simultaneous band; no MC bars.")
}

revision_retained_tables <- function(runs,summary) {
  if(anyDuplicated(runs[c("generator","N","model","hypothesis","procedure","reference","run")]))
    stop("Duplicate simulation test records")
  completed<-runs |> dplyr::distinct(N,run) |>
    dplyr::count(N,name="Completed") |> dplyr::arrange(N)
  count_range<-function(x) {
    if(!length(x))return("-")
    r<-range(x);if(r[1]==r[2])format(r[1],scientific=FALSE,trim=TRUE) else
      paste(format(r,scientific=FALSE,trim=TRUE),collapse="-")
  }
  z<-summary |> dplyr::filter((model %in% c("PIM","PIM_adj") & reference=="Asymptotic") |
    (model %in% c("GEE_SA","PGEE_SA","GEE","PGEE") & reference=="Finite"))
  main<-as.data.frame(completed)
  for(id in names(revision_method_labels())) {
    main[[paste0(unname(revision_method_labels()[id])," used")]]<-vapply(main$N,function(nn)
      count_range(z$n_valid[z$N==nn & z$model==id]),character(1))
  }
  benchmarks<-as.data.frame(completed)
  for(proc in c("Lachin","nparLD_WTS","nparLD_ATS")) {
    label<-c(Lachin="Lachin used",nparLD_WTS="nparLD WTS used",nparLD_ATS="nparLD ATS used")[[proc]]
    benchmarks[[label]]<-vapply(benchmarks$N,function(nn) {
      a<-summary$n_valid[summary$N==nn & summary$procedure==proc];
      if(length(a))count_range(a) else "-"
    },character(1))
  }
  detail<-summary |> dplyr::select(N,model,hypothesis,procedure,reference,n_total,n_valid)
  list(main=main,benchmarks=benchmarks,detail=detail)
}
revision_save_retained_tables <- function(runs,summary,outdir) {
  tab<-revision_retained_tables(runs,summary)
  write.csv(tab$main,file.path(outdir,"retained_runs_main.csv"),row.names=FALSE)
  write.csv(tab$benchmarks,file.path(outdir,"retained_runs_benchmarks.csv"),row.names=FALSE)
  write.csv(tab$detail,file.path(outdir,"retained_runs_by_test.csv"),row.names=FALSE)
  html_table<-function(x) {
    esc<-function(x)gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",as.character(x),fixed=TRUE),fixed=TRUE),fixed=TRUE)
    paste0("<table><thead><tr>",paste0("<th>",esc(names(x)),"</th>",collapse=""),
      "</tr></thead><tbody>",paste(apply(x,1,function(row)
        paste0("<tr>",paste0("<td>",esc(row),"</td>",collapse=""),"</tr>")),collapse=""),"</tbody></table>")
  }
  writeLines(paste0("<!doctype html><html lang='en'><meta charset='utf-8'><title>Completed and used simulation runs</title>",
    "<style>body{font:15px Arial,sans-serif;margin:32px;color:#111}table{border-collapse:collapse;margin:16px 0 28px;width:100%}",
    "th,td{padding:10px;text-align:right;border-bottom:1px solid #ccc}th{background:#eee}th:first-child,td:first-child{text-align:left}",
    "p{max-width:1000px;line-height:1.5}@media print{body{margin:10px;font-size:11px}}</style>",
    "<h1>Completed and used simulation runs</h1><p>Completed = distinct simulated datasets returned, including those with unsuccessful tests. ",
    "Used = valid tests contributing to rejection-rate estimates. A range indicates differing counts across hypotheses/contrast procedures; ",
    "it is not a confidence interval. Main-table references match the main figures.</p>",
    "<h2>Six inference methods</h2>",html_table(tab$main),"<h2>Benchmarks</h2>",html_table(tab$benchmarks),
    "<p>Exact counts for each hypothesis, procedure and reference are available in retained_runs_by_test.csv. ",
    "Variance diagnostics have their own matched-replicate counts in contrast_variance_summary.csv.</p></html>"),
    file.path(outdir,"retained_runs.html"))
  tab
}

# Replot saved results without rerunning simulation or changing checkpoint settings.
revision_refresh_outputs <- function(results_file,output_dir=NULL) {
  x<-readRDS(results_file)
  if(is.null(output_dir))output_dir<-dirname(results_file)
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  x$plots<-revision_save_plots(x$summary,x$config,output_dir)
  x$retained_runs<-revision_save_retained_tables(x$test_runs,x$summary,output_dir)
  if(!is.null(x$variance_summary))x$variance_plots<-revision_save_variance_plots(x$variance_summary,x$config,output_dir)
  message("Updated figures and retained-run tables: ",normalizePath(output_dir))
  invisible(x)
}

# Public labels are separate from internal IDs, preserving stored test identifiers.
revision_method_labels <- function() c(PIM="PIM",PIM_adj="Adjusted PIM",
  GEE_SA="GEE",PGEE_SA="PGEE",GEE="GEE + FW",PGEE="LSPIM (PGEE + FW)")
revision_method_shapes <- function() c(PIM=1,PIM_adj=2,GEE_SA=0,PGEE_SA=5,GEE=16,PGEE=17)
revision_method_lines <- function() c(PIM="dotted",PIM_adj="dotdash",GEE_SA="longdash",
  PGEE_SA="twodash",GEE="solid",PGEE="dashed")
revision_method_scales <- function() list(
  ggplot2::scale_shape_manual(values=revision_method_shapes(),labels=revision_method_labels()),
  ggplot2::scale_linetype_manual(values=revision_method_lines(),labels=revision_method_labels()))
revision_plot_theme <- function() ggplot2::theme_bw(base_size=10)+
  ggplot2::theme(legend.position="bottom",panel.grid.minor=ggplot2::element_blank(),
    axis.text.x=ggplot2::element_text(angle=45,hjust=1),
    plot.caption=ggplot2::element_text(size=8,hjust=0),
    strip.text=ggplot2::element_text(size=9),legend.text=ggplot2::element_text(size=9))

revision_ingredient_plot <- function(summary,cfg,hypothesis,uncertainty="MC") {
  revision_plot(summary,cfg,hypothesis,references="Ingredients",uncertainty=uncertainty)
}

revision_plot <- function(summary,cfg,hypothesis="treatment",references="Main",uncertainty=c("MC","Null_band")) {
  uncertainty<-match.arg(uncertainty)
  models<-names(revision_method_labels())
  dat<-summary |> dplyr::filter(.data$hypothesis==.env$hypothesis,.data$model %in% models)
  if(references=="Main") {
    dat<-dat |> dplyr::filter((.data$model %in% c("PIM","PIM_adj") & .data$reference=="Asymptotic") |
      (!.data$model %in% c("PIM","PIM_adj") & .data$reference=="Finite"))
  } else if(references=="Ingredients") {
    dat<-dat |> dplyr::filter(.data$model %in% c("GEE_SA","PGEE_SA","GEE","PGEE"),.data$reference=="Finite")
  } else dat<-dat |> dplyr::filter(.data$reference==references)
  if(!nrow(dat))return(NULL)
  dat$model<-factor(dat$model,levels=models)
  labs_proc<-c(Global="Global Wald",Holm="Visit versus mean - Holm",
    Single_step="Visit versus mean - single-step",Tukey="All visit pairs - single-step",
    Combined="Combined contrasts - single-step")
  if(hypothesis=="time") {
    # For one scalar contrast, Global, Holm and single-step give the SAME p-value.
    # Plot it once, retaining all three calculations in the result tables.
    dat<-dat[dat$procedure=="Single_step",,drop=FALSE]
    labs_proc["Single_step"]<-"Temporal-effect difference"
  }
  dat$procedure<-factor(dat$procedure,levels=names(labs_proc))
  grouping<-dat[c("model","procedure")]
  line_dat<-dat[duplicated(grouping)|duplicated(grouping,fromLast=TRUE),,drop=FALSE]
  caption<-switch(references,
    Main="PIM/Adjusted PIM: asymptotic normal/chi-square. GEE/PGEE, with or without FW: finite t/F, df=N-1.",
    Ingredients="GEE/PGEE, with or without FW: identical finite t/F references, df=N-1.",
    Finite="All six methods: finite t/F references, df=N-1.",
    Asymptotic="All six methods: asymptotic normal/chi-square references.")
  caption<-paste0(caption,"\n",revision_uncertainty_caption(uncertainty),
    if(references!="Ingredients")" Adjusted PIM and GEE have equivalent estimates/covariances in this design." else "")
  pd<-if(uncertainty=="MC")ggplot2::position_dodge(width=.7) else ggplot2::position_identity()
  band<-revision_null_band(dat,cfg$alpha)
  ggplot2::ggplot(dat,ggplot2::aes(N,rejection_rate,shape=model,linetype=model,group=model))+
    (if(uncertainty=="Null_band")ggplot2::geom_rect(data=band,inherit.aes=FALSE,
      ggplot2::aes(xmin=xmin,xmax=xmax,ymin=band_lower,ymax=band_upper),fill="grey90",colour=NA))+
    ggplot2::geom_hline(yintercept=cfg$alpha,linetype="dashed",colour="grey45",linewidth=.4)+
    ggplot2::geom_line(data=line_dat,position=pd,linewidth=.45,na.rm=TRUE)+
    (if(uncertainty=="MC")ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),position=pd,width=.25,linewidth=.35,na.rm=TRUE))+
    ggplot2::geom_point(position=pd,size=2,na.rm=TRUE)+
    ggplot2::facet_wrap(~procedure,ncol=3,labeller=ggplot2::as_labeller(labs_proc),drop=TRUE)+
    revision_method_scales()+
    ggplot2::scale_x_continuous(breaks=sort(unique(dat$N)))+
    ggplot2::scale_y_continuous(limits=c(0,NA),labels=function(x)paste0(format(100*x,trim=TRUE),"%"))+
    ggplot2::labs(title=paste(if(cfg$generator=="PO")"Ordinal PO" else "Gaussian random intercept",
      if(hypothesis=="treatment")"- treatment-PI constancy" else "- equal temporal effects"),
      x="Total number of subjects",y="Empirical Type I error",shape="Method",linetype="Method",caption=caption)+
    revision_plot_theme()+ggplot2::guides(shape=ggplot2::guide_legend(nrow=2),linetype=ggplot2::guide_legend(nrow=2))
}

# A single set of contrast estimates serves Holm and all single-step procedures.
# Combined adds no new rows: it is the union of visit-mean and pairwise rows.
revision_variance_records <- function(models,K,N,run,cfg,truth) {
  cs<-revision_contrasts(K)
  Ls<-list(Visit_mean=cs$treatment$Single_step,All_pairs=cs$treatment$Tukey,
    Temporal_difference=cs$time$Single_step)
  rownames(Ls$Temporal_difference)<-"Temporal coefficient: treated - control"
  dplyr::bind_rows(lapply(names(models),function(method) {
    fit<-models[[method]]
    dplyr::bind_rows(lapply(names(Ls),function(family) {
      L<-Ls[[family]];q<-nrow(L)
      ans<-tryCatch({
        if(!is.null(fit$error))stop(fit$error)
        est<-drop(L%*%fit$b);v<-rowSums((L%*%fit$V)*L)
        valid<-is.finite(est)&is.finite(v)&v>0
        list(est=est,v=v,valid=valid)
      },error=function(e)list(est=rep(NA_real_,q),v=rep(NA_real_,q),valid=rep(FALSE,q)))
      data.frame(generator=cfg$generator,N=N,model=method,family=family,
        contrast=rownames(L),run=run,truth=drop(L%*%truth),
        estimate=ans$est,estimated_variance=ans$v,valid=ans$valid)
    }))
  }))
}
revision_variance_keys <- function() c("generator","N","model","family","contrast","truth")

# Batch sufficient statistics avoid retaining millions of contrast records.
# M2 is the sum of squared deviations about the batch mean (stable, not raw squares).
revision_variance_moments <- function(records) {
  if(anyDuplicated(records[c("generator","N","model","family","contrast","run")]))
    stop("Duplicate contrast records within variance batch")
  records |> dplyr::group_by(dplyr::across(dplyr::all_of(revision_variance_keys()))) |>
    dplyr::summarise(n_total=dplyr::n(),n_valid=sum(valid),
      mean_estimate=if(any(valid))mean(estimate[valid]) else NA_real_,
      M2=if(any(valid))sum((estimate[valid]-mean(estimate[valid]))^2) else 0,
      sum_estimated_variance=sum(estimated_variance[valid]),.groups="drop")
}
revision_variance_merge <- function(moments) {
  moments |> dplyr::group_by(dplyr::across(dplyr::all_of(revision_variance_keys()))) |>
    dplyr::group_modify(function(.x,.y) {
      n<-sum(.x$n_valid);ok<-.x$n_valid>0
      mu<-if(n)sum(.x$n_valid[ok]*.x$mean_estimate[ok])/n else NA_real_
      data.frame(n_total=sum(.x$n_total),n_valid=n,mean_estimate=mu,
        M2=if(n)sum(.x$M2[ok]+.x$n_valid[ok]*(.x$mean_estimate[ok]-mu)^2) else 0,
        sum_estimated_variance=sum(.x$sum_estimated_variance))
    }) |> dplyr::ungroup()
}
revision_variance_summary <- function(moments) {
  revision_variance_merge(moments) |>
    dplyr::mutate(n_failed=n_total-n_valid,failure_rate=n_failed/n_total,
      empirical_variance=dplyr::if_else(n_valid>1,M2/(n_valid-1),NA_real_),
      average_estimated_variance=dplyr::if_else(n_valid>0,sum_estimated_variance/n_valid,NA_real_),
      variance_ratio=empirical_variance/average_estimated_variance,
      bias=mean_estimate-truth,method=unname(revision_method_labels()[model]),
      variance_scale="Linear contrasts of logit-PI coefficients") |>
    dplyr::select(-M2,-sum_estimated_variance)
}
revision_variance_plot <- function(summary,cfg,family,ingredients=FALSE) {
  dat<-summary[summary$family==family,,drop=FALSE]
  if(ingredients)dat<-dat[dat$model %in% c("GEE_SA","PGEE_SA","GEE","PGEE"),,drop=FALSE]
  dat$model<-factor(dat$model,levels=names(revision_method_labels()))
  dat$contrast<-factor(dat$contrast,levels=unique(dat$contrast))
  grp<-dat[c("model","contrast")]
  line<-dat[duplicated(grp)|duplicated(grp,fromLast=TRUE),,drop=FALSE]
  famlab<-c(Visit_mean="visit versus mean",All_pairs="all visit pairs",Temporal_difference="temporal-effect difference")
  ggplot2::ggplot(dat,ggplot2::aes(N,variance_ratio,shape=model,linetype=model,group=model))+
    ggplot2::geom_hline(yintercept=1,linetype="dashed",colour="grey45",linewidth=.4)+
    ggplot2::geom_line(data=line,linewidth=.45,na.rm=TRUE)+ggplot2::geom_point(size=2,na.rm=TRUE)+
    ggplot2::facet_wrap(~contrast,ncol=if(family=="Temporal_difference")1 else 2)+
    revision_method_scales()+ggplot2::scale_x_continuous(breaks=sort(unique(dat$N)))+
    ggplot2::scale_y_continuous(limits=c(0,NA))+
    ggplot2::labs(title=paste(cfg$generator,"- contrast variance:",famlab[[family]]),
      x="Total number of subjects",y="Empirical variance / average estimated variance",
      shape="Method",linetype="Method",
      caption=paste0("Linear contrasts on the logit-PI coefficient scale. Reference line = 1.\n",
        "Within each method/contrast, numerator and denominator use the same valid replicates; counts are in contrast_variance_summary.csv.\n",
        "Values above 1 indicate variance underestimation; below 1 indicate overestimation. Variance about the empirical mean, not mean squared error."))+
    revision_plot_theme()+ggplot2::guides(shape=ggplot2::guide_legend(nrow=2),linetype=ggplot2::guide_legend(nrow=2))
}
revision_save_variance_plots <- function(summary,cfg,outdir) {
  plots<-list()
  for(family in unique(summary$family))for(ingredients in c(FALSE,TRUE)) {
    nm<-paste0(family,if(ingredients)"_Ingredients" else "_All")
    p<-revision_variance_plot(summary,cfg,family,ingredients);plots[[nm]]<-p
    nfac<-length(unique(summary$contrast[summary$family==family]))
    h<-max(4.8,2.1*ceiling(nfac/2)+1.8)
    for(ext in c("pdf","png")) {
      args<-list(filename=file.path(outdir,paste0("variance_ratio_",nm,".",ext)),plot=p,width=11.5,height=h)
      if(ext=="pdf")args$device<-if(capabilities("cairo"))grDevices::cairo_pdf else "pdf" else args$dpi<-400
      do.call(ggplot2::ggsave,args)
    }
  }
  plots
}

revision_save_plots <- function(summary,cfg,outdir) {
  plots<-list()
  save_plot<-function(p,stem,height) {
    if(is.null(p))return(invisible(NULL))
    ggplot2::ggsave(file.path(outdir,paste0(stem,".pdf")),p,width=11.5,height=height,
      device=if(capabilities("cairo"))grDevices::cairo_pdf else "pdf")
    ggplot2::ggsave(file.path(outdir,paste0(stem,".png")),p,width=11.5,height=height,dpi=400)
  }
  for(hypothesis in c("treatment","time"))for(ref in c("Main","Asymptotic","Finite","Ingredients")) {
    nm<-paste(hypothesis,ref,sep="_")
    for(u in c("MC","Null_band")) {
      suffix<-if(u=="MC")"" else "_Null_band"
      p<-revision_plot(summary,cfg,hypothesis,ref,u);plots[[paste0(nm,suffix)]]<-p
      stem<-if(ref=="Ingredients")paste0("typeI_ingredients_",hypothesis,suffix) else paste0("typeI_",nm,suffix)
      save_plot(p,stem,if(hypothesis=="treatment")7.5 else 5)
    }
  }
  for(u in c("MC","Null_band")) {
    suffix<-if(u=="MC")"" else "_Null_band"
    p<-revision_benchmark_plot(summary,cfg,u);plots[[paste0("benchmarks",suffix)]]<-p
    save_plot(p,paste0("benchmark_rejection_rates",suffix),5.2)
  }
  fail<-summary |>
    dplyr::filter((model %in% c("PIM","PIM_adj")&reference=="Asymptotic")|
      (model %in% c("GEE_SA","PGEE_SA","GEE","PGEE")&reference=="Finite"))
  write.csv(fail,file.path(outdir,"main_comparison_summary.csv"),row.names=FALSE)
  plots
}

revision_write_notes <- function(cfg,outdir) {
  lines<-c("LSPIM revision: Type I error simulation",paste("Generator:",cfg$generator),
    paste("Visits:",cfg$n_visits),paste("Replicates per sample size:",cfg$iterations),
    "Plot methods: PIM; Adjusted PIM; GEE; PGEE; GEE + FW; LSPIM (PGEE + FW).",
    "LSPIM denotes the longitudinal small-sample PIM procedure; finite t/F reference is specified separately.",
    "Internal IDs retained: PIM, PIM_adj, GEE_SA, PGEE_SA, GEE, PGEE. Use method column for public labels.",
    "Type I panels: Global Wald; Visit versus mean - Holm; Visit versus mean - single-step; All visit pairs - single-step; Combined contrasts - single-step.",
    "For the temporal scalar contrast, Global/Holm/single-step are equivalent and are plotted only once.",
    "Variance ratios: empirical sample variance of contrast estimates / average estimated contrast variance.",
    "Both parts use the same finite-estimate, positive-finite-variance replicates within each method/contrast.",
    "No selection by rejection/p-value or whole-family covariance definiteness is applied for variance ratios.",
    "Empirical variance is centered about the Monte Carlo mean (not the null or true value); bias is reported separately.",
    "Variance ratios concern logit-PI coefficient contrasts, not PIs on their probability scale.",
    "Visit-mean and pairwise rows also constitute the Combined family: do not duplicate them by multiplicity procedure.",
    "Counts and ratios are in contrast_variance_summary.csv. Batched central moments are saved to checkpoints and final RDS.",
    "Original and adjusted PIM share coefficients; their covariance estimates differ.",
    "GEE/PGEE FW covariance = V_C1 + V_C2 - V_C3. No PSD repair or contrast deletion.",
    "Global: full-rank Wald test. Holm: visit-minus-mean elementary p-values, family p=min adjusted p.",
    "Single_step: maximum across visit-minus-mean contrasts. Tukey: maximum across all visit pairs.",
    "Combined: maximum across both families with a SINGLE joint correlation-based adjustment.",
    "Contrasts use logit PI coefficients; mean means coefficient mean, not arithmetic PI mean.",
    "Finite Global uses F(r,N-1) on Q/r; finite maximum tests use multivariate t(df=N-1).",
    "All models have both reference calibrations stored. Main plot uses PIM asymptotic and GEE/PGEE finite.",
    "Both hypotheses are true in the population. time tests equality between group temporal coefficients.",
    "PO: adjacent-gap temporal PI is fixed; all gaps follow the calibrated logit-linear target.",
    "RI: Gaussian time PIs follow a probit curve, so the working logit time model is approximate.",
    "Lachin: direct treatment-PI homogeneity benchmark retained from earlier supplied implementation; no FW.",
    "Lachin has one treatment panel; it is not repeated as a comparison inside unrelated contrast families.",
    "MC figures: pointwise 95% Wilson intervals using actual valid runs.",
    "Null_band figures: central exact binomial .025/.975 quantiles at p=.05 divided by actual valid counts.",
    "One grey envelope covers the method-specific pointwise ranges at each N/panel; it is not simultaneous.",
    "A null reference band shows expected Monte Carlo variation if rejection probability is .05; it is not a confidence interval for .05.",
    "Retained-run HTML/CSV tables show completed datasets and used tests. Ranges summarize differing counts across displayed tests.",
    "Use revision_refresh_outputs(results_file) to create updated tables/figures from saved results without rerunning simulations.",
    "Rates are conditional on a valid test. Failed results remain in n_total and are reported separately.",
    "Integration warnings are retained and reported; inspect integration_warnings.csv.",
    "Checkpoint resume requires identical settings, package versions and script checksum.",
    "Ingredient comparison: GEE_SA, PGEE_SA, GEE (FW), PGEE (FW); same finite t/F reference.",
    "SA retains the SAME three-clustering decomposition, with no small-sample correction.",
    "For GEE, the subject-adjusted PIM and three-fit SA covariance agree for this design.",
    "nparLD uses subject IDs as repeated-measure units; group and visit are factors.",
    "nparLD <=2.2: classical f1.ld.f1 ordinary-rank tests. Redesigned versions: nparLD formula, H0p, unweighted effects.",
    "For balanced complete designs weighted and unweighted reference distributions coincide; inferential implementations may differ.",
    "Set lspim.benchmark_common_null=TRUE for identical group distributions: a true interaction null for all benchmarks.",
    "This common-null option sets treatment PI=.5 for PO and treatment coefficient=0 for RI, retaining the time trend.",
    "nparLD version and effect definition are recorded in population checks and checkpoint signature.",
    "nparLD WTS and ATS are the treatment-by-visit interaction rows, with package reference distributions.",
    "nparLD interaction is a different null. See nparLD_population_null_check.csv before interpreting rejection rates.",
    "nparLD rates are labelled rejection rates; no extra FW correction or manual df change applied.",
    "No score tests, resampling tests, or Bonferroni combined test are run.")
  writeLines(lines,file.path(outdir,"analysis_notes.txt"))
}

# ---- Parallel driver, deterministic replicates, checkpointing ---------------------
run_revision_simulation <- function(cfg=revision_config(),script_path=.revision_script) {
  for(pkg in c("mvtnorm","dplyr","ggplot2","geessbin","nparLD")) {
    if(!requireNamespace(pkg,quietly=TRUE))stop("Install required package: ",pkg)
  }
  if(cfg$generator=="PO"&&!requireNamespace("lpSolve",quietly=TRUE))stop("Install lpSolve")
  if(cfg$validate&&!requireNamespace("pim",quietly=TRUE))stop("Install pim for implementation validation")
  if(is.null(script_path)||!file.exists(script_path))stop("Use source('LSPIM_revision_typeI.R')")
  options(lspim.maxpts=cfg$maxpts,lspim.abseps=cfg$abseps)
  outdir<-file.path(cfg$output_root,cfg$generator)
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  pop<-prepare_population(cfg,outdir)
  np_truth<-revision_nparld_population(cfg,pop)
  write.csv(np_truth,file.path(outdir,"nparLD_population_null_check.csv"),row.names=FALSE)
  if(any(!np_truth$null_true))message("nparLD interaction null is FALSE in this PI-null scenario: its rejection rates are not Type I error. See nparLD_population_null_check.csv")
  cfg_signature<-cfg;cfg_signature[c("workers","output_root","resume","batch_size")]<-NULL
  signature<-list(config=cfg_signature,script=unname(tools::md5sum(script_path)),
    versions=vapply(c("mvtnorm","geessbin","dplyr","nparLD"),function(pkg)as.character(utils::packageVersion(pkg)),character(1)))
  message("Running ",cfg$generator,": ",cfg$n_visits," visits; ",cfg$iterations," replicates per N")
  # Fail before launching workers if a reference implementation disagrees.
  if(cfg$validate) {
    message("Validating first dataset against pim and geessbin")
    check<-revision_replicate(list(N=cfg$sample_sizes[1],n0=cfg$n_control[1],run=1L),cfg,pop)
    if(all(check$tests$status[check$tests$model!="Lachin"]=="failed")) {
      print(unique(check$tests[,c("model","error")]))
      stop("Initial model fits all failed; see diagnostic errors above")
    }
  }
  cl<-if(cfg$workers>1L)parallel::makePSOCKcluster(cfg$workers) else NULL
  if(!is.null(cl)) {
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(path,maxpts,abseps) {
      Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
      options(lspim.revision.helpers_only=TRUE,lspim.maxpts=maxpts,lspim.abseps=abseps)
      source(path,local=.GlobalEnv);TRUE
    },script_path,cfg$maxpts,cfg$abseps)
  }
  blocks<-diagnostic_blocks<-variance_blocks<-list()
  for(ni in seq_along(cfg$sample_sizes)) {
    N<-cfg$sample_sizes[ni];n0<-cfg$n_control[ni]
    path<-file.path(outdir,paste0("completed_N",N,".rds"))
    if(file.exists(path)&&cfg$resume) {
      old<-readRDS(path)
      if(!identical(old$signature,signature))stop("Checkpoint settings differ: use a new lspim.output_dir. File: ",path)
      message("Resuming: N=",N," already completed")
      blocks[[ni]]<-old$tests;diagnostic_blocks[[ni]]<-old$diagnostics
      variance_blocks[[ni]]<-old$variance_moments;next
    }
    rows<-diagnostics<-vector("list",cfg$iterations)
    variance_batches<-list()
    started<-proc.time()[3]
    stride<-cfg$workers*cfg$batch_size
    for(first in seq.int(1L,cfg$iterations,by=stride)) {
      runs<-first:min(cfg$iterations,first+stride-1L)
      splitruns<-split(runs,ceiling(seq_along(runs)/cfg$batch_size))
      jobs<-lapply(splitruns,function(r)list(N=N,n0=n0,runs=r))
      ans<-if(is.null(cl))lapply(jobs,revision_job,cfg=cfg,pop=pop) else
        parallel::parLapplyLB(cl,jobs,revision_job,cfg=cfg,pop=pop)
      ans<-unlist(ans,recursive=FALSE)
      vr<-dplyr::bind_rows(lapply(ans,function(a)a$variance_records))
      variance_batches[[length(variance_batches)+1L]]<-revision_variance_moments(vr)
      for(i in seq_along(runs)){rows[[runs[i]]]<-ans[[i]]$tests;diagnostics[[runs[i]]]<-ans[[i]]$diagnostics}
      if(first==1||max(runs)==cfg$iterations||max(runs)%%100<stride)
        message("N=",N,": ",max(runs),"/",cfg$iterations," collected; ",round(proc.time()[3]-started,1)," s")
    }
    tests<-dplyr::bind_rows(rows)
    diag<-dplyr::bind_rows(diagnostics)
    expected<-(6L*(5L+3L)*2L+3L)*cfg$iterations
    stopifnot(nrow(tests)==expected)
    vm<-revision_variance_merge(dplyr::bind_rows(variance_batches))
    stopifnot(all(vm$n_total==cfg$iterations))
    saveRDS(list(signature=signature,tests=tests,diagnostics=diag,variance_moments=vm),path)
    blocks[[ni]]<-tests;diagnostic_blocks[[ni]]<-diag;variance_blocks[[ni]]<-vm
    rm(rows,diagnostics);gc(verbose=FALSE)
  }
  test_runs<-dplyr::bind_rows(blocks)
  summary<-revision_summarise(test_runs,cfg$alpha)
  summary$method<-unname(c(revision_method_labels(),Lachin="Lachin",nparLD="nparLD")[summary$model])
  variance_moments<-dplyr::bind_rows(variance_blocks)
  variance_summary<-revision_variance_summary(variance_moments)
  write.csv(variance_summary,file.path(outdir,"contrast_variance_summary.csv"),row.names=FALSE)
  retained_runs<-revision_save_retained_tables(test_runs,summary,outdir)
  diagnostics<-dplyr::bind_rows(diagnostic_blocks)
  write.csv(summary,file.path(outdir,"typeI_summary.csv"),row.names=FALSE)
  write.csv(subset(summary,model %in% c("GEE_SA","PGEE_SA","GEE","PGEE") & reference=="Finite"),
    file.path(outdir,"ingredient_comparison_summary.csv"),row.names=FALSE)
  write.csv(subset(summary,model %in% c("Lachin","nparLD")),
    file.path(outdir,"benchmark_summary.csv"),row.names=FALSE)
  write.csv(subset(test_runs,status=="failed"),file.path(outdir,"failed_tests.csv"),row.names=FALSE)
  write.csv(subset(test_runs,status=="warning"),file.path(outdir,"integration_warnings.csv"),row.names=FALSE)
  write.csv(diagnostics,file.path(outdir,"implementation_checks.csv"),row.names=FALSE)
  saveRDS(list(config=cfg,population_truth=pop$truth,summary=summary,test_runs=test_runs,
    diagnostics=diagnostics,variance_moments=variance_moments,variance_summary=variance_summary,retained_runs=retained_runs),
    file.path(outdir,"revision_results.rds"))
  capture.output(sessionInfo(),file=file.path(outdir,"sessionInfo.txt"))
  revision_write_notes(cfg,outdir)
  plots<-revision_save_plots(summary,cfg,outdir)
  variance_plots<-revision_save_variance_plots(variance_summary,cfg,outdir)
  print(plots$treatment_Main);print(plots$time_Main)
  print(summary[,c("N","method","hypothesis","procedure","reference","n_valid","n_failed","rejection_rate")],n=Inf)
  message("Saved results and figures: ",normalizePath(outdir))
  invisible(list(config=cfg,summary=summary,test_runs=test_runs,plots=plots,diagnostics=diagnostics,
    variance_summary=variance_summary,variance_plots=variance_plots,retained_runs=retained_runs))
}

# Run examples:
# options(lspim.generator="PO",lspim.workers=4L,lspim.sample_sizes=c(16,20,24,30,40,60),
#         lspim.nr_of_iters=10000L,lspim.output_dir="LSPIM_revision_variance_results")
# source("LSPIM_revision_typeI.R")
# Common-null benchmark run (genuine Type I error for nparLD as well):
# options(lspim.benchmark_common_null=TRUE,lspim.output_dir="LSPIM_common_null_results")
# Reset lspim.benchmark_common_null=FALSE for the earlier nonzero constant-PI scenario.
# For the prior Gaussian RI generator: options(lspim.generator="RI"); source(...)
# To load functions only: options(lspim.revision.helpers_only=TRUE); source(...)
if(!isTRUE(getOption("lspim.revision.helpers_only",FALSE))) {
  revision_results<-run_revision_simulation()
  typeI_summary<-revision_results$summary
  test_runs<-revision_results$test_runs
  p_typeI_treatment<-revision_results$plots$treatment_Main
  p_typeI_time<-revision_results$plots$time_Main
  p_typeI_treatment_band<-revision_results$plots$treatment_Main_Null_band
  p_typeI_time_band<-revision_results$plots$time_Main_Null_band
  p_ingredients_treatment_band<-revision_results$plots$treatment_Ingredients_Null_band
  p_ingredients_time_band<-revision_results$plots$time_Ingredients_Null_band
  retained_runs<-revision_results$retained_runs
  p_ingredients_treatment<-revision_results$plots$treatment_Ingredients
  p_ingredients_time<-revision_results$plots$time_Ingredients
  p_benchmarks<-revision_results$plots$benchmarks
  p_benchmarks_band<-revision_results$plots$benchmarks_Null_band
  contrast_variance_summary<-revision_results$variance_summary
  p_variance_visit_mean<-revision_results$variance_plots$Visit_mean_All
  p_variance_all_pairs<-revision_results$variance_plots$All_pairs_All
  p_variance_time<-revision_results$variance_plots$Temporal_difference_All
}
