dat <- read.csv("nonlinreg.csv")
str(dat) 


x <- dat[[1]]    
y <- dat[[2]]    

f <- function(x, b) b[1] / (1 + exp(b[2] + b[3] * x))

rss <- function(b, x, y) sum((y - f(x, b))^2)

#Gradient vector
grad_r <- function(b, x, y) {
  e <- exp(b[2] + b[3] * x); d <- 1 + e
  res <- y - b[1] / d
  G <- cbind(1 / d, -b[1] * e / d^2, -b[1] * x * e / d^2)   # n x 3, rows = g_i
  as.vector(-2 * t(G) %*% res)
}

#Hessian Matrix
hess_r <- function(b, x, y) {
  e <- exp(b[2] + b[3] * x); d <- 1 + e
  res <- y - b[1] / d
  G <- cbind(1 / d, -b[1] * e / d^2, -b[1] * x * e / d^2)
  f01 <- -e / d^2
  f02 <- -x * e / d^2
  f11 <- -b[1] * e * (1 - e) / d^3
  f12 <- x * f11
  f22 <- x^2 * f11
  S <- matrix(0, 3, 3)   
  S[1, 2] <- S[2, 1] <- sum(res * f01)
  S[1, 3] <- S[3, 1] <- sum(res * f02)
  S[2, 2] <- sum(res * f11)
  S[2, 3] <- S[3, 2] <- sum(res * f12)
  S[3, 3] <- sum(res * f22)
  2 * (t(G) %*% G - S)
}


newton_raphson <- function(x, y, b0 = NULL, halve = FALSE, modify = FALSE, tol = 1e-6, maxit = 100) {
  if (is.null(b0)) {
    B0 <- 1.1 * max(y)
    z <- log(B0 / y - 1)
    co <- coef(lm(z ~ x))
    b0 <- c(B0, co[1], co[2])
  } 
  b <- unname(b0)
  fail <- list(beta = rep(NA, 3), rss = NA, converged = FALSE, iterations = NA)
  for (k in 1:maxit) {
    g <- grad_r(b, x, y)
    H <- hess_r(b, x, y)
    if (any(!is.finite(g)) || any(!is.finite(H))) return(fail)
    if (sqrt(sum(g^2)) < tol)
      return(list(beta = b, rss = rss(b, x, y), converged = TRUE, iterations = k))
    
    lam <- 0
    if (modify) {
      while (inherits(try(chol(H + lam * diag(3)), silent = TRUE), "try-error"))
        lam <- if (lam == 0) 1e-4 else lam * 10
    }
    step <- tryCatch(-solve(H + lam * diag(3), g), error = function(e) NULL)
    if (is.null(step)) return(fail)
    
    t <- 1
    if (halve) {
      r0 <- rss(b, x, y)
      repeat {
        r1 <- rss(b + t * step, x, y)
        if (is.finite(r1) && r1 <= r0) break
        t <- t / 2
        if (t < 1e-10) break
      }
    }
    b <- b + t * step
  }
  fail   
}

fit_newton <- newton_raphson(x, y)
fit_newton

fit_newton_hs <- newton_raphson(x, y, halve = TRUE, modify = TRUE)
fit_newton_hs

b_bad <- c(50, 3, -0.5)
newton_raphson(x, y, b0 = b_bad)
newton_raphson(x, y, b0 = b_bad, halve = TRUE, modify = TRUE)


bfgs <- function(x, y, b0 = NULL, H0_scale = NULL, tol = 1e-6, maxit = 500) {
  if (is.null(b0)) {
    B0 <- 1.1 * max(y)
    co <- coef(lm(log(B0 / y - 1) ~ x))
    b0 <- c(B0, co[1], co[2])
  }
  b <- unname(b0)
  fail <- list(beta = rep(NA, 3), rss = NA, converged = FALSE, iterations = NA)
  
  g <- grad_r(b, x, y)
  if (any(!is.finite(g))) return(fail)
  if (is.null(H0_scale)) H0_scale <- 1 / sqrt(sum(g^2))
  H <- H0_scale * diag(3)
  
  for (k in 1:maxit) {
    if (sqrt(sum(g^2)) < tol)
      return(list(beta = b, rss = rss(b, x, y), converged = TRUE, iterations = k))
    
    p <- -as.vector(H %*% g)
    if (sum(p * g) >= 0) {                  
      H <- H0_scale * diag(3)
      p <- -as.vector(H %*% g)
    }
    
    s <- p                                  
    b_new <- b + s
    g_new <- grad_r(b_new, x, y)
    if (any(!is.finite(g_new))) return(fail)
    yk <- g_new - g
    
    sy <- sum(s * yk)
    if (sy > 1e-10) {
      rho <- 1 / sy
      I <- diag(3)
      H <- (I - rho * s %*% t(yk)) %*% H %*% (I - rho * yk %*% t(s)) +
        rho * s %*% t(s)
    }
    b <- b_new; g <- g_new
  }
  fail
}


bfgs_half <- function(x, y, b0 = NULL, tol = 1e-6, maxit = 500) {
  
  if (is.null(b0)) {
    B0 <- 1.1 * max(y)
    co <- coef(lm(log(B0 / y - 1) ~ x))
    b0 <- c(B0, co[1], co[2])
  }
  b <- unname(b0)
  
  fail <- list(beta = rep(NA, 3), rss = NA, converged = FALSE, iterations = NA)
  H <- diag(3)
  g <- grad_r(b, x, y)
  
  
  if (any(!is.finite(g))) return(fail)
  for (k in 1:maxit) {
    if (sqrt(sum(g^2)) < tol)
      return(list(beta = b, rss = rss(b, x, y), converged = TRUE, iterations = k))
    
    p <- -as.vector(H %*% g)
    if (sum(p * g) >= 0) { H <- diag(3); p <- -g }
    t <- 1
    
    r0 <- rss(b, x, y)
    repeat {
      r1 <- rss(b + t * p, x, y)
      if (is.finite(r1) && r1 <= r0) break
      t <- t / 2
      if (t < 1e-12) break
    }
    
    
    s <- t * p
    b_new <- b + s
    g_new <- grad_r(b_new, x, y)
    if (any(!is.finite(g_new))) return(fail)
    yk <- g_new - g
    
    sy <- sum(s * yk)
    if (sy > 1e-10) {
      rho <- 1 / sy
      I   <- diag(3)
      H   <- (I - rho * s %*% t(yk)) %*% H %*% (I - rho * yk %*% t(s)) +
        rho * s %*% t(s)
    }
    b <- b_new; g <- g_new
  }
  fail   
}


fit_bfgs <- bfgs(x, y)  
fit_bfgs

fit_bfgs_hs <- bfgs_half(x, y)
fit_bfgs_hs

bfgs(x, y, b0 = b_bad)
bfgs_half(x, y, b0 = b_bad)

fit_to_row <- function(fit, method, start_type) {
  beta <- if (length(fit$beta) == 3L) fit$beta else rep(NA_real_, 3L)
  data.frame(
    method = method,
    start_type = start_type,
    converged = isTRUE(fit$converged),
    iterations = if (is.null(fit$iterations)) NA_integer_ else as.integer(fit$iterations),
    rss = if (is.null(fit$rss)) NA_real_ else as.numeric(fit$rss),
    beta_1 = beta[1],
    beta_2 = beta[2],
    beta_3 = beta[3],
    stringsAsFactors = FALSE
  )
}

fit <- newton_raphson(x, y, halve = TRUE, modify = TRUE)
bhat <- fit$beta
n <- length(y)
sig <- sqrt(fit$rss / (n - 3))
yhat <- f(x, bhat)

B <- 2000
set.seed(1)
beta2_star <- rep(NA_real_, B)
ok <- logical(B)

for (b in 1:B) {
  ystar <- yhat + rnorm(n, 0, sig)
  out <- newton_raphson(x, ystar, b0 = bhat, halve = TRUE, modify = TRUE)
  
  if (isTRUE(out$converged)) {
    beta2_star[b] <- out$beta[3]
    ok[b] <- TRUE
  }
}

beta2_star <- beta2_star[ok]

mean(beta2_star)
quantile(beta2_star, c(0.025, 0.975))



hist(beta2_star, breaks = 40, main = "Parametric bootstrap of beta2")


b_bad <- c(50, 3, -0.5)

results_df <- rbind(
  fit_to_row(newton_raphson(x, y), "newton_raphson", "default"),
  fit_to_row(newton_raphson(x, y, halve = TRUE, modify = TRUE), "newton_raphson_hs", "default"),
  fit_to_row(newton_raphson(x, y, b0 = b_bad), "newton_raphson", "b_bad"),
  fit_to_row(newton_raphson(x, y, b0 = b_bad, halve = TRUE, modify = TRUE), "newton_raphson_hs", "b_bad"),

  fit_to_row(bfgs(x, y), "bfgs", "default"),
  fit_to_row(bfgs_half(x, y), "bfgs_half", "default"),
  fit_to_row(bfgs(x, y, b0 = b_bad), "bfgs", "b_bad"),
  fit_to_row(bfgs_half(x, y, b0 = b_bad), "bfgs_half", "b_bad")
)

rownames(results_df) <- NULL
print(results_df)
