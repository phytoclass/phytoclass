suppressMessages(library(phytoclass))
Fs <- as.matrix(Fm); Fs[Fs > 0] <- 1; lim <- phytoclass:::Default_min_max(as.data.frame(min_max), Fs)
act <- Fs > 0 & colnames(Fs)[col(Fs)] != "Tchla"; lo <- hi <- 0*Fs; lo[Fs > 0] <- lim[[1]]; hi[Fs > 0] <- lim[[2]]
lo2 <- lo; lo2[act] <- pmax(lo[act], 1e-3 * hi[act]); cls <- rownames(Fs)
addnoise <- function(X) pmax(X * exp(matrix(rnorm(length(X), 0, 0.05), nrow(X))) + matrix(rnorm(length(X), 0, 0.002), nrow(X)), 0)
clip <- function(F) { F[act] <- pmin(pmax(F[act], lo2[act]), hi[act]); F }
# One synthetic dataset: n samples, scenario in constant/independent/linked/gradient.
simulate <- function(scenario, rep, n = 120, shift = 0.4) {
  set.seed(1000 * match(scenario, c("constant", "independent", "linked", "gradient")) + rep)
  F1 <- lo; F1[act] <- exp(runif(sum(act), log(lo2[act]), log(hi[act]))); F1[, "Tchla"] <- 1
  delta <- 0 * F1; delta[act] <- rnorm(sum(act), 0, shift)
  type <- rbinom(n, 1, 0.5)
  a1 <- rep(0.6, 8); a2 <- a1 * exp(rnorm(8, 0, 1))
  shape <- if (scenario == "linked") t(sapply(type, function(t) if (t) a2 else a1)) else matrix(a1, n, 8, byrow = TRUE)
  g <- matrix(rgamma(n * 8, shape), n, 8); Ct <- g / rowSums(g) * exp(rnorm(n, -.5, .8)); colnames(Ct) <- cls
  env <- switch(scenario, constant = rep(0, n), independent = rbinom(n, 1, 0.5), linked = type, gradient = runif(n))
  X <- t(sapply(seq_len(n), function(i) Ct[i, ] %*% clip(F1 * exp(delta * env[i]))))
  S <- as.data.frame(addnoise(X)); colnames(S) <- colnames(Fs)
  list(S = S, Ctrue = Ct / rowSums(Ct) * S$Tchla, oracle = if (scenario == "gradient") 1 + (env > 0.5) else 1 + env,
       scenario = scenario, rep = rep)
}
err <- function(C, Ctrue) mean(abs(as.matrix(C)[, cls] - Ctrue) / rowSums(Ctrue)) * 100
