# Set PHYTOCLASS_TEST_CUNLS=true on a CUDA runner with the documented bindings.
if (identical(Sys.getenv("PHYTOCLASS_TEST_CUNLS"), "true")) {
  library(phytoclass)
  F <- rbind(A=c(p=.35,q=0,Tchla=1), B=c(p=0,q=.8,Tchla=1))
  truth <- rbind(c(2,0),c(0,1.3),c(1,1),c(.3,.2))
  S <- truth %*% F
  bounds <- data.frame(k=c("A","B","A","B"), p=c("p","q","Tchla","Tchla"),
                       lo=c(.1,.2,1,1),hi=c(.9,1.1,1,1))
  fit <- fit_pigments(S,F,bounds,method="cunls",n_starts=2)
  stopifnot(fit$objective < 1e-6, max(abs(fit[["Class abundances"]]-truth)) < .005,
            all(fit[["F matrix"]][F==0]==0))
}
# Set PHYTOCLASS_TEST_GPU=true with reticulate configured for numpy, scipy and cupy.
# PHYTOCLASS_GPU_DEVICE=cpu runs the same backend with NumPy.
if (identical(Sys.getenv("PHYTOCLASS_TEST_GPU"), "true")) {
  library(phytoclass)
  options(phytoclass.gpu_device = Sys.getenv("PHYTOCLASS_GPU_DEVICE", "cuda"))
  F <- rbind(A=c(p=.35,q=0,Tchla=1), B=c(p=0,q=.8,Tchla=1))
  truth <- rbind(c(2,0),c(0,1.3),c(1,1),c(.3,.2))
  S <- truth %*% F
  bounds <- data.frame(k=c("A","B","A","B"), p=c("p","q","Tchla","Tchla"),
                       lo=c(.1,.2,1,1),hi=c(.9,1.1,1,1))
  fit <- fit_pigments(S,F,bounds,method="gpu",n_starts=2)
  cpu <- fit_pigments(S,F,bounds,method="varpro",n_starts=2)
  stopifnot(fit$objective < 1e-10, max(abs(fit[["Class abundances"]]-truth)) < 1e-5,
            all(fit[["F matrix"]][F==0]==0),
            max(abs(fit[["F matrix"]]-cpu[["F matrix"]])) < 1e-5)
}
# fit_pigments_prior on the GPU backend matches the CPU fit with a fixed prior.
if (identical(Sys.getenv("PHYTOCLASS_TEST_GPU"), "true")) {
  library(phytoclass)
  options(phytoclass.gpu_device = Sys.getenv("PHYTOCLASS_GPU_DEVICE", "cuda"))
  set.seed(11)
  F <- rbind(A = c(p = .35, q = 0, r = .2, Tchla = 1), B = c(p = 0, q = .8, r = .1, Tchla = 1))
  b <- data.frame(k = c("A","A","B","B","A","B"), p = c("p","r","q","r","Tchla","Tchla"),
                  l = c(.1,.05,.2,.02,1,1), u = c(.9,.6,1.1,.4,1,1))
  S <- matrix(rgamma(80, 1), 40, 2) %*% F * exp(rnorm(160, 0, .03))
  colnames(S) <- colnames(F)
  cpu <- fit_pigments_prior(S, F, b, anneal = FALSE)
  gpu <- fit_pigments_prior(S, F, b, anneal = FALSE, method = "gpu")
  stopifnot(max(abs(cpu[["F matrix"]] - gpu[["F matrix"]])) < 1e-3,
            abs(cpu$score - gpu$score) < 0.1)
}
