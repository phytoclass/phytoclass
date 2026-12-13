pigment_gpu <- function(S, weights, lower, upper, initial, maxit) {
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("Install reticulate and configure a Python environment with pycunls and warp-lang.")
  path <- system.file("python", package = "phytoclass", mustWork = TRUE)
  backend <- reticulate::import_from_path("phytoclass_cunls", path = path)
  result <- backend$solve(unname(S), as.array(unname(weights)), unname(lower),
                          unname(upper), unname(initial), as.integer(maxit))
  residual <- sweep(result$C %*% result$F - S, 2L, weights, "*")
  result$loss <- sum(residual^2) / 2
  result
}

# Variable projection with an exact batched NNLS on the GPU (CuPy).
# options(phytoclass.gpu_device = "cpu") runs the same code with NumPy;
# options(phytoclass.gpu_dtype = "float32") halves device memory and suits
# consumer GPUs with slow double precision.
pigment_cupy <- function(S, weights, lower, upper, initial, maxit, chunk_size) {
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("Install reticulate and configure a Python environment with numpy, scipy and cupy.")
  path <- system.file("python", package = "phytoclass", mustWork = TRUE)
  backend <- reticulate::import_from_path("phytoclass_gpu", path = path)
  result <- backend$solve(unname(S), as.array(unname(weights)), unname(lower),
                          unname(upper), unname(initial), as.integer(maxit),
                          chunk_size = as.integer(chunk_size),
                          device = getOption("phytoclass.gpu_device", "cuda"),
                          dtype = getOption("phytoclass.gpu_dtype", "float64"))
  result$C <- as.matrix(result$C)
  result$F <- as.matrix(result$F)
  result
}
