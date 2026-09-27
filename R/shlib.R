.zoib_shlib <- function() {
  dll <- getLoadedDLLs()[["zoibINLA"]]
  if (is.null(dll)) {
    stop("The compiled library of zoibINLA is not loaded.", call. = FALSE)
  }
  normalizePath(dll[["path"]])
}
