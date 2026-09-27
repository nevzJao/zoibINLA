.zoib_shlib <- function() {
  dll <- getLoadedDLLs()[["zoibINLA"]]
  if (is.null(dll)) {
    stop("A biblioteca compilada do zoibINLA não está carregada.", call. = FALSE)
  }
  normalizePath(dll[["path"]])
}
