# R/assertions.R

assert_that <- function(condition, msg) {
  if (!isTRUE(condition)) {
    stop(msg, call. = FALSE)
  }
}
