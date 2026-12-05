test_that("opaque-literal size estimates never undercount R serialization", {
  for (n in c(4097L, 16000L, 480L * 1024L)) {
    for (depth in 1:5) {
      x <- call("methodDS", payload = strrep("A", n), offset = 0)
      for (i in seq_len(depth)) x <- call("outerDS", value = x, metadata = "x")
      actual <- nchar(paste(deparse(x, width.cutoff = 500L), collapse = "\n"), type = "bytes")
      expect_gte(.dsvert_dsi_expression_bytes(x), actual)
    }
  }
  x <- call("methodDS", payload = paste(rep('a\"b\nc', 2000L), collapse = ""))
  actual <- nchar(paste(deparse(x, width.cutoff = 500L), collapse = "\n"), type = "bytes")
  expect_equal(.dsvert_dsi_expression_bytes(x), actual)
})
