test_that("public scaling optimization admits only exact reciprocal powers of two", {
  encode <- function(bit) {
    bytes <- raw(16L); bytes[bit %/% 8L + 1L] <- as.raw(2^(bit %% 8L))
    .to_b64url(jsonlite::base64_enc(bytes))
  }
  for (shift in c(1L, 3L, 20L, 50L))
    expect_identical(.dsvert_public_scalar_shift(encode(50L - shift)), shift)
  expect_null(.dsvert_public_scalar_shift(encode(50L)))
  expect_null(.dsvert_public_scalar_shift(encode(51L)))
  expect_null(.dsvert_public_scalar_shift(.to_b64url(jsonlite::base64_enc(raw(16L)))))
  bytes <- raw(16L); bytes[6L] <- as.raw(3L)
  expect_null(.dsvert_public_scalar_shift(.to_b64url(jsonlite::base64_enc(bytes))))
})
