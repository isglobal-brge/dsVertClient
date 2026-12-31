test_that("refinement stops even when the caller keeps making small progress", {
  advance<-.vert_refinement("The test fit",2L)
  expect_identical(advance(),1L)
  expect_identical(advance(),2L)
  expect_error(advance(),"Check for nearly redundant columns",fixed=TRUE)
})
