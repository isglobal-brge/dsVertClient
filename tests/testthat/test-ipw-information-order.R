test_that("IPW information schedules unequal local column blocks", {
  columns<-lapply(c("A","A","A","B","C","A"),function(site)list(site=site))
  expect_identical(.vert_ipw_information_order(columns,c("A","B","C")),c("C","B","A"))
  # Names, not roster positions, determine ownership.
  expect_identical(.vert_ipw_information_order(columns,c("C","B","A")),c("B","C","A"))
  expect_null(.vert_ipw_information_order(columns,c("A","B")))
  expect_null(.vert_ipw_information_order(lapply(c("A","A","B","C"),function(site)list(site=site)),c("A","B","C")))
  columns[[3]]$site<-NULL
  expect_null(.vert_ipw_information_order(columns,c("A","B","C")))
})
