test_that("packed-node product bounds agree with exact rational arithmetic", {
  bn<-openssl::bignum
  for(bits in c(45L,49L,53L,57L))for(exponents in list(c(0,0,0),c(0,4,20),c(13,25,30))) {
    scale<-bn("2")^bits;a<-bn("2")^(bits-exponents[1]);b<-bn("2")^(bits-exponents[2]);c<-bn("2")^(bits-exponents[3])
    exact<-as.numeric(as.character((a+bn("1"))*(b+bn("1"))*(c+bn("1"))*(scale+bn("1"))-a*b*c*scale))/2^(4*bits)
    actual<-.vert_row3_product_error(2^-exponents[1],2^-exponents[2],2^-exponents[3],2^-bits)
    expect_true(actual*(1+64*.Machine$double.eps)>=exact)
    expect_equal(actual,exact,tolerance=1e-14*exact)
  }
  expect_equal(.vert_row3_product_error(c(0,1,1),c(1,0,1),c(1,1,0),2^-49),c(0,0,0))
  a<-c(1,1/8,1/64);b<-c(1/4,1/16,1/128);c<-1/2
  expect_lte(sum(.vert_row3_product_error(a,b,c,2^-49)),3*.vert_row3_product_error(max(a),max(b),c,2^-49))
})
test_that('output subdivisions retain the exact client total sequence', {
  original<-list(list(combo=1L,owner='A',outputs=1:4),list(combo=2L,owner='C',outputs=c(7L,9L)))
  split<-list(list(combo=1L,owner='A',outputs=list(1L,2L)),list(combo=1L,owner='A',outputs=list(3L,4L)),original[[2]])
  expect_identical(.vert_row3_group_totals(original),.vert_row3_group_totals(split))
  split[[2]]$combo<-2L
  expect_false(identical(.vert_row3_group_totals(original),.vert_row3_group_totals(split)))
})
