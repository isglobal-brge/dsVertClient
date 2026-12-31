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

test_that('information batches reassemble values and their component bounds', {
  sites<-c('A','B','C');p<-20L
  cols<-c(list(list(name='y',site='A',factors=list(1))),lapply(seq_len(p),function(i)
    list(name=paste0('x',i),site=sites[(i-1L)%%3L+1L],factors=list(1))))
  base<-list(columns=cols,recipe=list(terms=terms(reformulate(paste0('x',seq_len(p)),'y'))))
  groups<-.vert_row3_information_groups(base,sites)
  expect_identical(sort(unlist(groups,use.names=FALSE)),1:231)
  expect_lte(max(lengths(groups)),48L);expect_length(groups,5L)
  seen<-list()
  testthat::local_mocked_bindings(.vert_row3_information_piece=function(base,coefficients,data,conns,fraction,approximation,outputs) {
    seen[[length(seen)+1L]]<<-outputs
    list(value=outputs/10,error=outputs*1e-12,function_error=c(information=1e-10),function_rounding=c(information=1e-12),
      profiles=list(list(outputs=outputs)),traffic=list(keys=1,inputs=2,replies=3,relay_legs=4),preparation_seconds=.5)
  },.package='dsVertClient')
  z<-suppressMessages(.vert_row3_information(base,rep(0,p+1L),'D',setNames(as.list(sites),sites),50L,list()))
  expect_equal(z$value,(1:231)/10);expect_equal(z$error,(1:231)*1e-12)
  expect_identical(seen,groups);expect_equal(z$function_error,c(information=1e-10))
  expect_equal(z$traffic$inputs,2*length(groups));expect_equal(z$preparation_seconds,.5*length(groups))
  expect_equal(length(z$profiles),length(groups))
  base$moments<-list(n=10000L)
  sites<-c('B','A','C');large<-.vert_row3_information_groups(base,sites)
  expect_identical(sort(unlist(large,use.names=FALSE)),1:231)
  expect_lte(max(lengths(large)),24L);expect_length(large,18L)
  source(test_path('..','row3-piece-merge.R'),local=TRUE)
  family<-row3_information_families(base,sites)
  expect_true(all(vapply(large,function(ids)length(unique(family[ids]))==1L,logical(1))))
  owner<-c(sites[1L],vapply(cols[-1L],`[[`,character(1),'site'))
  input<-unlist(lapply(seq_len(p+1L),function(i)vapply(seq_len(i),function(j) {
    at<-c(i,j);paste(sort(at[at>1L&owner[at]==sites[3L]]),collapse=',')
  },character(1))),use.names=FALSE)
  uploads<-vapply(large,function(ids)length(unique(input[ids])),integer(1))
  expect_lte(max(uploads),6L)
  expect_equal(sum(uploads),74L) # The former triangular slices repeated 99.
  seen<-list()
  z<-suppressMessages(.vert_row3_information(base,rep(0,p+1L),'D',setNames(as.list(sites),sites),50L,list()))
  expect_identical(seen,large)
  expect_equal(z$value,(1:231)/10);expect_equal(z$error,(1:231)*1e-12)
  expect_equal(z$function_error,c(information=1e-10))
  expect_equal(z$traffic$inputs,2*length(large))
  base$plan<-list(n=10000L);base$moments$n<-100L
  expect_identical(.vert_row3_information_groups(base,sites),large)
})

test_that('multi-function information batches retain every total and bound', {
  conns<-setNames(as.list(LETTERS[1:3]),LETTERS[1:3]);seen<-list()
  testthat::local_mocked_bindings(.vert_row3_information_piece=function(base,coefficients,data,conns,fraction,approximation,outputs,kind='information') {
    seen[[length(seen)+1L]]<<-list(ids=outputs,kind=kind)
    list(value=outputs,error=outputs*1e-12,function_error=c(a=1e-11,b=2e-11),function_rounding=c(a=1e-13,b=2e-13),
      profiles=list(),traffic=list(keys=1,inputs=2,replies=3,relay_legs=4),preparation_seconds=.5)
  },.package='dsVertClient')
  for(family in c('negative.binomial','ordinal','survival'))for(kind in if(family=='survival')c('information','observed') else 'information') {
    count<-switch(family,negative.binomial=57L,ordinal=27L,survival=27L*if(kind=='observed')2L else 1L)
    seen<-list();base<-list(plan=list(family=family))
    z<-suppressMessages(.vert_row3_information(base,rep(0,6),'D',conns,48L,list(cutpoints=c(-1,1),periods=c(-1,1)),kind))
    expect_equal(z$value,seq_len(count));expect_equal(z$error,seq_len(count)*1e-12)
    expect_lte(max(vapply(seen,function(x)length(x$ids),integer(1))),if(family=='negative.binomial')24L else 16L)
    expect_true(all(vapply(seen,function(x)identical(x$kind,kind),logical(1))))
    expect_equal(z$function_error,c(a=1e-11,b=2e-11));expect_equal(z$traffic$inputs,2*length(seen))
  }
})

test_that('NB information reuses intercept identities across function batches', {
  set.seed(8442);X<-cbind(1,matrix(rnorm(300),60,5));q<-plogis(drop(X%*%rep(.1,6)))
  w<-runif(60,1,3)*q*(1-q);pack<-function(h)unlist(lapply(seq_len(nrow(h)),function(i)h[i,seq_len(i)]))
  full<-c(pack(crossprod(X,X*w)),pack(crossprod(X,X*q)),drop(crossprod(X,q)),drop(crossprod(X,w)),sum(w),sum(q),.2)
  base<-list(plan=list(family='negative.binomial'),recipe=list(terms=terms(y~x1+x2+x3+x4+x5)))
  conns<-setNames(as.list(LETTERS[1:3]),LETTERS[1:3]);seen<-list()
  testthat::local_mocked_bindings(.vert_row3_information_piece=function(base,coefficients,data,conns,fraction,approximation,outputs) {
    seen[[length(seen)+1L]]<<-outputs
    list(value=full[outputs],error=outputs*1e-12,function_error=c(mean=1e-11,information=2e-11),
      function_rounding=c(mean=1e-13,information=2e-13),profiles=list(),traffic=list(keys=1,inputs=2,replies=3,relay_legs=4),preparation_seconds=.5)
  },.package='dsVertClient')
  z<-suppressMessages(.vert_row3_information(base,rep(0,6),'D',conns,48L,list()))
  expect_equal(z$value,full,tolerance=1e-12);expect_length(seen,2L)
  expect_equal(length(unlist(seen)),43L);expect_lte(max(lengths(seen)),24L)
  first<-(1:6)*(0:5)/2+1
  expect_equal(z$error,c(1:42,21+first,first,1,22,57)*1e-12)
})
