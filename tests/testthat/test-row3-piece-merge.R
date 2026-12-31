test_that('continuation preserves every verified output and its enclosures', {
  source(test_path('..','row3-piece-merge.R'),local=TRUE)
  make<-function(value,error,fe,fr,tag)list(value=value,error=error,
    function_error=c(information=fe),function_rounding=c(information=fr),
    profiles=list(list(tag=tag)),traffic=list(keys=2,inputs=3,replies=4,relay_legs=14),
    preparation_seconds=5)
  a<-make(c(7,-3),c(.02,.04),.003,.001,'a')
  b<-make(11,.01,.002,.0015,'b')
  z<-row3_merge_pieces(list(a,b),c(2,1))
  expect_identical(z$value,c(7,-3,11))
  expect_identical(z$error,c(.02,.04,.01))
  expect_identical(z$function_error,c(information=.003))
  expect_identical(z$function_rounding,c(information=.0015))
  expect_identical(z$profiles,list(list(tag='a'),list(tag='b')))
  expect_identical(z$traffic,list(keys=4,inputs=6,replies=8,relay_legs=28))
  expect_identical(z$preparation_seconds,10)
  truth<-c(7.019,-3.039,11.009)
  expect_true(all(abs(z$value-truth)<=z$error))
  expect_identical(row3_merge_pieces(list(a),2),a)
  expect_error(row3_merge_pieces(list(a,b),c(2,2)))
  wrong<-b;names(wrong$function_error)<-'mean'
  expect_error(row3_merge_pieces(list(a,wrong),c(2,1)))
  wrong<-b;wrong$error<--1
  expect_error(row3_merge_pieces(list(a,wrong),c(2,1)))
  wrong<-b;wrong$value<-Inf
  expect_error(row3_merge_pieces(list(a,wrong),c(2,1)))
})

test_that('continuation keeps completed requests and separates new product families', {
  source(test_path('..','row3-piece-merge.R'),local=TRUE)
  ids<-as.integer(seq(2,120,by=2));families<-c(rep(0L,43),rep(2L,7),rep(5L,10))
  chunks<-row3_information_chunks(ids,families,list(ids[1:12]))
  expect_identical(chunks[[1]],1:12)
  expect_identical(lengths(chunks),c(12L,24L,7L,7L,10L))
  expect_identical(unlist(chunks,use.names=FALSE),seq_along(ids))
  expect_true(all(vapply(chunks[-1],function(at)length(unique(families[at]))==1L,logical(1))))
  expect_identical(row3_information_chunks(ids,families,list(ids)),list(seq_along(ids)))
  expect_error(row3_information_chunks(ids,families,list(ids[c(1:11,13)])))
  expect_error(row3_information_chunks(ids,families,list(integer())))
  expect_error(row3_information_chunks(ids,families,width=0))
  base<-list(columns=c(list(list(site='A',factors=list('y'))),
    lapply(c('A','B','C'),function(s)list(site=s,factors=list('x')))),
    recipe=list(terms=terms(y~a+b+c)))
  expect_identical(row3_information_families(base,c('A','B','C')),
    c(0L,0L,0L,0L,0L,0L,0L,0L,3L,0L))
})

test_that('synthetic moment replay rebinds only after exact admission metadata checks', {
  source(test_path('..','row3-piece-merge.R'),local=TRUE)
  m<-structure(list(n=100L,mass=100,center=c(x=50),scatter=matrix(7)),
    coordinates=list(center=c(x=48),scale=c(x=8)),definitions=list(x='exact definition'),
    cohort=list(subset='x>0'),fraction=48L,columns=list(list(name='x',site='A')),
    score.signature='old admitted identity',raw.error=list(mass=1e-12))
  args<-list(moments=m,plan=list(n=100L,columns=attr(m,'columns'),keys=list(A='recovered')),
    coordinates=attr(m,'coordinates'),definitions=attr(m,'definitions'),
    cohort=attr(m,'cohort'),fraction=48L,key='new admitted identity')
  z<-do.call(row3_rebind_moments,args)
  expect_identical(attr(z,'score.signature'),'new admitted identity')
  attr(z,'score.signature')<-attr(m,'score.signature')
  expect_identical(z,m)
  changes<-list(function(a){a$coordinates$center[1]<-49;a},
    function(a){a$definitions$x<-'different';a},function(a){a$cohort$subset<-'x>1';a},
    function(a){a$fraction<-52L;a},function(a){a$plan$columns[[1]]$site<-'B';a},
    function(a){a$plan$n<-99L;a})
  for(change in changes)expect_error(do.call(row3_rebind_moments,change(args)))
})
