test_that('released moment reuse retains revision and exact plan bindings', {
  plan<-list(session='first',alignment='rows',keys=list(A='a',B='b',C='c'),
    revisions=list(A='r1',B='r2',C='r3'),mode='score-gram')
  args<-list(plan=plan,coordinates=list(center=c(x=50),scale=c(x=16)),
    definitions=list(x='column definition'),cohort='eligible rows',fraction=48L)
  key<-do.call(.vert_score_signature,args)
  same<-args;same$plan$session<-'fresh session'
  expect_identical(do.call(.vert_score_signature,same),key)
  changed<-list(
    function(x){x$plan$revisions$A<-'r4';x},
    function(x){x$plan$keys$A<-'d';x},
    function(x){x$plan$alignment<-'other rows';x},
    function(x){x$coordinates$center[1]<-51;x},
    function(x){x$definitions$x<-'other column';x},
    function(x){x$cohort<-'other subset';x},
    function(x){x$fraction<-52L;x})
  for(change in changed)expect_false(identical(do.call(.vert_score_signature,change(args)),key))
})
