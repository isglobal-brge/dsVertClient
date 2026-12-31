test_that('information scheduling shares the actual producer row combinations', {
  skip_if_not_installed('dsVert')
  server<-function(name)getFromNamespace(name,'dsVert')
  set.seed(9174);n<-80L;p<-20L;sites<-c('A','B','C');order<-c('B','A','C')
  x<-matrix(sample(-8:8,n*p,replace=TRUE)/16,n,p)
  column<-function(id,site)list(name=id,site=site,
    factors=list(list(id=id,site=site,code=1L,column=1L)))
  cols<-c(list(column('y','A')),lapply(seq_len(p),function(j)
    column(paste0('x',j),sites[(j-1L)%%3L+1L])))
  formula<-reformulate(paste0('x',seq_len(p)),'y')
  plan<-list(formula=paste(deparse(formula),collapse=' '),
    keys=as.list(setNames(sites,sites)),parameters=p+1L,columns=cols)
  parents<-setNames(lapply(sites,function(site) {
    z<-new.env(parent=emptyenv());z$id<-'parent';z$n<-n;z$site<-site
    z$plan<-plan;z$alignment<-'aligned';z$family<-'binomial'
    z$done<-which(vapply(server('.model_pairs')(plan$keys),function(pair)site%in%pair,logical(1)))
    z$mask<-rep(TRUE,n);z$admitted<-TRUE;z$eligible<-n
    ids<-which(vapply(cols[-1L],`[[`,character(1),'site')==site)
    values<-setNames(lapply(ids,function(j)x[,j]),paste0('x',ids))
    z$roles<-setNames(rep(list('predictor'),length(values)),names(values))
    if(site=='A'){values$y<-rep(0,n);z$roles$y<-'response'}
    z$expressions<-lapply(values,function(v)list(one=matrix(v,ncol=1),two=matrix(v,ncol=1)))
    z
  }),sites)
  beta<-c(.03,rep(.01,p));X<-cbind(1,x);eta<-drop(X%*%beta)
  pack<-function(h)unlist(lapply(seq_len(nrow(h)),function(i)h[i,seq_len(i)]),use.names=FALSE)
  expected<-pack(crossprod(X,X*(plogis(eta)*plogis(-eta))))
  mass<-pack(crossprod(abs(X)))
  bands<-lapply(parents,function(z)server('.model_score_bands')(z,list(coefficients=beta)))
  request<-list(model='shared-rows',kind='information',coefficients=beta,
    producer='row',site_order=as.list(order),radius=lapply(bands[order],`[[`,'radius'),tolerance=1e-13)
  request$series<-server('.model_score_series')(parents$A,request)$series
  # The scheduling row count selects the large-cohort policy; the small
  # dyadic fixture evaluates every resulting producer graph independently.
  base<-list(columns=cols,recipe=list(terms=terms(formula)),plan=list(n=10000L))
  groups<-.vert_row3_information_groups(base,order);forwarded<-integer()
  for(k in seq_along(groups)) {
    ids<-groups[[k]];request$model<-paste0('shared-rows-',k);request$outputs<-as.list(ids)
    prepared<-list()
    states<-lapply(parents,function(z) {
      storage<-new.env(parent=emptyenv());storage$.models<-new.env(parent=emptyenv())
      prepared[[z$site]]<<-server('.model_score_pass')(z,request,storage)
      storage$.models[[request$model]]
    })
    first<-states[[order[1]]];middle<-states[[order[2]]];input<-states[[order[3]]]
    rows<-seq_len(first$row_total)
    branches<-lapply(seq_along(middle$row_branches),function(b)Reduce(`+`,Map(function(i,w)
      input$row_factor(i,rows)*w,middle$row_branches[[b]]$inputs,middle$row_combine(b,rows))))
    actual<-rounding<-numeric(length(ids));eps<-.Machine$double.eps
    operations<-16*length(rows)*sum(vapply(middle$row_branches,function(b)length(b$inputs),integer(1)))*
      (1+max(vapply(first$row_combos,function(co)length(co$branches),integer(1))))
    gamma<-operations*eps/(1-operations*eps)
    for(g in first$row_groups) {
      co<-first$row_combos[[g$combo]]
      value<-Reduce(`+`,Map(`*`,branches[co$branches],first$row_combine2(g$combo,rows)))
      for(j in g$outputs) {
        terms<-value*states[[g$owner]]$row_evaluate(j,rows)
        actual[j]<-sum(terms);rounding[j]<-gamma*sum(abs(terms))
      }
    }
    function_error<-.vert_row3_function_error(prepared,order,'information')$error['information']
    bound<-mass[ids]*(function_error+64*eps)+rounding
    expect_true(all(abs(actual-expected[ids])<=bound))
    expect_lte(max(bound),1e-8)
    forwarded[k]<-sum(vapply(first$row_combos,function(co)length(co$send),integer(1)))
  }
  expect_lte(max(forwarded),6L)
  expect_identical(sum(forwarded),28L) # Previous triangular slices forwarded 73.
})
