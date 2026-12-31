# Gaussian GEE (identity link) from protected cluster moments, as geepack::geeglm.
# Released aggregates: the design Gram, cluster sums of the design and response
# (clusters below nfilter.subset/nfilter.tab are refused by groups()), and the
# per-cluster scores X_c' r_c at the final coefficients. geepack's moment
# estimators then follow exactly: scale sum(r^2)/N, exchangeable correlation
# sum_c sum_{i!=j} r_i r_j / (phi * sum_c n_c (n_c - 1)), robust sandwich.

.vert_gee_terms <- function(formula) {
  formula<-stats::as.formula(formula,env=baseenv())
  terms<-stats::terms(formula)
  if(attr(terms,"response")!=1L)stop("Supply a response in the formula",call.=FALSE)
  list(formula=formula,labels=attr(terms,"term.labels"),intercept=attr(terms,"intercept")==1L,
    response=paste(deparse(formula[[2]]),collapse=""))
}

.vert_gee_solve <- function(G,Xy,yy,N,S,Sy,nc,corstr,tolerance=1e-15,maxit=1000L) {
  beta<-drop(.vert_inverse(G)%*%Xy);alpha<-0
  residual_ss<-function(b)yy-2*sum(b*Xy)+drop(crossprod(b,G%*%b))
  update_alpha<-function(b) {
    rss<-residual_ss(b);phi<-rss/N;Rc<-Sy-drop(S%*%b)
    (sum(Rc^2)-rss)/sum(nc*(nc-1))/phi
  }
  converged<-corstr=="independence"
  if(!converged)for(iteration in seq_len(maxit)) {
    alpha<-update_alpha(beta);w<-alpha/(1+(nc-1)*alpha)
    # crossprod(S,S*w) = S'WS also for a negative correlation (w < 0).
    A<-G-crossprod(S,S*w);new<-drop(.vert_inverse(A)%*%(Xy-drop(crossprod(S,w*Sy))))
    change<-max(abs(new-beta));beta<-new
    if(change<=tolerance*max(1,abs(beta))){converged<-TRUE;break}
  }
  if(!converged)stop("The GEE correlation iteration did not converge",call.=FALSE)
  if(corstr=="exchangeable")alpha<-update_alpha(beta)
  phi<-residual_ss(beta)/N
  list(beta=beta,alpha=alpha,phi=phi,iterations=if(corstr=="exchangeable")iteration else 0L)
}

# Entrywise error bounds of the raw Gram, cross products and response square
# that the protected moments release: per-total bounds when the producer
# reports them, otherwise its quantization at the columns' RMS scales.
.vert_gee_gram_errors <- function(m,design,predictors,response,intercept) {
  raw<-attr(m,"raw.error");eps<-.Machine$double.eps
  # Forming raw totals from centered moments rounds once more.
  fp<-4*eps*(abs(m$scatter)+m$mass*abs(outer(m$center,m$center)));fm<-4*eps*m$mass*abs(m$center)
  if(!is.null(raw)){e<-raw$second;first<-raw$first[names(m$center)];mass<-raw$mass} else {
    sd<-sqrt(diag(m$scatter)/m$n);e<-attr(m,"quantization")*outer(sd,sd);first<-0*m$center;mass<-0
  }
  e<-e+fp;first<-first+fm
  eG<-e[predictors,predictors,drop=FALSE];eXy<-e[predictors,response];eyy<-e[response,response]
  if(intercept){eG<-rbind(c(mass,first[predictors]),cbind(first[predictors],eG));eXy<-c(first[[response]],eXy)}
  list(G=unname(eG),Xy=unname(eXy),yy=unname(eyy))
}

# Certificate of the Gaussian GEE solution against the exact released moments.
# Every aggregate D is known within an entrywise bound e (|D*-D| <= e). For a
# fixed alpha the estimating equation is linear in beta, so the only iteration
# is the scalar map T(alpha) = N*sum_c sum_{i!=j} r_i r_j/(K*rss) at
# beta(alpha) (K = sum n_c(n_c-1)). If the exact T(a)-a changes sign between
# alpha-delta and alpha+delta while A(a) stays nonsingular there, a fixed point
# lies in that interval. beta follows from one linear solve; the sandwich
# A^-1 M A^-1 (the scale cancels) from the released cluster scores at the
# returned beta. Norms are infinity norms; vectors are bounded entrywise.
.vert_gee_certificate <- function(G,Xy,yy,N,S,Sy,nc,fit,XR,errors,corstr,goal=1e-8) {
  eps<-.Machine$double.eps;p<-ncol(G);C<-nrow(S);K<-sum(nc*(nc-1))
  eG<-errors$G;eXy<-errors$Xy;eyy<-errors$yy;eS<-errors$S;eSy<-errors$Sy;eXR<-errors$XR
  norm<-function(x)max(rowSums(abs(x)))
  fail<-list(valid=FALSE,coef=Inf,se=Inf,alpha=Inf,scale=Inf,delta=NA_real_)
  aS<-abs(S)+eS;exchangeable<-identical(corstr,"exchangeable")
  # Bounds at one alpha, around a computed beta (the returned one at alpha).
  state<-function(alpha,beta=NULL) {
    w<-alpha/(1+(nc-1)*alpha);aw<-abs(w)
    A<-G-crossprod(S,S*w);cv<-Xy-drop(crossprod(S,w*Sy))
    Ai<-tryCatch(.vert_inverse(A),error=function(e)NULL)
    if(is.null(Ai))return(NULL)
    if(is.null(beta))beta<-drop(Ai%*%cv)
    ab<-abs(beta)
    eA<-eG+crossprod(eS,abs(S)*aw)+crossprod(abs(S),eS*aw)+crossprod(eS,eS*aw)+
      4*(C+2)*eps*(abs(G)+crossprod(abs(S),abs(S)*aw))
    ec<-eXy+drop(crossprod(eS,aw*abs(Sy))+crossprod(abs(S),aw*eSy)+crossprod(eS,aw*eSy))+
      4*(C+2)*eps*(abs(Xy)+drop(crossprod(abs(S),aw*abs(Sy))))
    residual<-max(rowSums(abs(diag(1,p)-A%*%Ai)))+p*eps/(1-p*eps)*norm(abs(A)%*%abs(Ai))
    if(!is.finite(residual)||residual>=1)return(NULL)
    nA<-norm(Ai)/(1-residual)
    if(nA*norm(eA)>=1)return(NULL)
    star<-nA/(1-nA*norm(eA))
    r<-cv-drop(A%*%beta);rfp<-(p+2)*eps*(drop(abs(A)%*%ab)+abs(cv))
    db<-star*max(abs(r)+rfp+ec+drop(eA%*%ab))
    # rss = yy - 2 b'Xy + b'Gb at the computed beta, then at the exact one.
    rss<-yy-2*sum(beta*Xy)+drop(crossprod(beta,G%*%beta))
    data<-eyy+2*sum(ab*eXy)+drop(crossprod(ab,eG%*%ab))+(p+3)^2*eps*(abs(yy)+2*sum(ab*abs(Xy))+drop(crossprod(ab,abs(G)%*%ab)))
    score1<-sum(abs(drop(G%*%beta)-Xy))+sum(drop(eG%*%ab)+eXy)+(p+2)*eps*sum(drop(abs(G)%*%ab)+abs(Xy))
    erss<-data+2*db*score1+db^2*sum(abs(G)+eG)
    R<-Sy-drop(S%*%beta)
    eR0<-eSy+drop(eS%*%ab)+(p+2)*eps*(abs(Sy)+drop(abs(S)%*%ab))
    eR<-eR0+rowSums(aS)*db
    Q<-sum(R^2)-rss
    eQ<-sum(2*abs(R)*eR+eR^2)+erss+(C+3)*eps*(sum(R^2)+abs(rss))
    map<-if(K>0&&rss>erss)N*Q/(K*rss) else NA_real_
    emap<-if(is.finite(map))N/K*(eQ*rss+abs(Q)*erss)/(rss*(rss-erss))+8*eps*abs(map) else Inf
    list(alpha=alpha,w=w,A=A,Ai=Ai,beta=beta,eA=eA,nA=nA,residual=residual,db=db,rss=rss,data=data,score1=score1,
      erss=erss,R=R,eR0=eR0,map=map,emap=emap)
  }
  alpha<-if(exchangeable)fit$alpha else 0
  z<-state(alpha,fit$beta)
  if(is.null(z))return(fail)
  delta<-0;slope<-rep(0,C)
  if(exchangeable) {
    # The smallest interval, from the computed residual of the map outward.
    found<-FALSE;base<-abs(z$map-alpha)+z$emap+16*eps*max(1,abs(alpha))
    for(scale in c(1.25,1.5,2,3,4^(1:8))) {
      delta<-base*scale
      if(delta>1e-6*max(1,abs(alpha)))break
      ends<-alpha+c(-1,1)*delta
      if(any(outer(nc-1,ends)<= -1))break
      lo<-state(ends[1]);hi<-state(ends[2])
      if(is.null(lo)||is.null(hi)||!is.finite(lo$map)||!is.finite(hi$map))next
      flo<-lo$map-ends[1];fhi<-hi$map-ends[2]
      if((flo-lo$emap>0&&fhi+hi$emap<0)||(flo+lo$emap<0&&fhi-hi$emap>0)){found<-TRUE;break}
    }
    if(!found)return(fail)
    # dw/da = 1/(1+(n_c-1)a)^2 is largest at the interval's lower end.
    slope<-1/(1+(nc-1)*(alpha-delta))^2
  }
  # A(a) for every a in the interval, with exact data.
  move<-norm(z$eA)+delta*norm(crossprod(aS,aS*slope))
  if(z$nA*move>=1)return(fail)
  interval<-z$nA/(1-z$nA*move)
  # D bounds |beta*(a)-beta| on the interval: |dbeta/da| <= ||A^-1|| ||S'W'R||,
  # where S'W'R is the computed one at alpha plus its moves (released errors,
  # w' within delta |w''|, |R*_c(a)-R_c| <= eR0_c+||S*_c||_1 D), so
  # D <= (db+delta a)/(1-delta b).
  wp<-1/(1+(nc-1)*alpha)^2;wpp<-if(delta>0)2*abs(nc-1)/(1+(nc-1)*(alpha-delta))^3 else 0*nc
  Rb<-abs(z$R)+z$eR0
  a<-interval*(max(abs(drop(crossprod(S,wp*z$R))))+max(drop(crossprod(eS,slope*Rb)))+
    delta*max(drop(crossprod(abs(S),wpp*Rb)))+max(drop(crossprod(abs(S),wp*z$eR0))))
  b<-interval*max(drop(crossprod(aS,(slope+delta*wpp)*rowSums(aS))))
  if(delta*b>=1)return(fail)
  D<-(z$db+delta*a)/(1-delta*b)
  # The exact rss stays positive on the interval, so the map is continuous.
  shift<-2*D*z$score1+D^2*sum(abs(G)+eG)
  if(z$rss-z$data-shift<=0)return(fail)
  # Sandwich: u_c = XR_c - w_c S_c R_c at the computed point, in 2-norms
  # (for symmetric matrices the infinity norms above bound them too). The
  # exact u_c differs by nu_c (released errors, alpha within delta) plus
  # X_c'X_c(beta-beta*), whose sums obey ||sum_c X_c'X_c d v_c'|| <= lambda ||d||
  # max ||v_c|| by Cauchy-Schwarz, lambda = ||G||.
  w<-z$w;U<-XR-S*(w*z$R);M<-crossprod(U)
  eRs<-z$eR0+rowSums(aS)*D
  nu<-eXR+delta*slope*aS*(abs(z$R)+eRs)+abs(w)*(eS*(abs(z$R)+eRs)+abs(S)*eRs)+
    4*(p+2)*eps*(abs(XR)+abs(S)*abs(w*z$R))
  size<-function(x)sqrt(rowSums(x^2))
  lambda<-base::norm(G,"2")+base::norm(eG,"2");db2<-sqrt(p)*D
  dM<-sum(2*size(nu)*size(U)+size(nu)^2)+2*lambda*db2*(max(size(U))+max(size(nu)))+(lambda*db2)^2+
    2*(C+1)*eps*sum(size(U)^2)
  error_inverse<-z$nA^2*move/(1-z$nA*move)+z$nA*z$residual
  na<-base::norm(z$Ai,"2");nm<-base::norm(M,"2")
  dV<-na^2*dM+2*error_inverse*(nm+dM)*na+error_inverse^2*(nm+dM)+4*p*eps*na^2*nm
  V<-z$Ai%*%M%*%z$Ai;variances<-diag(V)
  se<-max(ifelse(variances>dV,dV/(sqrt(variances)+sqrt(pmax(0,variances-dV))),sqrt(dV)))
  scale<-(z$data+shift)/max(z$rss-z$data-shift,.Machine$double.xmin)
  valid<-is.finite(D)&&D<=goal&&is.finite(se)&&se<=goal
  list(valid=isTRUE(valid),coef=D,se=se,alpha=delta,scale=scale,delta=delta,covariance=V,covariance.error=dV)
}

.vert_gee <- function(formula,data,id,corstr,datasources) {
  conns<-.dsvert_datasources(datasources);t<-.vert_gee_terms(formula)
  if(length(conns)<2L)stop("Gaussian GEE needs at least two owners",call.=FALSE)
  if(!is.character(id)||length(id)!=1L)stop("Name the cluster variable with id=",call.=FALSE)
  # Traffic adds by name; a cached Gram reports cached=TRUE and no transfer.
  traffic<-list();add<-function(x)for(k in names(x))if(is.numeric(x[[k]]))traffic[[k]]<<-(if(is.null(traffic[[k]]))0 else traffic[[k]])+x[[k]]
  # The certificate decides: a failed bound repeats the moments at a finer
  # quantization, up to 64 fractional bits.
  for(fraction in c(52L,58L,64L)) {
    # Design Gram on the complete aligned cohort.
    moments<-.vert_protected_moments(t$formula,data,conns,fraction=fraction,joint=FALSE,normalize="all")
    m<-moments$moments;names<-vapply(moments$columns,`[[`,character(1),"name");response<-names[1];predictors<-names[-1]
    design<-c(if(t$intercept)"(Intercept)",predictors);p<-length(design)
    raw<-m$scatter+m$mass*outer(m$center,m$center);N<-m$n
    G<-raw[predictors,predictors,drop=FALSE];Xy<-raw[predictors,response];yy<-raw[response,response]
    if(t$intercept){first<-m$mass*m$center[predictors];G<-rbind(c(m$mass,first),cbind(first,G));Xy<-c(m$mass*m$center[response],Xy)}
    dimnames(G)<-list(design,design);names(Xy)<-design
    errors<-.vert_gee_gram_errors(m,design,predictors,response,t$intercept)
    add(attr(m,"traffic"))
    # Cluster sums of the design and the response.
    group<-paste0("groups(",id,")")
    coordinate<-attr(m,"coordinates");sy<-coordinate$scale[[response]];cy<-coordinate$center[[response]]
    text<-function(v)formatC(v,digits=17,format="g")
    expression<-setNames(vapply(c(predictors,response),function(name)
      paste0("I((",name,"-(",text(coordinate$center[[name]]),"))/",text(coordinate$scale[[name]]),")"),character(1)),c(predictors,response))
    pieces<-c(group,paste0(group,":(",expression,")"))
    sums<-.vert_protected_moments(stats::reformulate(pieces,intercept=FALSE),data,conns,fraction=fraction,mode="totals",joint=FALSE)
    add(sums$traffic)
    C<-length(sums$totals)%/%(length(predictors)+2L)
    if(C<2L||C*(length(predictors)+2L)!=length(sums$totals)||length(sums$error)!=length(sums$totals))
      stop("Unexpected cluster moment layout",call.=FALSE)
    totals<-matrix(sums$totals,C);bound<-matrix(sums$error,C)
    nc<-round(totals[,1])
    if(any(abs(totals[,1]-nc)+bound[,1]>=.5))stop("Inconsistent cluster sizes",call.=FALSE)
    S<-cbind(if(t$intercept)nc,totals[,1L+seq_along(predictors),drop=FALSE]);Sy<-totals[,ncol(totals)]
    colnames(S)<-design
    errors$S<-cbind(if(t$intercept)0,bound[,1L+seq_along(predictors),drop=FALSE]);errors$Sy<-bound[,ncol(bound)]
    fit<-.vert_gee_solve(G,Xy,yy,N,S,Sy,nc,corstr)
    # Per-cluster scores at the final coefficients: the response carries the
    # local partial predictors as offsets, so no row-level residual is formed.
    b<-fit$beta;text<-function(v)formatC(v,digits=17,format="g")
    owner<-vapply(moments$columns[-1],`[[`,character(1),"site")
    offsets<-character()
    sites<-names(conns);constant<-if(t$intercept)text(b[1]) else "0"
    for(s in sites) {
      own<-which(owner==s);parts<-if(length(own))paste0(text(b[predictors[own]]),"*",expression[predictors[own]]) else character()
      if(s==sites[1])parts<-c(constant,parts)
      if(length(parts))offsets<-c(offsets,paste0("offset(",paste(parts,collapse="+"),")"))
    }
    if(any(!predictors%in%t$labels))stop("GEE design terms must be plain numeric columns",call.=FALSE)
    score<-.vert_protected_moments(stats::reformulate(c(group,paste0(group,":(",expression[predictors],")"),offsets),response=expression[[response]],intercept=FALSE),
      data,conns,fraction=fraction,mode="score-base",joint=FALSE)
    add(attr(score$moments,"traffic"))
    # terms() orders main effects before interactions: the C group indicators
    # come first, then one block of C columns per predictor.
    sm<-score$moments
    cross<-sm$scatter[-1,1]+sm$mass*sm$center[-1]*sm$center[1]
    if(length(cross)!=C*(length(predictors)+1L))stop("Unexpected cluster score layout",call.=FALSE)
    raw<-attr(sm,"raw.error")
    cross_error<-if(is.null(raw))attr(sm,"quantization")*sqrt(sm$scatter[1,1]/sm$n)*sqrt(diag(sm$scatter)[-1]/sm$n) else raw$second[-1,1]
    cross_error<-cross_error+4*.Machine$double.eps*(abs(sm$scatter[-1,1])+sm$mass*abs(sm$center[-1]*sm$center[1]))
    XR<-matrix(cross,C);eXR<-matrix(cross_error,C)
    if(!t$intercept){XR<-XR[,-1,drop=FALSE];eXR<-eXR[,-1,drop=FALSE]}
    errors$XR<-eXR
    certificate<-.vert_gee_certificate(G,Xy,yy,N,S,Sy,nc,fit,XR,errors,corstr)
    T<-sy*.vert_coordinate_matrix(m,design)
    reported<-if(!is.null(certificate$covariance.error)).vert_coordinate_report(T,b,certificate$covariance,
      sqrt(p)*certificate$coef,certificate$covariance.error) else list(coef=Inf,se=Inf)
    certificate$valid<-certificate$valid&&reported$coef+4*.Machine$double.eps*abs(cy)<=1e-8&&reported$se<=1e-8
    if(certificate$valid)break
    message("Refining the GEE moments to meet the 1e-8 error bound.")
  }
  if(!certificate$valid)stop("The GEE certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
  V<-reported$covariance;dimnames(V)<-list(design,design)
  b<-reported$coefficients;if(t$intercept)b["(Intercept)"]<-b["(Intercept)"]+cy
  certificate$coef<-reported$coef+4*.Machine$double.eps*abs(cy);certificate$se<-reported$se
  alpha<-fit$alpha;phi<-fit$phi*sy^2
  structure(list(coefficients=setNames(b,design),vcov=V,se=sqrt(diag(V)),
    geese=list(alpha=if(corstr=="exchangeable")c(alpha=alpha) else numeric(),gamma=c(`(Intercept)`=phi),
      clusz=nc,ncluster=C,iterations=fit$iterations),corstr=corstr,std.err="san.se",nobs=N,
    family=stats::gaussian(),formula=t$formula,id=id,traffic=traffic,
    coef.error=certificate$coef,se.error=certificate$se,alpha.error=certificate$alpha,scale.error=certificate$scale,
    error.scope="Protected quantization of the released moments and the GEE fixed point; local floating point is bounded, not fully certified"),
    class=c("dsvert_geeglm","geeglm"))
}

#' Gaussian GEE from protected cluster moments
#'
#' Fits \code{geepack::geeglm(formula, family = gaussian, id = id, corstr = corstr)}
#' with robust (sandwich) standard errors from released cluster moments. Each
#' cluster must reach the disclosure threshold; the cohort is the complete
#' aligned cohort.
#' @param formula Model formula with numeric design columns.
#' @param family Only \code{gaussian()} (identity link) here.
#' @param data Aligned table name.
#' @param id Name of the cluster variable (held by one owner).
#' @param corstr "independence" or "exchangeable".
#' @param datasources DataSHIELD connections (two or more owners; three or more use the keyed chain).
#' @export
ds.vert.geeglm <- function(formula,family=stats::gaussian(),data=NULL,id,corstr=c("independence","exchangeable"),datasources=NULL) {
  if(is.character(family))family<-get(family,asNamespace("stats"))()
  if(is.function(family))family<-family()
  if(!identical(family$family,"gaussian")||!identical(family$link,"identity"))stop("This GEE producer fits the Gaussian identity family",call.=FALSE)
  out<-.vert_gee(formula,data,id,match.arg(corstr),datasources);out$call<-match.call();out
}

coef.dsvert_geeglm <- function(object,...)object$coefficients
vcov.dsvert_geeglm <- function(object,...)object$vcov
summary.dsvert_geeglm <- function(object,...) {
  wald<-(object$coefficients/object$se)^2
  table<-cbind(Estimate=object$coefficients,Std.err=object$se,Wald=wald,`Pr(>|W|)`=stats::pchisq(wald,1,lower.tail=FALSE))
  structure(list(coefficients=table,corstr=object$corstr,alpha=object$geese$alpha,scale=object$geese$gamma,
    clusters=object$geese$ncluster,call=object$call),class="summary.dsvert_geeglm")
}
print.summary.dsvert_geeglm <- function(x,...) {
  cat("Gaussian GEE (",x$corstr,") with robust standard errors, ",x$clusters," clusters\n\n",sep="")
  stats::printCoefmat(x$coefficients,P.values=TRUE,has.Pvalue=TRUE,...)
  if(length(x$alpha))cat("\nCorrelation alpha:",format(x$alpha),"\n")
  cat("Scale:",format(x$scale),"\n");invisible(x)
}
print.dsvert_geeglm <- function(x,...){print(summary(x),...);invisible(x)}
