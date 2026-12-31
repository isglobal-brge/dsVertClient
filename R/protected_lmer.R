# Gaussian grouped moments are cross sums of clear local design columns. No
# row membership, mode, or random effect is sent to another owner.
.vert_grouped <- function(formula,data,datasources,fraction=36L) {
  if(!requireNamespace("reformulas",quietly=TRUE))stop("Install reformulas to parse mixed-model formulas",call.=FALSE)
  if(is.character(formula))formula<-stats::as.formula(formula,env=baseenv())
  bars<-reformulas::findbars(formula)
  if(length(bars)!=1L)stop("This grouped producer requires one random-effect grouping term",call.=FALSE)
  fixed<-reformulas::nobars(formula)
  text<-function(x)paste(deparse(x),collapse="")
  random<-stats::as.formula(paste("~",text(bars[[1]][[2]])),env=baseenv())
  rt<-stats::terms(random);slopes<-attr(rt,"term.labels")
  indicator<-paste0("groups(",text(bars[[1]][[3]]),")")
  extra<-c(indicator,paste0(indicator,":(",slopes,")"))[seq_len(1L+length(slopes))]
  augmented<-stats::update.formula(fixed,paste(". ~ . +",paste(extra,collapse=" + ")))
  z<-.vert_protected_moments(augmented,data,datasources,fraction=fraction,joint=FALSE,normalize="all")
  select_recipe<-function(f) {
    recipe<-z$recipe;recipe$terms<-stats::terms(f)
    labels<-vapply(as.list(attr(recipe$terms,"variables"))[-1L],text,character(1))
    index<-match(labels,vapply(recipe$expressions,`[[`,character(1),"label"))
    if(anyNA(index))stop("Incomplete grouped model basis",call.=FALSE)
    recipe$expressions<-recipe$expressions[index];recipe
  }
  fixed_columns<-.vert_expand_columns(select_recipe(fixed),z$prepared)
  random_columns<-.vert_expand_columns(select_recipe(random),z$prepared)
  # The old grouped engine accepts numeric random slopes. Factor slopes need
  # their separate contrast correspondence before this path can release them.
  if(length(random_columns)!=length(slopes))stop("Random factor slopes require their grouped contrast producer",call.=FALSE)
  group_expr<-Filter(function(e)identical(e$label,indicator),z$recipe$expressions)[[1]]
  gid<-group_expr$id
  G<-length(z$prepared[[group_expr$site]]$expressions[[gid]]$one)
  sig<-function(factors)paste(sort(vapply(factors,function(f)paste(f$id,f$code,f$column,sep="/"),character(1))),collapse=";")
  available<-vapply(z$columns,function(col)sig(col$factors),character(1))
  intercept<-attr(rt,"intercept")==1L
  components<-c(if(intercept)list(list()) else list(),lapply(random_columns,`[[`,"factors"))
  if(!length(components))stop("The random design has no columns",call.=FALSE)
  group_indices<-lapply(seq_len(G),function(g) {
    vapply(components,function(fs)match(sig(c(list(list(id=gid,code=1L,column=g)),fs)),available),integer(1))
  })
  if(anyNA(unlist(group_indices)))stop("Incomplete protected grouped moments",call.=FALSE)
  m<-z$moments;raw<-m$scatter+m$mass*outer(m$center,m$center)
  raw<-rbind(c(m$mass,m$mass*m$center),cbind(m$mass*m$center,raw))
  labels<-c("(Intercept)",names(m$center));dimnames(raw)<-list(labels,labels)
  # Entrywise error bounds of raw: per-total bounds where the producer reports
  # them, else its quantization at the columns' RMS scales; plus the rounding
  # of forming raw totals from centered moments.
  eps<-.Machine$double.eps;e<-attr(m,"raw.error")
  if(!is.null(e)){second<-e$second;first<-e$first[names(m$center)];mass<-e$mass} else {
    sd<-sqrt(diag(m$scatter)/m$n);second<-attr(m,"quantization")*outer(sd,sd);first<-0*m$center;mass<-0
  }
  second<-second+4*eps*(abs(m$scatter)+m$mass*abs(outer(m$center,m$center)));first<-first+4*eps*m$mass*abs(m$center)
  error<-rbind(c(mass,first),cbind(first,second));dimnames(error)<-list(labels,labels)
  fixed_names<-vapply(fixed_columns,`[[`,character(1),"name")
  response<-fixed_names[1];predictors<-fixed_names[-1]
  cn<-c(if(attr(stats::terms(fixed),"intercept"))"(Intercept)",predictors)
  indices<-lapply(group_indices,function(i)i+1L)
  group_mean<-vapply(seq_len(G),function(g) {
    i<-match(sig(list(list(id=gid,code=1L,column=g))),available)
    m$center[i]
  },numeric(1))
  sizes<-round(m$mass*group_mean)
  list(XtX=raw[cn,cn,drop=FALSE],Xty=raw[cn,response],yty=raw[response,response],
    n=m$n,sizes=sizes,q=length(components),
    ZtZ=lapply(indices,function(i)raw[i,i,drop=FALSE]),
    ZtXy=lapply(indices,function(i)raw[i,c(cn,response),drop=FALSE]),
    coefficient_names=cn,traffic=attr(m,"traffic"),moments=m,
    random_names=c(if(intercept)"(Intercept)",slopes),fixed=fixed,
    errors=list(XtX=unname(error[cn,cn,drop=FALSE]),Xty=unname(error[cn,response]),yty=unname(error[response,response]),
      ZtZ=lapply(indices,function(i)unname(error[i,i,drop=FALSE])),ZtXy=lapply(indices,function(i)unname(error[i,c(cn,response),drop=FALSE]))))
}

#' Gaussian mixed models from protected grouped moments
#' @importFrom stats logLik
#' @export
ds.vert.lmer <- function(formula,data=NULL,REML=TRUE,control=list(),datasources=NULL) {
  if(!is.logical(REML)||length(REML)!=1L||is.na(REML))stop("REML must be logical",call.=FALSE)
  if(!is.list(control)||length(control)&&
     (is.null(names(control))||any(!names(control)%in%c("tol","maxit"))))
    stop("Supported mixed-model controls are tol and maxit",call.=FALSE)
  tol<-control$tol %||% 1e-12;maxit<-control$maxit %||% 1000L
  if(!is.numeric(tol)||length(tol)!=1L||!is.finite(tol)||tol<=0||
     !is.numeric(maxit)||length(maxit)!=1L||!is.finite(maxit)||maxit<1||maxit!=floor(maxit))
    stop("tol must be positive and maxit a positive integer",call.=FALSE)
  # The certificate decides: a failed bound repeats the grouped moments at a
  # finer quantization, up to 64 fractional bits.
  traffic<-NULL
  for(fraction in c(52L,58L,64L)) {
    s<-.vert_grouped(formula,data,datasources,fraction)
    traffic<-if(is.null(traffic))s$traffic else Map(`+`,traffic,s$traffic)
    fit<-.dsvert_lmm_profile(s,reml=REML,tol=tol,max_iter=maxit)
    if(!isTRUE(fit$converged))stop("The mixed-model likelihood did not converge",call.=FALSE)
    certificate<-.vert_lmm_certificate(s,fit,REML,s$errors)
    coordinate<-attr(s$moments,"coordinates");response<-names(s$moments$center)[1L]
    sy<-coordinate$scale[[response]];cy<-coordinate$center[[response]]
    T<-sy*.vert_coordinate_matrix(s$moments,names(fit$coefficients))
    reported<-if(!is.null(certificate$covariance)).vert_coordinate_report(T,fit$coefficients,fit$covariance,
      certificate$coef,certificate$covariance,certificate$same,certificate$exponent) else list(coef=Inf,se=Inf)
    certificate$valid<-certificate$valid&&reported$coef<=1e-8&&reported$se<=1e-8
    if(certificate$valid)break
    message("Refining the grouped moments to meet the 1e-8 error bound.")
  }
  if(!certificate$valid)stop("The mixed-model certificate could not meet the numerical error bound. Check for nearly redundant columns or extreme weights and refit; if this persists, ask the administrator to update dsVert.",call.=FALSE)
  fit$coefficients<-reported$coefficients
  if("(Intercept)"%in%names(fit$coefficients))fit$coefficients["(Intercept)"]<-fit$coefficients["(Intercept)"]+cy
  fit$covariance<-reported$covariance;fit$std_errors<-sqrt(diag(fit$covariance))
  fit$sigma2<-fit$sigma2*sy^2;fit$random_covariance<-fit$random_covariance*sy^2
  df<-s$n-if(REML)length(fit$coefficients) else 0L
  jacobian<-2*df*log(sy)+if(REML)2*sum(log(coordinate$scale[intersect(names(fit$coefficients),names(coordinate$scale))])) else 0
  fit$criterion<-fit$criterion+jacobian
  certificate$coef<-reported$coef+4*.Machine$double.eps*abs(cy);certificate$se<-reported$se
  certificate$loglik<-certificate$loglik+8*.Machine$double.eps*(abs(fit$criterion)+abs(jacobian))
  dimnames(fit$random_covariance)<-list(s$random_names,s$random_names)
  fit$se<-fit$std_errors;fit$nobs<-s$n;fit$REML<-REML;fit$traffic<-traffic;fit$profiles<-attr(s$moments,"profiles")
  fit$logLik<--fit$criterion/2;fit$formula<-formula;fit$call<-match.call()
  fit$coef.error<-certificate$coef;fit$se.error<-certificate$se;fit$logLik.error<-certificate$loglik;fit$theta.error<-certificate$theta
  fit$error.scope<-"Protected grouped-moment quantization and the profiled optimum; local floating point is bounded, not fully certified"
  class(fit)<-"dsvert_lmer";fit
}
coef.dsvert_lmer <- function(object,...)object$coefficients
vcov.dsvert_lmer <- function(object,...)object$covariance
nobs.dsvert_lmer <- function(object,...)object$nobs
logLik.dsvert_lmer <- function(object,...)structure(object$logLik,
  df=length(object$coefficients)+1L+nrow(object$random_covariance)*(nrow(object$random_covariance)+1L)/2,
  nobs=object$nobs,class="logLik")
print.dsvert_lmer <- function(x,...) {
  cat("Gaussian mixed model from protected grouped moments\n")
  print(x$coefficients);invisible(x)
}

# Profiled Gaussian (RE)ML pieces in the lower-triangular relative factor L,
# written with plain transposes so that complex L continues them analytically.
# aug = [X y]'V^-1[X y] with V = I + Z L L' Z', from the grouped moments.
.vert_lmm_pieces <- function(s,L) {
  p<-ncol(s$XtX);q<-s$q
  aug<-rbind(cbind(s$XtX,s$Xty),c(s$Xty,s$yty));groups<-vector("list",length(s$sizes))
  for(g in seq_along(s$sizes)) {
    P<-s$ZtZ[[g]];Z<-s$ZtXy[[g]]
    Hi<-solve(diag(q)+t(L)%*%P%*%L);V<-L%*%Hi;B<-V%*%t(L)
    aug<-aug-t(Z)%*%B%*%Z;groups[[g]]<-list(P=P,Z=Z,Hi=Hi,V=V,B=B)
  }
  A<-aug[seq_len(p),seq_len(p),drop=FALSE];b<-aug[seq_len(p),p+1L]
  Ai<-solve(A);beta<-drop(Ai%*%b)
  list(aug=aug,A=A,Ai=Ai,b=b,beta=beta,rss=aug[p+1L,p+1L]-sum(beta*b),groups=groups)
}

# The criterion's gradient in L (the profile score of .dsvert_lmm_profile),
# and the size of its terms for the floating-point allowance.
.vert_lmm_gradient <- function(s,L,reml,pieces=.vert_lmm_pieces(s,L)) {
  p<-ncol(s$XtX);q<-s$q;df<-s$n-if(reml)p else 0;sigma2<-pieces$rss/df;grad<-matrix(0,q,q);gross<-0
  for(z in pieces$groups) {
    U<-diag(q)-z$B%*%z$P;zx<-z$Z[,seq_len(p),drop=FALSE];r<-z$Z[,p+1L,drop=FALSE]-zx%*%pieces$beta
    C<-r%*%t(r)/sigma2;if(reml)C<-C+zx%*%pieces$Ai%*%t(zx)
    one<-z$P%*%z$V;two<-t(U)%*%C%*%z$V
    grad<-grad+2*(one-two);gross<-gross+2*(sum(abs(one))+sum(abs(t(U))%*%abs(C)%*%abs(z$V)))
  }
  structure(grad,gross=gross)
}

# Certificate of a profiled lmer fit against the exact grouped moments, which
# the released ones match within entrywise bounds (errors). With V = I+ZSZ',
# S = LL', a change E of S (complex too) gives V' = V^(1/2)(I+K)V^(1/2) with
# ||K|| <= kappa = max_g ||R_g^(1/2) E R_g^(1/2)||, R_g = P_g(I+S P_g)^-1, and
# since L'R_g L = I-H_g^-1 <= I, kappa <= 2 sqrt(R) rho + R rho^2 for
# ||dL|| <= rho. Then [X y]'V^-1[X y], its X block and det V move by
# relative factors (psi = kappa/(1-kappa)), which bounds the criterion on a
# complex ball; Cauchy's estimates give the data error of the score and
# Hessian and a third-derivative bound. The score over the curvature then
# bounds the distance to the exact minimiser (strong convexity on that ball),
# and the same relative factors bound the fixed effects and their errors.
.vert_lmm_certificate <- function(s,fit,reml,errors,goal=1e-8) {
  eps<-.Machine$double.eps;q<-s$q;p<-ncol(s$XtX);df<-s$n-if(reml)p else 0;G<-length(s$sizes)
  fail<-list(valid=FALSE,coef=Inf,se=Inf,loglik=Inf,theta=Inf)
  L<-fit$theta;index<-which(lower.tri(matrix(0,q,q),diag=TRUE));m<-length(index)
  if(!is.matrix(L)||any(dim(L)!=q)||any(!is.finite(L)))return(fail)
  two<-function(x)if(!length(x))0 else norm(as.matrix(x),"2")
  bound_inverse<-function(a,ai){res<-two(diag(nrow(a))-a%*%ai);if(is.finite(res)&&res<1)two(ai)/(1-res) else Inf}
  z<-.vert_lmm_pieces(s,L);S<-L%*%t(L);l<-two(L)
  # Released moments: norms of their entrywise error bounds.
  eW<-sqrt(sum(errors$XtX^2)+2*sum(errors$Xty^2)+errors$yty^2)
  eP<-vapply(errors$ZtZ,function(x)sqrt(sum(x^2)),numeric(1));eZ<-vapply(errors$ZtXy,function(x)sqrt(sum(x^2)),numeric(1))
  nZ<-vapply(z$groups,function(g)two(g$Z),numeric(1))+eZ;nB<-vapply(z$groups,function(g)two(g$B),numeric(1))
  # ||P_g^-1||: B moves by at most psi ||P^-1|| when V does by psi (ZB'Z'-ZBZ' = V^-1-V'^-1).
  nPi<-vapply(z$groups,function(g){r<-tryCatch(bound_inverse(g$P,solve(g$P)),error=function(e)Inf);r},numeric(1))
  nAi<-bound_inverse(z$A,z$Ai);nAugi<-tryCatch(bound_inverse(z$aug,solve(z$aug)),error=function(e)Inf)
  if(!is.finite(nAi)||!is.finite(nAugi)||!is.finite(z$rss)||z$rss<=0)return(fail)
  # Released to exact moments at the returned L: B' - B = -B' dP B.
  data_A<-function(nb,scale=1) {
    ep<-scale*eP;ez<-scale*eZ
    dB<-nb^2*ep/(1-nb*ep);if(any(!is.finite(dB)|nb*ep>=.5))return(Inf)
    scale*eW+sum((2*nZ*ez+ez^2)*(nb+dB)+nZ^2*dB)
  }
  dA<-data_A(nB);if(!is.finite(dA)||nAugi*dA>=.25)return(fail)
  nAugi_star<-nAugi/(1-nAugi*dA);nAi_star<-nAi/(1-nAi*dA);nB_star<-nB+nB^2*eP/(1-nB*eP)
  zeta0<-nAugi*dA/(1-nAugi*dA);rss_low<-z$rss/(1+zeta0);rss_high<-z$rss/(1-zeta0)
  # R_g = P_g(I+S P_g)^-1 at the exact moments: R(P+D)-R(P) = (I+P'S)^-1 D (I+SP)^-1.
  R<-vapply(seq_len(G),function(g) {
    P<-z$groups[[g]]$P;n1<-two(solve(diag(q)+P%*%S));shrink<-1-n1*eP[g]*two(S)
    if(shrink<=0)return(Inf)
    two(P%*%solve(diag(q)+S%*%P))+n1^2*eP[g]/shrink
  },numeric(1))
  top<-max(R);if(!is.finite(top)||top<=0)return(fail)
  kappa<-function(rho)2*sqrt(top)*rho+top*rho^2
  # |d(L+dL) - d(L)| at the exact moments for complex ||dL|| <= rho.
  theta_move<-function(rho) {
    k<-kappa(rho);if(k>=1/3)return(Inf);psi<-k/(1-k)
    -df*log1p(-psi/(1-psi))-(if(reml)p else 0)*log1p(-psi)-G*q*log1p(-k)
  }
  # |d at the released moments - d at the exact ones| for complex L within rho,
  # or for moments within scale times the released errors of the exact ones.
  data_move<-function(rho,scale=1) {
    k<-kappa(rho);if(k>=1/4)return(Inf);psi<-k/(1-k);lr<-l+rho
    nb<-pmin(nB_star+psi*nPi,lr^2*(1+lr^2*R/(1-k)))
    dA<-data_A(nb,scale);if(!is.finite(dA))return(Inf)
    pd<-nAugi_star*dA;if(psi+pd>=1)return(Inf)
    zeta<-pd/((1-psi)*(1-psi-pd))/(1-psi/(1-psi));if(zeta>=.5)return(Inf)
    px<-nAi_star*dA/(1-psi);cond<-(1+lr^2*R/(1-k))*lr^2*scale*eP
    if(px>=.5||any(cond>=.5))return(Inf)
    -df*log1p(-zeta)-(if(reml)p else 0)*log1p(-px)-sum(q*log1p(-cond))
  }
  # kappa(limit) = 1/4: the largest radius where every bound holds.
  limit<-(sqrt(5)-2)/(2*sqrt(top))
  rho<-limit*(1-1e-9);best<-Inf;chosen<-NA_real_
  for(trial in rho*2^-(0:6)){move<-data_move(trial);if(is.finite(move)&&move/trial<best){best<-move/trial;chosen<-trial}}
  if(!is.finite(best))return(fail)
  rho<-chosen;md<-data_move(rho)
  grad<-.vert_lmm_gradient(s,L,reml,z);F<-grad[index]
  # The score's data error to first order, by complex steps on each released
  # moment; the rest (Cauchy in a data direction t, |t| <= tau) is at most
  # sup|score(t)-score(0)|/(tau(tau-1)), itself bounded by the data moves.
  sensitivity<-rep(0,m);hd<-1e-20
  step<-function(field,i,j=NULL,g=NULL,bound) {
    if(!is.finite(bound)||bound==0)return(invisible(NULL))
    t<-s
    if(is.null(g)) {
      x<-t[[field]]+0i;if(is.null(j))x[i]<-x[i]+1i*hd else {x[i,j]<-x[i,j]+1i*hd;if(i!=j)x[j,i]<-x[j,i]+1i*hd};t[[field]]<-x
    } else {
      x<-t[[field]][[g]]+0i;x[i,j]<-x[i,j]+1i*hd;if(field=="ZtZ"&&i!=j)x[j,i]<-x[j,i]+1i*hd;t[[field]][[g]]<-x
    }
    sensitivity<<-sensitivity+abs(Im(.vert_lmm_gradient(t,L,reml)[index])/hd)*bound
    invisible(NULL)
  }
  for(i in seq_len(p))for(j in seq_len(i))step("XtX",i,j,bound=errors$XtX[i,j])
  for(i in seq_len(p))step("Xty",i,bound=errors$Xty[i])
  step("yty",1L,bound=errors$yty)
  for(g in seq_len(G)) {
    for(i in seq_len(q))for(j in seq_len(i))step("ZtZ",i,j,g,errors$ZtZ[[g]][i,j])
    for(i in seq_len(q))for(j in seq_len(p+1L))step("ZtXy",i,j,g,errors$ZtXy[[g]][i,j])
  }
  tau<-NA_real_
  for(trial in 10^(6:2))if(is.finite(data_move(rho,trial+1))){tau<-trial;break}
  if(is.na(tau))return(fail)
  rest<-(data_move(rho,tau+1)+md)/rho/(tau*(tau-1))
  h<-1e-20*max(1,l);H<-matrix(0,m,m)
  for(j in seq_len(m)) {
    E<-matrix(0,q,q);E[index[j]]<-1
    H[,j]<-Im(.vert_lmm_gradient(s,L+1i*h*E,reml)[index])/h
  }
  H<-(H+t(H))/2
  fpF<-64*eps*attr(grad,"gross");fpH<-1e3*eps*max(1,sqrt(sum(H^2)))
  score<-sqrt(sum((abs(F)+fpF+pmin(md/rho,sensitivity+rest))^2))
  ev<-eigen(H,symmetric=TRUE,only.values=TRUE)$values
  mu<-min(ev)-64*eps*max(abs(ev))-2*md/rho^2-fpH
  if(!is.finite(mu)||mu<=0)return(fail)
  r<-2*score/mu
  third<-limit-r;if(third<=0)return(fail)
  gamma<-12*theta_move(r+third)/third^3
  if(!is.finite(gamma)||gamma*r>mu/2)return(fail)
  # Fixed effects and their covariance at the exact minimiser, L within r.
  k<-kappa(r);psi<-k/(1-k)
  beta_theta<-sqrt(nAi_star)*psi*sqrt(rss_high)/(1-psi)
  residual<-sqrt(sum((z$b-drop(z$A%*%fit$coefficients))^2))+(p+2)*eps*sqrt(sum((abs(z$A)%*%abs(fit$coefficients)+abs(z$b))^2))
  beta_data<-nAi*(dA*(1+sqrt(sum(fit$coefficients^2)))+residual)/(1-nAi*dA)
  coef<-beta_theta+beta_data
  variance<-diag(fit$covariance);sigma2<-z$rss/df;dAi<-nAi^2*dA/(1-nAi*dA)
  dcov<-(rss_high-z$rss)/df*(nAi+dAi)+sigma2*dAi+sigma2*nAi*two(diag(p)-z$A%*%z$Ai)+two(fit$covariance-sigma2*z$Ai)
  se_data<-max(ifelse(variance>dcov,dcov/(sqrt(variance)+sqrt(pmax(0,variance-dcov))),sqrt(dcov)))
  se<-se_data+(sqrt(max(variance))+se_data)*(sqrt((1+k)/(1-k))-1)
  loglik<-(score*r+data_move(0))/2
  valid<-coef<=goal&&se<=goal
  list(valid=isTRUE(valid),coef=coef,se=se,loglik=loglik,theta=r,score=score,curvature=mu,third=gamma,
    covariance=dcov+(two(fit$covariance)+dcov)*2*k/(1-k),same=dcov,exponent=log((1+k)/(1-k)))
}
