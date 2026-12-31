# Profile the exact Gaussian likelihood using globally and locally guarded
# sufficient statistics. This routine has no row-level input or prediction.
.dsvert_lmm_profile <- function(statistics, reml = TRUE, tol = 1e-6,
    max_iter = 300L, sigma_b2_override = NULL) {
  s <- statistics; p <- ncol(s$XtX); df <- s$n - if (reml) p else 0L
  q <- s$q
  evaluate <- function(L, fixed_sigma2 = NULL) {
    A <- s$XtX; rhs <- s$Xty; yy <- s$yty; logdet <- 0
    for (g in seq_along(s$sizes)) {
      H <- diag(q) + crossprod(L, s$ZtZ[[g]] %*% L)
      M <- L %*% solve(H, t(L))
      zx <- s$ZtXy[[g]][, seq_len(p), drop = FALSE]
      zy <- s$ZtXy[[g]][, p + 1L, drop = FALSE]
      A <- A - crossprod(zx, M %*% zx)
      rhs <- rhs - drop(crossprod(zx, M %*% zy))
      yy <- yy - drop(crossprod(zy, M %*% zy))
      logdet <- logdet + as.numeric(determinant(H, logarithm = TRUE)$modulus)
    }
    beta <- drop(solve(A, rhs)); rss <- yy - sum(beta * rhs)
    if (!is.finite(rss) || rss <= 0) stop("Invalid residual information", call. = FALSE)
    sigma2 <- if (is.null(fixed_sigma2)) rss / df else fixed_sigma2
    criterion <- df * log(2*pi*sigma2) + rss/sigma2 + logdet
    if (reml) criterion <- criterion + as.numeric(determinant(A, logarithm = TRUE)$modulus)
    list(coefficients = stats::setNames(beta, s$coefficient_names),
      covariance = sigma2 * solve(A), sigma2 = sigma2,
      random_covariance = sigma2 * tcrossprod(L), criterion = criterion)
  }
  evaluations <- 0L
  objective <- function(L, sigma2 = NULL) {
    evaluations <<- evaluations + 1L
    tryCatch(evaluate(L, sigma2)$criterion, error = function(e) .Machine$double.xmax/100)
  }
  # Analytic profile derivative. This differentiates the Gaussian likelihood
  # of the released moments; it never constructs fitted values or group rows.
  gradient <- function(L) {
    fit <- evaluate(L)
    grad <- matrix(0,q,q)
    inverse <- fit$covariance/fit$sigma2
    for(g in seq_along(s$sizes)) {
      Z <- s$ZtZ[[g]]
      V <- L %*% solve(diag(q)+crossprod(L,Z%*%L))
      M <- V %*% t(L)
      U <- diag(q)-M%*%Z
      zx <- s$ZtXy[[g]][,seq_len(p),drop=FALSE]
      r <- s$ZtXy[[g]][,p+1L,drop=FALSE]-zx%*%fit$coefficients
      C <- tcrossprod(r)/fit$sigma2
      if(reml)C<-C+zx%*%inverse%*%t(zx)
      grad<-grad+2*(Z%*%V-t(U)%*%C%*%V)
    }
    grad
  }
  if (!is.null(sigma_b2_override)) {
    if (q != 1L || length(sigma_b2_override) != 1L ||
        !is.finite(sigma_b2_override) || sigma_b2_override < 0)
      stop("A fixed between-group variance requires a nonnegative scalar random-intercept variance", call. = FALSE)
    scale <- s$yty/s$n
    opt <- optimize(function(v) objective(matrix(sqrt(sigma_b2_override/exp(v)),1), exp(v)),
      log(scale) + c(-20,20), tol = tol)
    fit <- evaluate(matrix(sqrt(sigma_b2_override/exp(opt$minimum)),1), exp(opt$minimum))
    fit$theta <- matrix(sqrt(sigma_b2_override/exp(opt$minimum)),1)
    converged <- TRUE
  } else if (q == 1L) {
    score <- function(v) {
      f <- evaluate(matrix(sqrt(v),1))
      inverse <- f$covariance/f$sigma2
      total <- 0
      for(g in seq_along(s$sizes)) {
        z <- s$ZtZ[[g]][1,1];h<-1+v*z
        zx <- s$ZtXy[[g]][,seq_len(p),drop=FALSE]
        r <- drop(s$ZtXy[[g]][,p+1L]-zx%*%f$coefficients)
        c <- r*r/f$sigma2
        if(reml)c<-c+drop(zx%*%inverse%*%t(zx))
        total<-total+z/h-c/h^2
      }
      total
    }
    variance<-0
    if(score(0)<0) {
      upper<-1;refine<-.vert_refinement("The random-effect variance search",128L)
      while(score(upper)<0) {
        refine()
        upper<-upper*4
        if(!is.finite(upper))stop("The random-effect variance is unbounded",call.=FALSE)
      }
      variance<-stats::uniroot(score,c(0,upper),tol=max(.Machine$double.eps,tol),maxiter=max_iter,check.conv=TRUE)$root
    }
    fit<-evaluate(matrix(sqrt(variance),1));fit$theta<-matrix(sqrt(variance),1);converged<-TRUE
  } else {
    index <- which(lower.tri(matrix(0,q,q), diag = TRUE), arr.ind = TRUE)
    unpack <- function(par) { L <- matrix(0,q,q); L[index] <- par; L }
    start <- diag(q)[index] * .3
    lower<-ifelse(index[,1]==index[,2],0,-Inf)
    opt <- stats::nlminb(start,function(par)objective(unpack(par)),
      gradient=function(par)gradient(unpack(par))[index],lower=lower,
      control=list(rel.tol=max(.Machine$double.eps,tol),x.tol=max(.Machine$double.eps,tol),
        iter.max=max_iter,eval.max=10L*max_iter))
    # PORT can stop on objective resolution before the covariance score has
    # converged. Refine the analytic score itself with damped Newton steps.
    par<-opt$par;gr<-function(x)gradient(unpack(x))[index]
    projected<-function(x,g) {
      active<-is.finite(lower)&x<=lower+64*.Machine$double.eps*pmax(1,abs(x))&g>0
      g[active]<-0;g
    }
    converged<-FALSE
    for(iteration in seq_len(max_iter)) {
      value<-objective(unpack(par));g<-gr(par);pg<-projected(par,g)
      goal<-max(1e-10,64*.Machine$double.eps*max(1,abs(value)))
      if(max(abs(pg)*pmax(1,abs(par)))<=goal){converged<-TRUE;break}
      free<-which(pg!=0)
      h<-.Machine$double.eps^(1/3)*pmax(1,abs(par))
      H<-vapply(free,function(j) {
        a<-b<-par;a[j]<-a[j]+h[j];b[j]<-b[j]-h[j]
        (gr(a)[free]-gr(b)[free])/(2*h[j])
      },numeric(length(free)))
      H<-matrix(H,length(free),length(free));H<-(H+t(H))/2
      direction<-tryCatch(-solve(H,pg[free]),error=function(e)NULL)
      if(is.null(direction)||sum(direction*pg[free])>=0)direction<--pg[free]/max(1,sum(abs(pg[free])))
      step<-rep(0,length(par));step[free]<-direction;factor<-1;accepted<-FALSE
      while(factor>.Machine$double.eps) {
        trial<-pmax(lower,par+factor*step)
        tg<-projected(trial,gr(trial))
        if(objective(unpack(trial))<=value+goal&&sum(tg^2)<sum(pg^2)) {
          par<-trial;accepted<-TRUE;break
        }
        factor<-factor/2
      }
      if(!accepted)break
    }
    fit <- evaluate(unpack(par));fit$theta<-unpack(par)
    fit$optimizer.score<-max(abs(projected(par,gr(par)))*pmax(1,abs(par)))
  }
  dimnames(fit$covariance) <- list(s$coefficient_names, s$coefficient_names)
  fit$std_errors <- sqrt(diag(fit$covariance)); fit$converged <- converged
  fit$iterations <- evaluations
  fit
}

