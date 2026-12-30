# Multiply two stored share vectors without opening either input or output.
.dsvert_shared_product <- function(x_key, y_key, output_key, n, ring,
    conns, parties, transport_pks, session_id) {
  ring <- as.integer(ring); fb <- if (ring == 127L) 50L else 20L
  aggregate <- function(conns, expr) .dsvert_aggregate_strict(conns, expr)
  send <- function(blob, key, conn_idx) .dsvert_store_transfer_or_legacy(
    blob, key, conns[conn_idx], session_id, producer_conns = conns)
  if (ring == 127L) {
    .ring127_vecmul(x_key, y_key, output_key, n, conns,
      match(parties[[1L]], names(conns)), parties, names(conns),
      parties[[1L]], parties[[2L]], transport_pks, session_id, aggregate, send)
    return(invisible(output_key))
  }
  indices <- match(parties, names(conns)); selected <- conns[indices]
  .ot_beaver_prepare_vecmul(datasources = conns, party_conns = indices,
    party_names = parties, transport_pks = transport_pks,
    session_id = session_id, n = n, ring = ring,
    .dsAgg = aggregate, .sendBlob = send)
  calls <- stats::setNames(lapply(seq_along(parties), function(i) call(name = "k2BeaverVecmulR1DS", peer_pk = transport_pks[[parties[[3L-i]]]],
    x_key = x_key, y_key = y_key, n = as.numeric(n), session_id = session_id,
    frac_bits = fb, ring = ring)), parties)
  first <- aggregate(selected, calls)
  for (i in seq_along(parties)) send(first[[i]]$peer_blob,
    first[[i]]$peer_transfer, indices[[3L-i]])
  calls <- stats::setNames(lapply(seq_along(parties), function(i) call(name = "k2BeaverVecmulR2DS", is_party0 = i == 1L, peer_name = parties[[3L-i]], x_key = x_key,
    y_key = y_key, output_key = output_key, n = as.numeric(n),
    session_id = session_id, frac_bits = fb, ring = ring)), parties)
  aggregate(selected, calls)
  invisible(output_key)
}

.dsvert_open_sum <- function(key, conns, parties, session_id, ring) {
  tag <- paste0("ring", ring); fb <- if (ring == 127L) 50L else 20L
  result <- .dsvert_aggregate_strict(conns[parties], call(name = "k2BeaverSumShareDS",
    source_key = key, session_id = session_id, frac_bits = fb, ring = tag))
  value <- dsVert:::.callMpcTool("k2-ring63-aggregate", list(
    share_a = result[[1L]]$sum_share_fp, share_b = result[[2L]]$sum_share_fp,
    frac_bits = fb, ring = tag))$values
  as.numeric(value[[1L]])
}

.dsvert_grouped_normal_statistics <- function(formula, data, cluster_col,
    random_slopes, conns, ring) {
  parties <- names(conns)
  if (length(parties) > 2L)
    return(.dsvert_grouped_normal_statistics_many(formula, data, cluster_col,
      random_slopes, conns, ring))
  if (length(parties) != 2L) stop("At least two computation peers are required", call. = FALSE)
  y <- .ds_gee_extract_lhs(formula)
  owner <- .ds_gee_find_server_holding(conns, parties, data, y)
  if (is.null(owner)) stop("Outcome column is unavailable", call. = FALSE)
  peer <- setdiff(parties, owner)
  terms <- attr(stats::terms(formula), "term.labels")
  columns <- lapply(parties, function(s) .dsvert_aggregate_strict(
    conns[s], call(name = "dsvertColNamesDS", data_name = data))[[1L]]$columns)
  names(columns) <- parties
  mapping <- lapply(columns, function(z) intersect(terms, z))
  if (!setequal(unlist(mapping, use.names = FALSE), terms) ||
      anyDuplicated(unlist(mapping, use.names = FALSE)))
    stop("Fixed effects must identify unique numeric columns", call. = FALSE)
  if (!all(c(cluster_col, random_slopes) %in% columns[[owner]]))
    stop("Cluster and random-slope columns must be owned with the outcome", call. = FALSE)
  session_id <- .mpc_session_id()
  on.exit(try(.dsvert_aggregate_strict(conns,
    call(name = "mpcCleanupDS", session_id = session_id)), silent = TRUE), add = TRUE)
  pks <- .dsvert_setup_peer_transport(conns, parties, parties, session_id)
  .dsvert_aggregate_strict(conns,
    call(name = "k2SeedSingleClusterDS", data_name = data, session_id = session_id))
  normal <- .ds_vertLMM_closed_form(conns, parties, owner, peer, data, y,
    mapping[[owner]], mapping[[peer]], 0, pks, session_id,
    share_scale = 1, standardize = FALSE, ring = paste0("ring", ring), resident = FALSE)
  group <- .dsvert_aggregate_strict(conns[owner], call(name = "dsvertGroupDesignShareDS",
    data_name = data, cluster_col = cluster_col, z_columns = random_slopes,
    peer_pk = pks[[peer]], session_id = session_id, ring = ring))[[1L]]
  .dsvert_store_blob(group$peer_blob, "group_design_blob", conns[peer], session_id)
  .dsvert_aggregate_strict(conns[peer], call(name = "dsvertGroupDesignReceiveDS", session_id = session_id))
  coefficient_names <- names(normal$coefficients)
  share_names <- coefficient_names
  share_names[share_names == "(Intercept)"] <- "dsvertlmmint"
  share_names <- c(share_names, paste0(y, ".Y"))
  G <- length(group$sizes); q <- group$q
  ZtXy <- lapply(seq_len(G), function(g) matrix(0, q, length(share_names)))
  for (g in seq_len(G)) for (j in seq_len(q)) for (v in seq_along(share_names)) {
    .dsvert_shared_product(paste0("group_design_", g, "_", j),
      paste0("lmm_gram_col_", share_names[[v]]), "group_moment_product",
      normal$n, ring, conns, c(owner, peer), pks, session_id)
    ZtXy[[g]][j, v] <- .dsvert_open_sum("group_moment_product", conns,
      c(owner, peer), session_id, ring)
  }
  list(XtX = normal$XtX, Xty = normal$Xty, yty = normal$yty,
    n = normal$n, sizes = as.integer(group$sizes), q = q,
    ZtZ = lapply(group$ZtZ, as.matrix), ZtXy = ZtXy,
    coefficient_names = coefficient_names)
}

# Each pair uses a distinct authenticated session. Only aggregate blocks are
# combined across pairs, so a third custodian never receives a raw column.
.dsvert_lmm_gram_pair <- function(data, response, mapping, conns, ring,
                                   source_session_id = NULL) {
  parties <- names(conns); owner <- parties[[1L]]; peer <- parties[[2L]]
  session_id <- .mpc_session_id()
  on.exit(try(.dsvert_aggregate_strict(conns,
    call(name = "mpcCleanupDS", session_id = session_id)), silent = TRUE), add = TRUE)
  keys <- .dsvert_setup_peer_transport(conns, parties, parties, session_id)
  .dsvert_aggregate_strict(conns,
    call(name = "k2SeedSingleClusterDS", data_name = data, session_id = session_id,
      source_session_id = source_session_id))
  .ds_vertLMM_closed_form(conns, parties, owner, peer, data, response,
    mapping[[owner]], mapping[[peer]], 0, keys, session_id,
    share_scale = 1, standardize = FALSE, ring = paste0("ring", ring), resident = TRUE)
}

.dsvert_grouped_normal_statistics_many <- function(formula, data, cluster_col,
    random_slopes, conns, ring) {
  parties <- names(conns); response <- .ds_gee_extract_lhs(formula)
  terms <- attr(stats::terms(formula), "term.labels")
  columns <- lapply(parties, function(site) .dsvert_aggregate_strict(conns[site],
    call(name = "dsvertColNamesDS", data_name = data))[[1L]]$columns)
  names(columns) <- parties
  owners <- parties[vapply(columns, function(z) response %in% z, logical(1L))]
  if (length(owners) != 1L) stop("Outcome must have one custodian", call. = FALSE)
  owner <- owners[[1L]]; peers <- setdiff(parties, owner)
  mapping <- lapply(columns, function(z) intersect(terms, z))
  if (!setequal(unlist(mapping, use.names = FALSE), terms) ||
      anyDuplicated(unlist(mapping, use.names = FALSE)))
    stop("Fixed effects must identify unique numeric columns", call. = FALSE)
  coefficient_names <- c("(Intercept)", terms); p <- length(coefficient_names)
  out <- NULL
  for (peer in peers) {
    selected <- c(owner, peer)
    local_formula <- stats::reformulate(unlist(mapping[selected], use.names = FALSE), response)
    block <- .dsvert_grouped_normal_statistics(local_formula, data, cluster_col,
      random_slopes, conns[selected], ring)
    if (is.null(out)) {
      out <- block
      out$coefficient_names <- coefficient_names
      out$XtX <- matrix(NA_real_, p, p, dimnames = list(coefficient_names, coefficient_names))
      out$Xty <- stats::setNames(rep(NA_real_, p), coefficient_names)
      out$ZtXy <- lapply(block$sizes, function(size) matrix(NA_real_, block$q, p + 1L))
    } else if (!identical(out$n, block$n) || !identical(out$sizes, block$sizes) ||
               !isTRUE(all.equal(out$ZtZ, block$ZtZ, tolerance = 0))) {
      stop("Pairwise grouped analyses disagree on the common cohort", call. = FALSE)
    }
    index <- match(block$coefficient_names, coefficient_names)
    out$XtX[index, index] <- block$XtX
    out$Xty[index] <- block$Xty
    for (g in seq_along(out$sizes))
      out$ZtXy[[g]][, c(index, p + 1L)] <- block$ZtXy[[g]]
  }
  if (length(peers) > 1L) for (pair in utils::combn(peers, 2L, simplify = FALSE)) {
    if (!length(mapping[[pair[[1L]]]]) || !length(mapping[[pair[[2L]]]])) next
    pivot <- mapping[[pair[[1L]]]][[1L]]
    local_mapping <- mapping[pair]
    local_mapping[[1L]] <- setdiff(local_mapping[[1L]], pivot)
    block <- .dsvert_lmm_gram_pair(data, pivot, local_mapping, conns[pair], ring)
    block_names <- c(names(block$coefficients), pivot)
    augmented <- rbind(cbind(block$XtX, block$Xty), c(block$Xty, block$yty))
    index <- match(block_names, coefficient_names)
    out$XtX[index, index] <- augmented
  }
  if (anyNA(out$XtX) || anyNA(out$Xty) || any(vapply(out$ZtXy, anyNA, logical(1L))))
    stop("Incomplete mixed-model sufficient statistics", call. = FALSE)
  out
}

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
      upper<-1
      while(score(upper)<0) {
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

.dsvert_secure_group_sums <- function(key, conns, parties, pks, session_id, ring,
                                      retain_key = NULL) {
  meta <- .dsvert_aggregate_strict(conns[parties],
    call(name = "dsvertGroupInfoDS", session_id = session_id))
  if (!identical(meta[[1L]], meta[[2L]]) || meta[[1L]]$ring != ring)
    stop("Computation peers disagree on grouped-design dimensions", call. = FALSE)
  sizes <- meta[[1L]]$sizes; n <- meta[[1L]]$n
  if (n > 65536L) return(.dsvert_group_sums_products(key,conns,parties,pks,
    session_id,ring,sizes,n,retain_key))
  aggregate <- function(conns, expr) .dsvert_aggregate_strict(conns, expr)
  send <- function(blob, contract, conn_idx) .dsvert_store_transfer_or_legacy(
    blob, contract, conns[conn_idx], session_id, producer_conns=conns)
  output_key <- "group_sum_complete"
  block <- max(1L,min(16L,floor(65536/n)))
  for (start in seq.int(1L,length(sizes),by=block)) {
    count <- min(block,length(sizes)-start+1L)
    operation <- make.names(paste0("group_",.dsvert_uuid4()))
    roles <- aggregate(conns[parties],call(name="dsvertGroupSumPrepareDS",
      source_key=key,output_key=output_key,start=start,count=count,operation_id=operation,session_id=session_id))
    owner <- parties[vapply(roles,function(x)isTRUE(x$owner),logical(1L))]
    if (length(owner) != 1L) stop("Group membership must have exactly one custodian",call.=FALSE)
    peer <- setdiff(parties,owner)
    .iknp_beaver_direction(conns,match(peer,names(conns)),match(owner,names(conns)),
      x_key=".__group_inputs",y_key=".__group_choices",
      output_sender_key=".__group_cross",output_receiver_key=".__group_cross",
      iknp_key=operation,
      n=as.integer(n*count),ring=ring,session_id=session_id,
      sender_name=peer,receiver_name=owner,sender_pk=pks[[peer]],receiver_pk=pks[[owner]],
      .dsAgg=aggregate,.sendBlob=send)
    aggregate(conns[parties],call(name="dsvertGroupSumCommitDS",session_id=session_id))
  }
  parts <- aggregate(conns[parties],call(name="dsvertGroupSumResultDS",
    source_key=output_key,retain_key=retain_key,session_id=session_id))
  if (!identical(parts[[1L]]$sizes,sizes) || !identical(parts[[2L]]$sizes,sizes) ||
      parts[[1L]]$ring != ring || parts[[2L]]$ring != ring)
    stop("Group aggregate dimensions changed",call.=FALSE)
  values <- dsVert:::.callMpcTool("k2-ring63-aggregate",list(
    share_a=parts[[1L]]$share,share_b=parts[[2L]]$share,ring=paste0("ring",ring),
    frac_bits=if(ring==127L)50L else 20L))$values
  list(values=as.numeric(values),sizes=sizes,cluster_sizes=sizes)
}

# Preserve the existing large-cohort route beyond the bounded selector block.
.dsvert_group_sums_products <- function(key,conns,parties,pks,session_id,ring,
                                      sizes,n,retain_key) {
  values <- numeric(length(sizes))
  for (g in seq_along(sizes)) {
    out <- paste0("group_sum_product_",g)
    .dsvert_shared_product(key,paste0("group_design_",g,"_1"),out,
      n,ring,conns,parties,pks,session_id)
    if (!is.null(retain_key))
      .dsvert_aggregate_strict(conns[parties],call(name="k2StoreSumShareDS",
        source_key=out,output_key=retain_key,append=g>1L,session_id=session_id,
        ring=paste0("ring",ring)))
    values[[g]] <- .dsvert_open_sum(out,conns,parties,session_id,ring)
  }
  list(values=values,sizes=sizes,cluster_sizes=sizes)
}
