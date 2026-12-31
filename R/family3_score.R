.vert_nb_three_pass <- function(base,beta,kind,data,conns,fraction,approximation) {
  labels<-if(kind=="score")c("softplusY","meanY","softplus") else c("informationY","mean")
  row<-approximation;row$series<-setNames(lapply(labels,function(label)approximation$series[[sub("Y$","",label)]]),labels)
  z<-.vert_row3_score_pass(base,beta,kind,data,conns,fraction,row)
  omit<-kind=="score"&&!length(c(attr(base$recipe$terms,"offset"),base$recipe$offset))
  local<-.vert_chain_score_pass(base,beta,paste0("nb-",kind,"-constants"),data,conns,fraction,
    list(theta=approximation$theta,omit_offsets=omit))
  if(omit)for(field in c("value","error"))local[[field]]<-c(local[[field]][1:2],rep(0,length(conns)),local[[field]][3])
  z$value<-c(z$value,local$value);z$error<-c(z$error,local$error)
  z$traffic<-Map(`+`,z$traffic,local$traffic);z$profiles<-c(z$profiles,local$profiles)
  for(field in c("function_error","function_rounding")) {
    bases<-sub("Y$","",names(z[[field]]))
    z[[field]]<-vapply(unique(bases),function(b)max(z[[field]][bases==b]),numeric(1))
  }
  z
}

.vert_cloglog_three_pass <- function(base,beta,kind,data,conns,fraction,approximation) {
  z<-.vert_row3_score_pass(base,beta,kind,data,conns,fraction,approximation)
  if(kind=="information")return(z)
  local<-.vert_chain_score_pass(base,beta,paste0("cloglog-",kind),data,conns,fraction,
    approximation[c("periods","radius")])
  if(kind=="observed") {
    size<-length(beta);k<-base$plan$periods;np<-(size-1L)*size/2L;block<-np+size*k
    for(j in seq_len(k)) {
      at<-(j-1L)*(np+size)+seq_len(np+size)
      to<-block+c(seq_len(np),np+(j-1L)*size+seq_len(size))
      z$value[to]<-z$value[to]+local$value[at];z$error[to]<-z$error[to]+local$error[at]
    }
  } else {z$value<-c(local$value,z$value);z$error<-c(local$error,z$error)}
  z$traffic<-Map(`+`,z$traffic,local$traffic);z$profiles<-c(z$profiles,local$profiles);z
}

.vert_ipw_three_log_pass <- function(base,beta,kind,data,conns,fraction,approximation) {
  linear<-.vert_chain_score_pass(base,beta,"ipw-log-linear",data,conns,fraction)
  if(base$plan$ipw$estimand!="ATE")return(linear)
  z<-.vert_row3_score_pass(base,beta,kind,data,conns,fraction,approximation)
  z$value<-c(z$value,linear$value);z$error<-c(z$error,linear$error)
  z$traffic<-Map(`+`,z$traffic,linear$traffic);z$profiles<-c(z$profiles,linear$profiles);z
}
