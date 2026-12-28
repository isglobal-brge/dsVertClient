library(dsVertClient)
bn<-openssl::bignum
convert<-dsVertClient:::.vert_scaled_integer
stopifnot(identical(convert(bn("2")^80,40),1),
 identical(convert(bn("2")^80+bn("2")^27,40),1),
 identical(convert(bn("2")^80+bn("3")*bn("2")^27,40),1+2^-51),
 identical(convert(bn("2")^1200,600),1),
 identical(convert(bn("2")^1200,600,TRUE),-1))
cat("PASS: exact integer rounding including ties and integers beyond binary64 range\n")
x<-c(pi,sqrt(2),-1.2345678901234567,2^-100,2^50+1,
  pi*2^seq(-1020,1020,by=5),1.2345678901234567*10^(-12:12),2^-1074)
token<-dsVertClient:::.vert_token(list(coefficients=as.list(x)))
y<-unlist(dsVert:::.vert_decode(token)$coefficients)
stopifnot(identical(x,y))
cat('PASS: model coefficients retain binary64 precision through JSON tokens\n')
