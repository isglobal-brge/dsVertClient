library(dsVertClient)
bn<-openssl::bignum
convert<-dsVertClient:::.vert_scaled_integer
stopifnot(identical(convert(bn("2")^80,40),1),
 identical(convert(bn("2")^80+bn("2")^27,40),1),
 identical(convert(bn("2")^80+bn("3")*bn("2")^27,40),1+2^-51),
 identical(convert(bn("2")^1200,600),1),
 identical(convert(bn("2")^1200,600,TRUE),-1))
cat("PASS: exact integer rounding including ties and integers beyond binary64 range\n")
