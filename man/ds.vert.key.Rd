\name{ds.vert.key}
\alias{ds.vert.key}
\alias{ds.vert.trusted}
\title{Inspect public server keys and local recognition lists}
\usage{ds.vert.key(datasources = NULL)
ds.vert.trusted(datasources = NULL)}
\arguments{\item{datasources}{DataSHIELD connections; NULL uses current connections.}}
\value{key returns named public keys with public storage information. trusted returns a table of recognised connections and unknown registered keys.}
\description{Keys are created on first runtime use. Administrators register only
public keys in dsvert.trusted. Lists are pinned at the first call of each login;
after changing a list, start a new login. No private material is returned.}
