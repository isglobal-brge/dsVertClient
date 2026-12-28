\name{ds.vert.align}
\alias{ds.vert.align}
\title{Match people and reuse sealed row orders}
\usage{ds.vert.align(data, id = NULL, newobj = NULL, datasources = NULL)}
\arguments{\item{data}{A table name, a named per-server map, or a saved alignment object.}
\item{id}{Identifier column name or named map.}
\item{newobj}{Name for the assigned aligned table; defaults to the first source name with _aligned appended.}
\item{datasources}{DataSHIELD connections; NULL uses current connections.}}
\value{A dsvert_alignment object with sealed row orders, public server keys, source names and the common count. Save with saveRDS and pass readRDS output to ds.vert.align.}
\description{Each server recognises every other participant using its own pinned
list. Identifiers must be unique among nonmissing rows; missing identifiers are
excluded. People matching reveals cardinality. The source tables are preserved;
aligned views are used by supported descriptive functions. Saved orders remain
valid after other columns change, but identifier changes cause a fresh match.
Every call authenticates fresh session keys. Saved parts contain no session
secrets or matching masks.}
