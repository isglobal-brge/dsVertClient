# People matching in dsVert 2

```r
keys <- ds.vert.key(conns)
ds.vert.trusted(conns)
fed <- ds.vert.align("D", id = "patient_id", datasources = conns)
saveRDS(fed, "alignment.rds")
# In a later login, after loading the source tables:
fed <- ds.vert.align(readRDS("alignment.rds"), datasources = conns)
ds.vert.desc("D", variables = c("age", "bmi"), probs = numeric(), datasources = conns)
```

Each administrator registers every other participating server's independently confirmed public key in `dsvert.trusted` and then starts new DataSHIELD logins. Keys use 45 ASCII letters so they can be pasted as text. Use quotes around a comma-separated list. `ds.vert.trusted()` reports missing recognition and unknown registered keys.

Each server signs its effective `datashield.privacyControlLevel` in the session
hello. Participating servers must use the same known mode (`permissive`,
`avocado`, `banana`, `carrot`, or `non-permissive`). A refusal names the
connection and the conflicting modes so administrators can align their settings.
Clients cannot override a server's mode. Changing it during a login requires a
fresh login and alignment. This admission rule remains subject to outside review.

The source table is preserved. The assigned table defaults to `D_aligned`; supported descriptive and same-owner table functions also resolve `D` to its current aligned view. Matching requires unique nonmissing identifiers; rows with missing identifiers are excluded. The common count is visible and nfilter.subset applies.

The sealed object works after a lost login and after changes to other columns. Identifier changes, missing parts, different participating keys or incompatible parts require fresh matching. Every reuse establishes new authenticated session keys. The object contains no one-use random masks or session secrets.

Supported after matching: descriptive moments/histograms, same-owner Fisher and chi-square tests, aggregate epidemiology/standardization, and the implemented model families. Gaussian GLM, correlation, PCA, ridge and lasso use protected moments and support complete cohorts across wider owner rosters. Poisson and binary logistic models currently require two owners. Limited Gaussian mixed models use `ds.vert.lmer`; local imputation uses `ds.vert.mi`. See their help and the server's scenario register for the exact supported inputs. Cox, NB, ordinal, multinomial, GLMM, Gaussian GEE, non-Gaussian penalized fits, IPW and general cross-owner tables remain unfinished. No old transport is silently selected.

See the server package's SECURITY.md for disclosure, collector visibility, persistent-storage requirements, current memory limits and unvalidated deployment boundaries. This is an intermediate implementation, not a production release.
