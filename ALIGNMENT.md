# People matching in dsVert 2, step 1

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

The source table is preserved. The assigned table defaults to `D_aligned`; supported descriptive and same-owner table functions also resolve `D` to its current aligned view. Matching requires unique nonmissing identifiers; rows with missing identifiers are excluded. The common count is visible and nfilter.subset applies.

The sealed object works after a lost login and after changes to other columns. Identifier changes, missing parts, different participating keys or incompatible parts require fresh matching. Every reuse establishes new authenticated session keys. The object contains no one-use random masks or session secrets.

Supported on the new matching: descriptive moments/histograms, same-owner Fisher and chi-square tests, aggregate-only epidemiology/standardization, and existing local inference/penalty helpers on already released fit summaries. Federated GLM, Cox, NB, ordinal, multinomial, LMM/GLMM, GEE, iterative LASSO, IPW, MI, correlation, PCA and cross-owner tables wait for the new core and report this plainly. No old transport is silently selected.

See the server package's SECURITY.md for disclosure, collector visibility, persistent-storage requirements, current memory limits and unvalidated deployment boundaries. This is an intermediate implementation, not a production release.
