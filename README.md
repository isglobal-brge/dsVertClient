# dsVert 2 — development

This branch supports authenticated people matching, saved row-order reuse and the implemented protected model families. Step 2d is incomplete.

Use `ds.vert.glm` for Gaussian, Poisson or binary logistic models. Complete-cohort Gaussian models, correlation, PCA, ridge and lasso support wider owner rosters; Poisson and logistic currently require two owners. `ds.vert.lmer` supports a single grouping term with numeric random slopes, and `ds.vert.mi` provides local imputation with protected analysis fits. Both have explicit limitations in their help pages. Negative binomial, ordinal, Gaussian GEE and the separate-key chain remain unfinished.

Read [ALIGNMENT.md](ALIGNMENT.md) for matching and saved row orders, [NEWS.md](NEWS.md) for API migration, and the server's `inst/docs/scenarios.md` for current behavior and validation. Numerical parity is not a whole-fit error proof or cryptographic approval. This is not a production release.
