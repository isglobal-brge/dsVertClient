# Step 1 public API migration

Only the `ds.vert.*` public names remain exported. Existing dotted family names that need private cross-server computation wait for the new core.

| Removed export | Replacement/status |
|---|---|
| `ds.getIdentityPks` | ds.vert.key / ds.vert.trusted |
| `ds.isPsiAligned` | ds.vert.is_aligned |
| `ds.psiAlign` | ds.vert.align |
| `ds.vertChisq` | ds.vert.chisq |
| `ds.vertChisqCross` | ds.vert.chisq_cross |
| `ds.vertConfint` | ds.vert.confint |
| `ds.vertContrast` | ds.vert.contrast |
| `ds.vertCor` | ds.vert.cor |
| `ds.vertCox` | ds.vert.cox |
| `ds.vertCoxDiscreteNonDisclosive` | ds.vert.cox (method = discrete) |
| `ds.vertCoxProfileNonDisclosive` | ds.vert.cox (method = profile) |
| `ds.vertDesc` | ds.vert.desc |
| `ds.vertDirectStandardization` | ds.vert.direct_standardization |
| `ds.vertEpi2x2` | ds.vert.epi2x2 |
| `ds.vertFisher` | ds.vert.fisher |
| `ds.vertGEE` | ds.vert.gee |
| `ds.vertGLM` | ds.vert.glm |
| `ds.vertGLMM` | ds.vert.glmm |
| `ds.vertIPW` | ds.vert.ipw |
| `ds.vertIndirectStandardization` | ds.vert.indirect_standardization |
| `ds.vertLASSO` | ds.vert.lasso |
| `ds.vertLASSO1Step` | ds.vert.lasso_1step |
| `ds.vertLASSOCV` | ds.vert.lasso_cv (existing information-criterion helper) |
| `ds.vertLASSOIter` | ds.vert.lasso_iter |
| `ds.vertLASSOProximal` | ds.vert.lasso_proximal |
| `ds.vertLMM` | ds.vert.lmer (random effects in the formula) |
| `ds.vertLMM.k3` | ds.vert.lmer (random effects in the formula) |
| `ds.vertLR` | ds.vert.lr |
| `ds.vertMI` | ds.vert.mi |
| `ds.vertMantelHaenszel` | ds.vert.mantelhaen.test |
| `ds.vertMethodStatus` | Retired; see ALIGNMENT.md for the current supported surface |
| `ds.vertMultinom` | ds.vert.multinom |
| `ds.vertMultinomJoint` | ds.vert.multinom |
| `ds.vertMultinomJointNewton` | ds.vert.multinom |
| `ds.vertNB` | ds.vert.nb |
| `ds.vertNBFullRegTheta` | ds.vert.nb |
| `ds.vertNumericPreflight` | Retired with the old computation core |
| `ds.vertOrdinal` | ds.vert.ordinal |
| `ds.vertOrdinalJointNewton` | ds.vert.ordinal |
| `ds.vertPCA` | ds.vert.pca |
| `ds.vertSecurityStatus` | Use ds.vert.trusted for recognition; old runtime status retired |
| `ds.vertWald` | ds.vert.wald |
