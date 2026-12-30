test_that("every original export stays or has a migration entry", {
  original_exports <- c(
    "ds.getIdentityPks", "ds.isPsiAligned", "ds.psiAlign", "ds.vert.align",
    "ds.vert.chisq", "ds.vert.chisq_cross", "ds.vert.confint",
    "ds.vert.contrast", "ds.vert.cor", "ds.vert.cox", "ds.vert.coxph",
    "ds.vert.desc", "ds.vert.fisher", "ds.vert.gee", "ds.vert.glm",
    "ds.vert.glmm", "ds.vert.ipw", "ds.vert.is_aligned",
    "ds.vert.lasso", "ds.vert.lasso_1step", "ds.vert.lasso_cv",
    "ds.vert.lasso_iter", "ds.vert.lasso_proximal", "ds.vert.lmm",
    "ds.vert.lr", "ds.vert.mi", "ds.vert.multinom", "ds.vert.nb",
    "ds.vert.ordinal", "ds.vert.pca", "ds.vert.wald", "ds.vertChisq",
    "ds.vertChisqCross", "ds.vertConfint", "ds.vertContrast",
    "ds.vertCor", "ds.vertCox", "ds.vertCoxDiscreteNonDisclosive",
    "ds.vertCoxProfileNonDisclosive", "ds.vertDesc", "ds.vertFisher",
    "ds.vertGEE", "ds.vertGLM", "ds.vertGLMM", "ds.vertIPW",
    "ds.vertLASSO", "ds.vertLASSO1Step", "ds.vertLASSOCV",
    "ds.vertLASSOIter", "ds.vertLASSOProximal", "ds.vertLMM",
    "ds.vertLMM.k3", "ds.vertLR", "ds.vertMI", "ds.vertMultinom",
    "ds.vertMultinomJoint", "ds.vertMultinomJointNewton",
    "ds.vertNBFullRegTheta", "ds.vertOrdinal",
    "ds.vertOrdinalJointNewton", "ds.vertPCA", "ds.vertWald"
  )

  # Only ds.vert.* names stay exported; every other original export, and
  # ds.vert.lmm (now ds.vert.lmer), has an entry in the migration notes.
  exports <- getNamespaceExports("dsVertClient")
  kept <- grep("^ds\\.vert\\.", original_exports, value = TRUE)
  expect_setequal(intersect(kept, exports), setdiff(kept, "ds.vert.lmm"))
  expect_true(all(vapply(intersect(kept, exports), function(name) {
    exists(name, envir = asNamespace("dsVertClient"), mode = "function",
           inherits = FALSE)
  }, logical(1L))))
  removed <- setdiff(original_exports, exports)
  expect_false(any(grepl("^ds\\.vert[A-Z]", exports)))
  root <- dirname(.dsvert_client_source_root())
  notes <- c(file.path(root, "NEWS-step1-migration.md"), file.path(root, "NEWS.md"))
  notes <- notes[file.exists(notes)]
  if (length(notes) < 2L) skip("the migration notes are not shipped with the package")
  text <- paste(unlist(lapply(notes, readLines, warn = FALSE)), collapse = "\n")
  documented <- vapply(removed, function(name) grepl(paste0("`", name, "`"), text,
                                                      fixed = TRUE), logical(1L))
  expect_true(all(documented), info = paste(removed[!documented], collapse = ", "))
})
