library(coloc)
data(coloc_test_data)
attach(coloc_test_data)
  result.nonull=runsusie(D1)
  pi0=1e-4
  result.null=expect_warning(runsusie(D1,null_weight=pi0))

test_that("passing null_weight works", {
  expect_equal(result.null$pi[ length(D1$beta)+1 ], pi0)
  expect_equal(ncol(result.null$lbf_variable), ncol(result.nonull$lbf_variable)+1)
  expect_equal(length(result.null$pip), length(result.nonull$pip))
})

test_that("adding dimnames", {
  expect_equal(names(result.null$pip), D1$snp)
  expect_equal(colnames(result.null$lbf_variable), c(D1$snp,"null"))
  expect_equal(colnames(result.nonull$lbf_variable), c(D1$snp))
  expect_equal(colnames(result.null$alpha), c(D1$snp,"null"))
  expect_equal(colnames(result.nonull$alpha), c(D1$snp))
})

## p now removed
## test_that("runsusie argument p is deprecated", {
##   expect_warning(runsusie(D1,p=pi0), "Argument p is deprecated")
## })

test_that("null_weight=0 and null_weight=NULL are equivalent", {
  # Confirm that upstream susieR behavior hasn't changed
  expect_equal(runsusie(D1,null_weight=NULL), runsusie(D1,null_weight=0))
})

test_that("coloc.bf_bf is order invariant",{
    a <- rnorm(10)
    b <- rnorm(10)
    names(a) <- names(b) <- paste0("s",1:10)
    expect_equal(coloc.bf_bf(a,b), coloc.bf_bf(a,rev(b)))
})


test_that("coloc.susie preserves the no-shared-SNP result for pruned fits", {
  fit <- function(cs, snps) {
    lbf <- matrix(c(3, 1, 0, 0, 4, 0, 0, 1, 3), nrow=3, byrow=TRUE,
                  dimnames=list(NULL, snps))
    structure(list(sets=list(cs=as.list(cs), cs_index=cs), lbf_variable=lbf),
              class="susie")
  }

  left <- fit(c(1, 3), c("s1", "s2", "s3"))
  right <- fit(c(2, 3), c("s1", "s2", "s3"))
  shared <- coloc.susie(left, right, trim_by_posterior=FALSE)
  expect_identical(shared$summary$idx1, c(1, 3, 1, 3))
  expect_identical(shared$summary$idx2, c(2, 2, 3, 3))

  single <- coloc.susie(fit(3, c("s1", "s2", "s3")),
                        fit(2, c("s1", "s2", "s3")), trim_by_posterior=FALSE)
  expect_identical(single$summary$idx1, 3)
  expect_identical(single$summary$idx2, 2)

  shared_bf <- coloc.susie_bf(left, c(s1=3, s2=1, s3=0), trim_by_posterior=FALSE)
  expect_identical(shared_bf$summary$idx1, c(1, 3))

  right <- fit(c(2, 3), c("s4", "s5", "s6"))
  disjoint <- coloc.susie(left, right)
  expect_s3_class(disjoint, "data.table")
  expect_identical(disjoint$nsnps, NA)

  disjoint_bf <- coloc.susie_bf(left, c(s4=3, s5=1, s6=0))
  expect_s3_class(disjoint_bf, "data.table")
  expect_identical(disjoint_bf$nsnps, NA)
})
