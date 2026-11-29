test_that("pure SpectroPath features retain asymmetry and remove amplitude", {
  v <- seq(-4,4,length.out=17)
  core <- exp(-0.5*(v/0.9)^2)
  x <- array(0,c(2,2,length(v)))
  for (i in 1:2) for (j in 1:2) x[i,j,] <- core
  x[2,1,] <- 4*core
  x[2,2,] <- core+0.5*exp(-0.5*((v-2)/0.5)^2)
  x[1,2,5] <- NA_real_
  p <- prepare_spectropath_profiles(x,v,continuum=0)
  expect_identical(p$representation,"pure_spectropath_path_coordinates")
  expect_equal(p$feature_cube[1,1,],p$feature_cube[2,1,],tolerance=1e-10)
  expect_false(p$valid[1,2])
  expect_true(p$valid[2,2])
  expect_gt(sum(abs(p$feature_cube[2,2,]-p$feature_cube[1,1,])),0.01)
  expect_null(p$feature_sd)
})

test_that("SpectroPath uncertainty and anomaly screening abstain honestly", {
  set.seed(14)
  v <- seq(-4,4,length.out=17)
  core <- exp(-0.5*(v/0.9)^2)
  x <- array(0,c(6,6,length(v)))
  for (i in 1:6) for (j in 1:6) x[i,j,] <- core
  x <- x+array(rnorm(36L*length(v),sd=0.01),c(6,6,length(v)))
  x[6,6,] <- core+0.7*exp(-0.5*((v-2)/0.45)^2)
  variance <- array(0.01^2,dim(x))
  p <- prepare_spectropath_profiles(x,v,continuum=0,variance=variance,
    n_mc=5L,seed=7L,psf_fwhm=2,lsf_sigma=0.3)
  expect_true(all(is.finite(p$feature_sd[p$valid])))
  expect_identical(p$provenance$physical_inference,"none")
  ref <- matrix(TRUE,6,6); ref[6,6] <- FALSE
  ranked <- screen_spectropath_anomalies(p,ref,ridge=0.01)
  expect_identical(ranked$status,"DESCRIPTIVE_UNCALIBRATED")
  expect_gt(ranked$score[6,6],stats::median(ranked$score[ref]))
  empty <- screen_spectropath_anomalies(p,matrix(FALSE,6,6))
  expect_identical(empty$status,"INSUFFICIENT_REFERENCE")
  expect_true(all(is.na(empty$score)))
  x[1,1,1] <- NA_real_
  q <- prepare_spectropath_profiles(x,v,continuum=0)
  expect_false(q$valid[1,1])
})

test_that("SpectroPath rejects invalid spectral covariance", {
  v <- seq(-4,4,length.out=8)
  x <- array(exp(-0.5*v^2),c(1,1,8))
  bad <- diag(8)
  bad[1,2] <- bad[2,1] <- 2
  expect_error(prepare_spectropath_profiles(x,v,continuum=0,
    spectral_covariance=bad),"positive semidefinite")
  good <- diag(0.01,8)
  p <- prepare_spectropath_profiles(x,v,continuum=0,
    spectral_covariance=good,n_mc=3L,seed=8L)
  expect_true(p$valid[1,1])
  expect_true(all(is.finite(p$feature_sd[1,1,])))
})
