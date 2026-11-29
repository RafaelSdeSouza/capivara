resolution_fixture <- function(rare = FALSE) {
  nr <- 4L; nc <- 4L; nw <- 3L
  x <- array(0, c(nr,nc,nw))
  if (rare) x[2,2,] <- 4 else {
    x[1:2,,] <- 1
    x[3:4,,] <- 3
  }
  input <- list(imDat=x)
  fit <- segment_large(input,Ncomp=2L,representation=full_flux_representation(),
                       return_details=TRUE)
  list(fit=fit,x=x)
}

resolution_validation <- function(fit,variance=0) {
  p <- fit$prepared_representation
  list(features=p$features,variance=matrix(variance,nrow(p$features),ncol(p$features)),
       representation_id=p$representation_id,
       selected_channel_indices=p$selected_channel_indices,
       source="independent deterministic controlled replicate",independent=TRUE,
       unbiased=TRUE,error_model="variance_only")
}

test_that("chronological replay reproduces original cut and direct observed-entry loss", {
  fit <- resolution_fixture()$fit
  n <- sum(fit$analysis_support$final_analysis_mask)
  profile <- partition_resolution(fit,c(1L,2L,3L,8L,n,99L))
  expect_identical(profile$labels[[as.character(fit$hierarchy$actual_k)]],
                   fit$cluster_map)
  expect_identical(profile$unavailable_k,99L)
  expect_identical(profile$selection_status,"NO_INDEPENDENT_VALIDATION")
  p <- fit$prepared_representation
  ids <- which(fit$analysis_support$final_analysis_mask)
  for (i in seq_along(profile$profile$k)) {
    labels <- profile$labels[[i]][ids]
    direct <- 0
    for (j in seq_len(ncol(p$features))) {
      for (g in unique(labels)) {
        v <- p$features[ids[labels==g],j]
        direct <- direct+sum((v-mean(v))^2)
      }
    }
    expect_equal(profile$profile$observed_sse[i],direct,tolerance=1e-10)
  }
  broken <- fit
  broken$hierarchy$children[1,1] <- n+1L
  expect_error(partition_resolution(broken,c(1L,2L)),"Invalid merge children")
})

test_that("fixed local loss prevents a globally cheap rare-structure merge", {
  fit <- resolution_fixture(rare=TRUE)$fit
  v <- resolution_validation(fit)
  global <- partition_resolution(fit,c(1L,2L,16L),validation=v,tolerance=3)
  rare <- matrix(FALSE,4,4); rare[2,2] <- TRUE
  local <- partition_resolution(fit,c(1L,2L,16L),validation=v,tolerance=3,
                                local_domains=list(rare_spaxel=rare),
                                local_tolerances=c(rare_spaxel=0.1))
  expect_identical(global$selected_k,1L)
  expect_identical(local$selected_k,2L)
  expect_gt(local$local_profiles$rare_spaxel$excess_validation_loss[1],0.1)
  expect_equal(local$local_profiles$rare_spaxel$excess_validation_loss[2],0)
  expect_identical(local$local_profiles$rare_spaxel$observed_entries,rep(3L,3L))
  pending <- partition_resolution(fit,1L,validation=v,tolerance=3,
                                  local_domains=list(rare_spaxel=rare))
  expect_identical(pending$selection_status,"NO_LOCAL_TOLERANCES")
  expect_true(pending$selection_abstained)
})

test_that("full covariance sharpens bounds and resolution mismatch is rejected", {
  fit <- resolution_fixture()$fit
  v <- resolution_validation(fit,variance=0.01)
  v$error_model <- "gaussian"; v$joint_gaussian <- TRUE
  loose <- partition_resolution(fit,c(1L,2L,16L),validation=v,tolerance=1)
  n <- length(v$variance)
  v$covariance <- diag(0.01,n)
  exact <- partition_resolution(fit,c(1L,2L,16L),validation=v,tolerance=1)
  expect_lte(exact$profile$upper_excess_loss[1],loose$profile$upper_excess_loss[1])
  expect_equal(exact$profile$excess_validation_loss,loose$profile$excess_validation_loss)
  v$covariance <- NULL; v$covariance_structure <- "independent"
  diagonal <- partition_resolution(fit,c(1L,2L,16L),validation=v,tolerance=1)
  expect_equal(diagonal$profile$upper_excess_loss,exact$profile$upper_excess_loss)
  j <- match(2L,diagonal$profile$k)
  expect_equal(diagonal$profile$marginal_validation_gain_per_region[j],
               diagonal$profile$excess_validation_loss[j-1L]-
                 diagonal$profile$excess_validation_loss[j])
  p <- fit$prepared_representation
  labels <- lapply(diagonal$labels,function(map) as.vector(map))
  reconstruction <- function(lab) {
    means <- rowsum(p$features,lab,reorder=TRUE)/as.vector(table(lab))
    means[lab,,drop=FALSE]
  }
  coarse <- reconstruction(labels[[j-1L]])
  fine <- reconstruction(labels[[j]])
  expected_se <- sqrt(sum((2*(fine-coarse)/length(p$features))^2*0.01))
  expect_equal(diagonal$profile$marginal_validation_gain_sd_bound[j],expected_se)
  expect_equal(diagonal$profile$marginal_validation_gain_lower_bound[j],
               diagonal$profile$marginal_validation_gain_per_region[j]-
                 diagonal$profile$marginal_validation_gain_threshold[j])
  expect_true(all(is.na(diagonal$profile[1L,c(
    "marginal_validation_gain_per_region",
    "marginal_validation_gain_sd_bound",
    "marginal_validation_gain_threshold",
    "marginal_validation_gain_lower_bound")])))
  v$covariance <- diag(0.008,n)+matrix(0.002,n,n)
  v$covariance_structure <- NULL
  correlated <- partition_resolution(fit,c(1L,2L,16L),validation=v)
  coefficient <- as.vector(2*(fine-coarse)/length(p$features))
  expected_correlated_se <- sqrt(drop(crossprod(coefficient,
                                                v$covariance%*%coefficient)))
  expect_equal(correlated$profile$marginal_validation_gain_sd_bound[j],
               expected_correlated_se)
  v$covariance <- NULL
  v$covariance_structure <- "independent"
  expect_equal(partition_resolution(fit,c(1L,2L,16L),validation=v)$profile$upper_excess_loss,
               diagonal$profile$upper_excess_loss)
  v$joint_gaussian <- FALSE
  expect_error(partition_resolution(fit,1L,validation=v),"jointly Gaussian")
  v$joint_gaussian <- TRUE
  contract <- list(discovery_psf_fwhm=2,validation_psf_fwhm=2,
                   discovery_lsf_fwhm=2.5,validation_lsf_fwhm=3,
                   psf_unit="arcsec",lsf_unit="Angstrom",source="controlled fixture")
  expect_error(partition_resolution(fit,1L,resolution_contract=contract),
               "PSF/LSF must be matched")
  contract$validation_lsf_fwhm <- 2.5
  out <- partition_resolution(fit,1L,resolution_contract=contract)
  expect_identical(out$provenance$spatial_spectral_resolution,contract)
})

test_that("missing native samples never enter reconstruction or validation scoring", {
  x <- array(seq_len(4L*4L*4L)/10,c(4,4,4))
  validity <- array(TRUE,dim(x)); validity[1,1,4] <- FALSE
  x[1,1,4] <- NA_real_
  fit <- segment_large(list(imDat=x),Ncomp=2L,
                       representation=full_flux_representation(),
                       sample_validity=validity,return_details=TRUE)
  p <- partition_resolution(fit,c(1L,2L,16L))
  expect_identical(p$profile$observed_entries,rep(63L,nrow(p$profile)))
  expect_equal(p$profile$observed_sse[nrow(p$profile)],0)
  v <- resolution_validation(fit,variance=0.01)
  v$features[1,4] <- NA_real_
  v$variance[1,4] <- NA_real_
  scored <- partition_resolution(fit,c(1L,2L,16L),validation=v,tolerance=1)
  expect_true(all(is.finite(scored$profile$upper_excess_loss)))
  v$features[2,4] <- NA_real_
  expect_error(partition_resolution(fit,1L,validation=v),"entire fixed scoring domain")
})

test_that("PSF area screen and nominated count remain distinct from selection", {
  fit <- resolution_fixture(rare=TRUE)$fit
  rare <- matrix(FALSE,4,4); rare[2,2] <- TRUE
  out <- partition_resolution(fit,c(1L,2L,16L),
    validation=resolution_validation(fit),tolerance=3,
    local_domains=list(rare_spaxel=rare),
    local_tolerances=c(rare_spaxel=0.1),
    min_region_pixels=2L,suggestion_method="nominated",suggestion_k=2L)
  expect_identical(out$suggested_k,2L)
  expect_identical(out$suggestion_status,"CALLER_NOMINATED_DISPLAY_CUT")
  expect_true(out$selection_abstained)
  expect_identical(out$selection_status,"NO_ADMISSIBLE_CANDIDATE")
  expect_identical(out$profile$regions_below_minimum[out$profile$k==2L],1L)
  expect_true(all(out$profile$marginal_mse_gain_per_region[-1L]>=0))
  expect_error(partition_resolution(fit,1L,suggestion_method="nominated",
                                    suggestion_k=3L),"evaluated feasible")
})
