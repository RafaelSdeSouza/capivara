#' Prepare a pure SpectroPath line-profile representation
#'
#' Computes only named SpectroPath path coordinates from continuum-subtracted
#' native line profiles. Flux, velocity moments and kinematic descriptors are
#' never appended. A profile with a missing native sample is excluded rather
#' than interpolated. The measured profile remains PSF- and LSF-convolved.
#' Optional Gaussian Monte Carlo errors are diagnostics conditional on the
#' supplied variance/covariance; they are not an anomaly calibration.
#' @param profiles Numeric native cube (axis 1, axis 2, velocity channel).
#' @param velocity Strictly increasing native velocity coordinates in km/s.
#' @param continuum Explicit scalar or native-grid matrix of continuum levels.
#' @param mask Optional logical native-grid inclusion mask.
#' @param variance Optional nonnegative per-sample variance cube.
#' @param spectral_covariance Optional shared channel covariance matrix for
#'   Monte Carlo propagation. Otherwise supplied variances are treated as
#'   independent across channels for that diagnostic only.
#' @param feature_names SpectroPath feature names; no kinematic moments allowed.
#' @param profile_centering_mode Systemic or local positive-profile centroid.
#' @param min_peak_snr Optional declared measured peak S/N eligibility cut.
#' @param n_mc Number of Gaussian error replicates. Zero disables propagation.
#' @param seed Explicit seed when n_mc is positive.
#' @param psf_fwhm,lsf_sigma Optional declared observed instrumental resolutions.
#' @return A pure path-coordinate cube, validity map, optional Monte Carlo
#'   feature standard deviations and explicit measurement provenance.
#' @export
prepare_spectropath_profiles <- function(profiles,velocity,continuum,
                                         mask=NULL,variance=NULL,
                                         spectral_covariance=NULL,
                                         feature_names=c("p2","p3u","p3F","p4F","p4T","p_pm"),
                                         profile_centering_mode=c("systemic","local_centroid"),
                                         min_peak_snr=NULL,n_mc=0L,seed=NULL,
                                         psf_fwhm=NULL,lsf_sigma=NULL) {
  profile_centering_mode <- match.arg(profile_centering_mode)
  d <- dim(profiles)
  if (!is.numeric(profiles) || length(d)!=3L || any(d<1L) || d[3]<8L ||
      !is.numeric(velocity) || length(velocity)!=d[3] ||
      any(!is.finite(velocity)) || any(diff(velocity)<=0))
    stop("Supply a numeric native profile cube and increasing velocity axis with at least eight channels.")
  grid <- d[1:2]
  if (is.numeric(continuum) && length(continuum)==1L && is.finite(continuum))
    continuum <- matrix(continuum,grid[1],grid[2])
  if (!is.matrix(continuum) || !is.numeric(continuum) ||
      !identical(dim(continuum),grid))
    stop("continuum must be an explicit finite scalar or native-grid matrix.")
  if (is.null(mask)) mask <- matrix(TRUE,grid[1],grid[2])
  if (!is.logical(mask) || anyNA(mask) || !identical(dim(mask),grid))
    stop("mask must be a complete logical native-grid matrix.")
  if (!is.null(variance) && (!is.numeric(variance) || !identical(dim(variance),d)))
    stop("variance must match the profile cube.")
  if (!is.character(feature_names) || !length(feature_names) ||
      anyNA(feature_names) || anyDuplicated(feature_names) ||
      !all(feature_names %in% c("p2","p3u","p3F","p4F","p4T","p_pm")))
    stop("Select named pure SpectroPath path coordinates.")
  if (!is.null(min_peak_snr) &&
      (!is.numeric(min_peak_snr) || length(min_peak_snr)!=1L ||
       !is.finite(min_peak_snr) || min_peak_snr<0 || is.null(variance)))
    stop("min_peak_snr requires a nonnegative threshold and native variance.")
  if (!is.numeric(n_mc) || length(n_mc)!=1L || !is.finite(n_mc) ||
      n_mc<0 || n_mc!=floor(n_mc) ||
      (n_mc>0 && (n_mc<3 || is.null(seed) ||
        (!is.numeric(seed) || length(seed)!=1L || !is.finite(seed)))))
    stop("n_mc must be zero or at least three with an explicit finite seed.")
  if (n_mc>0 && is.null(variance) && is.null(spectral_covariance))
    stop("Monte Carlo propagation requires declared spectral error covariance.")
  if (!is.null(spectral_covariance)) {
    C <- spectral_covariance
    if (!is.matrix(C) || !is.numeric(C) || !identical(dim(C),c(d[3],d[3])) ||
        any(!is.finite(C)) || !isTRUE(all.equal(C,t(C),tolerance=1e-10)) ||
        min(eigen(C,symmetric=TRUE,only.values=TRUE)$values) < -1e-10*max(1,max(diag(C))))
      stop("spectral_covariance must be finite, symmetric and positive semidefinite.")
    if (!is.null(variance)) {
      target <- array(rep(diag(C),each=prod(grid)),d)
      if (any(abs(variance[is.finite(variance)]-target[is.finite(variance)])>1e-8))
        stop("spectral_covariance diagonal disagrees with supplied variance.")
    }
  }
  for (x in list(psf_fwhm,lsf_sigma)) if (!is.null(x) &&
      (!is.numeric(x) || any(!is.finite(x)|x<=0)))
    stop("Declared PSF and LSF resolutions must be positive and finite.")
  feature_cube <- array(NA_real_,c(grid,length(feature_names)),
                        dimnames=list(NULL,NULL,feature_names))
  feature_sd <- if(n_mc>0) feature_cube else NULL
  valid <- matrix(FALSE,grid[1],grid[2])
  peak_snr <- matrix(NA_real_,grid[1],grid[2])
  one <- function(y) {
    amp <- max(abs(y))
    if (!is.finite(amp) || amp<=0) return(NULL)
    represented <- .centre_velocity_profile(velocity,y/amp,profile_centering_mode)
    z <- tryCatch(spectropath::path_features(represented$path,depth=4,
      normalize=TRUE,notation="paper"),error=function(e) NULL)
    if (is.null(z) || !all(feature_names %in% colnames(z))) return(NULL)
    as.numeric(z[1,feature_names,drop=TRUE])
  }
  if (n_mc>0) {
    old_seed <- if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
      get(".Random.seed",envir=.GlobalEnv) else NULL
    on.exit({if(is.null(old_seed)) {
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv)
    } else assign(".Random.seed",old_seed,envir=.GlobalEnv)},add=TRUE)
    set.seed(as.integer(seed))
    if (!is.null(spectral_covariance)) {
      eig <- eigen(spectral_covariance,symmetric=TRUE)
      root <- eig$vectors %*% diag(sqrt(pmax(eig$values,0)),d[3])
    }
  }
  for (id in which(mask)) {
    ij <- arrayInd(id,grid); i <- ij[1]; j <- ij[2]
    y <- profiles[i,j,]-continuum[i,j]
    if (!is.finite(continuum[i,j]) || any(!is.finite(y))) next
    if (!is.null(variance) && any(!is.finite(variance[i,j,])|variance[i,j,]<0)) next
    if (!is.null(variance)) {
      den <- sqrt(max(variance[i,j,]))
      peak_snr[i,j] <- if(den>0) max(y)/den else Inf
    }
    if (!is.null(min_peak_snr) &&
        (!is.finite(peak_snr[i,j]) || peak_snr[i,j]<min_peak_snr)) next
    value <- one(y)
    if (is.null(value) || any(!is.finite(value))) next
    feature_cube[i,j,] <- value
    valid[i,j] <- TRUE
    if (n_mc>0) {
      draws <- matrix(NA_real_,n_mc,length(feature_names))
      for (b in seq_len(n_mc)) {
        error <- if(!is.null(spectral_covariance))
          drop(root%*%stats::rnorm(d[3])) else stats::rnorm(d[3],sd=sqrt(variance[i,j,]))
        val <- one(y+error)
        if (!is.null(val)) draws[b,] <- val
      }
      if (colSums(is.finite(draws))[1]>=3L && all(colSums(is.finite(draws))>=3L))
        feature_sd[i,j,] <- apply(draws,2,stats::sd,na.rm=TRUE)
    }
  }
  structure(list(feature_cube=feature_cube,feature_sd=feature_sd,
    valid=valid,peak_snr=peak_snr,feature_names=feature_names,
    velocity=velocity,representation="pure_spectropath_path_coordinates",
    provenance=list(centering=profile_centering_mode,continuum="explicit caller-supplied",
      native_samples="complete profiles only; no interpolation",
      amplitude="removed by per-profile peak-absolute normalization",
      psf_fwhm=psf_fwhm,lsf_sigma=lsf_sigma,
      resolution="observed convolved profile; no deconvolution",
      uncertainty=if(n_mc>0) if(is.null(spectral_covariance))
        "Gaussian Monte Carlo with caller-declared independent spectral errors" else
        "Gaussian Monte Carlo with supplied channel covariance" else
        "not propagated",n_mc=n_mc,seed=seed,
      physical_inference="none")),class=c("capivara_spectropath_profiles","list"))
}

#' Screen pure SpectroPath profile anomalies against a declared reference
#'
#' Reports descriptive Mahalanobis distances in SpectroPath coordinate space.
#' The reference footprint and ridge must be declared by the caller. Distances
#' are not probabilities or calibrated significance, particularly with PSF
#' covariance or heterogeneous measurement uncertainty.
#' @param prepared Result of prepare_spectropath_profiles().
#' @param reference_mask Logical native-grid mask fixed before score inspection.
#' @param ridge Nonnegative diagonal covariance ridge in squared path units.
#' @return Native score map and explicit screening or abstention status.
#' @export
screen_spectropath_anomalies <- function(prepared,reference_mask,ridge=0) {
  if (!inherits(prepared,"capivara_spectropath_profiles") ||
      !is.logical(reference_mask) || anyNA(reference_mask) ||
      !identical(dim(reference_mask),dim(prepared$valid)) ||
      !is.numeric(ridge) || length(ridge)!=1L || !is.finite(ridge) || ridge<0)
    stop("Supply a prepared pure SpectroPath object, native reference mask and nonnegative ridge.")
  X <- matrix(prepared$feature_cube,prod(dim(prepared$valid)),length(prepared$feature_names))
  ref <- which(reference_mask & prepared$valid)
  score <- matrix(NA_real_,dim(prepared$valid)[1],dim(prepared$valid)[2])
  if (length(ref)<=ncol(X)+1L)
    return(list(score=score,status="INSUFFICIENT_REFERENCE",
                reference_n=length(ref),interpretation="No anomaly ranking"))
  centre <- colMeans(X[ref,,drop=FALSE])
  C <- stats::cov(X[ref,,drop=FALSE])+diag(ridge,ncol(X))
  inverse <- tryCatch(solve(C),error=function(e) NULL)
  if (is.null(inverse))
    return(list(score=score,status="SINGULAR_REFERENCE",
                reference_n=length(ref),interpretation="No anomaly ranking"))
  ok <- which(prepared$valid)
  residual <- sweep(X[ok,,drop=FALSE],2,centre)
  score[ok] <- sqrt(pmax(0,rowSums((residual%*%inverse)*residual)))
  list(score=score,status="DESCRIPTIVE_UNCALIBRATED",
       reference_n=length(ref),reference_centre=centre,reference_covariance=C,
       interpretation="Larger score means further from declared reference in pure path-coordinate space; no p-value or physical classification")
}
