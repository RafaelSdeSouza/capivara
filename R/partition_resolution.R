#' Information--resolution profile of an observed-entry hierarchy
#'
#' Replays the chronological cuts of a declared CAPIVARA hierarchy. The
#' representation, eligible footprint and measured entries remain fixed across
#' cuts. Empirical distortion is weighted observed-entry mean squared error;
#' it is not Shannon information or independent predictive evidence.
#'
#' Optional independent validation compares each discovery reconstruction with
#' the finest evaluated reconstruction. The difference of squared losses has
#' an expectation equal to the difference of latent squared losses under the
#' declared unbiased measurement model. Marginal variances give a conservative
#' standard-deviation bound even under unknown spatial/spectral correlation.
#' Simultaneous one-sided bounds use Gaussian or Cantelli inequalities with
#' Bonferroni correction. A selection is conditional on these assumptions,
#' the reference resolution, the feature weights and the scientific tolerance.
#' @param segmentation Result of segment_large(..., representation=...,
#'   return_details=TRUE). The original hierarchy and its prepared representation
#'   are required; legacy sparse partitions are not accepted.
#' @param candidate_k Integer candidate region counts. Counts below unresolved
#'   roots or above the eligible pixel count are reported as unavailable.
#'   The coarsest feasible count is always included.
#' @param weights Optional nonnegative vector of weights on selected native
#'   feature coordinates; at least one observed entry must receive positive weight.
#'   The weights must be fixed without seeing validation observations.
#' @param validation Optional list with aligned feature and marginal variance
#'   matrices (features, variance), representation_id, selected_channel_indices,
#'   source, independent=TRUE, unbiased=TRUE, and error_model ("gaussian" or
#'   "variance_only"). These are caller-supplied assumptions, not verified by
#'   the package. Validation must be finite on the entire fixed scoring domain.
#'   For nonlinear features, the caller must establish the target mean and
#'   marginal variances in feature space, not pass raw flux variances. Optional
#'   covariance is the full matrix in column-major order of scored entries.
#'   Set covariance_structure="independent" only for genuinely independent
#'   feature errors; otherwise the marginal-only worst-case bound is used.
#'   Gaussian bounds additionally require joint_gaussian=TRUE.
#'   With validation, consecutive evaluated cuts additionally report the
#'   held-out gain per added region and its simultaneous one-sided uncertainty
#'   threshold. Its reported standard-deviation bound is exact with a supplied
#'   covariance or justified independent-entry model, and conservative when
#'   only marginal variances are known. The gain contrast is scored directly;
#'   its uncertainty is not
#'   obtained by subtracting bounds on two losses.
#' @param tolerance Nonnegative tolerated excess loss in weighted squared feature
#'   units relative to the finest evaluated cut. NULL disables selection.
#' @param alpha Family-wise one-sided error probability.
#' @param local_domains Optional named list of logical native-grid masks fixed
#'   before inspecting validation measurements. Each mask defines a local
#'   scientific-loss diagnostic on the same reconstruction and observed entries.
#' @param local_tolerances Optional named nonnegative tolerances for every local
#'   domain. A selection with local domains requires these tolerances.
#' @param resolution_contract Optional list declaring discovery and validation
#'   PSF and LSF FWHM, their units, and provenance. Equal declared FWHM values
#'   establish a matched observed-resolution comparison; no deconvolution or
#'   intrinsic-resolution claim is made. Mismatched values are rejected.
#' @param suggestion_method NULL by default. Set to "nominated" with
#'   suggestion_k to report a caller-nominated display count alongside the
#'   diagnostic curve. This is not a selected resolution or a physical-population
#'   estimate.
#' @param suggestion_k An evaluated chronological count nominated before
#'   reporting it as a display suggestion. No automatic count is inferred.
#' @param min_region_pixels Optional positive integer minimum region area,
#'   fixed before validation. It screens cuts with sub-threshold regions.
#'   A PSF-FWHM disk area is one conservative descriptive choice, but area
#'   alone does not establish that a narrow or irregular region is resolved.
#' @return List containing a profile data frame, native label maps, available
#'   and unavailable counts, and a conditional selection or explicit abstention.
#' @export
partition_resolution <- function(segmentation, candidate_k=seq_len(32L),
                                 weights=NULL, validation=NULL,
                                 tolerance=NULL, alpha=0.05,
                                 local_domains=NULL, local_tolerances=NULL,
                                 resolution_contract=NULL,
                                 suggestion_method=NULL,suggestion_k=NULL,
                                 min_region_pixels=NULL) {
  h <- segmentation$hierarchy
  p <- segmentation$prepared_representation
  if (!inherits(h,"capivara_observed_hierarchy") ||
      !inherits(p,"capivara_prepared_representation") ||
      !identical(segmentation$representation_id,p$representation_id))
    stop("Require declared hierarchy with return_details=TRUE.",call.=FALSE)
  final <- segmentation$analysis_support$final_analysis_mask
  if (!is.logical(final) || anyNA(final) || !identical(dim(final),dim(segmentation$cluster_map)))
    stop("Invalid frozen analysis support.")
  original <- which(final)
  n <- length(original)
  m <- nrow(h$children)
  if (n<1L || is.null(m) || m!=length(h$cost) || length(h$labels)!=n ||
      !is.matrix(h$children) || ncol(h$children)!=2L ||
      n-m!=length(h$roots) || any(!is.finite(h$cost)|h$cost<0))
    stop("Invalid chronological hierarchy.")
  if (!is.numeric(candidate_k) || !length(candidate_k) ||
      any(!is.finite(candidate_k)|candidate_k<1|candidate_k!=floor(candidate_k)|
            candidate_k>.Machine$integer.max))
    stop("candidate_k must contain positive integers.")
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("alpha must lie in (0,1).")
  if (!is.null(min_region_pixels) &&
      (!is.numeric(min_region_pixels) || length(min_region_pixels)!=1L ||
       !is.finite(min_region_pixels) || min_region_pixels<1 ||
       min_region_pixels!=floor(min_region_pixels)))
    stop("min_region_pixels must be one positive integer.")
  if (!is.null(tolerance) && (!is.numeric(tolerance)||length(tolerance)!=1L||
      !is.finite(tolerance)||tolerance<0)) stop("tolerance must be finite and nonnegative.")
  candidate_k <- sort(unique(as.integer(candidate_k)))
  root_k <- n-m
  available <- sort(unique(c(root_k,candidate_k[candidate_k>=root_k & candidate_k<=n])))
  unavailable <- setdiff(candidate_k,available)
  if (length(available)>256L) stop("Request at most 256 feasible cuts per profile.")
  X <- p$features[original,,drop=FALSE]
  q <- p$sample_validity[original,,drop=FALSE]
  if (!is.numeric(X)||!is.logical(q)||anyNA(q)||!identical(dim(X),dim(q))||
      any(!is.finite(X[q]))) stop("Invalid prepared measured features.")
  nc <- ncol(X)
  if (is.null(weights)) weights <- rep(1,nc)
  if (!is.numeric(weights)||length(weights)!=nc||any(!is.finite(weights)|weights<0))
    stop("weights must be nonnegative and aligned to selected feature coordinates.")
  # The target domain is fixed by discovery, not by candidate-specific coverage
  # or the realised validation fluxes. Zero-weight entries remain excluded.
  domain <- q & matrix(rep(weights>0,each=n),nrow=n)
  W <- sum(colSums(domain)*weights)
  if (!is.finite(W)||W<=0) stop("No positive weighted observed entries.")
  if (!is.null(local_domains)) {
    if (!is.list(local_domains) || !length(local_domains) ||
        is.null(names(local_domains)) || anyNA(names(local_domains)) ||
        any(!nzchar(names(local_domains))) || anyDuplicated(names(local_domains)))
      stop("local_domains must be a nonempty named list of native-grid masks.")
    if (!all(vapply(local_domains,function(mask)
        is.logical(mask) && !anyNA(mask) && identical(dim(mask),dim(final)),logical(1))))
      stop("Each local domain must be a complete logical native-grid mask.")
  }
  local_names <- names(local_domains)
  local_domain <- lapply(local_domains,function(mask)
    domain & matrix(rep(mask[original],nc),nrow=n))
  local_W <- vapply(local_domain,function(d)sum(colSums(d)*weights),numeric(1))
  if (any(!is.finite(local_W)|local_W<=0))
    stop("Every local domain needs positive weighted measured entries.")
  if (!is.null(local_tolerances) &&
      (is.null(local_domains) || !is.numeric(local_tolerances) ||
       !identical(names(local_tolerances),local_names) ||
       any(!is.finite(local_tolerances)|local_tolerances<0)))
    stop("local_tolerances must be named, finite, nonnegative and aligned to local_domains.")
  if (!is.null(resolution_contract)) {
    keys <- c("discovery_psf_fwhm","validation_psf_fwhm",
              "discovery_lsf_fwhm","validation_lsf_fwhm","psf_unit","lsf_unit","source")
    if (!is.list(resolution_contract) || !all(keys %in% names(resolution_contract)) ||
        any(!vapply(resolution_contract[keys[1:4]],function(x)
          is.numeric(x) && length(x)>0L && all(is.finite(x)&x>0),logical(1))) ||
        any(!vapply(resolution_contract[keys[5:7]],function(x)
          is.character(x) && length(x)==1L && !is.na(x) && nzchar(x),logical(1))))
      stop("Declare finite positive PSF/LSF FWHM, units and source.")
    for (pair in list(keys[1:2],keys[3:4])) {
      if (!isTRUE(all.equal(resolution_contract[[pair[1]]],
                            resolution_contract[[pair[2]]],tolerance=1e-8,
                            check.attributes=FALSE)))
        stop("Discovery and validation PSF/LSF must be matched before scoring.")
    }
  }
  X[!q] <- 0
  # Replay full chronological history once; preserve raw inversions and roots.
  group <- seq_len(n)
  members <- vector("list", n+m)
  for (i in seq_len(n)) members[[i]] <- i
  cuts <- vector("list",length(available)); names(cuts) <- as.character(available)
  capture <- function(k) {
    lab <- match(group,unique(group))
    stopifnot(length(unique(lab))==k)
    cuts[[as.character(k)]] <<- lab
  }
  if (n %in% available) capture(n)
  if (m>0L) for (t in seq_len(m)) {
    child <- h$children[t,]
    node <- n+t
    if (anyNA(child)||any(child<1L|child>=node)||child[1]==child[2]||
        any(lengths(members[child])==0L)) stop("Invalid merge children.")
    idx <- c(members[[child[1]]],members[[child[2]]])
    group[idx] <- node
    members[child] <- list(integer(),integer())
    members[[node]] <- idx
    if ((n-t) %in% available) capture(n-t)
  }
  # Check the original reported cut independently of label numbering.
  if (h$actual_k %in% available &&
      !identical(as.integer(cuts[[as.character(h$actual_k)]]),as.integer(h$labels)))
    stop("Chronological replay does not reproduce the original labels.")
  if (any(lengths(cuts)!=n)) stop("Missing feasible hierarchy cut.")
  # No imputation: zero is used only in sums with an explicit contributor count.
  predict <- function(lab) {
    cnt <- rowsum(q+0,lab,reorder=TRUE)
    mu <- rowsum(X,lab,reorder=TRUE)/pmax(cnt,1)
    # On the scoring domain each mean has at least its own measured contributor.
    mu[lab,,drop=FALSE]
  }
  weighted_sum <- function(a) sum(colSums(a)*weights)
  profile <- data.frame(k=available, observed_mse=NA_real_,
                        observed_sse=NA_real_, observed_entries=sum(domain),
                        compression_ratio=n/available,
                        internal_boundary_edges=NA_integer_,
                        minimum_region_pixels=NA_integer_,
                        regions_below_minimum=NA_integer_,
                        excess_validation_loss=NA_real_, upper_excess_loss=NA_real_,
                        marginal_validation_gain_per_region=NA_real_,
                        marginal_validation_gain_sd_bound=NA_real_,
                        marginal_validation_gain_threshold=NA_real_,
                        marginal_validation_gain_lower_bound=NA_real_)
  local_profiles <- lapply(local_names,function(name) data.frame(
    k=available, observed_mse=NA_real_, observed_entries=sum(local_domain[[name]]),
    excess_validation_loss=NA_real_, upper_excess_loss=NA_real_,
    marginal_validation_gain_per_region=NA_real_,
    marginal_validation_gain_sd_bound=NA_real_,
    marginal_validation_gain_threshold=NA_real_,
    marginal_validation_gain_lower_bound=NA_real_))
  names(local_profiles) <- local_names
  edges <- .four_neighbour_edges(final)
  reference_k <- max(available)
  have_validation <- !is.null(validation)
  if (have_validation) {
    if (!is.list(validation) || !isTRUE(validation$independent) ||
        !isTRUE(validation$unbiased) || !is.character(validation$source) ||
        length(validation$source)!=1L || is.na(validation$source) || !nzchar(validation$source) ||
        !identical(validation$representation_id,p$representation_id) ||
        !identical(as.integer(validation$selected_channel_indices),as.integer(p$selected_channel_indices)) ||
        !is.character(validation$error_model) || length(validation$error_model)!=1L ||
        !validation$error_model %in% c("gaussian","variance_only") ||
        !is.matrix(validation$features) || !is.numeric(validation$features) ||
        !is.matrix(validation$variance) || !is.numeric(validation$variance) ||
        !identical(dim(validation$features),dim(p$features)) ||
        !identical(dim(validation$variance),dim(p$features)))
      stop("Require independently measured, aligned, unbiased validation with marginal variance and provenance.")
    Y <- validation$features[original,,drop=FALSE]
    V <- validation$variance[original,,drop=FALSE]
    if (any(!is.finite(Y[domain]))||any(!is.finite(V[domain])|V[domain]<0))
      stop("Validation must cover the entire fixed scoring domain; no silent deletion.")
    Y[!domain] <- 0
    V[!domain] <- 0
    sd <- sqrt(V)
    covariance <- validation[["covariance", exact=TRUE]]
    covariance_structure <- if (is.null(validation[["covariance_structure", exact=TRUE]]))
      "unknown" else validation[["covariance_structure", exact=TRUE]]
    if (!is.character(covariance_structure) || length(covariance_structure)!=1L ||
        !covariance_structure %in% c("unknown","independent"))
      stop("covariance_structure must be 'unknown' or 'independent'.")
    if (!is.null(covariance) && covariance_structure=="independent")
      stop("Supply either full covariance or an independent-entry declaration.")
    if (!is.null(covariance)) {
      nv <- sum(domain)
      if (!is.matrix(covariance) || !is.numeric(covariance) ||
          !identical(dim(covariance),c(nv,nv)) ||
          any(!is.finite(covariance)) ||
          !isTRUE(all.equal(covariance,t(covariance),tolerance=1e-10)) ||
          !isTRUE(all.equal(diag(covariance),V[domain],tolerance=1e-8)) ||
          min(eigen(covariance,symmetric=TRUE,only.values=TRUE)$values) <
            -1e-8*max(1,max(diag(covariance))))
        stop("Validation covariance must be finite, symmetric, positive semidefinite and match marginal variance.")
    }
    if (validation$error_model=="gaussian" && !isTRUE(validation$joint_gaussian))
      stop("Gaussian bounds require an explicitly declared jointly Gaussian validation error model.")
    base <- predict(cuts[[as.character(reference_k)]])
    # A one-sided union bound is simultaneous over every non-reference candidate.
    tail <- alpha/max(1,(length(available)-1L)*(1L+length(local_domain)))
    critical <- if (validation$error_model=="gaussian")
      stats::qnorm(tail,lower.tail=FALSE) else sqrt((1-tail)/tail)
  }
  score <- function(fit,reference,mask,normalizer) {
    a <- reference-fit
    a[!mask] <- 0
    delta <- weighted_sum(a*(2*Y-fit-reference))/normalizer
    coefficient <- 2*a*matrix(rep(weights,each=n),nrow=n)/normalizer
    bound_sd <- if (!is.null(covariance))
      sqrt(max(0,drop(crossprod(coefficient[domain],covariance%*%coefficient[domain])))) else
      if (covariance_structure=="independent")
        sqrt(sum(coefficient[domain]^2*V[domain])) else
        sum(abs(coefficient[domain])*sd[domain])
    c(delta=delta,sd_bound=bound_sd,threshold=critical*bound_sd,
      upper=delta+critical*bound_sd,lower=delta-critical*bound_sd)
  }
  previous_fit <- NULL
  for (i in seq_along(available)) {
    lab <- cuts[[i]]
    fit <- predict(lab)
    resid <- X-fit
    resid[!domain] <- 0
    sse <- weighted_sum(resid^2)
    if (!is.finite(sse)) stop("Nonfinite reconstruction loss.")
    profile$observed_sse[i] <- sse
    profile$observed_mse[i] <- sse/W
    profile$internal_boundary_edges[i] <- if(nrow(edges))sum(lab[edges[,1]]!=lab[edges[,2]]) else 0L
    region_sizes <- tabulate(lab,nbins=available[i])
    profile$minimum_region_pixels[i] <- min(region_sizes)
    if (!is.null(min_region_pixels))
      profile$regions_below_minimum[i] <- sum(region_sizes<min_region_pixels)
    if (have_validation) {
      # (Y-m)^2 - (Y-base)^2 = (base-m)*(2Y-m-base).
      # The contrast is linear in validation noise. No noise-floor subtraction
      # or independence between voxels is required for its expectation.
      scored <- score(fit,base,domain,W)
      delta <- scored[["delta"]]; upper <- scored[["upper"]]
      if (!is.finite(delta)||!is.finite(upper)) stop("Nonfinite validation contrast.")
      profile$excess_validation_loss[i] <- delta
      profile$upper_excess_loss[i] <- upper
      if (i>1L) {
        gain <- score(previous_fit,fit,domain,W)/diff(available[(i-1L):i])
        profile$marginal_validation_gain_per_region[i] <- gain[["delta"]]
        profile$marginal_validation_gain_sd_bound[i] <- gain[["sd_bound"]]
        profile$marginal_validation_gain_threshold[i] <- gain[["threshold"]]
        profile$marginal_validation_gain_lower_bound[i] <- gain[["lower"]]
      }
    }
    if (length(local_domain)) for (name in local_names) {
      local_profiles[[name]]$observed_mse[i] <-
        weighted_sum(replace(resid^2,!local_domain[[name]],0))/local_W[[name]]
      if (have_validation) {
        scored <- score(fit,base,local_domain[[name]],local_W[[name]])
        local_profiles[[name]]$excess_validation_loss[i] <- scored[["delta"]]
        local_profiles[[name]]$upper_excess_loss[i] <- scored[["upper"]]
        if (i>1L) {
          gain <- score(previous_fit,fit,local_domain[[name]],local_W[[name]])/
            diff(available[(i-1L):i])
          local_profiles[[name]]$marginal_validation_gain_per_region[i] <- gain[["delta"]]
          local_profiles[[name]]$marginal_validation_gain_sd_bound[i] <- gain[["sd_bound"]]
          local_profiles[[name]]$marginal_validation_gain_threshold[i] <- gain[["threshold"]]
          local_profiles[[name]]$marginal_validation_gain_lower_bound[i] <- gain[["lower"]]
        }
      }
    }
    previous_fit <- fit
  }
  # Same-entry, same-weight squared reconstruction error cannot increase
  # under refinement. Check the exact unweighted SSE against Ward increments.
  if (all(weights==1)) {
    expected <- c(0,cumsum(h$cost))[n-available+1L]
    if (!isTRUE(all.equal(profile$observed_sse,expected,tolerance=1e-7,
                         check.attributes=FALSE)))
      stop("Observed-entry loss does not reproduce the frozen merge objective.")
  }
  coarse_loss <- profile$observed_mse[1]
  profile$relative_distortion <- if (coarse_loss>0)
    profile$observed_mse/coarse_loss else rep(0,nrow(profile))
  profile$marginal_mse_gain_per_region <- c(NA_real_,
    -diff(profile$observed_mse)/diff(profile$k))
  profile$marginal_boundary_edges_per_region <- c(NA_real_,
    diff(profile$internal_boundary_edges)/diff(profile$k))
  if (!is.null(suggestion_method) &&
      (!is.character(suggestion_method) || length(suggestion_method)!=1L ||
       is.na(suggestion_method) || suggestion_method!="nominated"))
    stop("suggestion_method must be NULL or 'nominated'.")
  suggested <- NA_integer_
  suggestion_status <- "NOT_REQUESTED"
  if (!is.null(suggestion_k) && is.null(suggestion_method))
    stop("suggestion_k requires suggestion_method='nominated'.")
  if (identical(suggestion_method,"nominated")) {
    if (!is.numeric(suggestion_k) || length(suggestion_k)!=1L ||
        !is.finite(suggestion_k) || suggestion_k!=floor(suggestion_k) ||
        !suggestion_k %in% available)
      stop("Nominate one evaluated feasible count as suggestion_k.")
    suggested <- as.integer(suggestion_k)
    suggestion_status <- "CALLER_NOMINATED_DISPLAY_CUT"
  }
  selected <- NA_integer_
  reason <- if (!have_validation) "NO_INDEPENDENT_VALIDATION" else
    if (is.null(tolerance)) "NO_SCIENTIFIC_TOLERANCE" else
      if (length(local_domain) && is.null(local_tolerances)) "NO_LOCAL_TOLERANCES" else
        "NO_ADMISSIBLE_CANDIDATE"
  if (have_validation && !is.null(tolerance) &&
      (!length(local_domain) || !is.null(local_tolerances))) {
    ok <- profile$upper_excess_loss<=tolerance
    if (!is.null(min_region_pixels)) ok <- ok & profile$regions_below_minimum==0L
    if (length(local_domain)) for (name in local_names)
      ok <- ok & local_profiles[[name]]$upper_excess_loss<=local_tolerances[[name]]
    if (any(ok)) {
      selected <- min(profile$k[ok])
      reason <- if(selected==reference_k) "REFERENCE_ONLY_NO_SUPPORTED_COMPRESSION" else
        "CONDITIONAL_EXCESS_LOSS_BOUND"
    }
  }
  native_maps <- lapply(cuts,function(lab) {
    map <- matrix(NA_integer_,nrow(final),ncol(final))
    map[original] <- lab
    map
  })
  list(profile=profile,local_profiles=local_profiles,labels=native_maps,requested_k=candidate_k,
       unavailable_k=unavailable,coarsest_feasible_k=root_k,
       reference_k=reference_k,eligible_pixels=n,scoring_weight=W,
       selected_k=selected,selection_status=reason,
       selection_abstained=is.na(selected) || identical(reason,"REFERENCE_ONLY_NO_SUPPORTED_COMPRESSION"),
       suggested_k=suggested,suggestion_status=suggestion_status,
       tolerance=tolerance,local_tolerances=local_tolerances,alpha=alpha,
       min_region_pixels=min_region_pixels,
       representation_id=p$representation_id,representation=p$representation$type,
       coverage_qc=segmentation$coverage_qc,
       provenance=list(empirical="In-sample observed-entry weighted squared distortion; not information in bits",
         selection="Independent validation excess loss relative to finest evaluated cut; conditional on caller declarations",
         marginal_gain="Direct held-out contrast between consecutive evaluated cuts per added region; lower bound is simultaneous over evaluated intervals and local domains",
         covariance=if(have_validation && !is.null(covariance))
           "Supplied full covariance of scored entries" else
           if(have_validation && covariance_structure=="independent")
             "Caller-declared independent feature errors" else
             "Worst-case covariance bound from marginal variances; no voxel independence assumption",
         spatial_spectral_resolution=if(is.null(resolution_contract))
           "PSF and LSF unverified; observed convolved features only" else
           resolution_contract,
         spatial_area_screen="Minimum area is a necessary diagnostic, not proof of PSF resolution",
         validation_source=if(have_validation)validation$source else NULL,
         error_model=if(have_validation)validation$error_model else NULL,
         feature_weights=weights,
         hierarchy="Chronological cuts; no monotonicized heights or forced merges",
         physical_populations="Not inferred"))
}
