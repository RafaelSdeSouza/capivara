#!/usr/bin/env Rscript
# Discovery hierarchy from six complete dithered exposures, with three
# disjoint exposures reserved for descriptive held-out scoring in Python.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Usage: Rscript run_manga_exposure_split.R staged_split output_directory")
suppressPackageStartupMessages(pkgload::load_all(".",quiet=TRUE))
root <- normalizePath(args[1],mustWork=TRUE)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[2],mustWork=TRUE)
meta <- jsonlite::read_json(file.path(root,"metadata.json"),simplifyVector=TRUE)
stopifnot(identical(meta$schema,"capivara-manga-disjoint-dither-cubes-v1"))
d <- as.integer(meta$shape_r_x_y_wave)
n <- prod(d)
read_array <- function(name,size,what) {
  con <- file(file.path(root,name),"rb"); on.exit(close(con))
  x <- readBin(con,what=what,n=n,size=size,endian="little")
  if(length(x)!=n) stop("Truncated split cube: ",name)
  array(x,d)
}
flux <- read_array("discovery-flux.f32",4,"numeric")
variance <- read_array("discovery-variance.f32",4,"numeric")
valid <- read_array("discovery-valid.u8",1,"integer")==1L &
  read_array("validation-valid.u8",1,"integer")==1L
wave <- scan(file.path(root,"wavelength.csv"),quiet=TRUE,sep=",")
stopifnot(length(wave)==d[3],all(diff(wave)>0),sum(valid)>0,
          all(is.finite(flux[valid])),all(is.finite(variance[valid]) & variance[valid]>0))
message("Common complete native spectral entries: ",sum(valid))
rep <- full_flux_representation(coordinate_domain=list(
  kind="wavelength",frame="observed",medium="vacuum",range=NULL),
  units=list(input="1E-17 erg/s/cm2/Angstrom/spaxel",
             output="1E-17 erg/s/cm2/Angstrom/spaxel",
             amplitude="retained in representation"))
fit <- segment_large(list(imDat=flux,wavelength=wave,
  wavelength_frame="observed",wavelength_medium="vacuum"),
  Ncomp=8L,var_cube=list(imDat=variance),sample_validity=valid,
  representation=rep,return_details=TRUE)
candidate <- c(1L,2L,3L,4L,6L,8L,12L,16L,24L,32L,48L,64L)
profile <- partition_resolution(fit,candidate,suggestion_method="nominated",suggestion_k=8L,
  min_region_pixels=22L)
stopifnot(profile$selection_abstained,identical(profile$selection_status,
  "NO_INDEPENDENT_VALIDATION"),all(diff(profile$profile$observed_sse)<=1e-5))
message("Hierarchy: ",profile$eligible_pixels," spaxels, ",
        profile$reference_k," finest evaluated regions")
p <- fit$prepared_representation
X <- p$features
q <- p$sample_validity
X[!q] <- 0
for(k in profile$profile$k) {
  map <- profile$labels[[as.character(k)]]
  lab <- as.vector(map)
  original <- which(!is.na(lab))
  mu <- rowsum(X[original,,drop=FALSE],lab[original],reorder=TRUE)/
    pmax(rowsum(q[original,,drop=FALSE]+0,lab[original],reorder=TRUE),1)
  writeBin(as.integer(ifelse(is.na(lab),0L,lab)),file.path(out,paste0("labels-k",k,".i32")),
           size=4,endian="little")
  writeBin(as.numeric(t(mu)),file.path(out,paste0("means-k",k,".f64")),
           size=8,endian="little")
}
utils::write.csv(profile$profile,file.path(out,"discovery-loss-profile.csv"),row.names=FALSE)
jsonlite::write_json(list(schema="capivara-manga-exposure-hierarchy-v1",
  object=meta$object,held_out_set=meta$held_out_set,shape_r_x_y_wave=d,
  eligible_pixels=profile$eligible_pixels,reference_k=profile$reference_k,
  candidate_k=profile$profile$k,observed_entries=profile$profile$observed_entries[1],
  status="UNSELECTED; held-out PSF/LSF match and covariance still unverified"),
  file.path(out,"hierarchy-metadata.json"),auto_unbox=TRUE,pretty=TRUE)
saveRDS(list(profile=profile,split_metadata=meta),file.path(out,"profile.rds"),compress="xz")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
