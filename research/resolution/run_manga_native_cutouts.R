#!/usr/bin/env Rscript
# Direct DR17 LOGCUBE analysis of fixed 12x12, 5000--5100 A native cutouts.
# No DAP map or repeated exposure is used; selection therefore abstains.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Usage: Rscript run_manga_native_cutouts.R cutout_directory output_directory")
suppressPackageStartupMessages(library(capivara))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
if(!requireNamespace("jsonlite",quietly=TRUE)) stop("jsonlite required")
root <- normalizePath(args[1],mustWork=TRUE)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[2],mustWork=TRUE)
cases <- sort(list.dirs(root,recursive=FALSE,full.names=TRUE))
if(length(cases)<3L) stop("At least three direct IFU cubes are required.")
candidate <- c(1L,2L,3L,4L,6L,8L,12L,16L,24L,32L,48L,72L,144L)
record <- function(id,title,group,kind,unit,m,note) list(
  id=id,title=title,group=group,kind=kind,unit=unit,note=note,
  values=lapply(seq_len(ncol(m)),function(j)as.list(m[,j])))
map_panel <- function(mat,title,categorical=FALSE) {
  d <- data.frame(x=rep(1:12,12),y=rep(1:12,each=12),z=as.vector(mat))
  if(categorical) d$z <- factor(d$z)
  q <- ggplot(d,aes(x,y,fill=z))+geom_raster()+coord_equal(expand=FALSE)+
    labs(title=title,x=NULL,y=NULL)+theme_minimal(base_size=10)+
    theme(panel.grid=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),
          plot.title=element_text(size=10,face="bold"),legend.position="bottom")
  if(categorical) q+scale_fill_viridis_d(option="D",name="Region") else
    q+scale_fill_viridis_c(option="C",name="Flux density")
}
panels <- list(); summary <- list()
for(path in cases) {
  meta <- jsonlite::read_json(file.path(path,"metadata.json"),simplifyVector=TRUE)
  id <- meta$object
  readmat <- function(name) as.matrix(utils::read.csv(file.path(path,name),
    header=FALSE,na.strings=c("nan","NaN"),check.names=FALSE))
  f <- readmat("flux.csv"); vv <- readmat("variance.csv")
  q <- readmat("valid.csv")==1
  wave <- utils::read.csv(file.path(path,"wavelength.csv"))[[1]]
  stopifnot(identical(dim(f),c(144L,length(wave))),identical(dim(vv),dim(f)),
            identical(dim(q),dim(f)),all(is.finite(f[q])),all(is.finite(vv[q])&vv[q]>0),
            all(diff(wave)>0),meta$valid_entries==sum(q))
  d <- c(12L,12L,length(wave))
  flux <- array(f,d); variance <- array(vv,d); validity <- array(q,d)
  representation <- full_flux_representation(coordinate_domain=list(
    kind="wavelength",frame="observed",medium="vacuum",range=c(5000,5100)))
  fit <- segment_large(list(imDat=flux,wavelength=wave,
    wavelength_frame="observed",wavelength_medium="vacuum"),Ncomp=8L,
    var_cube=list(imDat=variance),sample_validity=validity,
    representation=representation,return_details=TRUE)
  profile <- partition_resolution(fit,candidate)
  stopifnot(identical(profile$selection_status,"NO_INDEPENDENT_VALIDATION"),
    is.na(profile$selected_k),profile$selection_abstained,
    all(diff(profile$profile$observed_sse)<=1e-6),
    identical(profile$labels[["8"]],fit$cluster_map))
  cuts <- lapply(seq_along(profile$profile$k),function(i) {
    k <- profile$profile$k[[i]]
    list(k=k,observed_mse=profile$profile$observed_mse[[i]],
      internal_boundary_edges=profile$profile$internal_boundary_edges[[i]],
      values=lapply(seq_len(12),function(j)
        as.list(profile$labels[[as.character(k)]][,j])))
  })
  band <- apply(replace(flux,!validity,NA_real_),c(1,2),mean,na.rm=TRUE)
  maps <- list(record("band_mean","Observed 5000–5100 Å mean","overview",
    "continuous",meta$flux_unit,band,"Native DR17 FLUX; no DAP measurement."),
    record("full_flux_k8","Full-flux display cut, k = 8","spectral",
      "categorical","Region ID",fit$cluster_map,
      "Chronological observed-entry hierarchy; k = 8 is a display cut, not a selected resolution."))
  bundle <- list(schema="capivara-galaxy-views-v1",object=id,
    source="SDSS DR17 MaNGA native LOGCUBE cutout; no DAP",
    nx=12L,ny=12L,line="Observed 5000–5100 Å native spectrum",
    redshift=NA_real_,maps=maps,
    resolutions=list(status="NO_INDEPENDENT_VALIDATION",
      interpretation="Diagnostic chronological cuts only; no scientifically selected resolution",
      representations=list(list(id="full_flux",title="Full flux",
        note="Native observed-vacuum 5000–5100 Å flux density; absolute amplitude retained.",
        reference_k=profile$reference_k,selected_k=NULL,cuts=cuts))),
    provenance=list(source_url=meta$source_url,source_sha256=meta$source_sha256,
      drp_version=meta$drp_version,drp_quality=meta$drp_quality,
      cutout_origin_zero_based_x_y=meta$cutout_origin_zero_based_x_y,
      native_channel_indices_zero_based=meta$selected_native_channel_indices_zero_based,
      wavelength_interval_angstrom=meta$wavelength_interval_angstrom,
      wavelength_frame="observed",wavelength_medium="vacuum",
      systemic_redshift="not used or inferred for this fixed observed-frame cutout",
      mask_rule=meta$mask_rule,valid_entries=meta$valid_entries,
      psf_r_band_fwhm_arcsec_header_proxy=meta$r_band_psf_fwhm_arcsec_header_proxy,
      lsfpost_median_native_header_values=meta$lsfpost_median_native_header_values,
      spatial_covariance="Uncalibrated; no independent validation or selected resolution",
      spectral_covariance="Not reconstructed from DRP; no held-out selection",
      selected_resolution="ABSTAIN",dap_dependency="none"))
  dest <- file.path(out,id); dir.create(dest,showWarnings=FALSE)
  jsonlite::write_json(bundle,file.path(dest,"views.json"),auto_unbox=TRUE,
    digits=NA,na="null",pretty=FALSE)
  saveRDS(list(profile=profile,metadata=meta),file.path(dest,"profile.rds"))
  summary[[id]] <- data.frame(object=id,native_channels=length(wave),
    eligible_pixels=profile$eligible_pixels,coarsest_feasible_k=profile$coarsest_feasible_k,
    observed_mse_k1=profile$profile$observed_mse[profile$profile$k==1],
    observed_mse_k8=profile$profile$observed_mse[profile$profile$k==8],
    selection_status=profile$selection_status,source_sha256=meta$source_sha256)
  curve <- ggplot(profile$profile,aes(k,observed_mse))+geom_line(colour="#1e295b")+
    geom_point(colour="#1e295b",size=1.5)+
    scale_x_log10(breaks=c(1,2,4,8,16,32,72,144))+
    labs(title="Observed-entry loss · selection abstains",x="Regions",
         y="Mean squared flux density")+theme_minimal(base_size=10)+
    theme(plot.title=element_text(size=10,face="bold"))
  panels[[id]] <- map_panel(band,paste("MaNGA",id,"· native mean"))+
    map_panel(profile$labels[["4"]],"Chronological cut · k = 4",TRUE)+
    map_panel(profile$labels[["8"]],"Chronological cut · k = 8",TRUE)+
    curve+plot_layout(widths=c(1,1,1,1.4))
  message(id,": ",profile$eligible_pixels," eligible pixels; ",
          length(wave)," native channels; ",profile$selection_status)
}
figure <- wrap_plots(panels,ncol=1)+plot_annotation(
  title="Direct DR17 cube cutouts: chronological spatial resolution",
  subtitle="Fixed central 12×12 spaxels and native observed-vacuum 5000–5100 Å channels; no DAP products",
  caption="The curves are in-sample observed-entry distortion. They cannot select a defensible cut without independent validation, a scientific tolerance and covariance calibration. k = 4 and 8 are display cuts only.")
ggsave(file.path(out,"manga-native-resolution.pdf"),figure,width=15,height=11,bg="white")
ggsave(file.path(out,"manga-native-resolution.png"),figure,width=15,height=11,dpi=220,bg="white")
utils::write.csv(do.call(rbind,summary),file.path(out,"summary.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
