#!/usr/bin/env Rscript
# Full spatial footprint and all 4563 native wavelengths of a MaNGA LOGCUBE.
# The nominated k=8 cut is a display suggestion, not a selected cut.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Usage: Rscript run_manga_native_full.R staged_cube output_directory")
suppressPackageStartupMessages(pkgload::load_all(".",quiet=TRUE))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
root <- normalizePath(args[1],mustWork=TRUE)
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[2],mustWork=TRUE)
meta <- jsonlite::read_json(file.path(root,"metadata.json"),simplifyVector=TRUE)
stopifnot(identical(meta$schema,"capivara-native-full-logcube-v1"))
d <- as.integer(meta$shape_r_x_y_wave); n <- prod(d)
read_array <- function(name,size,what) {
  con <- file(file.path(root,name),"rb"); on.exit(close(con))
  x <- readBin(con,what=what,n=n,size=size,endian="little")
  if(length(x)!=n) stop("Truncated binary staged cube: ",name)
  array(x,d)
}
flux <- read_array("flux.f32",4,"numeric")
variance <- read_array("variance.f32",4,"numeric")
valid <- read_array("valid.u8",1,"integer")==1L
wave <- scan(file.path(root,"wavelength.csv"),quiet=TRUE,sep=",")
stopifnot(length(wave)==d[3],all(diff(wave)>0),sum(valid)==meta$valid_entries,
          all(is.finite(flux[valid])),all(is.finite(variance[valid]) & variance[valid]>0))
message("Loaded full native cube: ",paste(d,collapse=" x "),"; valid samples ",sum(valid))
rep <- full_flux_representation(coordinate_domain=list(
  kind="wavelength",frame="observed",medium="vacuum",range=NULL),
  units=list(input=meta$flux_unit,output=meta$flux_unit,
             amplitude="retained in representation"))
fit <- segment_large(list(imDat=flux,wavelength=wave,
  wavelength_frame="observed",wavelength_medium="vacuum"),
  Ncomp=8L,var_cube=list(imDat=variance),sample_validity=valid,
  representation=rep,return_details=TRUE)
candidate <- c(1L,2L,3L,4L,6L,8L,12L,16L,24L,32L,48L,64L)
if(!is.numeric(meta$pixel_scale_arcsec)||length(meta$pixel_scale_arcsec)!=1L||
   !is.finite(meta$pixel_scale_arcsec)||meta$pixel_scale_arcsec<=0)
  stop("Native WCS pixel scale is required for the PSF area diagnostic.")
psf_footprint_pixels <- ceiling(pi*(meta$r_band_psf_fwhm_arcsec_header_proxy/
                                   (2*meta$pixel_scale_arcsec))^2)
profile <- partition_resolution(fit,candidate,suggestion_method="nominated",
  suggestion_k=8L,min_region_pixels=psf_footprint_pixels)
stopifnot(profile$selection_abstained,
          identical(profile$selection_status,"NO_INDEPENDENT_VALIDATION"),
          identical(profile$labels[[as.character(fit$Ncomp)]],fit$cluster_map),
          all(diff(profile$profile$observed_sse)<=1e-5))
message("Hierarchy done: ",profile$eligible_pixels," pixels; roots ",
        profile$coarsest_feasible_k,"; nominated display k ",profile$suggested_k)
f <- matrix(flux,nrow=prod(d[1:2])); q <- matrix(valid,nrow=prod(d[1:2]))
f[!q] <- 0
contributors <- rowSums(q)
mean_map <- matrix(rowSums(f)/pmax(contributors,1),d[1],d[2])
mean_map[contributors==0] <- NA_real_
v <- matrix(variance,nrow=prod(d[1:2])); v[!q] <- 0
sigma_map <- matrix(sqrt(rowSums(v)/pmax(contributors,1)),d[1],d[2])
sigma_map[contributors==0] <- NA_real_
record <- function(id,title,group,kind,unit,m,note) list(
  id=id,title=title,group=group,kind=kind,unit=unit,note=note,
  values=lapply(seq_len(ncol(m)),function(j)as.list(m[,j])))
suggestion <- profile$suggested_k
available <- profile$profile$k
maps <- list(record("native_mean","Mean flux across all native channels","overview",
  "continuous",meta$flux_unit,mean_map,
  "Mean of finite unmasked flux densities across the full observed-vacuum wavelength axis."),
  record("native_sigma","Typical diagonal flux error","overview",
    "continuous",meta$flux_unit,sigma_map,
    "RMS of native per-channel standard errors from IVAR; not an uncertainty on the spectral mean. Spatial covariance is excluded."))
# The Atlas displays every eighth native sample. The analysis and the exported
# suggested-cut regional spectrum table retain every native wavelength.
display_channel <- seq.int(1L,d[3],by=8L)
spectra <- list()
for(k in available) {
  lab <- as.vector(profile$labels[[as.character(k)]])
  idx <- which(!is.na(lab))
  acc <- rowsum(replace(f[idx,display_channel,drop=FALSE],
                        !q[idx,display_channel,drop=FALSE],0),lab[idx],reorder=TRUE)
  cnt <- rowsum(q[idx,display_channel,drop=FALSE]+0,lab[idx],reorder=TRUE)
  means <- acc/pmax(cnt,1)
  means[cnt==0] <- NA_real_
  spectra[[as.character(k)]] <- lapply(seq_len(nrow(means)),
    function(i)as.list(means[i,]))
}
lab <- as.vector(profile$labels[[as.character(suggestion)]])
idx <- which(!is.na(lab))
acc <- rowsum(replace(f[idx,,drop=FALSE],!q[idx,,drop=FALSE],0),lab[idx],reorder=TRUE)
cnt <- rowsum(q[idx,,drop=FALSE]+0,lab[idx],reorder=TRUE)
means <- acc/pmax(cnt,1); means[cnt==0] <- NA_real_
utils::write.csv(data.frame(wavelength_angstrom_vacuum_observed=wave,t(means)),
  file.path(out,"suggested-cut-regional-spectra-all-native-channels.csv"),row.names=FALSE)
cuts <- lapply(seq_along(available),function(i)list(
  k=available[i],observed_mse=profile$profile$observed_mse[i],
  internal_boundary_edges=profile$profile$internal_boundary_edges[i],
  minimum_region_pixels=profile$profile$minimum_region_pixels[i],
  regions_below_psf_footprint=profile$profile$regions_below_minimum[i],
  values=lapply(seq_len(d[2]),function(j)as.list(profile$labels[[i]][,j]))))
bundle <- list(schema="capivara-galaxy-views-v1",object=meta$object,
  source="SDSS DR17 MaNGA native full LOGCUBE; no DAP",
  nx=d[1],ny=d[2],line="Full observed-frame native spectrum",
  redshift=NA_real_,maps=maps,
  resolutions=list(status=profile$selection_status,
    interpretation="Scientific selection abstains: this full nine-exposure partition has no independent held-out validation.",
    representations=list(list(id="full_flux",title="Absolute flux",
      note="All native observed-vacuum channels; absolute amplitude retained.",
      reference_k=profile$reference_k,selected_k=NULL,
      suggested_k=suggestion,suggestion_status=profile$suggestion_status,
      cuts=cuts))),
  spectra=list(wavelength_angstrom_vacuum_observed=as.list(wave[display_channel]),
    display_native_channel_step=8L,representation_id="full_flux",by_k=spectra),
  provenance=list(source_url=meta$source_url,source_sha256=meta$source_sha256,
    drp_version=meta$drp_version,drp_quality=meta$drp_quality,
    source_shape_fits_wave_y_x=meta$shape_fits_wave_y_x,
    native_channels=d[3],wavelength_interval_angstrom=meta$wavelength_interval_angstrom,
    wavelength_frame="observed",wavelength_medium="vacuum",mask_rule=meta$mask_rule,
    valid_entries=meta$valid_entries,eligible_pixels=profile$eligible_pixels,
    psf_r_band_fwhm_arcsec_header_proxy=meta$r_band_psf_fwhm_arcsec_header_proxy,
    pixel_scale_arcsec=meta$pixel_scale_arcsec,
    psf_fwhm_disk_area_screen_pixels=psf_footprint_pixels,
    psf_screen_interpretation="Necessary area diagnostic only; narrow regions may remain unresolved",
    lsfpost_median_native_values=meta$lsfpost_median_native_values,
    spatial_covariance=meta$spatial_covariance,spectral_covariance=meta$spectral_covariance,
    selection="ABSTAIN: no independent validation or covariance-calibrated tolerance",
    suggestion="User-nominated visual display cut k=8; no statistical selection",dap_dependency="none"))
jsonlite::write_json(bundle,file.path(out,"views.json"),auto_unbox=TRUE,digits=NA,na="null")
saveRDS(list(profile=profile,metadata=meta),file.path(out,"profile.rds"),compress="xz")
utils::write.csv(profile$profile,file.path(out,"loss-profile.csv"),row.names=FALSE)
map_panel <- function(mat,title,categorical=FALSE,legend_name="Mean flux") {
  df <- data.frame(x=rep(seq_len(d[1]),d[2]),y=rep(seq_len(d[2]),each=d[1]),z=as.vector(mat))
  if(categorical)df$z <- factor(df$z)
  p <- ggplot(df,aes(x,y,fill=z))+geom_raster()+coord_equal(expand=FALSE)+
    labs(title=title,x="Native axis 1",y="Native axis 2")+
    theme_minimal(base_size=11)+theme(panel.grid=element_blank(),
      plot.title=element_text(face="bold",size=11),legend.position="bottom")
  if(categorical)p+scale_fill_manual(values=rep(c("#1E295B","#E3D75A","#4E74A6",
    "#B58B2B","#68A69C","#C96442","#80538A","#44312A"),8),
    na.value="white",name="Region ID") else
    p+scale_fill_viridis_c(option="C",na.value="white",name=legend_name)
}
curve <- ggplot(profile$profile,aes(k,observed_mse))+geom_line(colour="#1E295B")+
  geom_point(colour="#1E295B",size=1.5)+
  geom_vline(xintercept=suggestion,linetype=2,colour="#C96442")+
  scale_x_log10(breaks=available)+
  labs(title=paste0("Observed-entry loss · nominated k = ",suggestion),
       x="Regions",y="Mean squared flux density")+
  theme_minimal(base_size=11)+theme(plot.title=element_text(face="bold",size=11))
fig <- (map_panel(mean_map,"Full native mean spectrum")+
  map_panel(sigma_map,"Typical diagonal flux error",legend_name="RMS error")+
  map_panel(profile$labels[[as.character(suggestion)]],
            paste0("Suggested display cut · k = ",suggestion),TRUE)+curve)+
  plot_layout(widths=c(1,1,1,1.2))+plot_annotation(
    title=paste0("MaNGA ",meta$object," · complete native cube"),
    subtitle=paste0(d[1]," × ",d[2]," spaxels × ",d[3],
                    " observed-vacuum wavelengths; direct DR17 FLUX/IVAR/MASK"),
    caption="White cells lack usable samples. The dashed count is a visual nomination; the observed loss curve alone does not select it. Independent validation and covariance calibration are unavailable; PSF and LSF remain convolved.")
ggsave(file.path(out,"manga-full-cube-resolution.pdf"),fig,width=17,height=5.8,bg="white")
ggsave(file.path(out,"manga-full-cube-resolution.png"),fig,width=17,height=5.8,dpi=220,bg="white")
derivative <- ggplot(profile$profile[-1L,],
  aes(k,marginal_mse_gain_per_region))+geom_line(colour="#1E295B")+
  geom_point(colour="#1E295B",size=2)+
  geom_vline(xintercept=suggestion,linetype=2,colour="#C96442")+
  scale_x_log10(breaks=available)+scale_y_log10()+
  labs(title="Gain from each additional region",subtitle="Full native spectrum; finite candidate differences",
       x="Finer cut (regions)",y="Observed MSE decrease per added region")+
  theme_minimal(base_size=12)
ggsave(file.path(out,"manga-full-cube-derivative.pdf"),derivative,width=8,height=5,bg="white")
ggsave(file.path(out,"manga-full-cube-derivative.png"),derivative,width=8,height=5,dpi=220,bg="white")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
