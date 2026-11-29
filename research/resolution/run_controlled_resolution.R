#!/usr/bin/env Rscript
# Controlled observed-profile study. All tolerances below are experiment-specific
# declarations, not CAPIVARA defaults or astrophysical calibration.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Usage: Rscript run_controlled_resolution.R output_directory")
suppressPackageStartupMessages(pkgload::load_all(".",quiet=TRUE))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
dir.create(args[1],recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(args[1],mustWork=TRUE)
dir.create(file.path(out,"benchmark-inputs"),showWarnings=FALSE)
set.seed(20261128)
nr <- 12L; nc <- 12L; v <- seq(-4,4,length.out=17L)
noise_sd <- 0.08
global_tolerance <- 0.025
rare_tolerance <- 0.08
candidate <- c(1L,2L,3L,4L,6L,8L,12L,16L,24L,32L,48L,72L,144L)
dense_candidate <- c(1:16,24L,32L,48L,72L,144L)
psf_sigma_pixel <- 0.5
lsf_sigma_velocity <- 0.35
line <- function(center=0,width=0.85) exp(-0.5*((v-center)/sqrt(width^2+lsf_sigma_velocity^2))^2)
xy <- expand.grid(x=seq_len(nr),y=seq_len(nc))
rare <- matrix(FALSE,nr,nc); rare[5:6,5:6] <- TRUE
smooth_spatial <- function(a) {
  kernel <- outer(-2:2,-2:2,function(x,y) exp(-(x^2+y^2)/(2*psf_sigma_pixel^2)))
  kernel <- kernel/sum(kernel)
  z <- array(0,dim(a))
  for (j in seq_len(dim(a)[3])) for (x in seq_len(nr)) for (y in seq_len(nc)) {
    num <- 0; den <- 0
    for (dx in -2:2) for (dy in -2:2) {
      xx <- x+dx; yy <- y+dy
      if (xx<1||xx>nr||yy<1||yy>nc) next
      w <- kernel[dx+3,dy+3]; num <- num+w*a[xx,yy,j]; den <- den+w
    }
    z[x,y,j] <- num/den
  }
  z
}
signal <- function(case) {
  a <- array(0,c(nr,nc,length(v)))
  for (i in seq_len(nrow(xy))) {
    x <- xy$x[i]; y <- xy$y[i]
    profile <- switch(case,
      homogeneous=line(),
      discrete=line(if(x<=nr/2)-0.8 else 0.8),
      gradient=line((x-(nr+1)/2)*0.15),
      faint_structure=line()+if(rare[x,y]) 0.22*line(1.8,0.45) else 0,
      asymmetric=line()+if(x>nr/2) 0.38*line(1.6,0.5) else 0,
      multicomponent=line()+if(y>nc/2) 0.55*line(-1.6,0.45) else 0)
    a[x,y,] <- profile
  }
  smooth_spatial(a)
}
cases <- c("homogeneous","discrete","gradient","faint_structure",
           "asymmetric","multicomponent")
contract <- list(discovery_psf_fwhm=2.35482*psf_sigma_pixel,
                 validation_psf_fwhm=2.35482*psf_sigma_pixel,
                 discovery_lsf_fwhm=2.35482*lsf_sigma_velocity,
                 validation_lsf_fwhm=2.35482*lsf_sigma_velocity,
                 psf_unit="native pixels",lsf_unit="velocity grid units",
                 source="declared controlled convolution kernels")
results <- list(); panels <- list(); competing_panels <- list()
crossing_candidate <- function(profile) {
  d <- profile$profile
  supported <- d$marginal_validation_gain_lower_bound[-1L]>0
  first_unsupported <- which(!supported)[1L]
  if (is.na(first_unsupported)) first_unsupported <- length(d$k)
  list(k=d$k[first_unsupported],
       interval=if (first_unsupported<nrow(d))
         paste(d$k[first_unsupported],d$k[first_unsupported+1L],sep="->") else NA_character_,
       later_supported=if (first_unsupported<length(supported))
         any(supported[(first_unsupported+1L):length(supported)]) else FALSE)
}
map_panel <- function(mat,title,categorical=FALSE) {
  d <- data.frame(x=rep(seq_len(nr),nc),y=rep(seq_len(nc),each=nr),z=as.vector(mat))
  if(categorical) d$z <- factor(d$z)
  contrast_limit <- max(abs(mat),na.rm=TRUE)
  if (!categorical && contrast_limit<1e-6) contrast_limit <- 0.1
  ggplot(d,aes(x,y,fill=z))+geom_raster()+coord_equal(expand=FALSE)+
    (if(categorical) scale_fill_viridis_d(option="D",na.value="#e6e4df") else
       scale_fill_gradient2(low="#1E295B",mid="#F4F0DC",high="#C96442",
                            midpoint=0,limits=c(-contrast_limit,contrast_limit),
                            breaks=c(-contrast_limit,0,contrast_limit),
                            labels=function(x)formatC(x,format="f",digits=2),
                            na.value="#e6e4df"))+
    labs(title=title,x=NULL,y=NULL,fill=if(categorical) "Region" else "Red - blue")+
    theme_minimal(base_size=10)+
    theme(legend.position=if(categorical) "none" else "bottom",
          panel.grid=element_blank(),axis.text=element_blank(),
          axis.ticks=element_blank(),plot.title=element_text(size=10,face="bold"))
}
for (case in cases) {
  truth <- signal(case)
  discovery <- truth+array(rnorm(length(truth),sd=noise_sd),dim(truth))
  utils::write.csv(matrix(discovery,nr*nc,length(v)),
    file.path(out,"benchmark-inputs",paste0(case,".csv")),row.names=FALSE)
  validation_flux <- truth+array(rnorm(length(truth),sd=noise_sd),dim(truth))
  fit <- segment_large(list(imDat=discovery),Ncomp=1L,
    representation=full_flux_representation(),return_details=TRUE)
  p <- fit$prepared_representation
  validation <- list(features=matrix(validation_flux,nr*nc,length(v)),
    variance=matrix(noise_sd^2,nr*nc,length(v)),
    representation_id=p$representation_id,
    selected_channel_indices=p$selected_channel_indices,
    source="independent controlled Gaussian replicate",independent=TRUE,
    unbiased=TRUE,error_model="gaussian",joint_gaussian=TRUE,
    covariance_structure="independent")
  local <- if(case=="faint_structure") list(rare_structure=rare) else NULL
  local_tol <- if(case=="faint_structure") c(rare_structure=rare_tolerance) else NULL
  profile <- partition_resolution(fit,candidate,validation=validation,
    tolerance=global_tolerance,local_domains=local,local_tolerances=local_tol,
    resolution_contract=contract)
  dense_profile <- partition_resolution(fit,dense_candidate,validation=validation,
    tolerance=global_tolerance,local_domains=local,local_tolerances=local_tol,
    resolution_contract=contract)
  crossing <- crossing_candidate(profile)
  dense_crossing <- crossing_candidate(dense_profile)
  k <- if(profile$selection_abstained) profile$reference_k else profile$selected_k
  shown <- profile$labels[[as.character(k)]]
  results[[case]] <- list(profile=profile$profile,local_profiles=profile$local_profiles,
    selected_k=profile$selected_k,status=profile$selection_status,
    selection_abstained=profile$selection_abstained,displayed_k=k,
    crossing_candidate_k=crossing$k,crossing_interval=crossing$interval,
    later_supported=crossing$later_supported,
    dense_crossing_candidate_k=dense_crossing$k,
    dense_later_supported=dense_crossing$later_supported,
    actual_partition=shown,observed_line_flux=apply(discovery,1:2,sum),
    truth_line_flux=apply(truth,1:2,sum))
  loss <- profile$profile
  curve <- ggplot(loss,aes(k))+geom_line(aes(y=excess_validation_loss),colour="#1e295b")+
    geom_point(aes(y=excess_validation_loss),colour="#1e295b",size=1.5)+
    geom_line(aes(y=upper_excess_loss),colour="#b58b2b",linewidth=.6)+
    geom_hline(yintercept=global_tolerance,linetype=2,colour="#8a3333")+
    scale_x_log10(breaks=c(1,2,4,8,16,32,72,144))+
    labs(title="Held-out excess loss",x="Regions",y="Weighted squared flux")+
    theme_minimal(base_size=10)+theme(plot.title=element_text(size=10,face="bold"))
  signed <- apply(truth[,,v>0,drop=FALSE],1:2,sum)-
    apply(truth[,,v<0,drop=FALSE],1:2,sum)
  panels[[case]] <- map_panel(signed,paste(gsub("_"," ",case),"· true red-blue contrast"))+
    map_panel(shown,paste("Chronological cut · k =",k),TRUE)+
    curve+plot_layout(widths=c(1,1,1.5))
  competing_data <- rbind(
    data.frame(k=loss$k,y=loss$marginal_validation_gain_per_region,
               curve="Held-out gain"),
    data.frame(k=loss$k,y=loss$marginal_validation_gain_threshold,
               curve="Uncertainty threshold"))
  competing_data <- competing_data[is.finite(competing_data$y),]
  competing <- ggplot(competing_data,aes(k,y,colour=curve))+geom_hline(
    yintercept=0,colour="#999999",linewidth=.25)+
    geom_line(linewidth=.65)+geom_point(size=1.6)+
    geom_vline(xintercept=crossing$k,linetype=2,colour="#6B3F2A")+
    scale_x_log10(breaks=c(1,2,4,8,16,32,72,144))+
    scale_y_continuous(trans=scales::pseudo_log_trans(sigma=5e-5))+
    scale_colour_manual(values=c("Held-out gain"="#1E295B",
                                 "Uncertainty threshold"="#C96442"))+
    labs(title=paste0(gsub("_"," ",case)," · candidate ",crossing$k,
      if (crossing$k!=dense_crossing$k)
        paste0(" (dense grid: ",dense_crossing$k,")") else ""),
         x="Regions",y="Squared flux per added region",colour=NULL)+
    theme_minimal(base_size=10)+theme(
      plot.title=element_text(size=10,face="bold"),
      legend.position=if(case=="homogeneous") "bottom" else "none")
  competing_panels[[case]] <- map_panel(
    profile$labels[[as.character(crossing$k)]],
    paste("Chronological partition · k =",crossing$k),TRUE)+
    competing+plot_layout(widths=c(1,2))
  message(case,": ",profile$selection_status,"; selected=",profile$selected_k)
}
figure <- wrap_plots(panels,ncol=1)+plot_annotation(
  title="Spatial resolution under held-out profile loss",
  subtitle="Controlled Gaussian line profiles; blue = estimated excess, ochre = simultaneous upper bound, red = declared global tolerance",
  caption="Left maps show PSF- and LSF-convolved true red-minus-blue line flux, with separate colour scales. A displayed reference cut may indicate abstention. Local rare-structure tolerance is applied only to the predeclared faint case.")
ggsave(file.path(out,"controlled-resolution.pdf"),figure,width=14,height=20,bg="white")
ggsave(file.path(out,"controlled-resolution.png"),figure,width=14,height=20,dpi=220,bg="white")
competing_figure <- wrap_plots(competing_panels,ncol=1)
ggsave(file.path(out,"competing-curves.pdf"),competing_figure,
       width=12,height=18,bg="white")
ggsave(file.path(out,"competing-curves.png"),competing_figure,
       width=12,height=18,dpi=220,bg="white")
saveRDS(results,file.path(out,"controlled-resolution.rds"))
utils::write.csv(do.call(rbind,lapply(names(results),function(name) {
  r <- results[[name]]
  data.frame(case=name,r$profile,selected_k=r$selected_k,
    selection_status=r$status,selection_abstained=r$selection_abstained)
})),file.path(out,"controlled-resolution.csv"),row.names=FALSE)
utils::write.csv(do.call(rbind,lapply(names(results),function(name) {
  r <- results[[name]]
  data.frame(case=name,crossing_candidate_k=r$crossing_candidate_k,
    first_unsupported_interval=r$crossing_interval,
    later_supported=r$later_supported,
    dense_crossing_candidate_k=r$dense_crossing_candidate_k,
    dense_later_supported=r$dense_later_supported,
    tolerance_selected_k=r$selected_k)
})),file.path(out,"crossing-summary.csv"),row.names=FALSE)
# Exploratory repeatability check. Each row uses new, independently drawn
# discovery and validation cubes from the same fixed convolved signal.
set.seed(20261129)
repeat_rows <- vector("list",24L*length(cases)); row_id <- 0L
for (replicate_id in seq_len(24L)) for (case in cases) {
  truth <- signal(case)
  discovery <- truth+array(rnorm(length(truth),sd=noise_sd),dim(truth))
  validation_flux <- truth+array(rnorm(length(truth),sd=noise_sd),dim(truth))
  fit <- segment_large(list(imDat=discovery),Ncomp=1L,
    representation=full_flux_representation(),return_details=TRUE)
  p <- fit$prepared_representation
  validation <- list(features=matrix(validation_flux,nr*nc,length(v)),
    variance=matrix(noise_sd^2,nr*nc,length(v)),
    representation_id=p$representation_id,
    selected_channel_indices=p$selected_channel_indices,
    source="independent controlled Gaussian replicate",independent=TRUE,
    unbiased=TRUE,error_model="gaussian",joint_gaussian=TRUE,
    covariance_structure="independent")
  local <- if(case=="faint_structure") list(rare_structure=rare) else NULL
  local_tol <- if(case=="faint_structure") c(rare_structure=rare_tolerance) else NULL
  coarse <- partition_resolution(fit,candidate,validation=validation,
    tolerance=global_tolerance,local_domains=local,local_tolerances=local_tol,
    resolution_contract=contract)
  dense <- partition_resolution(fit,dense_candidate,validation=validation,
    tolerance=global_tolerance,local_domains=local,local_tolerances=local_tol,
    resolution_contract=contract)
  a <- crossing_candidate(coarse); b <- crossing_candidate(dense)
  row_id <- row_id+1L
  repeat_rows[[row_id]] <- data.frame(replicate=replicate_id,case=case,
    coarse_candidate_k=a$k,dense_candidate_k=b$k,
    coarse_later_supported=a$later_supported,
    dense_later_supported=b$later_supported,
    tolerance_selected_k=coarse$selected_k)
}
utils::write.csv(do.call(rbind,repeat_rows),file.path(out,"crossing-replicates.csv"),
  row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
