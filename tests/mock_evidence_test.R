# Simulated Thermo backend: checks the evidence module logic without raw files. Run from the package folder.
options(PeptidePapp.root="/mnt/user-data/outputs/PeptidePapp"); suppressMessages({library(dplyr);library(tidyr);library(ggplot2);library(ggpubr)})
for(f in list.files("/mnt/user-data/outputs/PeptidePapp/R",full.names=TRUE)) source(f,encoding="UTF-8")
set.seed(1)
# precursor centres sit about 0.26 below (MW + 4 H)/4, as in the real method; fragments for the two peptides come from the Quant Ion column
tg <- c(`GG-427`=1231.879, AMY5421=1220.101, TG_463_IS=1183.6235)
A0<-"/mnt/user-data/attachments/818fbc88-9a86-52c7-9572-55a72ea002ea/"
qi <- read_raw_peaks(paste0(A0,"31109e87-1AQED2_JC_82726_RawData.txt"))$data
qv <- function(an) as.numeric(strsplit(qi$quant_ion[qi$analyte==an & !is.na(qi$quant_ion)][1], ",")[[1]])
frag <- list(`GG-427`=qv("GG-427"), AMY5421=qv("AMY5421"), TG_463_IS=c(240.1,370.2,490.3))
rt0 <- c(`GG-427`=9.9, AMY5421=9.5, TG_463_IS=10.1); amp <- list(std=c(1e6,8e5,1.2e6), smp=c(2e5,0,1e6))
mk <- function(kind) {
  n <- 3*160; sc <- 1:n; tgt <- rep(names(tg), length.out=n); rt <- 8 + sc*(3/n)
  idx <- data.frame(scan=sc, scanType=sprintf("FTMS + p NSI Full ms2 %.4f@hcd30.00 [200-2500]", tg[tgt]), StartTime=rt, precursorMass=tg[tgt], MSOrder="Ms2", charge=4)
  ms1 <- data.frame(scan=n+1, scanType="FTMS + p NSI Full ms [300-2000]", StartTime=8, precursorMass=0, MSOrder="Ms", charge=NA)
  list(index=function(f) rbind(idx,ms1), spectra=function(f,scans) lapply(scans, function(s){ t<-tgt[s]; a<-amp[[kind]][match(t,names(tg))]*exp(-(rt[s]-rt0[t])^2/(2*0.05^2))
    fm <- frag[[t]]; list(scan=s, centroid.mZ=c(sort(c(fm+rnorm(3,0,0.0015), runif(40,150,900))), tg[t]), centroid.intensity=NULL)->z
    mzs <- z$centroid.mZ; it <- ifelse(apply(abs(outer(mzs,fm,"-"))<0.01,1,any), (a*c(1,.7,.5)[max.col(-abs(outer(mzs,fm,"-")))]+rnorm(length(mzs),0,200))+500, runif(length(mzs),200,3000)); it[length(it)] <- 5e4
    z$centroid.intensity <- pmax(it,1); z }))
}
dir.create("/tmp/evt",showWarnings=FALSE); file.create("/tmp/evt/Mix1_std.raw","/tmp/evt/sample_basal.raw")
cur <- "std"; options(PeptidePapp.raw_backend=list(index=function(f) mk(cur)$index(f), spectra=function(f,s){cur<<-if(grepl("std",f)) "std" else "smp"; mk(cur)$spectra(f,s)}))
A<-"/mnt/user-data/attachments/818fbc88-9a86-52c7-9572-55a72ea002ea/"
r<-withCallingHandlers(run_pipeline(paste0(A,"31109e87-1AQED2_JC_82726_RawData.txt"),paste0(A,"58eedb51-Protocol_Alternative_JC_82726_PPD.xlsx"),"/tmp/evt/out",evidence_files=c("/tmp/evt/sample_basal.raw","/tmp/evt/Mix1_std.raw"),make_report=FALSE), warning=function(w) {print(sys.calls()[max(1,length(sys.calls())-8):length(sys.calls())]); })
print(as.data.frame(r$evidence$table %>% select(analyte,type,label,role,n_scans,detected,apex_rt_min,fwhm_min,points_across_peak,cosine_vs_standard)))
print(r$evidence$unassigned)
