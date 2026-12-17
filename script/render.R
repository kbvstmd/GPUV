# GPUV | run from the repository root with Rscript --vanilla script/render.R [Fig1 ...]
if (.Platform$OS.type=="windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
}
root <- normalizePath(".",winslash="/",mustWork=TRUE)
all_figures <- c(paste0("Fig",1:6),paste0("FigS",1:7))
targets <- unique(commandArgs(trailingOnly=TRUE))
if(!length(targets)) targets <- all_figures
if(any(!targets %in% all_figures)) stop("Choose Fig1 to Fig6 or FigS1 to FigS7")
if(!file.exists(file.path(root,"script","Fig1","Fig1.R"))) stop("Run from the repository root")
if(!capabilities("cairo")) stop("R needs Cairo graphics support")
rscript <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
render <- function(id) {
  folder <- tempfile(pattern=paste0(id,"-"))
  dir.create(folder)
  on.exit({setwd(root);unlink(folder,recursive=TRUE)},add=TRUE)
  scripts <- file.path(root,"script",id)
  inputs <- file.path(root,"data",id)
  files <- c(list.files(scripts,full.names=TRUE),list.files(inputs,full.names=TRUE))
  if(!length(files) || !all(file.copy(files,folder,recursive=TRUE))) stop("Cannot stage ",id)
  setwd(folder)
  entry <- if (id=="FigS7") "render_fixed.R" else paste0(id,".R")
  status <- system2(rscript,c("--vanilla",entry))
  if (status!=0L) stop("Rendering failed for ",id)
  stem <- if (id=="Fig2") "Fig2_chord" else id
  suffix <- c(".pdf","_300dpi.jpg")
  result <- file.path(root,"build")
  dir.create(result,showWarnings=FALSE)
  if(!all(file.copy(paste0(stem,suffix),file.path(result,paste0(id,suffix)),overwrite=TRUE))) stop("Missing output for ",id)
  message("Rendered ",id)
}
for(id in targets) render(id)

