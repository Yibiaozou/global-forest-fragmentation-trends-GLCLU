# Reproduce the figures and table without external data or a compiler.
args <- commandArgs(trailingOnly=TRUE)
steps <- intersect(args,c("figures","table"))
if (!length(steps)) steps <- c("table","figures")
source("R/common.R")
if ("table" %in% steps) source("validation/qa_geometry.R",local=new.env())
if ("figures" %in% steps) {
  Sys.setenv(FIGURE_OUT=normalizePath(out_dir("figures"),winslash="/"))
  source("figures/draw_all.R",chdir=TRUE)
}
message("Output directory: ",normalizePath(out))
