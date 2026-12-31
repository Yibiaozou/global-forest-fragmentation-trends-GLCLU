# Run with Rscript --vanilla draw_all.R from this directory.
for (i in 1:5) {
  message("Drawing Figure ", i)
  source(sprintf("Figure_%d.R", i), local = new.env(parent=globalenv()))
}
