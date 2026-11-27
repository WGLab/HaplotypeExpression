# Embedded Arial fonts for both output and intermediate text measurement.
arial_pdf <- function(filename, width=7, height=7, family="Arial", ...) {
  if (capabilities("aqua")) {
    grDevices::quartz(type="pdf", file=filename, width=width, height=height,
                      family=family, ...)
  } else {
    grDevices::cairo_pdf(filename=filename, width=width, height=height,
                         family=family, ...)
  }
}
options(device=function(...) arial_pdf(tempfile(fileext=".pdf"), ...))
cowplot::set_null_device(function(width, height) {
  arial_pdf(tempfile(fileext=".pdf"), width=width, height=height)
  grDevices::dev.control("enable")
})
