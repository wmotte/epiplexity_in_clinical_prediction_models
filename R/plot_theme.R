# plot_theme.R
# ------------------------------------------------------------------------------
# House figure style, shared by sim/, emp/, math/ and ms/. Matches the style of
# wmotte's 2026 repositories: theme_classic base, top legend, bold facet strips,
# Okabe-Ito palette, pretty() ticks, 600 dpi PNG plus vector PDF.
# ------------------------------------------------------------------------------

#' Okabe-Ito palette used for every figure
#'
#' Colour-blind safe. Grey is reserved for references and the unshrunk model.
#'
#' @export
bc_palette <- c(grey = "#999999", orange = "#E69F00", skyblue = "#56B4E9",
                green = "#009E73", blue = "#0072B2", vermillion = "#D55E00",
                purple = "#CC79A7", yellow = "#F0E442")

#' Fixed colour per method family
#'
#' One colour per family so that a method looks the same in every figure.
#'
#' @export
method_colours <- c(
  "ML"            = unname(bc_palette["grey"]),
  "Heuristic"     = unname(bc_palette["skyblue"]),
  "Bootstrap"     = unname(bc_palette["skyblue"]),
  "Ridge"         = unname(bc_palette["blue"]),
  "Lasso"         = unname(bc_palette["green"]),
  "Elastic net"   = unname(bc_palette["green"]),
  "Epiplexity"    = unname(bc_palette["orange"]),
  "Epiplexity (variant)" = unname(bc_palette["vermillion"]),
  "PCA"           = unname(bc_palette["purple"])
)

#' ggplot2 theme for this project
#'
#' @param base_size Base font size in points.
#' @return A ggplot2 theme.
#' @export
theme_epi <- function(base_size = 11) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      legend.position = "top",
      strip.background = ggplot2::element_blank(),
      strip.text.x    = ggplot2::element_text(face = "bold"),
      strip.text.y    = ggplot2::element_text(face = "bold"))
}

#' Axis breaks from pretty()
#'
#' @param n Desired number of breaks.
#' @return A function of the axis limits, for `scale_*_continuous(breaks = )`.
#' @export
number_ticks <- function(n) function(limits) pretty(limits, n)

#' Save a figure as 600 dpi PNG and vector PDF
#'
#' The PNG goes through ragg (sRGB on macOS); the PDF through cairo_pdf, with a
#' plain pdf() fallback when cairo is unavailable.
#'
#' @param plot A ggplot object.
#' @param name File name without extension, e.g. `"fig1_learning_curve"`.
#' @param width,height Size in inches.
#' @param dir Output directory (created if needed).
#' @return The two file paths, invisibly.
#' @export
save_fig <- function(plot, name, width = 6.5, height = 3.9, dir = ".") {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  png_path <- file.path(dir, paste0(name, ".png"))
  pdf_path <- file.path(dir, paste0(name, ".pdf"))
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = 600,
                  device = png_dev, bg = "white")
  pdf_dev <- if (.cairo_ok()) grDevices::cairo_pdf else grDevices::pdf
  ggplot2::ggsave(pdf_path, plot, width = width, height = height, device = pdf_dev)
  invisible(c(png = png_path, pdf = pdf_path))
}

# capabilities("cairo") can report TRUE while the cairo DLL fails to load (macOS
# without XQuartz), so probe by opening a real device once per session.
.cairo_state <- new.env(parent = emptyenv())
.cairo_ok <- function() {
  if (is.null(.cairo_state$ok)) {
    tmp <- tempfile(fileext = ".pdf")
    .cairo_state$ok <- tryCatch({
      suppressWarnings(grDevices::cairo_pdf(tmp))
      grDevices::dev.off()
      file.exists(tmp) && file.size(tmp) > 0
    }, error = function(e) FALSE, warning = function(w) FALSE)
    unlink(tmp)
  }
  .cairo_state$ok
}
