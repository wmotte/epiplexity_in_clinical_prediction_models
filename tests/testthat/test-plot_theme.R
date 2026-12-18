test_that("palette and method colours are Okabe-Ito hex codes", {
  expect_length(bc_palette, 8)
  expect_true(all(grepl("^#[0-9A-F]{6}$", c(bc_palette, method_colours))))
  expect_true(all(method_colours %in% bc_palette))
})

test_that("number_ticks returns pretty breaks", {
  expect_equal(number_ticks(5)(c(0, 1)), pretty(c(0, 1), 5))
})

test_that("save_fig writes a PNG and a PDF", {
  dir <- withr::local_tempdir()
  p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
    ggplot2::geom_point() + theme_epi()
  out <- save_fig(p, "t", width = 2, height = 2, dir = dir)
  expect_true(all(file.exists(out)))
})
