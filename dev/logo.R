# Hex logo and favicons for the pkgdown site, drawn with grid and ragg.
#
# Run from the package root:
#
#   Rscript --vanilla dev/logo.R
#
# The geometry, fill, border and name size are shared with the hex logos of
# the author's other packages; the accent and the icon belong to this one.
# The icon repeats the plot() method for compare_widths(): one bar per
# direction over the tolerances at which it remains compatible, the strip
# that names the decision, a dashed line at the tolerance in use and
# diamonds at the two observed switching tolerances. The name is set in
# Century Gothic Bold. Writes man/figures/logo.png and the favicons in
# pkgdown/favicon; site.webmanifest there is kept by hand.

library(grid)
stopifnot(file.exists("DESCRIPTION"), dir.exists("man"), dir.exists("pkgdown"))
fonts <- systemfonts::system_fonts()
if (!any(fonts$family == "Century Gothic" & fonts$weight == "bold")) {
  stop("Century Gothic Bold is not installed.", call. = FALSE)
}
dir.create("man/figures", showWarnings = FALSE)
dir.create("pkgdown/favicon", showWarnings = FALSE)

# A pointy-top hexagon of circumradius 1 fills a 518 x 600 pixel image at
# 300 dpi. The icon is drawn in its own units, centred above the name.
s3 <- sqrt(3)
k <- (518 / 300) / s3
icon_centre <- c(0, 0.215)
icon_scale <- 0.455
inner_radius <- 1 - 0.05 / cos(pi / 6)
ink <- c(light = "#253446", dark = "#121A24", text = "#F4F6F8")
accent <- c(full = "#E57FC5", light = "#F8D0EA", dark = "#C0519A")

hexagon <- function(r) {
  a <- (90 + 60 * 0:5) * pi / 180
  list(x = r * cos(a), y = r * sin(a))
}
arc <- function(u, v, r, from, to) {
  t <- seq(from, to, length.out = 25) * pi / 180
  list(u = u + r * cos(t), v = v + r * sin(t))
}
icon_polygon <- function(u, v, gp) {
  grid.polygon(icon_centre[1] + icon_scale * u, icon_centre[2] + icon_scale * v,
               default.units = "native", gp = gp)
}
icon_line <- function(u, v, gp) {
  grid.lines(icon_centre[1] + icon_scale * u, icon_centre[2] + icon_scale * v,
             default.units = "native", gp = gp)
}
solid <- function(fill) {
  gpar(col = fill, fill = fill, lwd = 1.2, linejoin = "round")
}

# A rectangle with rounded corners; with r equal to half its height, a bar.
rounded <- function(u0, u1, v0, v1, r, gp) {
  corners <- list(
    arc(u1 - r, v1 - r, r, 0, 90), arc(u0 + r, v1 - r, r, 90, 180),
    arc(u0 + r, v0 + r, r, 180, 270), arc(u1 - r, v0 + r, r, 270, 360)
  )
  icon_polygon(unlist(lapply(corners, `[[`, "u")),
               unlist(lapply(corners, `[[`, "v")), gp)
}
# A bar without an upper end, which plot() draws with an arrowhead.
open_bar <- function(u0, u1, v, h, gp) {
  base <- u1 - 0.22
  left <- arc(u0 + h, v, h, 90, 270)
  icon_polygon(c(base, base, u1, base, base, left$u),
               c(v - h, v - 0.2, v, v + 0.2, v + h, left$v), gp)
}

draw_icon <- function() {
  rows <- c(reduce = 0.40, retain = -0.04, expand = -0.48)
  h <- 0.12
  # Reduction stays compatible at every tolerance above its lower limit,
  # expansion at every tolerance below its upper limit.
  reduce <- c(0.20, 1.04)
  retain <- c(-0.64, 0.58)
  expand <- c(-1.00, -0.24)
  axis_v <- -0.84
  strip_v <- 0.80

  faint <- gpar(col = grDevices::adjustcolor(ink[["text"]], alpha.f = 0.35),
                lwd = 1.3)
  icon_line(c(-1.02, 1.02), c(axis_v, axis_v), faint)
  for (tick in seq(-1, 1, by = 0.5)) {
    icon_line(c(tick, tick), c(axis_v, axis_v - 0.07), faint)
  }
  rounded(expand[1], expand[2], rows[["expand"]] - h, rows[["expand"]] + h, h,
          solid(accent[["dark"]]))
  rounded(retain[1], retain[2], rows[["retain"]] - h, rows[["retain"]] + h, h,
          solid(accent[["full"]]))
  open_bar(reduce[1], reduce[2], rows[["reduce"]], h, solid(accent[["light"]]))

  # The strip: one zone per direction where it is the only one compatible,
  # and a grey zone wherever several are and the decision is withheld.
  edges <- c(-1.02, retain[1], expand[2], reduce[1], retain[2], 1.02)
  withhold <- grDevices::adjustcolor(ink[["text"]], alpha.f = 0.22)
  zones <- c(accent[["dark"]], withhold, accent[["full"]], withhold,
             accent[["light"]])
  for (i in seq_along(zones)) {
    rounded(edges[i] + 0.022, edges[i + 1] - 0.022, strip_v - 0.075,
            strip_v + 0.075, 0.03, gpar(col = NA, fill = zones[i]))
  }

  # The tolerance in use falls where only retaining is compatible.
  icon_line(c(0, 0), c(axis_v, strip_v - 0.125),
            gpar(col = ink[["text"]], lwd = 1.8, lty = "22", lineend = "butt"))
  switching <- list(c(-0.44, mean(rows[c("expand", "retain")])),
                    c(0.39, mean(rows[c("retain", "reduce")])))
  for (at in switching) {
    icon_polygon(at[1] + 0.075 * c(0, 1, 0, -1), at[2] + 0.075 * c(1, 0, -1, 0),
                 solid(ink[["text"]]))
  }
}

draw_logo <- function() {
  pushViewport(viewport(width = unit(s3 * k, "in"), height = unit(2 * k, "in"),
                        xscale = c(-s3 / 2, s3 / 2), yscale = c(-1, 1)))
  outer <- hexagon(1)
  inner <- hexagon(inner_radius)
  grid.polygon(outer$x, outer$y, default.units = "native",
               gp = gpar(col = NA, fill = accent[["full"]]))
  grid.polygon(inner$x, inner$y, default.units = "native",
               gp = gpar(col = NA, fill = radialGradient(
                 unname(ink[c("light", "dark")]), cx1 = 0.5, cy1 = 0.62, r1 = 0,
                 cx2 = 0.5, cy2 = 0.62, r2 = 0.72)))
  pushViewport(viewport(
    xscale = c(-s3 / 2, s3 / 2), yscale = c(-1, 1),
    clip = polygonGrob(inner$x, inner$y, default.units = "native")
  ))
  draw_icon()
  name_gp <- gpar(fontfamily = "Century Gothic", fontface = "bold",
                  fontsize = 14.53, col = ink[["text"]])
  grid.text("dimcontrast", x = 0, y = -0.505, default.units = "native",
            vjust = 0, gp = name_gp)
  popViewport(2)
}

render <- function(file, scale) {
  ragg::agg_png(file, width = 518 * scale, height = 600 * scale,
                res = 300 * scale, background = "transparent")
  draw_logo()
  invisible(dev.off())
}
render("man/figures/logo.png", 1)

# Favicons: the logo fitted into a transparent square, as pkgdown expects.
large <- tempfile(fileext = ".png")
render(large, 2)
logo <- magick::image_read(large)
fit <- function(size) {
  img <- magick::image_resize(logo, magick::geometry_size_pixels(height = size),
                              filter = "Lanczos")
  img <- magick::image_extent(img, magick::geometry_size_pixels(size, size),
                              gravity = "center", color = "none")
  magick::image_strip(img)
}
icons <- c("favicon-96x96.png" = 96, "apple-touch-icon.png" = 180,
           "web-app-manifest-192x192.png" = 192,
           "web-app-manifest-512x512.png" = 512)
for (name in names(icons)) {
  magick::image_write(fit(icons[[name]]), file.path("pkgdown/favicon", name),
                      format = "png")
}
magick::image_write(c(fit(16), fit(32), fit(48)), "pkgdown/favicon/favicon.ico",
                    format = "ico")
small <- magick::image_strip(magick::image_resize(
  logo, magick::geometry_size_pixels(height = 192), filter = "Lanczos"))
small_png <- magick::image_write(small, format = "png")
svg <- paste0(
  "<svg xmlns=\"http://www.w3.org/2000/svg\" ",
  "xmlns:xlink=\"http://www.w3.org/1999/xlink\" width=\"518\" height=\"600\" ",
  "viewBox=\"0 0 518 600\"><image width=\"518\" height=\"600\" ",
  "xlink:href=\"data:image/png;base64,", jsonlite::base64_enc(small_png),
  "\"/></svg>\n"
)
writeBin(charToRaw(svg), "pkgdown/favicon/favicon.svg")
