# Shared by every page in this folder; files starting with "_" are not pages.
library(roadrunner)
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6.6, fig.height = 4,
                      dpi = 192, out.width = "100%", fig.align = "left", rr = TRUE, warning = FALSE, message = FALSE)
options(width = 76, digits = 4)
cols <- c(blue = "#1f7fa8", gold = "#d08400", plum = "#8c3b52", ink = "#3b2320", dim = "#6f6259", line = "#e6e0d2")
palette(c(cols[["ink"]], cols[["blue"]], cols[["gold"]], cols[["plum"]], "#55652f", "#a39b90"))
knitr::knit_hooks$set(rr = function(before, options, envir) if (before)
  par(bg = "#fbf9f2", fg = cols[["dim"]], col.axis = cols[["dim"]], col.lab = cols[["ink"]], col.main = cols[["ink"]],
      mar = c(4, 4.2, 1.5, 1), mgp = c(2.5, 0.6, 0), tcl = -0.25, las = 1, bty = "l", pch = 16, cex.axis = 0.9, font.main = 1))

# an interactive figure: its data go to the page as JSON, pkgdown/assets/learners/widgets.js draws it
widget <- function(...) knitr::raw_html(widget_html(...))
widget_html <- function(name, data = list(), do = NULL) {
  js <- gsub("</", "<\\/", jsonlite::toJSON(data, auto_unbox = TRUE, digits = 5), fixed = TRUE)
  paste0('<div class="rr-widget" data-widget="', name, '">',
    if (!is.null(do)) paste0('<p class="rr-do">', do, "</p>"),
    '<script type="application/json">', js, "</script></div>\n",
    if (is.null(knitr::opts_knit$get("rr.js"))) { knitr::opts_knit$set(rr.js = TRUE)
      '<script src="../../learners/widgets.js" defer></script>\n' })
}
# every real dataset the learner was tried on, against the usual package
scores <- function(learner, ref) knitr::raw_html(paste0('<script src="../../learners/scores-', learner, '.js"></script>\n',
  widget_html("scores", list(learner = learner, ref = ref), "Each dot is one real dataset. Point at a dot to see which.")))
lede <- function(x) knitr::raw_html(paste0('<p class="rr-lede">', x, "</p>"))

# the motorcycle crash, used on several pages to compare learners
crash <- MASS::mcycle
grid <- seq(0, 60, by = 0.5)
crash_data <- function(...) list(x = crash$times, y = crash$accel, gx = grid, xl = "milliseconds after impact",
                                 yl = "Acceleration of the rider's head (g)", ...)
on_grid <- function(fit, ...) as.numeric(predict(fit, data.frame(times = grid), ...))

# penguins in two measurements, used on the pages about classifiers
penguins <- as.data.frame(na.omit(palmerpenguins::penguins))
penguin_data <- function(...) list(x = penguins$bill_length_mm, y = penguins$bill_depth_mm, c = as.integer(penguins$species) - 1L,
  lv = levels(penguins$species), xr = c(31, 61), yr = c(12.5, 22), xl = "bill length (mm)", yl = "Bill depth (mm)", ...)
