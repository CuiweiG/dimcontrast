# Simulations and figures for README.md.
#
# Run from the package root:
#
#   Rscript --vanilla dev/figures.R [library] [workers]
#
# If `library` is given it goes first on the library path, so that a
# development version installed there is used. `workers` is the number of
# parallel processes. Every replicate sets its own seed, so the results do
# not depend on it. Besides dimcontrast the script needs ggplot2 (>= 3.5),
# patchwork, ragg and scales. It rewrites dev/figures-truth.csv,
# dev/figures-example.csv, dev/figures-sparse.csv and
# man/figures/README-*.png. With 48 workers a run takes a few minutes.

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args)) args[[1L]] else ""
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
workers <- if (length(args) > 1L) as.integer(args[[2L]]) else
  max(1L, parallel::detectCores() - 1L)
stopifnot(file.exists("DESCRIPTION"), dir.exists("man"))
dir.create("man/figures", showWarnings = FALSE)
suppressPackageStartupMessages({
  library(dimcontrast)
  library(ggplot2)
  library(patchwork)
})
reps <- 2000L
tolerance <- 0.01

# A binary connection keeps Unix line endings on every platform.
write_table <- function(x, path) {
  con <- file(path, "wb")
  on.exit(close(con))
  utils::write.csv(x, con, row.names = FALSE)
}

# The README example ------------------------------------------------------
# The outcome depends on x1, x2 and their product; x3 and x4 are noise.
# The four rules are fitted once, on the training sample of the README,
# and then held fixed.
make <- function(n) {
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  x4 <- rnorm(n)
  p <- plogis(-0.4 + 0.9 * x1 + 0.6 * x2 + 0.8 * x1 * x2)
  data.frame(y = rbinom(n, 1, p), x1, x2, x3, x4)
}
set.seed(2026)
train <- make(4000)
test <- make(4000)
fits <- list(
  R = glm(y ~ x1, binomial, train),
  B = glm(y ~ x1 + x2, binomial, train),
  pair = glm(y ~ x1 * x2, binomial, train),
  noise = glm(y ~ x1 + x2 + x3 + x4, binomial, train)
)
scores <- function(d) {
  sapply(fits, function(f) unname(predict(f, newdata = d, type = "response")))
}
s <- scores(test)
example <- compare_widths(test$y, reduced = s[, "R"], reference = s[, "B"],
                          expanded = s[, c("pair", "noise")],
                          margin = tolerance)
print(example)

# Margins and text sizes match the figures drawn at the end of the script.
ragg::agg_png("man/figures/README-frontier.png", width = 180, height = 70,
              units = "mm", res = 300, pointsize = 10)
graphics::par(mar = c(2.8, 4.6, 2.4, 1.1), mgp = c(1.6, 0.5, 0), tcl = -0.3,
              cex.main = 0.95, cex.axis = 0.8, cex.lab = 0.85)
plot(example)
invisible(dev.off())

cl <- parallel::makeCluster(workers)
invisible(parallel::clusterCall(cl, function(lib) {
  if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
  suppressPackageStartupMessages(library(dimcontrast))
  NULL
}, lib))
parallel::clusterExport(cl, c("make", "fits", "scores"))

# Population losses -------------------------------------------------------
# Class-conditional mean losses of the fixed rules over 10^8 new records,
# combined with equal class weights as in compare_widths(). The Monte
# Carlo error is far below the width of any limit in this simulation.
chunk <- function(seed, size = 2.5e5) {
  set.seed(seed)
  d <- make(size)
  s <- scores(d)
  pos <- d$y == 1
  c(colSums((1 - s[pos, ])^2), colSums(s[!pos, ]^2), sum(pos), sum(!pos))
}
sums <- Reduce(`+`, parallel::parLapply(cl, 3e6 + 1:400, chunk))
k <- length(fits)
loss <- 0.5 * sums[1:k] / sums[[2 * k + 1]] +
  0.5 * sums[k + 1:k] / sums[[2 * k + 2]]
names(loss) <- names(fits)
expansion <- min(loss[c("R", "B")]) - min(loss)
reduction <- loss[["R"]] - min(loss)
correct <- if (reduction <= tolerance) "R" else
  if (expansion <= tolerance) "B" else "E"
cat("\nPopulation losses\n")
print(round(loss, 5))
cat(sprintf("Expansion threshold %.5f, reduction threshold %.5f: %s\n\n",
            expansion, reduction,
            c(R = "reduce", B = "retain", E = "expand")[[correct]]))
truth <- data.frame(
  quantity = c("tolerance", paste("loss", names(loss)),
               "expansion threshold", "reduction threshold"),
  value = signif(c(tolerance, unname(loss), expansion, reduction), 6)
)
write_table(truth, "dev/figures-truth.csv")

# Repeated evaluation samples ---------------------------------------------
# Each replicate scores a new evaluation sample of n records and stores
#   * the direction named by the observed losses alone (`empirical`),
#   * the decision of compare_widths(),
#   * whether the betting limits of all five contrasts hold at once, and
#     the same for the normal limits of prediction_gain(), adjusted for
#     five comparisons and unadjusted.
one_sample <- function(n, seed) {
  set.seed(seed)
  d <- make(n)
  s <- scores(d)
  out <- compare_widths(d$y, s[, "R"], s[, "B"], s[, c("pair", "noise")],
                        margin = tolerance)
  ci <- out$contrasts
  truth <- unname(loss[ci$to] - loss[ci$from])
  normal <- function(comparisons) {
    all(vapply(seq_len(nrow(ci)), function(i) {
      g <- prediction_gain(d$y, reference = s[, ci$to[i]],
                           candidate = s[, ci$from[i]],
                           comparisons = comparisons, method = "normal")
      g$lower <= truth[i] && truth[i] <= g$upper
    }, logical(1)))
  }
  data.frame(records = n, positives = sum(d$y), empirical = out$empirical,
             decision = out$decision,
             betting = all(ci$lower <= truth & truth <= ci$upper),
             adjusted = normal(nrow(ci)), unadjusted = normal(1L))
}

# A gain carried by a few records -----------------------------------------
# The hard case of vignette("dimcontrast"): the candidate improves on the
# reference for one positive record in ten and agrees with it elsewhere.
# Each sample holds ten negative records per positive record.
sparse_sample <- function(n1, seed, rare = 0.1) {
  set.seed(seed)
  y <- rep(c(1, 0), c(n1, 10 * n1))
  reference <- rep(0.1, length(y))
  candidate <- reference
  candidate[seq_len(n1)][rbinom(n1, 1, rare) == 1] <- 1
  truth <- 0.5 * rare * 0.81
  limits <- function(method) {
    suppressWarnings(prediction_gain(y, reference, candidate, method = method))
  }
  b <- limits("betting")
  z <- limits("normal")
  data.frame(positives = n1,
             betting = b$lower <= truth && truth <= b$upper,
             normal = z$lower <= truth && truth <= z$upper,
             length_betting = b$upper - b$lower,
             length_normal = z$upper - z$lower)
}

parallel::clusterExport(cl, c("loss", "tolerance", "one_sample",
                              "sparse_sample"))
run <- function(fun, sizes, base) {
  i <- rep(seq_along(sizes), each = reps)
  r <- rep(seq_len(reps), length(sizes))
  out <- parallel::clusterMap(cl, fun, sizes[i], base + 1e4 * i + r,
                              SIMPLIFY = FALSE, .scheduling = "dynamic")
  do.call(rbind, out)
}
started <- Sys.time()
runs <- run(one_sample, 250 * 2^(0:8), 1e6)
sparse <- run(sparse_sample, 10 * 2^(0:6), 2e6)
parallel::stopCluster(cl)
cat(sprintf("%d replicates in %.0f s\n\n", nrow(runs) + nrow(sparse),
            as.numeric(Sys.time() - started, units = "secs")))

# Summaries ---------------------------------------------------------------
code <- c(reduce = "R", retain = "B", expand = "E")
runs$point_wrong <- runs$empirical != correct
runs$withheld <- runs$decision == "withhold"
runs$wrong <- !runs$withheld & code[runs$decision] %in% setdiff(code, correct)
count <- function(x, by) as.vector(tapply(x, by, sum))
by <- runs$records
results <- data.frame(
  records = sort(unique(by)), replicates = as.vector(table(by)),
  mean_positives = round(as.vector(tapply(runs$positives, by, mean)), 1),
  point_wrong = count(runs$point_wrong, by),
  compare_wrong = count(runs$wrong, by),
  compare_withheld = count(runs$withheld, by),
  cover_betting = count(runs$betting, by),
  cover_normal_adjusted = count(runs$adjusted, by),
  cover_normal_unadjusted = count(runs$unadjusted, by)
)
by <- sparse$positives
coverage <- data.frame(
  positives = sort(unique(by)), negatives = 10 * sort(unique(by)),
  replicates = as.vector(table(by)),
  cover_betting = count(sparse$betting, by),
  cover_normal = count(sparse$normal, by),
  mean_length_betting = signif(as.vector(tapply(sparse$length_betting, by,
                                                mean)), 4),
  mean_length_normal = signif(as.vector(tapply(sparse$length_normal, by,
                                               mean)), 4)
)
write_table(results, "dev/figures-example.csv")
write_table(coverage, "dev/figures-sparse.csv")
print(results, row.names = FALSE)
print(coverage, row.names = FALSE)

# Figures -----------------------------------------------------------------
# From here on only the three tables are needed, so the figures can be
# redrawn without the simulation once the packages above are loaded. Both
# figures are 180 mm wide with two panels each, and the text is sized to
# be read at the width of a README page. Blue stands for dimcontrast in
# every panel, vermillion for the usual alternative and grey for the same
# alternative with a Bonferroni correction.
truth <- utils::read.csv("dev/figures-truth.csv")
results <- utils::read.csv("dev/figures-example.csv")
coverage <- utils::read.csv("dev/figures-sparse.csv")
value <- function(what) truth$value[truth$quantity == what]
direction <- if (value("reduction threshold") <= value("tolerance")) {
  "reduce"
} else if (value("expansion threshold") <= value("tolerance")) {
  "retain"
} else {
  "expand"
}

# Wilson score intervals for every plotted proportion.
wilson <- function(x, n, level = 0.95) {
  z <- qnorm(1 - (1 - level) / 2)
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  data.frame(estimate = p, lower = centre - half, upper = centre + half)
}
long <- function(d, x, columns, labels) {
  out <- do.call(rbind, lapply(seq_along(columns), function(j) {
    data.frame(x = d[[x]], series = labels[j], count = d[[columns[j]]],
               n = d$replicates)
  }))
  out$series <- factor(out$series, levels = labels)
  cbind(out, wilson(out$count, out$n))
}
ours <- "#0072B2"
usual <- "#D55E00"
corrected <- "#8C8C8C"
ink <- "grey15"
theme_fig <- theme_minimal(base_size = 8.5, base_family = "Arial") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.3, colour = "grey90"),
    axis.line.x = element_line(linewidth = 0.35, colour = "grey30"),
    axis.ticks.x = element_line(linewidth = 0.35, colour = "grey30"),
    axis.ticks.length.x = unit(1.2, "mm"),
    axis.text = element_text(colour = "grey30", size = 8),
    axis.text.x = element_text(margin = margin(t = 2)),
    axis.title = element_text(colour = ink, size = 8.5),
    axis.title.x = element_text(margin = margin(t = 5)),
    axis.title.y = element_text(margin = margin(r = 4)),
    plot.title = element_text(face = "bold", size = 9.5, colour = "black",
                              margin = margin(b = 2)),
    plot.subtitle = element_text(size = 8, colour = "grey35",
                                 margin = margin(b = 7)),
    plot.title.position = "panel",
    plot.tag = element_text(face = "bold", size = 11),
    legend.position = "none",
    plot.margin = margin(4, 12, 3, 3)
  )
# Each line is named next to it, so the panels need no legend.
label <- function(x, y, text, hjust = 0, face = "plain") {
  annotate("text", x = x, y = y, label = text, hjust = hjust,
           size = 8.5 / .pt, colour = ink, family = "Arial",
           fontface = face)
}
# A white ring keeps overlapping points apart.
marks <- function(values) {
  list(
    geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = 0.2),
    geom_line(linewidth = 0.75),
    geom_point(shape = 21, size = 2.2, stroke = 0.45, colour = "white"),
    scale_colour_manual(values = values),
    scale_fill_manual(values = values)
  )
}
dashed <- function(y) {
  geom_hline(yintercept = y, linetype = "22", linewidth = 0.4,
             colour = "grey40")
}
# Panels a to c share this axis. The room on the left holds labels, and
# fixed limits keep labels from stretching the scale.
records_axis <- scale_x_log10(breaks = 250 * 4^(0:4),
                              labels = scales::label_comma(),
                              expand = expansion(mult = c(0.16, 0.04)))
records <- "Records in the evaluation sample"
share_axis <- function(breaks, bottom = 0.02, top = 0.03) {
  scale_y_continuous(breaks = breaks, labels = scales::label_percent(),
                     expand = expansion(mult = c(bottom, top)))
}

wrong <- long(results, "records", c("point_wrong", "compare_wrong"),
              c("point", "compare"))
fig_a <- ggplot(wrong, aes(x, estimate, colour = series, fill = series)) +
  dashed(0.05) +
  marks(c(usual, ours)) +
  label(290, 0.323, "31%", face = "bold") +
  label(640, 0.24, "observed losses alone") +
  label(112, 0.024, "compare_widths()") +
  label(80000, 0.067, "5% error bound", hjust = 1) +
  records_axis +
  share_axis(seq(0, 0.3, 0.1)) +
  coord_cartesian(xlim = c(250, 64000), ylim = c(0, 0.33)) +
  labs(title = "Wrong direction chosen",
       subtitle = paste("Correct direction:", direction),
       x = records, y = "Share of samples") +
  theme_fig

withheld <- long(results, "records", "compare_withheld", "compare")
fig_b <- ggplot(withheld, aes(x, estimate, colour = series, fill = series)) +
  marks(ours) +
  label(112, 0.88, "compare_widths()") +
  records_axis +
  share_axis(seq(0, 1, 0.25)) +
  coord_cartesian(xlim = c(250, 64000), ylim = c(0, 1)) +
  labs(title = "Decision withheld",
       subtitle = "Several directions still compatible",
       x = records, y = "Share of samples") +
  theme_fig

joint <- long(results, "records",
              c("cover_betting", "cover_normal_adjusted",
                "cover_normal_unadjusted"),
              c("betting", "bonferroni", "unadjusted"))
fig_c <- ggplot(joint, aes(x, estimate, colour = series, fill = series)) +
  dashed(0.95) +
  marks(c(ours, corrected, usual)) +
  label(112, 1.016, "betting limits (dimcontrast)") +
  label(112, 0.982, "normal-theory, Bonferroni") +
  label(80000, 0.938, "nominal 95%", hjust = 1) +
  label(112, 0.876, "normal-theory, unadjusted") +
  records_axis +
  share_axis(seq(0.8, 1, 0.05), bottom = 0.03, top = 0.12) +
  coord_cartesian(xlim = c(250, 64000), ylim = c(0.8, 1)) +
  labs(title = "All five contrasts covered at once",
       subtitle = "Same samples as panels a and b",
       x = records, y = "Share of samples") +
  theme_fig

cover <- long(coverage, "positives", c("cover_betting", "cover_normal"),
              c("betting", "normal"))
fig_d <- ggplot(cover, aes(x, estimate, colour = series, fill = series)) +
  dashed(0.95) +
  marks(c(ours, usual)) +
  label(9.4, 1.022, "betting limits (dimcontrast)") +
  label(9.4, 0.972, "nominal 95%") +
  label(11.2, 0.632, "64%", face = "bold") +
  label(24, 0.845, "normal-theory limits") +
  scale_x_log10(breaks = 10 * 2^(0:6)) +
  share_axis(seq(0.6, 1, 0.1), bottom = 0.03, top = 0.1) +
  coord_cartesian(xlim = c(10, 640), ylim = c(0.6, 1)) +
  labs(title = "Coverage of the true gain",
       subtitle = "Gain from one positive record in ten",
       x = "Positive records, ten negatives each",
       y = "Share of samples") +
  theme_fig

# Panel letters follow this map, so they cannot renumber silently.
fig_number_map <- c(a = "wrong", b = "withheld", c = "joint", d = "sparse")
panels <- list(wrong = fig_a, withheld = fig_b, joint = fig_c,
               sparse = fig_d)
save_figure <- function(tags, file) {
  figure <- wrap_plots(panels[fig_number_map[tags]], nrow = 1) +
    plot_annotation(tag_levels = list(tags)) &
    theme(plot.tag = element_text(face = "bold", size = 11))
  ggsave(file, figure, width = 180, height = 82, units = "mm", dpi = 300,
         device = ragg::agg_png, bg = "white")
}
save_figure(c("a", "b"), "man/figures/README-decisions.png")
save_figure(c("c", "d"), "man/figures/README-coverage.png")
