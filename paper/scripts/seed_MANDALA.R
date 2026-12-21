## How the random seed changes BubbleMAP's layout: the seed test in the text
## (results/seed_runs.csv, results/seed_by_type.csv).
##   sample_scRNA (391,963 cells) at the default settings, with seed 42 and seeds
##   1 to 20. Every run is compared with the seed 42 run.
## Run from this folder: Rscript seed_MANDALA.R

suppressPackageStartupMessages({ library(Seurat); library(MANDALA) })
data("sample_scRNA", package = "MANDALA")
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

## BubbleMAP prints its plot; only the layout is needed, so printing is skipped
BubbleMAP <- MANDALA::BubbleMAP
environment(BubbleMAP) <- list2env(list(print = function(x, ...)
  if (inherits(x, "ggplot")) invisible(x) else base::print(x, ...)),
  parent = asNamespace("MANDALA"))

xy   <- SeuratObject::Embeddings(sample_scRNA, "umap")[, 1:2]
span <- min(apply(xy, 2, function(v) diff(range(v))))   # the map's shorter side
lab  <- as.character(sample_scRNA$cell_type)
pct  <- function(d) d / span * 100                      # UMAP units -> % of map

## one run: each cell's bubble centre
run_bubblemap <- function(seed, radius, min_group) {
  sec <- system.time(res <- suppressMessages(suppressWarnings(
    BubbleMAP(sample_scRNA, seed = seed, radius = radius,
              min_group = min_group))))[["elapsed"]]
  b  <- res$bubbles
  cl <- res$cells
  i  <- match(cl$cell, rownames(xy))
  ok <- !is.na(cl$bubble) & !is.na(i)
  centre <- matrix(NA_real_, nrow(xy), 2)
  centre[i[ok], ] <- cbind(b$Dim1[cl$bubble[ok]], b$Dim2[cl$bubble[ok]])
  rm(res, cl); invisible(gc(verbose = FALSE))
  list(sec = sec, bubbles = b, centre = centre)
}

## share of cells drawn in another grid box, or under another type, than in
## layout b: 0 = the same drawing, 1 = nothing shared
box_of <- function(centre, g) {
  bx <- function(v, j) pmin(g, 1L + floor((v - min(xy[, j])) / diff(range(xy[, j])) * g))
  paste(lab, bx(centre[, 1], 1), bx(centre[, 2], 2))
}
layout_diff <- function(a, b, g) {
  ka <- table(box_of(a, g)); kb <- table(box_of(b, g))
  k  <- union(names(ka), names(kb))
  va <- as.numeric(ka[k]); va[is.na(va)] <- 0
  vb <- as.numeric(kb[k]); vb[is.na(vb)] <- 0
  sum(abs(va - vb)) / (2 * nrow(xy))
}

runs  <- rbind(data.frame(run_type = "default", seed = 42, radius = 0.30, min_group = 8),
               data.frame(run_type = "seed", seed = 1:20, radius = 0.30, min_group = 8))
types <- sort(unique(lab))
ref   <- run_bubblemap(42, 0.30, 8)
rows  <- by_type <- vector("list", nrow(runs))

for (k in seq_len(nrow(runs))) {
  r <- runs[k, ]
  x <- if (r$run_type == "default") ref else run_bubblemap(r$seed, r$radius, r$min_group)
  err  <- pct(sqrt(rowSums((xy - x$centre)^2)))          # cell to its bubble
  move <- pct(sqrt(rowSums((x$centre - ref$centre)^2)))  # against seed 42
  b    <- x$bubbles
  rows[[k]] <- data.frame(
    r, cells = nrow(xy),
    cells_drawn = sum(!is.na(x$centre[, 1])),
    bubbles = nrow(b), small_bubbles = sum(b$small),
    cells_per_bubble_median = median(b$count),
    pos_err_median_pct = round(median(err, na.rm = TRUE), 4),
    pos_err_p95_pct = round(quantile(err, 0.95, na.rm = TRUE, names = FALSE), 4),
    move_median_pct = round(median(move, na.rm = TRUE), 4),
    move_p95_pct = round(quantile(move, 0.95, na.rm = TRUE, names = FALSE), 4),
    moved_beyond_radius = round(mean(move > pct(0.30), na.rm = TRUE), 4),
    layout_diff_4pct = round(layout_diff(x$centre, ref$centre, 25), 4),
    layout_diff_2pct = round(layout_diff(x$centre, ref$centre, 50), 4),
    sec = round(x$sec, 2))
  st <- tapply(b$small, factor(b$class, levels = types), sum)
  by_type[[k]] <- data.frame(
    r, cell_type = types,
    cells = as.vector(table(factor(lab, levels = types))),
    bubbles = as.vector(table(factor(b$class, levels = types))),
    small_bubbles = ifelse(is.na(st), 0, as.vector(st)), row.names = NULL)
  rm(x); invisible(gc(verbose = FALSE))
}

write.csv(do.call(rbind, rows), file.path(out_dir, "seed_runs.csv"),
          row.names = FALSE, quote = FALSE)
write.csv(do.call(rbind, by_type), file.path(out_dir, "seed_by_type.csv"),
          row.names = FALSE, quote = FALSE)
