## MANDALA compared with existing tools: the tables behind Table 1 and the
## comparison in the text (results/B_*, C_*, D_*, F_*.csv).
##   Part 1  sample_scRNA (391,963 cells); every method gets the same UMAP and cell_type.
##   Part 2  mouse gastrulation atlas (Pijuan-Sala et al. 2019), set up as in the
##           miloR vignette: Milo, PAGA and SuperCell on the PCA, MANDALA on the UMAP.
## Run from this folder: Rscript comparison_MANDALA.R   (about 40 minutes, 16 GB of memory)
## R: MANDALA, Seurat, data.table, RANN, Matrix, dplyr, SuperCell, reticulate;
##    Bioconductor: schex, SingleCellExperiment, miloR, MouseGastrulationData.
## PAGA runs in scanpy: set PAGA_PYTHON to a Python with scanpy, python-igraph and
## leidenalg, or reticulate (>= 1.41) sets one up.

suppressPackageStartupMessages({ library(Seurat); library(MANDALA); library(data.table) })
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)
f_out <- function(x) file.path(out_dir, x)

## a two-column table; stops if any value is missing or not a single value
qv <- function(l) {
  bad <- lengths(l) != 1 | !nzchar(names(l))
  if (any(bad)) stop("summary table: no single value for: ", paste(names(l)[bad], collapse = "; "))
  data.table(quantity = names(l), value = vapply(l, function(v) as.character(v), ""))
}

## MANDALA on one object: bubbles, hexagon entropy, and the entropy landscape at
## each bandwidth (% of the map), read from what the functions return.
run_mandala <- function(obj, label, bws = c(2.5, 1, 0.5)) {
  xy <- SeuratObject::Embeddings(obj, "umap")
  png(tempfile(fileext = ".png"), 2000, 1600, res = 200)        # the time includes drawing
  tb <- system.time({ b <- BubbleMAP(obj, label = label); print(b$plot) })[["elapsed"]]; dev.off()
  if (!identical(b$cells$cell, rownames(xy))) stop("BubbleMAP did not return one row per cell, in order")
  invisible(gc())
  th <- system.time(h <- HexMAP(obj, label_col = label, plot_type = "entropy"))[["elapsed"]]
  surf <- list(); tm <- NA
  for (bw in bws) {
    t1 <- system.time(m <- MagnicMAP(obj, point_of_interest = colMeans(xy), group.by = label,
                                     combine_plots = FALSE, entropy_bw = bw / 100))[["elapsed"]]
    if (bw == 2.5) tm <- t1
    for (l in m$entropy_plot$layers)
      if (is.data.frame(l$data) && all(c("x", "y", "H") %in% names(l$data))) { surf[[as.character(bw)]] <- l$data; break }
    rm(m); invisible(gc())
  }
  if (length(surf) != length(bws)) stop("could not read the entropy grid from MagnicMAP's plot")
  list(xy = unname(xy), cells_id = rownames(xy), cls = as.character(obj[[label]][, 1]),
       bub = b$bubbles, bubble = b$cells$bubble, hex = as.data.frame(h$data), surf_bw = surf,
       sec = c(BubbleMAP = tb, HexMAP = th, MagnicMAP = tm))
}

## Shannon entropy in bits of the rows of a count / weight matrix
ent_rows <- function(P) { P <- P / rowSums(P); -rowSums(ifelse(P > 0, P * log2(P), 0)) }

## HexMAP's own binning rule: hexagon id of every cell
hex_id <- function(xy, dens, min_cells = 1, by = NULL) {
  size <- min(apply(xy, 2, function(v) diff(range(v)))) / dens; s3 <- sqrt(3)
  col <- round(xy[, 1] / (size * 1.5))
  row <- round((xy[, 2] - (col %% 2) * size * s3 / 2) / (size * s3))
  id <- as.integer(factor(if (is.null(by)) paste(col, row) else paste(col, row, by)))
  n <- tabulate(id); id[n[id] < min_cells] <- NA
  id
}
## integer setting whose count of marks is closest to M (count must rise with the setting)
closest_setting <- function(count, M, lo, hi) {
  while (hi - lo > 1) { mid <- (lo + hi) %/% 2; if (count(mid) < M) lo <- mid else hi <- mid }
  if (abs(count(lo) - M) <= abs(count(hi) - M)) lo else hi
}

## the landscape read at every cell (bilinear, from MagnicMAP's grid)
at_cells <- function(surf, xy) {
  s <- as.data.table(surf); setorder(s, y, x); gx <- sort(unique(s$x)); gy <- sort(unique(s$y))
  H <- matrix(s$H, length(gx), length(gy)); x <- xy[, 1]; y <- xy[, 2]
  i <- pmin(length(gx) - 1, pmax(1, findInterval(x, gx))); j <- pmin(length(gy) - 1, pmax(1, findInterval(y, gy)))
  u <- (x - gx[i]) / (gx[i + 1] - gx[i]); v <- (y - gy[j]) / (gy[j + 1] - gy[j])
  (1-u)*(1-v)*H[cbind(i, j)] + u*(1-v)*H[cbind(i+1, j)] + (1-u)*v*H[cbind(i, j+1)] + u*v*H[cbind(i+1, j+1)]
}
## HexMAP's entropy at every cell (that of the cell's hexagon; NA if HexMAP dropped it)
hex_at_cells <- function(hex, xy, dens = 50) {
  size <- min(apply(xy, 2, function(v) diff(range(v)))) / dens; s3 <- sqrt(3)
  col <- round(xy[, 1] / (size * 1.5)); row <- round((xy[, 2] - (col %% 2) * size * s3 / 2) / (size * s3))
  hex$entropy[match(paste(round(col * size * 1.5, 6), round(row * size * s3 + (col %% 2) * size * s3 / 2, 6)),
                    paste(round(hex$hex_x, 6), round(hex$hex_y, 6)))]
}

## Fidelity of a display: a set of marks. `grp`: the mark standing for each cell
## (NA = not drawn). A mark shows the majority label of its cells, sits at their
## mean position and encodes their count (x `weight` for a subsample).
fidelity <- function(name, grp, xy, cls, G = c(25, 50), r = 0.3, weight = 1, sec = NA_real_) {
  N <- nrow(xy); rng <- apply(xy, 2, function(v) diff(range(v))); span <- min(rng)
  types <- names(sort(table(cls)))                      # rarest first
  d <- data.table(g = grp, cls = cls, x = xy[, 1], y = xy[, 2])[!is.na(g)]
  tab <- d[, .N, by = .(g, cls)]; setorder(tab, g, -N)
  top <- tab[, .(shown = cls[1], nmax = N[1], n = sum(N)), by = g]
  cen <- d[, .(cx = mean(x), cy = mean(y)), by = g]
  mk <- merge(top, cen, by = "g")
  d <- merge(d, mk, by = "g")
  d[, err := sqrt((x - cx)^2 + (y - cy)^2) / span * 100]
  ok <- d$cls == d$shown
  recall <- sapply(types, function(t) sum(ok & d$cls == t) / sum(cls == t))
  disp   <- sapply(types, function(t) sum(as.numeric(mk$n[mk$shown == t]))) * weight
  tv <- sapply(G, function(g) {                         # where-and-what error
    bx <- function(v, j) pmin(g, 1L + floor((v - min(xy[, j])) / rng[j] * g))
    tr <- data.table(t = cls, i = bx(xy[, 1], 1), j = bx(xy[, 2], 2))[, .(a = .N), by = .(t, i, j)]
    m2 <- mk[, .(b = sum(n) * weight), by = .(t = shown, i = bx(cx, 1), j = bx(cy, 2))]
    z <- merge(tr, m2, by = c("t", "i", "j"), all = TRUE); z[is.na(z)] <- 0
    sum(abs(z$a - z$b)) / (2 * N) })
  k <- min(41L, nrow(mk)); dmin <- rep(Inf, nrow(mk))
  if (k > 1) { nn <- RANN::nn2(as.matrix(mk[, .(cx, cy)]), k = k)
    other <- matrix(mk$shown[nn$nn.idx[, -1]], ncol = k - 1) != mk$shown
    dd <- nn$nn.dists[, -1, drop = FALSE]; dd[!other] <- Inf; dmin <- do.call(pmin, as.data.frame(dd)) }
  res <- data.frame(display = name, marks = nrow(mk), cells_per_mark_median = median(mk$n),
             coverage = nrow(d) / N,
             label_fidelity = if (weight == 1) sum(ok) / N else NA,
             purity_mean = mean(mk$nmax / mk$n),
             recall_min = if (weight == 1) min(recall) else NA, worst_type = types[which.min(recall)],
             composition_err = sum(abs(disp - as.vector(table(cls)[types]))) / (2 * N),
             pos_med = median(d$err), pos_p95 = quantile(d$err, .95, names = FALSE),
             where_what_25 = tv[1], where_what_50 = tv[2],
             overlap_r = sum(mk$n[dmin < r]) / nrow(d), overlap_half_r = sum(mk$n[dmin < r / 2]) / nrow(d),
             marks_rarest_type = sum(mk$shown == types[1]),
             sec = sec, check.names = FALSE)
  attr(res, "recall") <- data.table(display = name, type = types, cells = as.vector(table(cls)[types]),
                                    recall = recall, marks = sapply(types, function(t) sum(mk$shown == t)))
  res
}
fid_tables <- function(res, prefix) {
  fid <- rbindlist(res, fill = TRUE); num <- names(fid)[sapply(fid, is.numeric)]
  fid[, (num) := lapply(.SD, signif, 4), .SDcols = num]; fwrite(fid, f_out(paste0(prefix, "_fidelity.csv")))
  rec <- rbindlist(lapply(res, attr, "recall")); rec[, recall := signif(recall, 4)]
  fwrite(dcast(rec, type + cells ~ display, value.var = "recall")[order(cells)], f_out(paste0(prefix, "_recall_by_type.csv")))
  fid
}

## LISI (Korsunsky et al. 2019), as in immunogenomics/lisi (compute_simpson_index).
## dst / lab: the 89 nearest neighbours of each cell.
lisi_r <- function(dst, lab, K, perplexity = 30, tol = 1e-5, iters = 50) {
  n <- nrow(dst); beta <- rep(1, n); lo <- rep(-Inf, n); hi <- rep(Inf, n); logU <- log(perplexity)
  for (it in seq_len(iters)) {
    P <- exp(-dst * beta); sP <- rowSums(P); sP[sP == 0] <- 1e-300
    d <- log(sP) + beta * rowSums(dst * P) / sP - logU
    done <- abs(d) < tol; if (all(done)) break
    up <- d > 0 & !done; dn <- d <= 0 & !done
    lo[up] <- beta[up]; beta[up] <- ifelse(is.finite(hi[up]), (beta[up] + hi[up]) / 2, beta[up] * 2)
    hi[dn] <- beta[dn]; beta[dn] <- ifelse(is.finite(lo[dn]), (beta[dn] + lo[dn]) / 2, beta[dn] / 2)
  }
  P <- exp(-dst * beta); P <- P / rowSums(P)
  1 / rowSums(sapply(seq_len(K), function(k) rowSums(P * (lab == k)))^2)
}

## PAGA connectivity (Wolf et al. 2019; scanpy model "v1.2") in R, a cross-check
## of the scanpy run.
paga_r <- function(idx, g) {
  g <- factor(g); K <- nlevels(g); gi <- as.integer(g)
  M <- matrix(0, K, K, dimnames = list(levels(g), levels(g)))
  for (j in seq_len(ncol(idx)))
    M <- M + matrix(as.numeric(table(factor(gi, 1:K), factor(gi[idx[, j]], 1:K))), K, K)
  ns <- tabulate(gi, K); n <- sum(ns); es <- rowSums(M)
  S <- M + t(M); diag(S) <- 0
  E <- (outer(es, ns) + outer(ns, es)) / (n - 1)
  C <- S / E; C[!is.finite(C)] <- 0; C[C > 1] <- 1; diag(C) <- 0
  list(connectivity = C, inter_edges = S, expected = E)
}
## PAGA in scanpy, in its own Python process. X: cells x dimensions.
py_path <- function() {
  py <- Sys.getenv("PAGA_PYTHON")
  if (nzchar(py)) return(py)
  Sys.setenv(RETICULATE_PYTHON = "managed")
  reticulate::py_require(c("scanpy", "python-igraph", "leidenalg"), python_version = "3.12")
  reticulate::py_config()$python
}
paga_scanpy <- function(X, groups, n_neighbors = 15L) {
  td <- tempfile("paga_"); dir.create(td); on.exit(unlink(td, recursive = TRUE), add = TRUE)
  log <- file.path(td, "log.txt")
  fwrite(as.data.table(unname(as.matrix(X))), file.path(td, "X.csv"))
  writeLines(enc2utf8(as.character(groups)), file.path(td, "groups.txt"), useBytes = TRUE)
  writeLines(c(
    "import sys, json, numpy as np, pandas as pd, anndata as ad, scanpy as sc",
    "from importlib.metadata import version",
    "td, n_nb = sys.argv[1], int(sys.argv[2])",
    "X = pd.read_csv(td + '/X.csv').to_numpy(dtype=np.float32)",
    "with open(td + '/groups.txt', encoding='utf-8') as f: grp = [l.rstrip('\\r\\n') for l in f]",
    "obs = pd.DataFrame({'grp': pd.Categorical(grp)}, index=[str(i) for i in range(X.shape[0])])",
    "A = ad.AnnData(X=np.zeros((X.shape[0], 1), dtype=np.float32), obs=obs)",
    "A.obsm['X_rep'] = X",
    "sc.pp.neighbors(A, n_neighbors=n_nb, use_rep='X_rep', random_state=0)",
    "sc.tl.paga(A, groups='grp')",
    "cats = [str(c) for c in A.obs['grp'].cat.categories]",
    "P = np.asarray(A.uns['paga']['connectivities'].todense(), dtype=float)",
    "pd.DataFrame(P, index=cats, columns=cats).to_csv(td + '/P.csv', encoding='utf-8')",
    "with open(td + '/version.json', 'w') as f: json.dump({'version': 'scanpy ' + version('scanpy') + ', anndata ' + version('anndata')}, f)"),
    file.path(td, "paga.py"))
  code <- system2(py_path(), c(shQuote(file.path(td, "paga.py")), shQuote(td), as.integer(n_neighbors)),
                  stdout = log, stderr = log)
  if (!identical(code, 0L) || !file.exists(file.path(td, "P.csv")))
    stop("scanpy failed (exit ", code, "): ", paste(utils::tail(readLines(log, warn = FALSE), 3), collapse = " | "))
  P <- as.matrix(utils::read.csv(file.path(td, "P.csv"), row.names = 1, check.names = FALSE, encoding = "UTF-8"))
  if (!all(dim(P) == length(unique(groups)))) stop("scanpy returned a connectivity matrix of the wrong size")
  list(P = P, version = jsonlite::fromJSON(file.path(td, "version.json"))$version)
}
## PAGA pairs against HexMAP co-occurrence: sum over hexagons of n_a n_b / n,
## over the value expected if both types were spread alike
paga_pairs <- function(P, xy, cls, inter = NULL) {
  cls <- factor(cls); P <- P[levels(cls), levels(cls)]; N <- nrow(xy)
  Th <- as.matrix(table(hex_id(xy, 50), cls)); nh <- rowSums(Th); na <- colSums(Th)
  co <- crossprod(Th / sqrt(nh)) / (outer(na, na) / N)
  pr <- which(upper.tri(co), arr.ind = TRUE)
  data.table(type_a = levels(cls)[pr[, 1]], type_b = levels(cls)[pr[, 2]], cells_a = na[pr[, 1]], cells_b = na[pr[, 2]],
             paga_connectivity = signif(P[pr], 3), inter_edges = if (is.null(inter)) NA else inter[levels(cls), levels(cls)][pr],
             hexmap_cooccurrence = signif(co[pr], 3))[order(-paga_connectivity)]
}

sp_cor <- function(a, b) { ok <- is.finite(a) & is.finite(b); if (sum(ok) < 3) NA else suppressWarnings(cor(a[ok], b[ok], method = "spearman")) }
auc <- function(score, pos) { ok <- is.finite(score) & !is.na(pos); r <- rank(score[ok]); p <- pos[ok]
  n1 <- as.numeric(sum(p)); n0 <- as.numeric(sum(!p)); if (!n1 || !n0) NA else (sum(r[p]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
## agreement of every pair of local-mixing measures (columns of `cells`)
agreement <- function(cells, measures, mandala, mixed) {
  pr <- combn(measures, 2, simplify = FALSE)
  a <- rbindlist(lapply(pr, function(p) { x <- cells[[p[1]]]; y <- cells[[p[2]]]
    data.table(m1 = p[1], m2 = p[2], kind = if (p[1] %in% mandala && p[2] %in% mandala) "MANDALA vs MANDALA" else
                 if (p[1] %in% mandala || p[2] %in% mandala) "MANDALA vs reference" else "reference vs reference",
               n = sum(is.finite(x) & is.finite(y)), spearman = sp_cor(x, y),
               spearman_mixed_only = sp_cor(x[mixed], y[mixed]),
               auc_m1_finds_mixed = auc(x, mixed), auc_m2_finds_mixed = auc(y, mixed)) }))
  num <- c("spearman", "spearman_mixed_only", "auc_m1_finds_mixed", "auc_m2_finds_mixed")
  a[, (num) := lapply(.SD, round, 3), .SDcols = num]; a
}


## ============================ Part 1: sample_scRNA ============================
data("sample_scRNA", package = "MANDALA")
o <- run_mandala(sample_scRNA, "cell_type")
rm(sample_scRNA); invisible(gc())

## ---- B: drawing the cells with few marks; same UMAP and cell_type for every row
xy <- o$xy; cls <- o$cls; N <- nrow(xy)
M <- nrow(o$bub)                                    # marks BubbleMAP used
res <- list()
res$bubble <- fidelity("BubbleMAP (default)", o$bubble, xy, cls, sec = o$sec[["BubbleMAP"]])
res$hex50  <- fidelity("HexMAP majority (default size)", hex_id(xy, 50, 3), xy, cls, sec = o$sec[["HexMAP"]])
nmarks <- function(by = NULL) function(d) length(unique(hex_id(xy, d, by = by)))
dm <- closest_setting(nmarks(), M, 10, 1500)
res$hexM <- fidelity(sprintf("Hexagons, same no. of marks (label-blind; density %d)", dm), hex_id(xy, dm), xy, cls)
d4 <- closest_setting(nmarks(), 4 * M, 10, 3000)
res$hex4 <- fidelity(sprintf("Hexagons, 4 x the marks (label-blind; density %d)", d4), hex_id(xy, d4), xy, cls)
dt <- closest_setting(nmarks(cls), M, 10, 1500)
res$hexT <- fidelity(sprintf("Hexagon x cell type, same no. of marks (label-aware; density %d)", dt),
                     hex_id(xy, dt, by = cls), xy, cls)
set.seed(1); t_km <- proc.time()[[3]]
km <- suppressWarnings(kmeans(xy, centers = xy[sample(N, M), ], iter.max = 10, algorithm = "Lloyd"))
res$km <- fidelity("k-means, same no. of marks (label-blind)", km$cluster, xy, cls, sec = proc.time()[[3]] - t_km)
set.seed(1); t_km <- proc.time()[[3]]; g <- integer(N); off <- 0L
for (t in unique(cls)) {                            # as many centres per type as BubbleMAP gave it
  ix <- which(cls == t); k <- min(sum(o$bub$class == t), nrow(unique(xy[ix, , drop = FALSE])))
  kk <- if (k < 2) rep(1L, length(ix)) else
    suppressWarnings(kmeans(xy[ix, ], centers = xy[sample(ix, k), , drop = FALSE], iter.max = 10, algorithm = "Lloyd"))$cluster
  g[ix] <- off + kk; off <- off + max(kk)
}
res$kmT <- fidelity("k-means within cell type, same no. of marks (label-aware)", g, xy, cls, sec = proc.time()[[3]] - t_km)
res$type <- fidelity("One mark per cell type (PAGA node scale)", as.integer(factor(cls)), xy, cls)
set.seed(1); s <- sample(N, M); g <- rep(NA_integer_, N); g[s] <- seq_along(s)   # each mark stands for N/M cells
res$rand <- fidelity("Random subsample, same no. of marks (each dot = N/M cells)", g, xy, cls, weight = N / M)

## schex (Freytag & Lister 2020): its own hexagon binning, nbins closest to M hexagons
sce <- SingleCellExperiment::SingleCellExperiment(
  assays = list(counts = Matrix::sparseMatrix(i = 1, j = 1, x = 0, dims = c(1, N))), reducedDims = list(UMAP = xy))
colnames(sce) <- o$cells_id
sx_id <- function(nb) schex::make_hexbin(sce, nbins = nb, dimension_reduction = "UMAP")@metadata$hexbin[[1]]
nb <- closest_setting(function(nb) length(unique(sx_id(nb))), M, 5, 2000)
gid <- sx_id(nb); if (length(gid) != N) stop("schex did not return one hexagon id per cell")
res$schex <- fidelity(sprintf("schex hexagons (label-blind; nbins %d)", nb), as.integer(factor(gid)), xy, cls)
rm(sce)

## metacells (SuperCell, Bilous et al. 2022) on the same 2D UMAP: 5-NN graph of
## all cells, walktrap, cut at M metacells (about 15 minutes)
X <- xy; rownames(X) <- o$cells_id; colnames(X) <- c("UMAP_1", "UMAP_2"); t_sc <- proc.time()[[3]]
sc <- SuperCell::SCimplify_from_embedding(X = X, gamma = N / M, k.knn = 5, seed = 1, do.approx = FALSE,
                                          return.singlecell.NW = FALSE, return.hierarchical.structure = FALSE)
if (length(sc$membership) != N) stop("SuperCell did not return one metacell per cell")
res$supercell <- fidelity("Metacells (SuperCell) on the UMAP, same no. of marks (label-blind)",
                          as.integer(sc$membership), xy, cls, sec = proc.time()[[3]] - t_sc)
rm(X, sc); invisible(fid_tables(res, "B"))

## the plain scatter plot (one dot per cell, one pixel wide, px x px panel)
rng <- apply(xy, 2, function(v) diff(range(v))); tc <- table(cls); types <- names(sort(tc)); share <- as.vector(table(cls)[types]) / N
sc_rows <- rbindlist(lapply(c(500, 1000, 2000), function(px) {
  p <- floor((xy[, 1] - min(xy[, 1])) / rng[1] * (px - 1)) * px + floor((xy[, 2] - min(xy[, 2])) / rng[2] * (px - 1))
  a <- data.table(p, cls)[, .N, by = .(p, cls)]; a[, n := sum(N), by = p]
  area <- a[, .(a = sum(N / n)), by = cls]; area <- setNames(area$a, area$cls)[types]
  mixed <- a[, .(k = .N, n = n[1]), by = p]
  one <- function(label, shown_at) {                  # shown_at: the cell on top in each pixel
    top <- data.table(p = p[shown_at], shown = cls[shown_at]); own <- top$shown[match(p, top$p)] == cls
    data.table(display = sprintf("Scatter, %d px, %s", px, label), cells_visible = nrow(mixed) / N,
               cells_under_own_colour = mean(own), worst_type = names(which.min(tapply(own, cls, mean))),
               worst_type_under_own_colour = min(tapply(own, cls, mean))) }
  ord_obj <- seq_len(N); ord_alpha <- order(match(cls, sort(unique(cls))))      # last drawn is on top
  ex <- a[, .(v = sum(N^2 / n)), by = cls]; ex$rec <- ex$v / as.vector(tc[ex$cls])
  rbind(data.table(display = sprintf("Scatter, %d px, random order (expected)", px), cells_visible = nrow(mixed) / N,
                   cells_under_own_colour = sum(ex$v) / N,
                   worst_type = ex$cls[which.min(ex$rec)], worst_type_under_own_colour = min(ex$rec),
                   cells_sharing_pixel_with_other_type = sum(mixed$n[mixed$k > 1]) / N,
                   area_over_cells_rarest = (area / sum(area) / share)[1],
                   area_over_cells_commonest = (area / sum(area) / share)[length(types)]),
        one("object order", ord_obj[!duplicated(p[ord_obj], fromLast = TRUE)]),
        one("cell types drawn in alphabetical order", ord_alpha[!duplicated(p[ord_alpha], fromLast = TRUE)]), fill = TRUE)
}))
num <- names(sc_rows)[sapply(sc_rows, is.numeric)]; sc_rows[, (num) := lapply(.SD, signif, 4), .SDcols = num]
fwrite(sc_rows, f_out("B_scatter_overplotting.csv"))

## ---- C: MANDALA's entropy against established measures of local mixing
cls <- factor(o$cls); K <- nlevels(cls); ci <- as.integer(cls); span <- min(apply(xy, 2, function(v) diff(range(v))))
cells <- data.table(`MagnicMAP 2.5%` = at_cells(o$surf_bw[["2.5"]], xy), `MagnicMAP 1%` = at_cells(o$surf_bw[["1"]], xy),
                    `MagnicMAP 0.5%` = at_cells(o$surf_bw[["0.5"]], xy), HexMAP = hex_at_cells(o$hex, xy))
nn <- RANN::nn2(xy, k = 91); idx <- nn$nn.idx[, -1]; dst <- nn$nn.dists[, -1]; rm(nn)
lab <- matrix(ci[idx], N, 90); cnt <- function(L) sapply(seq_len(K), function(k) rowSums(L == k))
cells[, `kNN entropy k=30` := ent_rows(cnt(lab[, 1:30]))][, `kNN entropy k=90` := ent_rows(cnt(lab))]
cells[, LISI := lisi_r(dst[, 1:89], lab[, 1:89], K)]
idx14 <- idx[, 1:14]; rm(idx, dst, lab); invisible(gc())

mixed <- cells$`kNN entropy k=30` > 0.5               # "a mixed neighbourhood"
mandala <- c("MagnicMAP 2.5%", "MagnicMAP 1%", "MagnicMAP 0.5%", "HexMAP")
agr <- agreement(cells, c(mandala, "kNN entropy k=30", "kNN entropy k=90", "LISI"), mandala, mixed)
agr[m1 == "kNN entropy k=30", auc_m1_finds_mixed := NA][m2 == "kNN entropy k=30", auc_m2_finds_mixed := NA]  # defines "mixed"
fwrite(agr, f_out("C_entropy_agreement.csv"))

## scale: the grid against the exact, unbinned kernel entropy, and kNN entropy
## with very many neighbours, on 2,000 cells
set.seed(1); q <- sample(N, min(N, 2000)); kw <- pmin(c(1000, 5000), N - 1)
ex <- sapply(c(2.5, 1, 0.5), function(bwp) { bw <- span * bwp / 100; H <- ne <- numeric(length(q))
  for (bb in split(seq_along(q), ceiling(seq_along(q) / 40))) {
    d2 <- outer(xy[q[bb], 1], xy[, 1], "-")^2 + outer(xy[q[bb], 2], xy[, 2], "-")^2
    W <- exp(-d2 / (2 * bw^2)); P <- sapply(seq_len(K), function(k) rowSums(W[, ci == k, drop = FALSE]))
    ne[bb] <- rowSums(P) * 2; H[bb] <- ent_rows(P) }
  H * pmin(1, pmax(0, ne / 10 - 1)) })                # MagnicMAP's fade where cells are sparse
wn <- RANN::nn2(xy, xy[q, ], k = max(kw) + 1)$nn.idx[, -1]; wl <- matrix(ci[wn], length(q)); rm(wn)
wide <- sapply(kw, function(k) ent_rows(sapply(seq_len(K), function(j) rowSums(wl[, 1:k] == j))))
sub <- cells[q]; bwn <- c("MagnicMAP 2.5%", "MagnicMAP 1%", "MagnicMAP 0.5%")
scale_tab <- rbindlist(lapply(1:3, function(i) data.table(
  landscape = bwn[i], cells = length(q),
  grid_vs_exact_max_bits = round(max(abs(sub[[bwn[i]]] - ex[, i])), 3),
  grid_vs_exact_p99_bits = round(quantile(abs(sub[[bwn[i]]] - ex[, i]), 0.99, names = FALSE), 3),
  grid_vs_exact_median_bits = round(median(abs(sub[[bwn[i]]] - ex[, i])), 4),
  spearman_knn30 = round(sp_cor(sub[[bwn[i]]], sub$`kNN entropy k=30`), 3),
  spearman_knn90 = round(sp_cor(sub[[bwn[i]]], sub$`kNN entropy k=90`), 3),
  spearman_knn1000 = round(sp_cor(sub[[bwn[i]]], wide[, 1]), 3),
  spearman_knn5000 = round(sp_cor(sub[[bwn[i]]], wide[, 2]), 3))))
fwrite(scale_tab, f_out("C_entropy_scale.csv"))

cells[, type := o$cls]
ty <- cells[, c(.(cells = .N), lapply(.SD, function(v) round(mean(v, na.rm = TRUE), 3))), by = type,
            .SDcols = c(mandala, "kNN entropy k=30", "kNN entropy k=90", "LISI")][order(-`kNN entropy k=30`)]
fwrite(ty, f_out("C_entropy_by_type.csv"))

## ---- D: PAGA says which cell types are connected; MANDALA shows where.
## PAGA (scanpy) on a 15-neighbour graph of the same UMAP.
pg <- paga_r(idx14, cls)
r <- paga_scanpy(xy, cls, 15L); P_py <- r$P[levels(cls), levels(cls)]
fwrite(as.data.table(P_py, keep.rownames = "type"), f_out("D_paga_scanpy_matrix.csv"))
pairs <- paga_pairs(P_py, xy, cls, pg$inter_edges)
from <- rep(seq_len(N), ncol(idx14)); to <- as.vector(idx14); cross <- ci[from] != ci[to]
Hc <- cells$`MagnicMAP 2.5%`; H1 <- cells$`MagnicMAP 1%`
ed <- data.table(type_a = levels(cls)[pmin(ci[from], ci[to])[cross]], type_b = levels(cls)[pmax(ci[from], ci[to])[cross]],
                 H = (Hc[from][cross] + Hc[to][cross]) / 2, H1 = (H1[from][cross] + H1[to][cross]) / 2)
pairs <- merge(pairs, ed[, .(edge_entropy_median_2.5 = signif(median(H), 3), edge_entropy_median_1 = signif(median(H1), 3)),
                         by = .(type_a, type_b)], by = c("type_a", "type_b"), all.x = TRUE)[order(-paga_connectivity)]
fwrite(pairs, f_out("D_paga_pairs.csv"))
share <- function(H, e) mean(H[from][e] >= 0.5 | H[to][e] >= 0.5)
ut <- upper.tri(P_py)
fwrite(qv(list(
  "PAGA computed by" = r$version, "pairs of cell types" = nrow(pairs), "pairs with any connecting edge" = sum(pairs$inter_edges > 0),
  "scanpy vs R re-implementation, Pearson over pairs" = round(cor(P_py[ut], pg$connectivity[ut]), 4),
  "scanpy vs R re-implementation, Spearman over pairs" = round(cor(P_py[ut], pg$connectivity[ut], method = "spearman"), 4),
  "Spearman, PAGA connectivity vs HexMAP co-occurrence (same embedding: expected to be high)" = round(sp_cor(pairs$paga_connectivity, pairs$hexmap_cooccurrence), 3),
  "share of kNN edges that join two cell types" = round(mean(cross), 4),
  "of those, share with an end at >= 0.5 bits: MagnicMAP 2.5% | 1% | kNN entropy k=30" =
    paste(round(c(share(Hc, cross), share(H1, cross), share(cells$`kNN entropy k=30`, cross)), 3), collapse = " | "),
  "same for edges within one cell type: MagnicMAP 2.5% | 1% | kNN entropy k=30" =
    paste(round(c(share(Hc, !cross), share(H1, !cross), share(cells$`kNN entropy k=30`, !cross)), 3), collapse = " | "),
  "pairs with PAGA connectivity >= 0.5 whose edges lie on flat ground (median < 0.1 bits at 1%)" =
    pairs[paga_connectivity >= 0.5 & edge_entropy_median_1 < 0.1, paste(paste(type_a, type_b, sep = " - "), collapse = "; ")])),
  f_out("D_paga_summary.csv"))
rm(o, cells, idx14, from, to, cross, ed); invisible(gc())


## ===================== Part 2: mouse gastrulation atlas =======================
suppressPackageStartupMessages({ library(MouseGastrulationData); library(SingleCellExperiment); library(miloR) })
embryo_data <- EmbryoAtlasData(samples = c(2, 3, 6, 4, 10, 14))      # as in the vignette: E7.5 x 4, E7.0 x 2
embryo_data <- embryo_data[, apply(reducedDim(embryo_data, "pca.corrected"), 1, function(x) !all(is.na(x)))]
embryo_data <- embryo_data[, !is.na(embryo_data$celltype)]           # MANDALA needs a label for every cell
atl <- list(pca = as.matrix(reducedDim(embryo_data, "pca.corrected"))[, 1:30], xy = as.matrix(reducedDim(embryo_data, "umap"))[, 1:2],
            cls = as.character(embryo_data$celltype), stage = as.character(embryo_data$stage),
            sample = as.character(embryo_data$sample), cells_id = colnames(embryo_data),
            counts20 = as(as.matrix(counts(embryo_data)[1:20, ]), "CsparseMatrix"))
NF <- nrow(atl$xy); clsF <- factor(atl$cls); KF <- nlevels(clsF); late <- atl$stage == max(atl$stage)   # E7.5

## MANDALA on the atlas UMAP
m <- atl$counts20; colnames(m) <- atl$cells_id
so <- SeuratObject::CreateSeuratObject(counts = m, meta.data = data.frame(celltype = atl$cls, stage = atl$stage, row.names = atl$cells_id))
emb <- atl$xy; dimnames(emb) <- list(atl$cells_id, c("umap_1", "umap_2"))
so[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "umap_", assay = "RNA")
oF <- run_mandala(so, "celltype", bws = c(2.5, 1)); MF <- nrow(oF$bub)
## the E7.5 share of the OTHER cells in each cell's bubble, and in its hexagon
## (NA when the cell is alone in its mark)
loo_share <- function(g) { s <- tapply(late, g, sum); n <- tapply(late, g, length); k <- as.character(g)
  ifelse(n[k] > 1, (s[k] - late) / (n[k] - 1), NA_real_) }
late_bubble <- loo_share(oF$bubble); late_hex <- loo_share(hex_id(atl$xy, 50))

## Milo, the vignette's calls
embryo_milo <- Milo(embryo_data)
embryo_milo <- buildGraph(embryo_milo, k = 30, d = 30, reduced.dim = "pca.corrected")
embryo_milo <- makeNhoods(embryo_milo, prop = 0.1, k = 30, d = 30, refined = TRUE, reduced_dims = "pca.corrected")
embryo_milo <- countCells(embryo_milo, meta.data = as.data.frame(colData(embryo_milo)), sample = "sample")
embryo_design <- data.frame(colData(embryo_milo))[, c("sample", "stage", "sequencing.batch")]
embryo_design$sequencing.batch <- as.factor(embryo_design$sequencing.batch)
embryo_design <- dplyr::distinct(embryo_design); rownames(embryo_design) <- embryo_design$sample
embryo_milo <- calcNhoodDistance(embryo_milo, d = 30, reduced.dim = "pca.corrected")
da_results <- testNhoods(embryo_milo, design = ~ sequencing.batch + stage, design.df = embryo_design,
                         reduced.dim = "pca.corrected")
da_results <- da_results[order(da_results$Nhood), ]
nhF <- nhoods(embryo_milo)
if (ncol(nhF) != nrow(da_results) || nrow(nhF) != NF) stop("neighbourhoods and test results do not line up")

## ---- F: Milo's test against what MANDALA shows
size <- Matrix::colSums(nhF)
mean_in <- function(v) { ok <- !is.na(v)
  as.vector(Matrix::crossprod(nhF, ifelse(ok, v, 0))) / pmax(1, as.vector(Matrix::crossprod(nhF, as.numeric(ok)))) }
cover <- function(v) as.vector(Matrix::crossprod(nhF, as.numeric(!is.na(v)))) / size
mt <- data.table(Nhood = da_results$Nhood, size, logFC = da_results$logFC, SpatialFDR = da_results$SpatialFDR,
                 late_share_neighbourhood = mean_in(as.numeric(late)),
                 late_share_bubbles = mean_in(late_bubble), cells_with_value_bubbles = cover(late_bubble),
                 late_share_hexagons = mean_in(late_hex), cells_with_value_hexagons = cover(late_hex))
mt[cells_with_value_bubbles == 0, late_share_bubbles := NA][cells_with_value_hexagons == 0, late_share_hexagons := NA]
fwrite(mt, f_out("F_milo_vs_mandala.csv"))
f0 <- mean(late); sig <- mt$SpatialFDR < 0.1
agree <- function(v) { k <- sig & !is.na(v); if (any(k)) mean((mt$logFC[k] > 0) == (v[k] > f0)) else NA }
fwrite(data.table(shown_by = c("neighbourhood's own share (by construction)", "BubbleMAP bubbles, other cells of the bubble",
                               "hexagons (HexMAP size), other cells of the hexagon"),
                  neighbourhoods = nrow(mt), significant_FDR10 = sum(sig),
                  cells_with_a_value = round(c(1, mean(!is.na(late_bubble)), mean(!is.na(late_hex))), 3),
                  median_cells_per_mark = c(NA, median(table(oF$bubble)), median(table(hex_id(atl$xy, 50)))),
                  spearman_with_logFC = round(c(sp_cor(mt$logFC, mt$late_share_neighbourhood), sp_cor(mt$logFC, mt$late_share_bubbles),
                                                sp_cor(mt$logFC, mt$late_share_hexagons)), 3),
                  same_direction_among_significant = round(c(agree(mt$late_share_neighbourhood), agree(mt$late_share_bubbles),
                                                             agree(mt$late_share_hexagons)), 3)),
       f_out("F_milo_summary.csv"))

## ---- F: PAGA on the PCA graph against HexMAP on the UMAP
idxF <- RANN::nn2(atl$pca, k = 90)$nn.idx[, -1]; pgF <- paga_r(idxF[, 1:14], clsF)
rF <- paga_scanpy(atl$pca, clsF, 15L); PF <- rF$P[levels(clsF), levels(clsF)]
pairsF <- paga_pairs(PF, atl$xy, clsF, pgF$inter_edges); fwrite(pairsF, f_out("F_paga_pairs.csv"))
big <- pairsF[cells_a >= 30 & cells_b >= 30]; ut <- upper.tri(PF)
fwrite(qv(list(
  "PAGA computed by" = rF$version,
  "pairs of cell types (both with >= 30 cells)" = nrow(big),
  "Spearman, PAGA connectivity (PCA graph) vs HexMAP co-occurrence (UMAP)" = round(sp_cor(big$paga_connectivity, big$hexmap_cooccurrence), 3),
  "of the 10 most connected pairs, how many are among the 10 highest co-occurrences" =
    length(intersect(big[order(-paga_connectivity)][1:10, paste(type_a, type_b)], big[order(-hexmap_cooccurrence)][1:10, paste(type_a, type_b)])),
  "scanpy vs R re-implementation, Spearman over pairs" = round(cor(PF[ut], pgF$connectivity[ut], method = "spearman"), 3))),
  f_out("F_paga_summary.csv"))

## ---- F: fidelity on the atlas; metacells built on the PCA
resF <- list()
resF$bubble <- fidelity("BubbleMAP (default)", oF$bubble, atl$xy, atl$cls)
dm <- closest_setting(function(d) length(unique(hex_id(atl$xy, d))), MF, 5, 1500)
resF$hexM <- fidelity(sprintf("Hexagons, same no. of marks (label-blind; density %d)", dm), hex_id(atl$xy, dm), atl$xy, atl$cls)
X <- atl$pca; rownames(X) <- atl$cells_id
scF <- SuperCell::SCimplify_from_embedding(X = X, gamma = NF / MF, k.knn = 5, seed = 1,
                                           return.singlecell.NW = FALSE, return.hierarchical.structure = FALSE)
if (length(scF$membership) != NF) stop("SuperCell did not return one metacell per cell")
resF$supercell <- fidelity("Metacells (SuperCell) built on the PCA, drawn on the UMAP", as.integer(scF$membership), atl$xy, atl$cls)
invisible(fid_tables(resF, "F"))

## ---- F: entropy on the UMAP against mixing in the PCA
nn <- RANN::nn2(atl$pca, k = 90); cF <- as.integer(clsF); labF <- matrix(cF[nn$nn.idx[, -1]], NF)
cnt <- function(L) sapply(seq_len(KF), function(k) rowSums(L == k))
n2 <- RANN::nn2(atl$xy, k = 31); lab2 <- matrix(cF[n2$nn.idx[, -1]], NF)
cF_ <- data.table(`MagnicMAP 2.5%` = at_cells(oF$surf_bw[["2.5"]], atl$xy), `MagnicMAP 1%` = at_cells(oF$surf_bw[["1"]], atl$xy),
                  HexMAP = hex_at_cells(oF$hex, atl$xy), `kNN entropy k=30, UMAP` = ent_rows(cnt(lab2)),
                  `kNN entropy k=30, PCA` = ent_rows(cnt(labF[, 1:30])), `LISI, PCA` = lisi_r(nn$nn.dists[, -1], labF, KF))
mandala <- c("MagnicMAP 2.5%", "MagnicMAP 1%", "HexMAP")
agF <- agreement(cF_, names(cF_), mandala, cF_$`kNN entropy k=30, PCA` > 0.5)
agF[m1 == "kNN entropy k=30, PCA", auc_m1_finds_mixed := NA][m2 == "kNN entropy k=30, PCA", auc_m2_finds_mixed := NA]
fwrite(agF, f_out("F_entropy_agreement.csv"))
cat("Tables written to", normalizePath(out_dir), "\n")
