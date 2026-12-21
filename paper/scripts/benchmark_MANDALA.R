## Runtime and peak memory of each MANDALA method on sample_scRNA (391,963 cells),
## each run in a fresh R process.
## Run from this folder: Rscript benchmark_MANDALA.R
## Writes results/benchmark_MANDALA_runs.csv and results/benchmark_MANDALA_summary.csv.

RUNS <- 3
out_dir  <- "results"
runs_csv <- file.path(out_dir, "benchmark_MANDALA_runs.csv")
methods <- list(
  BubbleMAP_count = quote(BubbleMAP(sample_scRNA, label = "cell_type")$plot),
  BubbleMAP_gene  = quote(BubbleMAP(sample_scRNA, label = "cell_type",
                                    size_by = "gene", gene = "NKG7", layer = "counts")$plot),
  BubbleMAP3D     = quote(BubbleMAP3D(sample_scRNA, label = "cell_type",
                                      gene = "NKG7", layer = "counts", launch = FALSE)),
  HexMAP          = quote(HexMAP(sample_scRNA, label_col = "cell_type", plot_type = "entropy")),
  MagnicMAP       = quote(MagnicMAP(sample_scRNA, point_of_interest = c(0, 5), group.by = "cell_type")))

arg <- commandArgs(trailingOnly = TRUE)
if (!length(arg)) {
  me <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (!length(me)) stop("run with: Rscript benchmark_MANDALA.R")
  dir.create(out_dir, showWarnings = FALSE)
  for (r in seq_len(RUNS)) for (m in names(methods))
    system2(file.path(R.home("bin"), "Rscript"), c(shQuote(me), m))
  runs <- read.csv(runs_csv)
  summ <- do.call(rbind, lapply(split(runs, runs$method), function(d) data.frame(
    method = d$method[1], cells = d$cells[1], runs = nrow(d),
    sec = median(d$sec), sec_min = min(d$sec), sec_max = max(d$sec),
    total_mb = median(d$total_mb), extra_mb = median(d$extra_mb),
    extra_mb_max = max(d$extra_mb), d[1, c("R", "cpu", "cores")])))
  write.csv(summ, file.path(out_dir, "benchmark_MANDALA_summary.csv"), row.names = FALSE)
  print(summ)
  quit(save = "no")
}

## one run of one method. The time includes drawing the figure (to an off-screen
## PNG). Memory from gc(): total = R's peak during the run, object included;
## extra = the run's own peak on top of what was already loaded.
suppressPackageStartupMessages(library(MANDALA))
data("sample_scRNA", package = "MANDALA")
name <- arg[1]
mb <- function(g, col) sum(g[, which(colnames(g) == col) + 1])
before <- mb(gc(reset = TRUE), "used")
t <- system.time({
  x <- suppressMessages(suppressWarnings(eval(methods[[name]])))
  if (inherits(x, c("gg", "patchwork"))) {
    png(tempfile(fileext = ".png"), 2000, 1600, res = 150)
    print(x); dev.off()
  }
  rm(x)
})[["elapsed"]]
peak <- mb(gc(), "max used")

done <- if (file.exists(runs_csv)) read.csv(runs_csv)$method else character(0)
row <- data.frame(method = name, cells = ncol(sample_scRNA),
                  run = sum(done == name) + 1,
                  time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  sec = round(t, 2), total_mb = round(peak),
                  extra_mb = round(peak - before),
                  R = paste(R.version$major, R.version$minor, sep = "."),
                  cpu = Sys.getenv("PROCESSOR_IDENTIFIER"),
                  cores = parallel::detectCores())
write.table(row, runs_csv, sep = ",", row.names = FALSE,
            col.names = !file.exists(runs_csv), append = file.exists(runs_csv))
