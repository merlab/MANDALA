## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  message = FALSE,
  warning = FALSE,
  dpi = 96,
  fig.align = "center"
)

## ----libs---------------------------------------------------------------------
library(MANDALA)
library(Seurat)

## ----data---------------------------------------------------------------------
data(sample_scRNA)     # 8 marker genes, 11 annotated cell types, UMAP precomputed
data(sample_spatial)   # bone marrow Visium: 4 genes, 1,714 spots, slice1 image

sample_scRNA
table(sample_scRNA$cell_type)

## ----app-quickstart, eval = FALSE---------------------------------------------
# MANDALA(sample_scRNA) #and select BubbleMAP3D, or other scRNA-seq
# 			   #visualizing function, in the pop up or
# 
# MANDALA(sample_spatial) #and select SpatialMAP3D in the popup

## ----bubble-count, fig.height = 6---------------------------------------------
BubbleMAP(
  sample_scRNA,
  reduction       = "umap",
  label           = "cell_type",
  radius          = 1,
  min_group       = 10,
  min_class       = 150,
  target_cells    = NULL,
  bubble_min_dens = NULL,
  size_by         = "count",
  celltype_legend = TRUE,
  label_size      = 3
)

## ----bubble-gene, fig.height = 6----------------------------------------------
BubbleMAP(
  sample_scRNA,
  reduction    = "umap",
  label        = "cell_type",
  radius       = 1,
  min_group    = 10,
  min_class    = 150,
  target_cells = NULL,
  size_by      = "gene",
  gene         = "CLDN5",
  assay        = "RNA",
  slot         = "counts",
  expr_cutoff  = 0.5,
  highlight    = "endothelial cell",
  celltype_legend = TRUE
)

## ----bubble-metric, fig.height = 6--------------------------------------------
BubbleMAP(
  sample_scRNA,
  reduction    = "umap",
  label        = "cell_type",
  radius       = 1,
  min_group    = 10,
  size_by      = "metric",
  metric       = "percent.mt",
  metric_scale = "colour",   # "alpha" for the transparency encoding
  metric_edge  = TRUE,       # ring each bubble by cell type
  celltype_legend = TRUE
)

## ----bubble-return------------------------------------------------------------
res <- BubbleMAP(sample_scRNA, label = "cell_type", layer = "counts")

names(res)
nrow(res$bubbles)
head(res$bubbles)
tapply(res$bubbles$count, res$bubbles$class, sum)

## ----live, eval = FALSE-------------------------------------------------------
# BubbleMAP3D(
#   sample_scRNA,
#   gene   = c("CLDN5", "COL1A1", "KRT14", "S100A8",
#              "NKG7", "LYZ", "IGKC", "TCL1A"),
#   metric = c("percent.mt"),          # metadata columns work as height too
#   label  = "cell_type",
#   layer  = "counts"
# )

## ----spatial, eval = FALSE----------------------------------------------------
# SpatialMAP3D(
#   sample_spatial,
#   gene      = c("COL1A1", "HBB", "MPO", "NKG7"),
#   metric    = c("dist_to_adipo"),
#   image     = "slice1",
#   label     = "MQ_compartment",
#   mode      = "point",
#   assay     = "SCT",
#   layer     = "data",
#   min_class = 20
# )

## ----hex-majority, fig.height = 5.5-------------------------------------------
HexMAP(sample_scRNA, reduction = "umap", label_col = "cell_type",
        hex_density = 70, plot_type = "majority", min_cells = 3,
        alpha = 0.3)

## ----hex-entropy, fig.height = 5.5--------------------------------------------
HexMAP(sample_scRNA, reduction = "umap", label_col = "cell_type",
        hex_density = 70, plot_type = "entropy", min_cells = 3,
        viridis = "magma")

## ----hex-gene, fig.height = 5.5-----------------------------------------------
HexMAP(sample_scRNA, reduction = "umap", label_col = "cell_type",
        hex_density = 70, plot_type = "gene", gene_name = "CLDN5",
        assay = "RNA", layer = "counts", min_cells = 3)

## ----magnic, eval = requireNamespace("patchwork", quietly = TRUE), fig.width = 9, fig.height = 8----
MagnicMAP(
  sample_scRNA,
  point_of_interest = c(0, 5),
  reduction     = "umap",
  group.by      = "cell_type",
  zoom_factor   = 4,
  pt.size       = 0.5,
  label         = TRUE,
  label.size    = 2.5,
  combine_plots = TRUE
)

## ----app, eval = FALSE--------------------------------------------------------
# MANDALA(sample_scRNA)

## ----session------------------------------------------------------------------
sessionInfo()

