# MANDALA benchmarks for Table 1

The pan-cancer example contains 391,963 cells from 11 annotated cell types. The mouse gastrulation example contains 6,875 cells from six samples. The comparisons below follow the three sections of Table 1. Runtime, memory and the random seed are reported separately.

## A. Cell-type displays

Each row describes a display of existing annotations. Misassignment is the percentage of cells displayed under a different label. Position error is the median cell-to-mark distance as a percentage of the shorter map dimension. Overlap is the percentage of cells whose mark is within 0.3 UMAP units of another type’s mark.

| Dataset | Display | Misassigned (%) | Lowest recall (%) | Rarest-type marks | Position error (%) | Overlap (%) |
|---|---|---:|---:|---:|---:|---:|
| Pan-cancer | BubbleMAP | 0 | 100 | 22 | 0.52 | 60.3 |
| Pan-cancer | SuperCell | 7.4 | 74.1 | 3 | 0.32 | 5.5 |
| Pan-cancer | One node per type (PAGA scale) | 0 | 100 | 1 | 10.68 | 0 |
| Pan-cancer | Static scatter, 500 × 500 pixels | 7.4 | 74.0 | — | 0 | — |
| Mouse | BubbleMAP | 0 | 100 | 1 | 0.58 | 23.1 |
| Mouse | SuperCell | 8.1 | 0 | 0 | 2.32 | 13.8 |

BubbleMAP pools within each label, so perfect label retention follows from the grouping rule. The same applies to one node per cell type. The rarest type contains 185 cells in the pan-cancer example and one cell in the mouse example. The scatter row uses expected visibility under random drawing order. At 500 × 500 pixels, 28.7% of individual points are visible. The benchmark did not run the cellxgene application.

## B. Agreement with local mixing measures

Spearman’s ρ ranges across k-nearest-neighbour entropy and LISI references computed on the pan-cancer UMAP or on 30 principal components for mouse. AUC measures detection of cells with neighbourhood entropy above 0.5 bits. The percentages in the method names give the bandwidth relative to the shorter map dimension.

| Method | Pan-cancer ρ | Pan-cancer AUC | Mouse ρ | Mouse AUC |
|---|---:|---:|---:|---:|
| MagnicMAP, 2.5% | 0.726–0.771 | 0.968 | 0.803–0.846 | 0.946 |
| MagnicMAP, 1% | 0.791–0.863 | 0.993 | 0.613–0.643 | 0.844 |
| HexMAP | 0.771–0.833 | 0.984 | 0.726–0.737 | 0.857 |
| kNN entropy on UMAP | Reference | — | 0.790–0.812 | 0.912 |

For context, correlations among reference measures span 0.887–0.957 in the pan-cancer example and equal 0.917 for the mouse reference pair. The HexMAP comparisons use 391,949 and 6,765 cells, respectively.

## C. Milo and PAGA comparisons in mouse

Milo reported 197 of 449 neighbourhoods at a spatial false discovery rate below 10%. The correlations compare Milo log fold change with the E7.5 share across neighbourhoods. Directional agreement uses only the significant neighbourhoods. The BubbleMAP and hexagon summaries exclude each focal cell from its own group’s share.

| Source of E7.5 share | Spearman’s ρ | Same direction (%) |
|---|---:|---:|
| BubbleMAP | 0.934 | 100 |
| Hexagons at HexMAP size | 0.886 | 97 |
| Neighbourhood’s own composition | 0.977 | 100 |

The neighbourhood’s own composition is a reference derived from the same groups used by Milo. For PAGA, connectivity on the PCA graph and HexMAP co-occurrence on the UMAP had Spearman’s ρ of 0.768 across 210 pairs in which each type had at least 30 cells. Six pairs appeared in both top-ten lists.

## Runtime and memory

These measurements cover the pan-cancer example, including drawing, with R 4.4.3 on Windows. The run log reports 32 logical processors. Memory columns give medians across runs. The two BubbleMAP settings were timed separately.

| Method | Runs | Median time (s) | Range (s) | Total memory (MB) | Added memory (MB) |
|---|---:|---:|---:|---:|---:|
| BubbleMAP, count | 9 | 3.44 | 2.96–4.41 | 1,192 | 484 |
| BubbleMAP, gene | 9 | 3.03 | 2.92–4.21 | 1,192 | 409 |
| BubbleMAP3D | 5 | 14.09 | 13.85–15.33 | 1,372 | 601 |
| HexMAP | 3 | 0.34 | 0.34–0.37 | 1,098 | 314 |
| MagnicMAP | 3 | 2.71 | 2.66–3.40 | 1,495 | 689 |

These runs use one dataset size. They do not estimate how runtime or memory scales with the number of cells.

## Random seed

BubbleMAP was run on the pan-cancer example at its default settings with seed 42 and with seeds 1 to 20. The seed sets only the order in which cells are visited, and the same seed reproduces the same layout. Movement and agreement compare seeds 1 to 20 with seed 42. Movement is the distance between a cell’s bubble centre in the two runs. Agreement is the percentage of cells drawn in the same grid box and colour.

| Measure | Range across runs |
|---|---:|
| Cells drawn | 391,963 in every run |
| Bubbles | 7,508–7,591 (CV 0.28%) |
| Small bubbles | 2,817–2,896 |
| Megakaryocyte bubbles | 21–24 |
| Position error, median (% of map) | 0.516–0.520 |
| Movement, median (UMAP units) | 0.22–0.23 |
| Cells moving less than the 0.30 radius (%) | 70.4–71.8 |
| Agreement on a 4% grid (%) | 93.4–94.0 |
| Agreement on a 2% grid (%) | 81.7–82.8 |

Other settings were not varied.
