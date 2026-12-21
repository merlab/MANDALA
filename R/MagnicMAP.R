#' Create Magnified View Plots for Single-Cell Data Visualization (Seurat Compatible)
#'
#' @description
#' `MagnicMAP` shows an overview and a magnified view of 
#' a specific region of interest in single-cell dimensionality reduction plots.
#' Requires Seurat 5.0.1 or later.
#'
#' Two further panels add context. Second, an entropy landscape of the whole
#' embedding: local group proportions are smoothed with one kernel and their
#' Shannon entropy is drawn like terrain over the cells, so mixed neighbourhoods
#' rise as hills and pure ones stay flat. The magnified region is outlined on it.
#' Fourth, the number of cells in each group (the \code{group.by} column, or the
#' identities) inside the magnified region. The landscape's subtitle gives the
#' height of the summit and the magnified region's overall entropy.
#'
#' @param seurat_obj A Seurat object or a SingleCellExperiment (read as described in \code{?MANDALA}) containing single-cell data with dimensionality reduction computed.
#' @param point_of_interest Numeric vector of length 2 specifying the x,y coordinates of the 
#'   center point for magnification. These should be coordinates in the reduced dimensional space.
#' @param reduction Character string specifying the dimensionality reduction to use for plotting.
#'   Default is "umap". Common options include "umap", "tsne", "pca".
#' @param group.by Character string specifying the metadata column to use for cell grouping/coloring.
#'   If NULL (default), uses the default identity from the Seurat object.
#' @param zoom_factor Numeric value specifying the magnification level. Default is 4.
#'   Higher values create more zoomed-in views (smaller regions), lower values show larger regions.
#' @param colors Character vector of custom colors to use for cell groups. If NULL (default),
#'   uses the specified color_palette. This parameter is deprecated in favor of custom_colors
#'   for consistency with other functions.
#' @param color_palette Character string specifying the color palette to use when custom_colors
#'   is not provided. Default is "npg". Available options include "npg", "aaas", "nejm", 
#'   "jama", "jco", "lancet", "d3".
#' @param custom_colors Character vector of custom colors to use instead of predefined palettes.
#'   If provided, overrides both the `color_palette` and `colors` parameters.
#' @param pt.size Numeric value specifying the size of points in the plots. Default is 1.
#' @param label Logical value indicating whether to add text labels to clusters. Default is FALSE.
#' @param label.size Numeric value specifying the size of cluster labels when label = TRUE. Default is 4.
#' @param marker_color Character string specifying the color of the point of interest marker.
#'   Default is "black".
#' @param marker_size Numeric value specifying the size of the point of interest marker. Default is 3.
#' @param marker_shape Numeric value specifying the shape of the point of interest marker.
#'   Default is 3 (plus sign). See ggplot2 shape codes for options.
#' @param box_color Character string specifying the color of the zoom region box in the main plot.
#'   Default is "black".
#' @param box_linetype Character string specifying the line type of the zoom region box.
#'   Default is "dashed". Options include "solid", "dashed", "dotted", "dotdash", "longdash", "twodash".
#' @param combine_plots Logical value indicating whether to combine the main and zoom plots
#'   into a single figure. Default is TRUE. If FALSE, returns a list with separate plots.
#' @param plot_ratio Numeric vector of length 2 giving the relative heights of the two rows
#'   when combine_plots = TRUE: overview above magnified view, or the top and bottom rows of
#'   the 2 x 2 layout. Default is c(2,2) for equal heights.
#' @param show_composition Logical. Add a panel counting the cells of each group inside the
#'   magnified region. Default is TRUE.
#' @param show_entropy Logical. Add a panel showing the Shannon entropy of the groups across
#'   the whole embedding as a smooth landscape, drawn like a topographic map over the
#'   cells, with the magnified region outlined. Default is TRUE.
#' @param entropy_bw Size of the neighbourhood whose mix is measured: the kernel bandwidth
#'   as a fraction of the embedding's shorter side. Larger values give broader, smoother
#'   hills. Default is 0.025.
#' @param entropy_min_cells Where fewer cells than this fall within the kernel's reach,
#'   the landscape fades to flat instead of being estimated, so sparse gaps between
#'   clusters do not show false ridges. Full height is reached at twice this number.
#'   Default is 10.
#' @param entropy_palette Any \code{grDevices::hcl.colors()} palette for the height bands.
#'   Default is "YlOrBr".
#' @param relief Logical. Shade the landscape as if lit from the upper left, so hills read
#'   as hills. Default is TRUE.
#' @param reuse Optional: a previous result of \code{MagnicMAP()} for the same object
#'   (or its "base").
#'   When only \code{point_of_interest} or \code{zoom_factor} differ, its overview and
#'   entropy landscape are reused rather than rebuilt, which on a large object takes
#'   most of the time. If anything else differs it is ignored. Default is NULL.
#'
#' @return
#' If combine_plots = TRUE (default), a patchwork object. With the extra panels shown it is
#' a 2 x 2 grid: overview and entropy landscape on top, magnified view and cell counts
#' below. The cell counts and the magnified region's entropy are attached as the attributes
#' "composition" and "region_entropy".
#' If combine_plots = FALSE, a list with the separate plots, the composition table
#' (group, n, pct), the region's Shannon entropy in bits, and version information.
#' Either way, the parts that do not depend on the region are kept (as the element or
#' attribute "base") for \code{reuse}.
#'
#' @export
MagnicMAP <- function(
    seurat_obj,
    point_of_interest,
    reduction = "umap",            
    group.by = NULL,               
    zoom_factor = 4,               
    colors = NULL,                 # Deprecated, use custom_colors
    color_palette = "npg",         
    custom_colors = NULL,
    pt.size = 1,                   
    label = FALSE,                 
    label.size = 4,               
    marker_color = "black",        
    marker_size = 3,              
    marker_shape = 3,             
    box_color = "black",          
    box_linetype = "dashed",      
    combine_plots = TRUE,         
    plot_ratio = c(2,2),
    show_composition = TRUE,
    show_entropy = TRUE,
    entropy_bw = 0.025,
    entropy_min_cells = 10,
    entropy_palette = "YlOrBr",
    relief = TRUE,
    reuse = NULL
) {
  seurat_obj <- sce_to_seurat(seurat_obj)   # a SingleCellExperiment is read as Seurat
  # ========== SEURAT VERSION COMPATIBILITY ==========
  seurat_version <- packageVersion("Seurat")
  is_v5 <- seurat_version >= "5.0.0"
  
  # Compatible embeddings extraction
  get_embeddings_compat <- function(seurat_obj, reduction) {
    if (reduction %in% names(seurat_obj@reductions)) {
      return(seurat_obj@reductions[[reduction]]@cell.embeddings)
    } else {
      stop(paste("Reduction", reduction, "not found in Seurat object"))
    }
  }
  
  # Inform user about version compatibility
  message(paste("MagnicMAP: Using Seurat version", as.character(seurat_version)))
  if (!is_v5) {
    message("Running in v4/v3 compatibility mode")
  }
  # ===============================================
  
  # Handle deprecated colors parameter
  if (!is.null(colors) && is.null(custom_colors)) {
    warning("The 'colors' parameter is deprecated. Use 'custom_colors' instead.")
    custom_colors <- colors
  }

  # A named palette (the app passes one) may lack groups that were merged into
  # "Other" elsewhere. Rare groups are what a magnified view is for, so they get
  # their own colours here instead of NA grey.
  if (!is.null(custom_colors) && !is.null(names(custom_colors))) {
    all_groups <- levels(droplevels(as.factor(
      if (is.null(group.by)) Seurat::Idents(seurat_obj)
      else seurat_obj@meta.data[[group.by]])))
    miss <- setdiff(all_groups, names(custom_colors))
    if (length(miss))
      custom_colors <- c(custom_colors,
                         stats::setNames(scales::hue_pal()(length(miss)), miss))
  }
  
  # Input validation
  if (!reduction %in% names(seurat_obj@reductions)) {
    stop(sprintf("Reduction '%s' not found in Seurat object", reduction))
  }
  
  if (!is.null(group.by) && !group.by %in% names(seurat_obj@meta.data)) {
    stop(sprintf("group.by column '%s' not found in meta.data. Pass group.by = one of: %s",
                 group.by, paste(names(seurat_obj@meta.data), collapse = ", ")))
  }
  
  # Check required packages
  required_packages <- c("ggplot2", "Seurat")
  if (combine_plots) {
    required_packages <- c(required_packages, "patchwork")
  }
  
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(paste0("Package '", pkg, "' is required but not installed. Please install it with install.packages('", pkg, "')"))
    }
  }
  
  # Function definitions inside MagnicMAP
  get_color_scale <- function(palette_name, custom_colors = NULL,
                              aesthetics = "colour", drop = TRUE) {
    # Helper function for adaptive palette
    adaptive_pal_inner <- function(values) {
      force(values)
      n_colors <- length(values)
      function(n) {
        if (n <= n_colors) {
          values[seq_len(n)]
        } else {
          colorRampPalette(values, alpha = TRUE)(n)
        }
      }
    }
    
    # Use custom colors if provided
    if (!is.null(custom_colors)) {
      raw_cols <- custom_colors
      names(raw_cols) <- paste0("color", seq_along(raw_cols))
    } else {
      # Use built-in palettes from ggsci if available
      if (requireNamespace("ggsci", quietly = TRUE) && 
          palette_name %in% c("npg", "aaas", "nejm", "jama", "jco", "lancet", "d3")) {
        
        raw_cols <- switch(palette_name,
                           "npg"    = ggsci::pal_npg("nrc")(10),
                           "aaas"   = ggsci::pal_aaas("default")(10),
                           "nejm"   = ggsci::pal_nejm("default")(8),
                           "jama"   = ggsci::pal_jama("default")(7),
                           "jco"    = ggsci::pal_jco("default")(10),
                           "lancet" = ggsci::pal_lancet("lanonc")(9),
                           "d3"     = ggsci::pal_d3("category20")(20)
        )
      } else {
        # Default colors from ggplot2
        warning("Using default ggplot2 colors. Either ggsci is not available, or the specified palette name is invalid.")
        raw_cols <- scales::hue_pal()(8)
        names(raw_cols) <- paste0("color", 1:8)
      }
    }
    
    # Process colors
    raw_cols_rgb <- col2rgb(raw_cols)
    alpha_cols <- rgb(
      raw_cols_rgb[1L, ], raw_cols_rgb[2L, ], raw_cols_rgb[3L, ],
      alpha = 255L, names = names(raw_cols),
      maxColorValue = 255L
    )
    
    # Return discrete scale
    discrete_scale(aesthetics, "custom", adaptive_pal_inner(unname(alpha_cols)),
                   drop = drop)
  }
  
  # Rest of the MagnicMAP function using compatible embeddings
  umap_coords <- get_embeddings_compat(seurat_obj, reduction)
  xlim <- range(umap_coords[,1])
  ylim <- range(umap_coords[,2])
  
  x_range <- diff(xlim)
  y_range <- diff(ylim)
  aspect_ratio <- y_range / x_range
  
  zoom_width <- x_range / zoom_factor
  zoom_height <- y_range / zoom_factor
  
  zoom_coords <- list(
    xmin = point_of_interest[1] - (zoom_width / 2),
    xmax = point_of_interest[1] + (zoom_width / 2),
    ymin = point_of_interest[2] - (zoom_height / 2),
    ymax = point_of_interest[2] + (zoom_height / 2)
  )
  
  plot_theme <- theme_minimal() +
    theme(aspect.ratio = aspect_ratio,
          panel.border = element_rect(fill = NA, color = "black"))
  
  # the groups, as the scatter colours them: for the counts and the landscape
  # below, and to tell whether `reuse` fits this call
  grp <- if (is.null(group.by)) {
    Seurat::Idents(seurat_obj)[rownames(umap_coords)]
  } else {
    seurat_obj@meta.data[rownames(umap_coords), group.by]
  }
  grp <- droplevels(as.factor(grp))      # same levels, so same colours, as the scatter

  # When only the centre or the zoom change, so does only the region. The rest
  # (the scatter, the entropy landscape) can come from a previous result made
  # from the same cells with the same settings.
  fingerprint <- list(reduction, group.by, label, label.size, pt.size,
                      entropy_bw, entropy_min_cells, entropy_palette, relief,
                      dim(umap_coords), colSums(umap_coords[, 1:2, drop = FALSE]),
                      rownames(umap_coords)[c(1, nrow(umap_coords))],
                      levels(grp), tabulate(as.integer(grp), nlevels(grp)))
  base <- if (inherits(reuse, "gg")) attr(reuse, "base")
          else if (is.list(reuse) && !is.null(reuse$fingerprint)) reuse   # its "base"
          else if (is.list(reuse)) reuse$base
  if (!identical(base$fingerprint, fingerprint)) base <- NULL

  plot_params <- list(
    object = seurat_obj,
    reduction = reduction,
    label = label,
    label.size = label.size,
    pt.size = pt.size
  )

  if (!is.null(group.by)) {
    plot_params$group.by <- group.by
  }

  # One scatter serves both panels, which differ only in their limits. On a
  # large object, building it is the slow step. Seurat wraps it in patchwork;
  # it is used bare.
  dim_plot <- base$dim_plot
  if (is.null(dim_plot)) {
    dim_plot <- tryCatch(do.call(Seurat::DimPlot, plot_params), error = function(e) {
      stop(paste("Error creating main plot:", e$message))
    })
    if (inherits(dim_plot, "patchwork") && length(dim_plot) == 1)
      dim_plot <- dim_plot[[1]]
  }

  # Create main plot
  main_plot <- dim_plot +
    plot_theme +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE)

  # Apply color scheme
  if (!is.null(custom_colors)) {
    main_plot <- main_plot + scale_color_manual(values = custom_colors)
  } else {
    main_plot <- main_plot + get_color_scale(color_palette, custom_colors)
  }
  
  main_plot <- main_plot +
    annotate("rect",
             xmin = zoom_coords$xmin, xmax = zoom_coords$xmax,
             ymin = zoom_coords$ymin, ymax = zoom_coords$ymax,
             fill = NA, color = box_color, linetype = box_linetype) +
    annotate("point",
             x = point_of_interest[1],
             y = point_of_interest[2],
             color = marker_color,
             size = marker_size,
             shape = marker_shape) +
    labs(title = "Overview")
  
  # Create zoom plot
  zoom_plot <- dim_plot +
    plot_theme +
    coord_cartesian(
      xlim = c(zoom_coords$xmin, zoom_coords$xmax),
      ylim = c(zoom_coords$ymin, zoom_coords$ymax),
      expand = FALSE
    )
  # It keeps only the cells in or just around its region, which the limits
  # would clip anyway, so it draws quickly however large the object.
  dims <- colnames(umap_coords)[1:2]
  zd   <- zoom_plot$data
  if (is.data.frame(zd) && all(dims %in% names(zd))) {
    mx <- 0.03 * zoom_width
    my <- 0.03 * zoom_height
    zoom_plot$data <- zd[zd[[dims[1]]] >= zoom_coords$xmin - mx &
                         zd[[dims[1]]] <= zoom_coords$xmax + mx &
                         zd[[dims[2]]] >= zoom_coords$ymin - my &
                         zd[[dims[2]]] <= zoom_coords$ymax + my, , drop = FALSE]
  }

  # Apply color scheme to zoom plot. Its key still lists every group, as when
  # it held every cell.
  if (!is.null(custom_colors)) {
    zoom_plot <- zoom_plot + scale_color_manual(values = custom_colors, drop = FALSE)
  } else {
    zoom_plot <- zoom_plot + get_color_scale(color_palette, custom_colors, drop = FALSE)
  }
  
  zoom_plot <- zoom_plot +
    annotate("point",
             x = point_of_interest[1],
             y = point_of_interest[2],
             color = marker_color,
             size = marker_size,
             shape = marker_shape) +
    labs(title = paste0("Magnified View (", zoom_factor, "x)"))
  
  # ---- what is inside the magnified region -------------------------------
  # The magnified view shows where cells sit. These two panels say what is
  # there: how many cells of each group fall inside the box, and how mixed
  # the groups are across it.
  in_box <- !is.na(grp) &
    umap_coords[, 1] >= zoom_coords$xmin & umap_coords[, 1] <= zoom_coords$xmax &
    umap_coords[, 2] >= zoom_coords$ymin & umap_coords[, 2] <= zoom_coords$ymax
  n_box <- sum(in_box)

  # Shannon entropy in bits, as in HexMAP
  shannon <- function(codes) {
    p <- tabulate(codes) / length(codes)
    p <- p[p > 0]
    h <- -sum(p * log2(p))
    if (h < 1e-12) 0 else h            # one group: 0, not -0
  }
  region_entropy <- if (n_box) shannon(as.integer(grp[in_box])) else NA_real_

  composition <- as.data.frame(table(group = grp[in_box]), responseName = "n",
                               stringsAsFactors = FALSE)
  composition <- composition[composition$n > 0, , drop = FALSE]
  composition <- composition[order(-composition$n), , drop = FALSE]
  composition$pct <- 100 * composition$n / max(1, n_box)
  rownames(composition) <- NULL

  axis_titles <- paste0(seurat_obj@reductions[[reduction]]@key, 1:2)
  empty_panel <- function(title) {
    ggplot() +
      annotate("text", x = 0, y = 0, label = "No cells in the magnified region") +
      labs(title = title) +
      theme_void()
  }

  composition_plot <- NULL
  if (show_composition) {
    composition_plot <- if (!n_box) empty_panel("Cells in magnified region") else {
      cd <- composition
      cd$group <- factor(cd$group, levels = levels(grp))
      cd$bar   <- factor(cd$group, levels = rev(as.character(cd$group)))
      fill_scale <- if (!is.null(custom_colors)) {
        scale_fill_manual(values = custom_colors, drop = FALSE)
      } else {
        get_color_scale(color_palette, NULL, aesthetics = "fill", drop = FALSE)
      }
      ggplot(cd, aes(x = n, y = bar, fill = group)) +
        geom_col(width = 0.7) +
        geom_text(aes(label = sprintf("%s (%.1f%%)", format(n, big.mark = ","), pct)),
                  hjust = -0.08, size = 3.2) +
        fill_scale +
        scale_x_continuous(expand = expansion(mult = c(0, 0.6))) +
        coord_cartesian(clip = "off") +      # a long count may run past the panel
        labs(title = "Cells in magnified region",
             subtitle = sprintf("%s cells from %d of %d groups",
                                format(n_box, big.mark = ","), nrow(cd), nlevels(grp)),
             x = "Cells", y = NULL) +
        theme_minimal() +
        theme(legend.position = "none",
              panel.grid.major.y = element_blank(),
              panel.grid.minor = element_blank())
    }
  }

  # the landscape itself does not depend on the region: built once, or reused
  entropy <- base$entropy
  entropy_plot <- NULL
  if (show_entropy && is.null(entropy)) {
    entropy <- local({
      # A smooth mixing surface over the whole embedding. Each group's kernel
      # density on a fine grid becomes a local proportion, and the proportions
      # give Shannon entropy at every point. All groups share one kernel,
      # because the kernel is the neighbourhood whose mix is measured.
      bw  <- min(x_range, y_range) * entropy_bw
      pad <- 3 * bw
      xr  <- xlim + c(-pad, pad)
      yr  <- ylim + c(-pad, pad)
      near <- which(!is.na(grp))
      gsz  <- 200
      dens <- lapply(split(near, droplevels(grp[near])), function(ix) {
        k <- KernSmooth::bkde2D(umap_coords[ix, 1:2, drop = FALSE],
                                bandwidth = c(bw, bw), gridsize = c(gsz, gsz),
                                range.x = list(xr, yr))
        k$fhat <- k$fhat * length(ix)            # cells per unit area
        k
      })
      gx  <- dens[[1]]$x1
      gy  <- dens[[1]]$x2
      tot <- Reduce(`+`, lapply(dens, `[[`, "fhat"))
      H   <- matrix(0, gsz, gsz)
      for (k in dens) {
        p  <- k$fhat / tot
        ok <- is.finite(p) & p > 0
        H[ok] <- H[ok] - p[ok] * log2(p[ok])
      }
      # Where few cells are within the kernel's reach the mix cannot be trusted,
      # so the landscape fades to flat: nothing below entropy_min_cells, full
      # height from twice that. A soft edge, so the hills end in smooth lines.
      n_eff <- tot * 4 * pi * bw^2
      H <- H * pmin(1, pmax(0, n_eff / entropy_min_cells - 1))

      surf <- data.frame(x = rep(gx, times = gsz), y = rep(gy, each = gsz),
                         H = as.vector(H))
      seen <- !is.na(surf$H) &
        surf$x >= xlim[1] & surf$x <= xlim[2] &
        surf$y >= ylim[1] & surf$y <= ylim[2]
      hmax <- if (any(seen)) max(surf$H[seen]) else 0
      peak <- if (any(seen)) surf[seen, ][which.max(surf$H[seen]), ] else NULL

      # Hill shading: light from the upper left, 45 degrees up. Slopes facing
      # away darken, slopes facing the light brighten, flat ground is left as
      # it is. Slopes are rescaled so the steepest read at about 45 degrees,
      # whatever the units of the embedding. Only ground inside the height
      # bands is shaded; the clear ground below the first band is left alone.
      hillshade <- function(H, floor) {
        n  <- nrow(H)
        fx <- (H[c(2:n, n), ] - H[c(1, 1:(n - 1)), ]) / (2 * (gx[2] - gx[1]))
        fy <- (H[, c(2:n, n)] - H[, c(1, 1:(n - 1))]) / (2 * (gy[2] - gy[1]))
        s  <- stats::quantile(sqrt(fx^2 + fy^2), 0.99, names = FALSE, na.rm = TRUE)
        if (is.finite(s) && s > 0) { fx <- fx / s; fy <- fy / s }
        shade <- (sin(pi / 4) + cos(pi / 4) * (fx - fy) / sqrt(2)) /
          sqrt(1 + fx^2 + fy^2)
        d <- shade - sin(pi / 4)
        d[is.na(d) | is.na(H) | H < floor] <- 0
        a <- pmin(0.5, abs(d) * 1.2)
        col <- ifelse(d < 0, grDevices::rgb(0.22, 0.13, 0.05, a),
                             grDevices::rgb(1, 1, 1, a * 0.8))
        t(matrix(col, n, n))[n:1, ]      # raster rows run top to bottom
      }

      # Height bands on a scale rounded up to the next half bit (at least one
      # bit), so a nearly pure region is not stretched into false hills. The
      # ground below the first band is left clear.
      top   <- max(1, ceiling(hmax * 2) / 2)
      brks  <- pretty(c(0, top), n = 8)
      brks  <- brks[brks > 0]
      # the map: every cell, thinned to at most 50,000 dots so a large atlas
      # stays quick to draw (the landscape itself uses every cell)
      thin <- near[seq(1, length(near), by = max(1, ceiling(length(near) / 5e4)))]
      cells_map <- data.frame(x = umap_coords[thin, 1], y = umap_coords[thin, 2])
      ep <- ggplot()
      if (hmax >= brks[1]) {
        ep <- ep +
          geom_contour_filled(data = surf, aes(x = x, y = y, z = H),
                              breaks = brks, alpha = 0.75, na.rm = TRUE) +
          scale_fill_manual(values = grDevices::hcl.colors(length(brks) - 1,
                                                           entropy_palette, rev = TRUE),
                            drop = FALSE, name = "Shannon\nentropy (bits)")
        if (relief)
          ep <- ep + annotation_raster(hillshade(H, brks[1]),
                                       xmin = min(gx), xmax = max(gx),
                                       ymin = min(gy), ymax = max(gy),
                                       interpolate = TRUE)
      }
      # the cells are the map the landscape sits on
      ep <- ep +
        geom_point(data = cells_map, aes(x = x, y = y), colour = "grey15",
                   size = max(0.2, pt.size * 0.4), alpha = 0.25, stroke = 0)
      if (hmax >= brks[1])
        ep <- ep +
          geom_contour(data = surf, aes(x = x, y = y, z = H), breaks = brks,
                       colour = "grey20", linewidth = 0.25, na.rm = TRUE) +
          annotate("point", x = peak$x, y = peak$y, shape = 17, size = 3.2) +
          annotate("text", x = peak$x, y = peak$y, label = sprintf("%.2f", peak$H),
                   vjust = -1.1, size = 3.3, fontface = "bold")
      list(plot = ep, peak = peak, hmax = hmax)
    })
  }
  if (show_entropy) {
    entropy_plot <- entropy$plot +
      annotate("rect", xmin = zoom_coords$xmin, xmax = zoom_coords$xmax,
               ymin = zoom_coords$ymin, ymax = zoom_coords$ymax,
               fill = NA, color = box_color, linetype = box_linetype) +
      annotate("point", x = point_of_interest[1], y = point_of_interest[2],
               color = marker_color, size = marker_size, shape = marker_shape) +
      plot_theme +
      coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
      labs(title = "Entropy landscape",
           subtitle = if (entropy$hmax > 0.01)
             paste0(sprintf("Summit: %.2f bits", entropy$peak$H),
                    if (!is.na(region_entropy))
                      sprintf(". Dashed box: %.2f bits", region_entropy))
           else "One group throughout: no mixing",
           x = axis_titles[1], y = axis_titles[2])
  }
  base <- list(fingerprint = fingerprint, dim_plot = dim_plot, entropy = entropy)

  # Return results based on combine_plots parameter
  if (combine_plots) {
    if (requireNamespace("patchwork", quietly = TRUE)) {
      # overview and landscape on top (the whole embedding), magnified view
      # and cell counts below (the selected region)
      panels <- Filter(Negate(is.null),
                       list(main_plot, entropy_plot, zoom_plot, composition_plot))
      result <- if (length(panels) > 2) {
        patchwork::wrap_plots(panels, ncol = 2) +
          patchwork::plot_layout(heights = plot_ratio, guides = "collect")
      } else {
        main_plot / zoom_plot + patchwork::plot_layout(heights = plot_ratio, guides = "collect")
      }
      attr(result, "seurat_version") <- as.character(seurat_version)
      attr(result, "composition") <- composition
      attr(result, "region_entropy") <- region_entropy
      attr(result, "base") <- base
      return(result)
    } else {
      warning("patchwork package not available. Returning separate plots.")
      combine_plots <- FALSE
    }
  }
  
  if (!combine_plots) {
    result <- list(
      main_plot = main_plot, 
      entropy_plot = entropy_plot,
      zoom_plot = zoom_plot,
      composition_plot = composition_plot,
      composition = composition,
      region_entropy = region_entropy,
      seurat_version = as.character(seurat_version),
      zoom_coordinates = zoom_coords,
      base = base
    )
    return(result)
  }
}
