#' Point-and-click front end for the MANDALA methods
#'
#' Opens a local Shiny app over a Seurat object already in your session. All
#' five methods are available, the grouping column can be switched without
#' re-running anything by hand, and figures are saved to a folder you pick.
#'
#' Runs locally, so there is no upload step and no size limit beyond your own
#' memory — the object is passed in directly rather than serialised.
#'
#' Each panel of a figure can be ticked on or off, and panels can be dragged
#' into a new order; Save writes what is shown. For MagnicMAP, clicking the
#' overview or the entropy landscape moves the magnified region, and dragging
#' a box on either magnifies that area.
#'
#' Closing the browser tab, or clicking Close MANDALA at the top right, asks
#' for confirmation first. Once confirmed, the session ends and the R console
#' is handed back, with no need to press Esc. The tab-closing dialog is the
#' browser's own, and its wording cannot be changed by the page.
#'
#' @section SingleCellExperiment:
#' The app and every method also take a SingleCellExperiment, a
#' SpatialExperiment included. It is read as a Seurat object holding what
#' MANDALA uses:
#' \itemize{
#'   \item its main experiment becomes the default assay, named after its
#'     \code{mainExpName} ("SCT", for example) or "RNA" when that is not set,
#'     with \code{counts} and \code{logcounts} as the layers "counts" and
#'     "data" (with neither, named otherwise or not at all, its first assay
#'     becomes "data"); each alternative experiment, such as antibody tags,
#'     becomes an assay of the same name;
#'   \item all of \code{colData} becomes \code{meta.data}, each column under
#'     its own name: a nested table or a matrix is flattened into one column
#'     each ("outer.inner"; "name.1", "name.2" for a matrix without column
#'     names), and an Rle, a Factor or a list of single values becomes a plain
#'     column. Only what has no single value per cell (a list of vectors, say)
#'     is left out, and the message names it. Any metadata column can be
#'     passed to the methods as the grouping: \code{label} (\code{label_col}
#'     in \code{HexMAP()}, \code{group.by} in \code{MagnicMAP()}). The
#'     app's Column menu offers the grouping-like columns, those with few
#'     enough levels;
#'   \item cell identities, which \code{MagnicMAP()} groups by when
#'     \code{group.by} is not given, are the \code{colData} column "ident"
#'     when there is one (\code{Seurat::as.SingleCellExperiment()} writes it).
#'     Otherwise all cells form one group, "all cells", so give
#'     \code{group.by};
#'   \item each \code{reducedDim} becomes a reduction named in lower case
#'     without AnnData's "X_" prefix: "UMAP" and "X_umap" both become
#'     "umap". Reductions kept inside an alternative experiment, where
#'     \code{Seurat::as.SingleCellExperiment()} puts those computed on that
#'     assay, are read too;
#'   \item a SpatialExperiment's spatial coordinates are what
#'     \code{SpatialMAP3D()} draws.
#' }
#' Names are adjusted to Seurat's rules: "_" and "|" in feature names become
#' "-", assay names keep only letters and digits, and clashing names are
#' numbered. The message printed when an object is read lists every change.
#'
#' This needs the SingleCellExperiment package (and SpatialExperiment for
#' spatial data), which any such object already requires.
#'
#' @param object A Seurat object or a SingleCellExperiment.
#' @param launch.browser Open in the system browser rather than the IDE's
#'   viewer pane. TRUE by default: the interactive viewers want the room, and
#'   closing the browser tab ends the session and hands the console back. In
#'   Positron, TRUE opens the system browser directly, since Positron would
#'   otherwise show the app in its Viewer pane, which stays open. FALSE opens
#'   nothing; pass \code{shiny::paneViewer()} to use the IDE's pane instead,
#'   and end the session there with the Close MANDALA button.
#' @param ... Passed to \code{shiny::runApp()}.
#'
#' @return Invisibly, the last figure rendered: a list of ggplot objects, or
#'   the path to an interactive viewer's HTML file. NULL if nothing was
#'   rendered.
#' @export
MANDALA <- function(object, launch.browser = TRUE, ...) {

  for (p in c("shiny", "Seurat")) if (!requireNamespace(p, quietly = TRUE))
    stop("MANDALA() requires the ", p, " package", call. = FALSE)
  object <- sce_to_seurat(object)     # a SingleCellExperiment is read as Seurat
  if (!inherits(object, "Seurat"))
    stop("object must be a Seurat object or a SingleCellExperiment", call. = FALSE)

  METHODS <- c("BubbleMAP", "BubbleMAP3D", "SpatialMAP3D",
               "HexMAP", "MagnicMAP")
  LIVE    <- c("BubbleMAP3D", "SpatialMAP3D")

  md          <- object@meta.data
  reductions  <- names(object@reductions)
  # UMAP first when there is one, so the selectors open on it and not on PCA
  reductions  <- reductions[order(!grepl("umap", reductions, ignore.case = TRUE))]
  images      <- names(object@images)
  assays      <- names(object@assays)
  n_cells     <- ncol(object)
  # every method but SpatialMAP3D draws a reduction
  if (!length(reductions)) {
    if (!length(images) && !length(object@misc$spatial_coords))
      stop("MANDALA() needs an object with a reduction (a UMAP, for example) ",
           "or spatial coordinates", call. = FALSE)
    METHODS <- "SpatialMAP3D"
  }

  # Grouping candidates. Cluster assignments are routinely stored as integers
  # — kmeans()$cluster and most leiden wrappers return them that way — so a
  # type check alone would hide them. Any column with few enough distinct
  # values is offered instead, which is what the level cap is for.
  n_uniq   <- vapply(md, function(x) length(unique(x)), integer(1))
  is_cat   <- vapply(md, function(x)
    is.factor(x) || is.character(x) || is.logical(x), logical(1))
  is_disc  <- vapply(md, function(x)
    is.numeric(x) && all(x == round(x), na.rm = TRUE), logical(1))
  # QC counts are whole numbers with few enough distinct values to look like a
  # grouping, but nobody wants to color by nFeature_RNA. Exclude them.
  is_qc    <- grepl("^nCount_|^nFeature_|^percent\\.|_prob$|score$|Score$",
                    names(md))
  cat_cols <- names(md)[(is_cat | is_disc) & !is_qc]
  n_lev    <- n_uniq[cat_cols]

  # An annotation column is almost always what you want first.
  default_label <- {
    pat <- c("^cell_?type$", "cell_?type", "^ident", "annotation",
             "seurat_clusters", "cluster", "compartment", "identity",
             "^labels?$")
    hit <- NULL
    for (p in pat) {
      h <- grep(p, cat_cols, ignore.case = TRUE, value = TRUE)
      if (length(h)) { hit <- h[1]; break }
    }
    if (is.null(hit)) {
      chr <- cat_cols[is_cat[cat_cols] & n_lev > 1 & n_lev <= 50]
      hit <- if (length(chr)) chr[1] else cat_cols[1]
    }
    hit
  }
  num_cols <- names(md)[vapply(md, is.numeric, logical(1))]

  # Hand a function only arguments it can actually receive. Most are declared
  # formals, but SpatialMAP3D() takes several through `...` and forwards them,
  # so its allowed set is its own formals plus those of the function it calls.
  # Filtering on declared formals alone silently drops those — which is how
  # min_class stopped reaching the grouping step.
  FORWARDS <- list(SpatialMAP3D = "BubbleMAP3D")

  # The five methods name the same ideas differently — seurat_obj vs object,
  # label_col vs label vs group.by, gene_name vs gene. Rather than hard-code a
  # table per function, each canonical name carries a list of candidates and
  # the first one the function actually declares is used.
  # Order matters: the specific names come first. MagnicMAP declares both
  # `group.by` (the column) and `label` (a logical, whether to draw text), so
  # matching the generic name first would push a column name into a flag.
  SYNONYMS <- list(
    label_size = c("label_size", "label.size"),
    label   = c("label_col", "group.by", "group_by", "labels", "label"),
    gene    = c("gene_name", "features", "feature", "gene"),
    palette = c("palette", "custom_colors", "custom_colours", "cols"),
    layer   = c("layer", "slot"),
    metric  = c("metric", "metric_col")
  )
  rename_args <- function(fn, args) {
    fm <- names(formals(fn))
    for (canon in names(SYNONYMS)) {
      if (is.null(args[[canon]])) next
      hit <- intersect(SYNONYMS[[canon]], fm)
      if (!length(hit)) next
      if (hit[1] != canon) { args[[hit[1]]] <- args[[canon]]; args[[canon]] <- NULL }
    }
    args
  }
  allowed_args <- function(fname) {
    fn <- get(fname, envir = asNamespace("MANDALA"))
    a <- names(formals(fn))
    if ("..." %in% a && !is.null(FORWARDS[[fname]]))
      a <- union(a, names(formals(get(FORWARDS[[fname]],
                                      envir = asNamespace("MANDALA")))))
    setdiff(a, "...")
  }
  # a single gene for the functions that take one, a vector for those that do not
  one_gene <- function(fname)
    !"metric" %in% names(formals(get(fname, envir = asNamespace("MANDALA"))))
  call_method <- function(fname, args) {
    fn <- get(fname, envir = asNamespace("MANDALA"))
    args <- rename_args(fn, args)
    # the object goes in under whatever the first formal is called
    obj <- args$object; args$object <- NULL
    args <- args[intersect(names(args), allowed_args(fname))]
    args[[names(formals(fn))[1]]] <- obj
    # BubbleMAP() also prints its plot. Send that to a null device so no
    # window opens outside the app; the app draws the figure itself.
    dev <- grDevices::dev.cur()
    grDevices::pdf(NULL)
    on.exit({
      grDevices::dev.off()
      if (dev > 1) grDevices::dev.set(dev)
    }, add = TRUE)
    # that device cannot draw some characters (the \u2265 in a gene key) and
    # warns once per glyph; the figure the app shows and saves is unaffected
    withCallingHandlers(do.call(fn, args), warning = function(w)
      if (grepl("conversion failure", conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning"))
  }

  # a native folder dialog, tried in the order most likely to work from a
  # running Shiny process
  choose_dir <- function() {
    d <- NULL
    if (requireNamespace("tcltk", quietly = TRUE))
      d <- tryCatch(tcltk::tk_choose.dir(caption = "Choose an output folder"),
                    error = function(e) NULL)
    if ((is.null(d) || is.na(d)) &&
        requireNamespace("rstudioapi", quietly = TRUE) &&
        rstudioapi::isAvailable())
      d <- tryCatch(rstudioapi::selectDirectory("Choose an output folder"),
                    error = function(e) NULL)
    if (is.null(d) || (length(d) == 1 && is.na(d))) NULL else d
  }

  # the object never changes within a session, so the key is just the settings
  digest_args <- function(a) {
    a$object <- NULL
    paste(vapply(a[order(names(a))],
                 function(x) paste(paste0(names(x), as.character(x)),
                                   collapse = "|"),
                 character(1)), collapse = ";")
  }

  # A light scatter of the embedding, used as the pick target for MagnicMAP.
  # Downsampled: this is for aiming, not for reading.
  picker_data <- function(red, lab, n = 25000) {
    em <- object@reductions[[red]]@cell.embeddings[, 1:2, drop = FALSE]
    i  <- if (nrow(em) > n) sample(nrow(em), n) else seq_len(nrow(em))
    data.frame(x = em[i, 1], y = em[i, 2],
               g = as.character(md[[lab]])[i], stringsAsFactors = FALSE)
  }

  # MagnicMAP's panels, labelled as their titles read. The magnified region
  # can be picked on the two that show the whole embedding.
  PANEL_LABELS <- c(main_plot = "Overview", entropy_plot = "Entropy landscape",
                    zoom_plot = "Magnified view",
                    composition_plot = "Cells in magnified region")
  PICK_PANELS  <- c("main_plot", "entropy_plot")
  picks_region <- function(r, i)
    !is.null(r) && identical(r$method, "MagnicMAP") &&
      isTRUE(names(r$value)[i] %in% PICK_PANELS)

  # Seurat's DimPlot() wraps even a single plot in patchwork. Shiny turns
  # clicks and boxes into data coordinates only on a plain ggplot, and the
  # text controls reach only a plain ggplot's layers, so a patchwork holding
  # one plot is unwrapped with patchwork's own indexing. It draws as before.
  unwrap <- function(p)
    if (inherits(p, "patchwork") && length(p) == 1) p[[1]] else p

  # The levels that survive min_class, in the order BubbleMAP() builds its
  # own ramp over — row order of first appearance, "Other" last. Matching that
  # here means the app's palette is the one BubbleMAP would have chosen.
  level_set <- function(lab, min_class) {
    v  <- as.character(md[[lab]])
    tb <- table(v)
    keep <- setdiff(names(tb)[tb >= min_class], "Unknown")
    k <- ifelse(v %in% keep, v, "Other")
    lv <- unique(k)
    c(setdiff(lv, "Other"), intersect("Other", lv))
  }
  default_palette <- function(lv) {
    base <- if (requireNamespace("ggsci", quietly = TRUE))
      ggsci::pal_d3("category20")(20) else scales::hue_pal()(20)
    p <- stats::setNames(grDevices::colorRampPalette(base)(length(lv)), lv)
    if ("Other" %in% lv) p[["Other"]] <- "#D8DCE0"
    p
  }

  serve_dir <- tempfile("scdataviz_")
  dir.create(serve_dir)
  shiny::addResourcePath("scdvout", serve_dir)

  # Closing the browser tab ends the Shiny session but not runApp(), which
  # would keep the console busy until Esc. end_session() stops the app. It
  # runs once the user has confirmed, either through the Close MANDALA button
  # or by accepting the browser's own leave-page dialog.
  n_open   <- 0L
  last_fig <- NULL
  done     <- FALSE
  end_session <- function() {
    if (done) return(invisible(NULL))
    done <<- TRUE
    shiny::stopApp()
  }

  # In the page: the browser asks before the tab closes or reloads, and once
  # the user confirms, the page tells R to stop. The Close MANDALA button
  # marks the session as ended, so closing the tab afterwards asks nothing.
  close_js <- "
    var mandala = { quitUrl: null, ended: false };
    Shiny.addCustomMessageHandler('mandala-quit-url', function(u) {
      mandala.quitUrl = u;
    });
    window.addEventListener('beforeunload', function(e) {
      if (mandala.ended) return;
      e.preventDefault();
      e.returnValue = '';
    });
    window.addEventListener('pagehide', function() {
      if (!mandala.ended && mandala.quitUrl && navigator.sendBeacon)
        navigator.sendBeacon(mandala.quitUrl);
    });
    function mandalaEnded() {
      mandala.ended = true;
      var d = document.createElement('div');
      d.id = 'mandala-ended';
      d.innerHTML = '<div>MANDALA session ended.<br>The R console is ready. ' +
                    'You can close this tab.</div>';
      document.body.appendChild(d);
    }"

  # A colour picked in an interactive viewer's legend. The viewer sits in an
  # iframe of this page and posts the colour here; R gets it as
  # input$viewer_colour, so the colour list in the side panel follows.
  colour_js <- "
    window.addEventListener('message', function(e) {
      var m = e.data;
      if (e.origin !== window.location.origin || !m ||
          m.type !== 'mandala-colour') return;
      Shiny.setInputValue('viewer_colour',
                          { cl: String(m.cl), col: String(m.col) },
                          { priority: 'event' });
    });"

  # The interactive viewers set their own text size (Text size, in the
  # viewer), so the side panel's Text settings are greyed out while one of
  # them is the chosen method.
  text_js <- sprintf("
    function mandalaTextLock(m) {
      var viewer = %s.indexOf(m) > -1;
      $('#textblk').toggleClass('mandala-off', viewer)
        .find('input').prop('disabled', viewer);
    }
    $(document).on('shiny:inputchanged', function(e) {
      if (e.name === 'method') mandalaTextLock(e.value);
    });
    $(document).on('shiny:connected', function() {
      mandalaTextLock($('#method').val());
    });", jsonlite::toJSON(LIVE))

  # A new figure on screen: a static method's image or a viewer's page has
  # loaded. R prints how long that took from the request (see shown_t).
  shown_js <- "
    document.addEventListener('load', function(e) {
      var t = e.target;
      if ((t.tagName === 'IMG' && t.closest('.shiny-plot-output')) ||
          t.tagName === 'IFRAME')
        Shiny.setInputValue('mandala_shown', Date.now(), { priority: 'event' });
    }, true);"

  # MagnicMAP's Zoom slider, live. R draws the figure, so it is redrawn once
  # the slider is let go. While it moves, the page shows the region it would
  # magnify: a box on the overview, the entropy landscape and the picker, and
  # a quick drawing of the cells inside it over the magnified view, whose cell
  # counts are dimmed until redrawn. Each preview goes when R's figure for it
  # arrives. R sends which panel is which, the embedding's extent and, once per
  # grouping and palette, every cell's position and colour (send_live()).
  live_js <- "
    (function() {
      var fig = null, pick = null, cells = null, maps = {}, next = null;
      function bytes(s) {
        var b = atob(s), a = new Uint8Array(b.length);
        for (var i = 0; i < b.length; i++) a[i] = b.charCodeAt(i);
        return a.buffer;
      }
      function rgb(h) {
        h = String(h).replace('#', '');
        return [parseInt(h.substr(0, 2), 16), parseInt(h.substr(2, 2), 16),
                parseInt(h.substr(4, 2), 16)];
      }
      function clear(id) {
        var s = id ? $('#' + id) : $('.mandala-grid');
        s.find('.mandala-live-box, .mandala-live-canvas').hide();
        (id ? s : s.find('.mandala-stale')).removeClass('mandala-stale');
      }
      Shiny.addCustomMessageHandler('mandala-live', function(m) {
        if (m.cells) cells = {
          x: new Float32Array(bytes(m.cells.x)),
          y: new Float32Array(bytes(m.cells.y)),
          g: new Uint16Array(bytes(m.cells.g)),
          col: m.cells.col.map(rgb), raster: m.cells.raster, dot: m.cells.dot };
        if (!m.on || m.same) clear();
        fig = m.on ? m : null;
      });
      Shiny.addCustomMessageHandler('mandala-live-range', function(m) {
        pick = m; setTimeout(drawPick, 0);
      });
      // data -> CSS pixels on a plot, from the coordinate map Shiny sends
      // with each image
      function mapper(id) {
        var cm = maps[id], el = document.getElementById(id),
            img = el && el.querySelector('img');
        if (!cm || !img || !img.clientWidth || !cm.panels || !cm.panels.length)
          return null;
        var d = cm.panels[0].domain, r = cm.panels[0].range,
            sx = img.clientWidth / (cm.dims.width || img.clientWidth),
            sy = img.clientHeight / (cm.dims.height || img.clientHeight),
            ox = img.offsetLeft, oy = img.offsetTop;
        return {
          x: function(v) { return ox + (r.left + (v - d.left) /
                 (d.right - d.left) * (r.right - r.left)) * sx; },
          y: function(v) { return oy + (r.top + (d.top - v) /
                 (d.top - d.bottom) * (r.bottom - r.top)) * sy; },
          left: ox + r.left * sx, right: ox + r.right * sx,
          top: oy + r.top * sy, bottom: oy + r.bottom * sy };
      }
      function layer(id, cls, tag) {
        var el = document.getElementById(id);
        if (!el) return null;
        var o = el.querySelector('.' + cls);
        if (!o) {
          o = document.createElement(tag); o.className = cls; el.appendChild(o);
        }
        return o;
      }
      // the region the slider's zoom gives around the centre, as MagnicMAP
      // works it out: the embedding's extent divided by the zoom
      function region(e) {
        var z = parseFloat($('#zoom_factor').val()),
            cx = parseFloat($('#poi_x').val()), cy = parseFloat($('#poi_y').val());
        if (!e || !(z > 0) || !isFinite(cx) || !isFinite(cy)) return null;
        var w = (e.xr[1] - e.xr[0]) / z / 2, h = (e.yr[1] - e.yr[0]) / z / 2;
        return { x0: cx - w, x1: cx + w, y0: cy - h, y1: cy + h, z: z,
                 cx: cx, cy: cy };
      }
      function box(id, q) {
        var m = mapper(id), o = layer(id, 'mandala-live-box', 'div');
        if (!m || !o) return;
        var l = Math.max(m.x(q.x0), m.left), r = Math.min(m.x(q.x1), m.right),
            t = Math.max(m.y(q.y1), m.top), b = Math.min(m.y(q.y0), m.bottom);
        if (r <= l || b <= t) { o.style.display = 'none'; return; }
        o.style.left = l + 'px'; o.style.top = t + 'px';
        o.style.width = (r - l) + 'px'; o.style.height = (b - t) + 'px';
        o.style.display = 'block';
      }
      // every cell inside the region on a w x h image, as an s x s dot in its
      // group's colour, in the figure's order so later cells lie on top
      function paint(w, h, q, s) {
        var im = new ImageData(w, h), px = im.data,
            kx = w / (q.x1 - q.x0), ky = h / (q.y1 - q.y0),
            X = cells.x, Y = cells.y, G = cells.g, C = cells.col;
        px.fill(255);
        function put(a, b, c) {
          if (a < 0 || b < 0 || a >= w || b >= h) return;
          var o = (b * w + a) * 4;
          px[o] = c[0]; px[o + 1] = c[1]; px[o + 2] = c[2];
        }
        for (var j = 0; j < X.length; j++) {
          var g = G[j];
          if (!g) continue;
          var a = (X[j] - q.x0) * kx, b = (q.y1 - Y[j]) * ky, c = C[g - 1];
          if (a < -s || b < -s || a >= w + s || b >= h + s) continue;
          a = Math.floor(a - (s - 1) / 2); b = Math.floor(b - (s - 1) / 2);
          for (var yy = b; yy < b + s; yy++)
            for (var xx = a; xx < a + s; xx++) put(xx, yy, c);
        }
        return im;
      }
      // the magnified view, drawn as R will draw it
      function magnify(id, q) {
        var m = mapper(id), cv = layer(id, 'mandala-live-canvas', 'canvas');
        if (!m || !cv || !cells) return;
        var dpr = window.devicePixelRatio || 1,
            cw = m.right - m.left, ch = m.bottom - m.top,
            W = Math.max(1, Math.round(cw * dpr)),
            H = Math.max(1, Math.round(ch * dpr));
        cv.style.left = m.left + 'px'; cv.style.top = m.top + 'px';
        cv.style.width = cw + 'px'; cv.style.height = ch + 'px';
        cv.style.display = 'block';
        if (cv.width !== W) cv.width = W;
        if (cv.height !== H) cv.height = H;
        var ctx = cv.getContext('2d');
        if (cells.raster) {
          // Seurat draws over 100,000 cells as one pixel each on a 512 x 512
          // raster, stretched over the panel without smoothing
          var off = cv.off || (cv.off = document.createElement('canvas'));
          off.width = 512; off.height = 512;
          off.getContext('2d').putImageData(paint(512, 512, q, 1), 0, 0);
          ctx.imageSmoothingEnabled = false;
          ctx.drawImage(off, 0, 0, W, H);
        } else {
          ctx.putImageData(paint(W, H, q,
                                 Math.max(1, Math.round(cells.dot * dpr))), 0, 0);
        }
        ctx.strokeStyle = '#000'; ctx.lineWidth = dpr;
        ctx.strokeRect(dpr / 2, dpr / 2, W - dpr, H - dpr);
        var mx = (q.cx - q.x0) / (q.x1 - q.x0) * W,
            my = (q.y1 - q.cy) / (q.y1 - q.y0) * H, k = 5 * dpr;
        ctx.beginPath();                       // the centre's marker
        ctx.moveTo(mx - k, my); ctx.lineTo(mx + k, my);
        ctx.moveTo(mx, my - k); ctx.lineTo(mx, my + k);
        ctx.stroke();
        var t = q.z + 'x';
        ctx.font = 'bold ' + Math.round(13 * dpr) + 'px system-ui, sans-serif';
        ctx.fillStyle = 'rgba(255,255,255,0.85)';
        ctx.fillRect(4 * dpr, 4 * dpr, ctx.measureText(t).width + 10 * dpr,
                     19 * dpr);
        ctx.fillStyle = '#D9480F'; ctx.fillText(t, 9 * dpr, 18 * dpr);
      }
      function drawPick() {
        var q = region(pick);
        if (q) box('picker', q);
      }
      function preview() {
        next = null;
        drawPick();
        if (!fig || fig.reduction !== $('#reduction').val()) return;
        var q = region(fig), P = fig.panels, r0 = fig.region;
        if (!q) return;
        // back on the figure's own region: the figure itself is the view
        if (r0 && Math.abs(q.cx - r0[0]) < 1e-9 && Math.abs(q.cy - r0[1]) < 1e-9 &&
            Math.abs(q.z - r0[2]) < 1e-9) { clear(); return; }
        if (P.main_plot) box(P.main_plot, q);
        if (P.entropy_plot) box(P.entropy_plot, q);
        if (P.zoom_plot) magnify(P.zoom_plot, q);
        if (P.composition_plot) $('#' + P.composition_plot).addClass('mandala-stale');
      }
      // the slider reports every step of a drag as an input event
      $(document).on('input', '#zoom_factor', function() {
        if (next === null) next = requestAnimationFrame(preview);
      });
      $(document).on('shiny:value', function(e) {
        if (e.value && e.value.coordmap) maps[e.name] = e.value.coordmap;
        if (e.name === 'picker') setTimeout(drawPick, 0);
        else if (/^gg[1-4]$/.test(e.name)) clear(e.name);
      });
    })();"

  # Drag a panel by its handle onto another panel to swap the two. The new
  # order goes back to R, so Save writes the figure as it is shown.
  panel_js <- "
    (function() {
      var dragged = null;
      function panelOf(el) {
        return el && el.closest ? el.closest('.mandala-panel') : null;
      }
      document.addEventListener('dragstart', function(e) {
        if (!e.target.closest || !e.target.closest('.mandala-grip')) return;
        dragged = panelOf(e.target);
        e.dataTransfer.effectAllowed = 'move';
        e.dataTransfer.setData('text/plain', 'panel');
        dragged.classList.add('mandala-dragging');
      });
      document.addEventListener('dragover', function(e) {
        if (!dragged) return;
        var t = panelOf(e.target);
        document.querySelectorAll('.mandala-over').forEach(function(p) {
          if (p !== t) p.classList.remove('mandala-over');
        });
        if (t && t !== dragged) {
          e.preventDefault();
          t.classList.add('mandala-over');
        }
      });
      document.addEventListener('drop', function(e) {
        var t = panelOf(e.target);
        if (!dragged || !t || t === dragged) return;
        e.preventDefault();
        var mark = document.createElement('div');
        t.parentNode.insertBefore(mark, t);
        dragged.parentNode.insertBefore(t, dragged);
        mark.parentNode.insertBefore(dragged, mark);
        mark.parentNode.removeChild(mark);
        var order = [];
        t.parentNode.querySelectorAll('.mandala-panel').forEach(function(p) {
          order.push(parseInt(p.getAttribute('data-idx'), 10));
        });
        Shiny.setInputValue('panel_order', order);
      });
      document.addEventListener('dragend', function() {
        if (dragged) dragged.classList.remove('mandala-dragging');
        document.querySelectorAll('.mandala-over').forEach(function(p) {
          p.classList.remove('mandala-over');
        });
        dragged = null;
      });
      // a newly rendered figure starts in its natural order
      $(document).on('shiny:value', function(e) {
        if (e.name === 'out') Shiny.setInputValue('panel_order', null);
      });
      // Unticked panels are hidden and give up their room. A panel left on
      // its own is drawn full height, and Shiny redraws it at the new size.
      function fit() {
        var grid = document.querySelector('.mandala-grid');
        if (!grid) return;
        var all = grid.querySelectorAll('.mandala-panel'), shown = 0;
        all.forEach(function(p) { if (p.style.display !== 'none') shown++; });
        var solo = all.length > 1 && shown === 1;
        if (grid.classList.contains('mandala-solo') !== solo) {
          grid.classList.toggle('mandala-solo', solo);
          $(window).trigger('resize');
        }
      }
      $(document).on('shown hidden', '.mandala-panel', fit);
      // Shiny reports a click as soon as the button goes down, before anyone
      // can tell whether a box is being drawn. Where a click and a box do
      // different things, the release decides: no movement means a click.
      var down = null;
      $(document).on('mousedown', '.mandala-tap', function(e) {
        down = e.which === 1 ? { id: this.id, x: e.pageX, y: e.pageY } : null;
      });
      $(document).on('mouseup', function(e) {
        if (down && Math.abs(e.pageX - down.x) < 4 &&
            Math.abs(e.pageY - down.y) < 4)
          Shiny.setInputValue('mandala_tap', { id: down.id, at: Date.now() });
        down = null;
      });
    })();"

  ui <- shiny::fluidPage(
    shiny::tags$style(shiny::HTML("
      body { font-family: system-ui, sans-serif; }
      .container-fluid { max-width: none; padding: 0 16px; }
      /* the controls are a reference column, not the subject: keep them
         narrow so the figure gets the room */
      .well { padding: 10px; }
      .blk { border:1px solid #E2E7EB; border-radius:4px; padding:10px 12px;
             margin-bottom:12px; background:#FBFBFC; }
      .blk h5 { margin:0 0 8px; font-size:12px; font-weight:600; }
      .note { font-size:11.5px; color:#5A6670; margin-top:6px; }
      .mandala-off { opacity:0.5; }   /* settings that do not apply (text_js) */
      .shiny-input-container { margin-bottom:8px; }
      #mandala-ended { position:fixed; inset:0; z-index:100000;
                       display:flex; align-items:center; justify-content:center;
                       background:rgba(251,251,252,0.97); color:#0E1A24;
                       font-size:18px; line-height:1.6; text-align:center; }
      .mandala-grip { display:inline-block; cursor:grab; user-select:none;
                      font-size:11px; color:#5A6670; padding:1px 7px;
                      margin:4px 0 2px; border:1px solid #E2E7EB;
                      border-radius:3px; background:#FBFBFC; }
      .mandala-grip:active { cursor:grabbing; }
      .mandala-dragging { opacity:0.45; }
      .mandala-over { outline:2px dashed #8A939B; outline-offset:-4px; }
      /* two panels to a row; one left alone on a row widens to fill it */
      .mandala-grid { display:flex; flex-wrap:wrap; margin:0 -8px; }
      .mandala-grid > .mandala-panel { flex:1 1 50%; min-width:0;
                                       padding:0 8px; box-sizing:border-box; }
      .mandala-solo .shiny-plot-output { height:88vh !important; }
      .bwlist { max-height:220px; overflow-y:auto; margin-top:2px; }
      .bwrow { display:flex; align-items:center; justify-content:space-between;
               gap:8px; margin:2px 0; font-size:11.5px; }
      .bwrow .form-group { margin:0; }
      .bwrow input { height:26px; padding:2px 6px; }
      /* The controls scroll on their own, beside the figure. Otherwise, on a
         laptop screen, reaching Render scrolls the figure out of sight and it
         seems nothing was drawn. Render stays in reach at their foot. */
      @media (min-width: 768px) {
        .mandala-side { position:sticky; top:8px; overflow-y:auto;
                        max-height:calc(100vh - 100px); }
      }
      #go { position:sticky; bottom:0; z-index:3;
            box-shadow:0 10px 0 10px #F5F5F5; }
      /* MagnicMAP's Zoom slider, while it moves (see live_js) */
      .shiny-plot-output { position:relative; }
      .mandala-live-box { position:absolute; display:none; pointer-events:none;
                          border:2px dashed #D9480F;
                          background:rgba(217,72,15,0.06); }
      .mandala-live-canvas { position:absolute; display:none; pointer-events:none; }
      .mandala-stale img { opacity:0.35; }
    ")),
    shiny::tags$script(shiny::HTML(close_js)),
    shiny::tags$script(shiny::HTML(colour_js)),
    shiny::tags$script(shiny::HTML(panel_js)),
    shiny::tags$script(shiny::HTML(live_js)),
    shiny::tags$script(shiny::HTML(text_js)),
    shiny::tags$script(shiny::HTML(shown_js)),
    shiny::titlePanel("MANDALA"),
    shiny::div(style = "position:absolute; top:22px; right:16px;",
               shiny::actionButton("quit", "Close MANDALA", class = "btn-sm")),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        width = 3, class = "mandala-side",
        shiny::div(class = "blk",
          shiny::h5("Object"),
          shiny::div(class = "note",
                     paste0(format(n_cells, big.mark = ","), " cells \u00b7 ",
                            length(assays), " assay(s) \u00b7 ",
                            length(reductions), " reduction(s)",
                            if (length(images))
                              paste0(" \u00b7 ", length(images), " image(s)")
                            else "")),
          shiny::fluidRow(
            shiny::column(6, shiny::selectInput("assay", "Assay", assays,
                            selected = Seurat::DefaultAssay(object))),
            shiny::column(6, shiny::uiOutput("layerui"))
          )
        ),

        # grouping, level cap and min_class sit together: they interact, and
        # the consequence of the combination is reported below them
        shiny::div(class = "blk",
          shiny::h5("Grouping"),
          shiny::fluidRow(
            shiny::column(12, shiny::numericInput("maxlev", "Max levels",
                                                 50, min = 2, step = 1)),
            shiny::column(12, shiny::numericInput("minclass", "Min cells/class",
                                                 1, min = 1, step = 1))
          ),
          shiny::uiOutput("labelui"),
          shiny::div(class = "note", shiny::textOutput("groupnote"))
        ),

        shiny::div(class = "blk",
          shiny::h5("Method"),
          shiny::selectInput("method", NULL, METHODS),
          if (!length(reductions))
            shiny::div(class = "note", "This object has no reduction (UMAP),
                        so only SpatialMAP3D is offered."),
          shiny::uiOutput("methodui")
        ),

        shiny::div(class = "blk",
          shiny::h5("Bubbles"),
          shiny::fluidRow(
            shiny::column(6, shiny::numericInput("radius", "Radius",
                                                 0.42, min = 0.05, step = 0.01)),
            shiny::column(6, shiny::numericInput("mingroup", "Min cells/bubble",
                                                 8, min = 3, step = 1))
          ),
          shiny::numericInput("target", "Cap cells (blank = all)", NA,
                              min = 5000, step = 5000),
          shiny::div(class = "note",
            "Blank uses every cell. A cap takes a stratified downsample before
             grouping: the bubble layout is a spatial summary, so a cap well
             above the bubble count changes the figure very little and cuts
             the wait a long way on large objects.")
        ),

        shiny::div(class = "blk",
          shiny::h5("Contours"),
          shiny::checkboxInput("bw_sync", "Sync all cell types", TRUE),
          shiny::conditionalPanel("input.bw_sync",
            shiny::sliderInput("bw_all", "Smoothing", min = 0.25, max = 4,
                               value = 1, step = 0.05)),
          shiny::conditionalPanel("!input.bw_sync", shiny::uiOutput("bwui")),
          shiny::div(class = "note",
            "Smoothing of the shaded contours, as a multiple of the default
             (1). Synced, one value sets every cell type; unsynced, each type
             has its own. Applies at the next Render.")
        ),

        shiny::div(class = "blk",
          shiny::h5("Colours"),
          shiny::div(class = "note",
                     "One palette, used by every method. Click a swatch to
                      change a type's colour."),
          shiny::uiOutput("colourui"),
          shiny::actionButton("palreset", "Reset colours", width = "100%",
                              style = "margin-top:6px;")
        ),

        shiny::div(class = "blk", id = "textblk",
          shiny::h5("Text"),
          shiny::fluidRow(
            shiny::column(6, shiny::numericInput("labelpt", "Labels (pt)", 9,
                                                 min = 4, max = 36, step = 0.5)),
            shiny::column(6, shiny::numericInput("textpt", "Legend, axes (pt)",
                                                 9, min = 4, max = 36,
                                                 step = 0.5))),
          shiny::checkboxInput("textbold", "Bold", FALSE),
          shiny::div(class = "note",
                     "Sizes on the saved page; titles are drawn larger. Live
                      \u2014 no re-render needed. Applies to the static
                      methods; the interactive viewers set theirs with Text
                      size, in the viewer.")
        ),

        shiny::actionButton("go", "Render", class = "btn-primary",
                            width = "100%"),

        shiny::div(class = "blk", style = "margin-top:12px",
          shiny::h5("Save"),
          shiny::actionButton("pickdir", "Choose folder\u2026", width = "100%"),
          shiny::div(class = "note", shiny::textOutput("dirnote")),
          shiny::fluidRow(
            shiny::column(6, shiny::numericInput("w", "Width (in)", 8, step = 1)),
            shiny::column(6, shiny::numericInput("h", "Height (in)", 6, step = 1))
          ),
          shiny::fluidRow(
            shiny::column(6, shiny::selectInput("fmt", "Format",
                            c("PDF (vector)" = "pdf", "PNG" = "png",
                              "Both" = "both"))),
            shiny::column(6, shiny::numericInput("dpi", "PNG dpi", 300,
                                                 min = 72, step = 1))
          ),
          shiny::actionButton("save", "Save figure", width = "100%"),
          shiny::div(class = "note",
                     "Interactive viewers save as HTML here; use their own
                      PDF and PNG buttons for the figure at the current angle.")
        )
      ),

      shiny::mainPanel(
        width = 9,
        shiny::uiOutput("out")
      )
    )
  )

  server <- function(input, output, session) {

    pal    <- shiny::reactiveVal(NULL)       # one palette, shared by every method
    shown_pal <- shown_key <- shown_args <- NULL   # the figure on screen
    zoom   <- shiny::reactiveValues()        # display zoom, per panel
    cache  <- new.env(parent = emptyenv())   # keyed on the full argument set
    # Layers differ per assay, and an object may carry only counts — the
    # default of "data" then reads an empty layer and fails on every gene.
    output$layerui <- shiny::renderUI({
      shiny::req(input$assay)
      ly <- tryCatch(SeuratObject::Layers(object[[input$assay]]),
                     error = function(e) c("counts", "data"))
      ly <- ly[!grepl("^scale", ly)]
      shiny::selectInput("layer", "Layer", ly,
                         selected = if ("data" %in% ly) "data" else ly[1])
    })

    saved  <- shiny::reactiveVal(NULL)   # chosen output folder
    result <- shiny::reactiveVal(NULL)   # last figure: list(kind, value, name)

    # ---- grouping column choices, filtered by the level cap ---------------
    labchoices <- shiny::reactive({
      ok <- cat_cols[n_lev[cat_cols] <= (input$maxlev %||% 50)]
      if (!length(ok)) return(character(0))
      stats::setNames(ok, paste0(ok, "  (", n_lev[ok], ")"))
    })

    output$labelui <- shiny::renderUI({
      ch <- labchoices()
      if (!length(ch))
        return(shiny::div(class = "note",
                          "No column has few enough levels. Raise Max levels."))
      sel <- if (!is.null(input$label) && input$label %in% ch) input$label
             else if (default_label %in% ch) default_label else ch[1]
      shiny::selectInput("label", "Column", ch, selected = sel)
    })

    # A new grouping column means new levels, so the palette is rebuilt. Colors
    # already chosen for a level of the same name are carried over, so switching
    # away and back does not lose your edits.
    shiny::observe({
      shiny::req(input$label, input$minclass)
      lv  <- level_set(input$label, input$minclass)
      old <- shiny::isolate(pal())
      new <- default_palette(lv)
      keep <- intersect(names(new), names(old))
      if (length(keep)) new[keep] <- old[keep]
      pal(new)
    })

    output$colourui <- shiny::renderUI({
      p <- pal()
      shiny::req(p)
      shiny::tagList(lapply(seq_along(p), function(i) {
        shiny::div(style = "display:flex;align-items:center;gap:8px;margin:2px 0;",
          shiny::tags$input(type = "color", id = paste0("col_", i),
                            value = tolower(p[[i]]),
                            class = "shiny-bound-input",
                            style = "width:22px;height:22px;padding:0;border:0;
                                     background:none;cursor:pointer;",
                            onchange = sprintf(
                              "Shiny.setInputValue('col_%d', this.value,
                               {priority: 'event'});", i)),
          shiny::span(style = "font-size:11.5px;", names(p)[i]))
      }))
    })

    # collect edits back into the shared palette
    lapply(1:100, function(i) {
      shiny::observeEvent(input[[paste0("col_", i)]], {
        p <- shiny::isolate(pal())
        if (!is.null(p) && i <= length(p)) {
          p[[i]] <- input[[paste0("col_", i)]]
          pal(p)
        }
      }, ignoreInit = TRUE)
    })

    # A colour picked in an interactive viewer's legend. The viewer already
    # shows it, so the palette, and with it the colour list above, follows
    # without a re-render. The viewer's file takes the colour too, so that
    # reopening or saving it keeps it, and its cached copy is filed under the
    # palette it now has.
    shiny::observeEvent(input$viewer_colour, {
      v  <- input$viewer_colour
      p  <- pal()
      cl <- v$cl
      col <- v$col
      if (is.null(p) || !is.character(cl) || length(cl) != 1L ||
          !cl %in% names(p) || !is.character(col) || length(col) != 1L ||
          !grepl("^#[0-9A-Fa-f]{6}$", col))
        return(NULL)
      p[[cl]] <- col
      r <- result()
      if (!is.null(r) && identical(r$kind, "html")) {
        set_file_colour(r$value, cl, col)
        if (!is.null(shown_key) && !is.null(cache[[shown_key]])) {
          shown_args$palette <<- p
          key <- paste(r$method, digest_args(shown_args))
          cache[[key]] <- cache[[shown_key]]
          if (!identical(key, shown_key)) rm(list = shown_key, envir = cache)
          shown_key <<- key
        }
      }
      shown_pal <<- p
      pal(p)
    })

    # ---- contour smoothing per cell type -----------------------------------
    # Values are kept by type name, like the colours, so a type keeps its own
    # value when the grouping column is switched away and back.
    bw_lv   <- shiny::reactive({
      shiny::req(input$label, input$minclass)
      level_set(input$label, input$minclass)
    })
    bw_vals <- shiny::reactiveValues()
    output$bwui <- shiny::renderUI({
      lv <- bw_lv()
      shiny::div(class = "bwlist", lapply(seq_along(lv), function(i)
        shiny::div(class = "bwrow", shiny::span(lv[i]),
          shiny::numericInput(paste0("bw_", i), NULL,
                              shiny::isolate(bw_vals[[lv[i]]] %||% input$bw_all),
                              min = 0.1, step = 0.05, width = "72px"))))
    })
    lapply(1:100, function(i) {
      shiny::observeEvent(input[[paste0("bw_", i)]], {
        lv <- shiny::isolate(bw_lv())
        v  <- input[[paste0("bw_", i)]]
        if (i <= length(lv) && is.numeric(v) && !is.na(v) && v > 0)
          bw_vals[[lv[i]]] <- v
      })
    })
    # unsyncing starts every type at the shared value, so nothing jumps
    shiny::observeEvent(input$bw_sync, {
      if (isFALSE(input$bw_sync)) {
        lv <- bw_lv()
        for (i in seq_along(lv)) {
          bw_vals[[lv[i]]] <- input$bw_all
          shiny::updateNumericInput(session, paste0("bw_", i),
                                    value = input$bw_all)
        }
      }
    }, ignoreInit = TRUE)
    # what the methods receive: one number, or one per type
    bw_adjust <- function() {
      if (!isFALSE(input$bw_sync)) return(input$bw_all %||% 1)
      lv <- level_set(input$label, input$minclass)
      stats::setNames(vapply(lv, function(l) bw_vals[[l]] %||% input$bw_all,
                             numeric(1)), lv)
    }

    output$groupnote <- shiny::renderText({
      shiny::req(input$label)
      # empty factor levels survive subsetting and would otherwise be counted
      tb   <- table(droplevels(as.factor(md[[input$label]])))
      mc   <- input$minclass %||% 1
      low  <- tb[tb < mc]
      paste0(length(tb), " levels present \u00b7 ",
             if (!length(low)) "none collapsed"
             else paste0(length(low), " below ", mc, " cells \u2192 \"Other\" (",
                         format(sum(low), big.mark = ","), " cells: ",
                         paste(names(low), collapse = ", "), ")"))
    })

    # ---- per-method controls ----------------------------------------------
    output$methodui <- shiny::renderUI({
      m <- input$method
      met_choices <- setdiff(num_cols,
                             names(md)[is_disc & n_uniq <= (input$maxlev %||% 50)])
      gene_input <- function(multi)
        shiny::selectizeInput("gene", "Gene(s)", choices = NULL, multiple = multi,
                              options = list(placeholder = "type to search",
                                             maxOptions = 200))
      switch(m,
        "BubbleMAP" = shiny::tagList(
          shiny::selectInput("reduction", "Reduction", reductions),
          shiny::selectInput("size_by", "Encode", c("count", "gene", "metric")),
          gene_input(FALSE),
          shiny::selectInput("metric", "Metric", c("", met_choices)),
          shiny::checkboxInput("celltype_legend", "Cell-type legend", TRUE)
        ),
        "BubbleMAP3D" = shiny::tagList(
          shiny::selectInput("reduction", "Reduction", reductions),
          gene_input(TRUE),
          shiny::selectInput("metric", "Metric(s)", met_choices, multiple = TRUE),
          shiny::checkboxInput("flat", "Open flat (2-D)", FALSE)
        ),
        "SpatialMAP3D" = shiny::tagList(
          if (length(images))
            shiny::selectInput("image", "Image", images)
          else if (length(object@misc$spatial_coords))      # a SpatialExperiment
            shiny::div(class = "note", "Spatial coordinates: ",
                       paste(object@misc$spatial_coords, collapse = ", "))
          else shiny::div(class = "note", "No image in this object."),
          gene_input(TRUE),
          shiny::selectInput("metric", "Metric(s)", met_choices, multiple = TRUE),
          shiny::selectInput("mode", "Marks", c("point", "bubble"))
        ),
        "HexMAP" = shiny::tagList(
          shiny::selectInput("reduction", "Reduction", reductions),
          shiny::selectInput("plot_type", "Bin summary",
                             c("majority", "entropy", "gene")),
          shiny::conditionalPanel("input.plot_type == 'gene'",
                                  gene_input(FALSE)),
          shiny::fluidRow(
            shiny::column(6, shiny::numericInput("hex_density", "Hex density",
                                                 70, min = 10, step = 10)),
            shiny::column(6, shiny::numericInput("min_cells", "Min cells/bin",
                                                 3, min = 1, step = 1))
          )
        ),
        shiny::tagList(                       # MagnicMAP
          shiny::selectInput("reduction", "Reduction", reductions),
          shiny::div(class = "note",
                     "Click to place the centre, or drag a box to set centre
                      and zoom together."),
          shiny::tagAppendAttributes(
            shiny::plotOutput("picker", height = "220px",
                              click = "pick_click", brush = shiny::brushOpts(
                                # sent once, when the mouse is released
                                "pick_brush", resetOnNew = TRUE, delay = 60000)),
            class = "mandala-tap"),
          shiny::fluidRow(
            shiny::column(6, shiny::numericInput("poi_x", "Centre x", 0, step = "any")),
            shiny::column(6, shiny::numericInput("poi_y", "Centre y", 0, step = "any"))
          ),
          shiny::sliderInput("zoom_factor", "Zoom", min = 1.5, max = 20,
                             value = 4, step = 0.5),
          shiny::checkboxInput("autorender", "Re-render on each pick", TRUE)
        )
      )
    })

    shiny::observe({
      shiny::req(input$method, input$assay)
      g <- rownames(object[[input$assay]])
      shiny::updateSelectizeInput(session, "gene", choices = g, server = TRUE)
    })

    output$picker <- shiny::renderPlot({
      shiny::req(input$method == "MagnicMAP", input$reduction, input$label)
      d <- picker_data(input$reduction, input$label)
      ggplot2::ggplot(d, ggplot2::aes(x, y, colour = g)) +
        ggplot2::geom_point(size = 0.2, alpha = 0.5, show.legend = FALSE) +
        ggplot2::annotate("point", x = input$poi_x %||% 0, y = input$poi_y %||% 0,
                          shape = 3, size = 4, colour = "#0E1A24") +
        ggplot2::coord_fixed() +
        ggplot2::theme_void() +
        ggplot2::theme(plot.background =
                         ggplot2::element_rect(fill = "#FBFBFC", colour = NA))
    })

    # Picking the magnified region: a click moves the centre, a box sets the
    # centre and the zoom together. Both work on the picker in the sidebar and
    # on MagnicMAP's overview and entropy landscape. The sidebar inputs are
    # updated to show the pick, but they only change once the browser reports
    # back, so the render is handed the new values directly. `red` is the
    # reduction the pick was made on; `method` is given when the pick comes
    # from a figure, as the method chosen in the sidebar may have changed.
    # `drawn` is the box the pick came from, if any.
    pick_region <- function(over, red, method = NULL, drawn = NULL) {
      if (!is.null(over$point_of_interest)) {
        shiny::updateNumericInput(session, "poi_x", value = over$point_of_interest[1])
        shiny::updateNumericInput(session, "poi_y", value = over$point_of_interest[2])
      }
      if (!is.null(over$zoom_factor))
        shiny::updateSliderInput(session, "zoom_factor", value = over$zoom_factor)
      if (!identical(red, input$reduction))
        shiny::updateSelectInput(session, "reduction", selected = red)
      if (isTRUE(input$autorender)) {
        render_now(c(over, list(reduction = red)), method)
        drawn <- NULL   # the figure now marks the region with its dashed box
      }
      # Only the latest pick stays marked. Every other box on the panels and
      # the picker is cleared, even when nothing is redrawn: with re-render
      # off, or when the pick lands on the region already shown. With
      # re-render off, the box just drawn stays to show the pick until Render.
      for (id in setdiff(c("pick_brush", paste0("gg", 1:4, "_brush")), drawn))
        session$resetBrush(id)
    }
    pick_point <- function(click, red, method = NULL) {
      if (is.null(click)) return(invisible(NULL))
      pick_region(list(point_of_interest = round(c(click$x, click$y), 2)),
                  red, method)
    }
    # The magnified region keeps the embedding's proportions, so the zoom is
    # the largest, in the slider's half steps, whose region holds the whole box.
    pick_box <- function(b, red, method = NULL) {
      if (is.null(b)) return(invisible(NULL))
      em <- object@reductions[[red]]@cell.embeddings
      z  <- min(diff(range(em[, 1])) / max(b$xmax - b$xmin, 1e-9),
                diff(range(em[, 2])) / max(b$ymax - b$ymin, 1e-9))
      pick_region(list(point_of_interest =
                         round(c(b$xmin + b$xmax, b$ymin + b$ymax) / 2, 2),
                       zoom_factor = max(1.5, min(20, floor(z * 2) / 2))),
                  red, method, drawn = b$brushId)
    }

    shiny::observeEvent(input$pick_brush,
                        pick_box(input$pick_brush, input$reduction))

    # a click that did not start a box (see panel_js)
    shiny::observeEvent(input$mandala_tap, {
      id <- input$mandala_tap$id
      if (identical(id, "picker")) {
        pick_point(input$pick_click, input$reduction)
      } else {
        r <- result()
        i <- suppressWarnings(as.integer(sub("^gg", "", id)))
        if (picks_region(r, i))
          pick_point(input[[paste0(id, "_click")]], r$reduction, "MagnicMAP")
      }
    })

    # The time from a render's request to its figure on screen, as the person
    # waits for it: the method's own run (what a console benchmark measures)
    # and what the app and the browser add. Printed once the last panel or the
    # viewer's page has loaded (shown_js).
    shown_t <- NULL
    shown_settled <- shiny::debounce(shiny::reactive(input$mandala_shown), 300)
    shiny::observeEvent(shown_settled(), {
      if (is.null(shown_t)) return()
      total <- shown_settled() / 1000 - as.numeric(shown_t$start)
      message(sprintf(paste("%s on screen %.1f s after the request: %.1f s in",
                            "%s(), %.1f s for the app and the browser"),
                      shown_t$m, total, shown_t$method, shown_t$m,
                      total - shown_t$method))
      shown_t <<- NULL
    })

    pal_settled <- shiny::debounce(shiny::reactive(pal()), 600)
    shiny::observeEvent(pal_settled(), {
      # not after a colour picked in a viewer's legend: it is already shown
      if (!is.null(result()) && !identical(pal(), shown_pal)) render_now()
    }, ignoreInit = TRUE)

    zoom_settled <- shiny::debounce(shiny::reactive(input$zoom_factor), 400)
    shiny::observeEvent(zoom_settled(), {
      if (isTRUE(input$autorender) && identical(input$method, "MagnicMAP"))
        render_now()
    }, ignoreInit = TRUE)

    # ---- render ------------------------------------------------------------
    # `over` replaces settings read from the sidebar; `method` the method
    render_now <- function(over = list(), method = NULL) {
      m <- method %||% input$method
      shiny::req(input$label, m)

      args <- list(
        object      = object,
        label       = input$label,
        assay       = input$assay,
        layer       = input$layer,
        palette     = pal(),
        min_class   = input$minclass,
        radius      = if (m != "SpatialMAP3D") input$radius,
        min_group   = input$mingroup,
        target_cells = if (is.null(input$target) || is.na(input$target))
                         NULL else input$target,
        bw_adjust   = bw_adjust(),
        reduction   = input$reduction,
        gene        = if (length(input$gene) && any(nzchar(input$gene)))
                        input$gene else NULL,
        metric      = if (length(input$metric) && any(nzchar(input$metric)))
                        input$metric else NULL,
        size_by     = input$size_by,
        plot_type   = input$plot_type,
        hex_density = input$hex_density,
        min_cells   = input$min_cells,
        zoom_factor = input$zoom_factor,
        # always request the panels individually: a combined patchwork has no
        # layers to scale and takes a theme on its last panel only, so text
        # controls would silently do nothing. The app combines them instead.
        combine_plots = FALSE,
        point_of_interest = if (!is.null(input$poi_x) && !is.null(input$poi_y))
                              c(input$poi_x, input$poi_y) else NULL,
        celltype_legend = input$celltype_legend,
        image       = input$image,
        mode        = input$mode,
        flat        = input$flat,
        shell       = input$shell,
        launch      = FALSE
      )
      args[names(over)] <- over
      keep_null <- "target_cells"
      args <- args[!vapply(args, is.null, logical(1)) |
                     names(args) %in% keep_null]

      key <- paste(m, digest_args(args))
      # what is on screen, for a colour then picked in a viewer's legend
      shown <- function(out) {
        shown_pal  <<- args$palette
        shown_key  <<- key
        shown_args <<- args[setdiff(names(args), c("object", "reuse"))]
        show_result(out)
      }
      if (!is.null(cache[[key]])) { shown(cache[[key]]); return(NULL) }
      # A new centre or zoom reuses the last MagnicMAP figure's overview and
      # landscape (MagnicMAP checks that they fit), so only the region is
      # redrawn. Added after the key: it does not make a figure different.
      if (m == "MagnicMAP") args$reuse <- magnic_base

      shiny::withProgress(message = paste("Running", m), value = 0.3, {
        t_start <- Sys.time()
        res <- tryCatch(call_method(m, args),
                        error = function(e) e)
        if (!inherits(res, "error"))
          shown_t <<- list(m = m, start = t_start, method = as.numeric(
            difftime(Sys.time(), t_start, units = "secs")))
        if (inherits(res, "error")) {
          # one id, so a repeated failure replaces its predecessor instead of
          # stacking a toast per attempt
          shiny::showNotification(conditionMessage(res), type = "error",
                                  duration = 10, id = "renderfail")
          return(NULL)
        }
        stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
        if (m %in% LIVE) {
          f <- file.path(serve_dir, paste0(m, "_", stamp, ".html"))
          file.copy(res, f, overwrite = TRUE)
          out <- list(kind = "html", value = f, method = m,
                      name = paste0(m, "_", input$label, "_", stamp, ".html"))
          cache[[key]] <- out; shown(out)
        } else {
          # a method may hand back one plot, or several under its own names
          p <- if (inherits(res, "ggplot")) list(Figure = res)
               else if (!is.null(res$plot)) list(Figure = res$plot)
               else Filter(function(x) inherits(x, "ggplot"), res)
          if (!length(p)) stop("no plot returned by ", m)
          p <- lapply(p, unwrap)
          if (m == "MagnicMAP" && !is.null(res$base)) magnic_base <<- res$base
          out <- list(kind = "plot", value = p, method = m,
                      name = paste0(m, "_", input$label, "_", stamp, ".pdf"),
                      # where a MagnicMAP figure was made, for picks made on it
                      reduction = args$reduction %||% "umap",
                      label = args$label,
                      region = if (m == "MagnicMAP")
                                 c(args$point_of_interest, args$zoom_factor))
          cache[[key]] <- out; shown(out)
        }
      })
    }

    # A zoom set on one figure means nothing on another: a different method,
    # or a new magnified region, so those clear it.
    show_result <- function(out) {
      old <- shiny::isolate(result())
      if (!identical(out$method, old$method) || !identical(out$region, old$region))
        for (k in 1:4) zoom[[paste0("p", k)]] <- NULL
      send_live(out, same = identical(out, old))
      result(out)
    }

    # What live_js needs to follow MagnicMAP's Zoom slider: which panel is
    # which, the embedding's extent, and (once per reduction, grouping and
    # palette, as it is large) each cell's position and group colour, in the
    # colours MagnicMAP gives them. `same`: the figure shown is unchanged, so
    # nothing will replace a preview but this.
    magnic_base <- NULL   # the last MagnicMAP figure's reusable parts
    live_cells  <- NULL   # what the page holds of the cells
    send_live <- function(out, same) {
      if (!identical(out$method, "MagnicMAP") || is.null(out$label)) {
        session$sendCustomMessage("mandala-live", list(on = FALSE))
        return(invisible(NULL))
      }
      em  <- object@reductions[[out$reduction]]@cell.embeddings[, 1:2, drop = FALSE]
      grp <- as.character(md[rownames(em), out$label])
      lv  <- sort(unique(grp[!is.na(grp)]))
      col <- shiny::isolate(pal())
      miss <- setdiff(lv, names(col))
      if (length(miss))
        col <- c(col, stats::setNames(scales::hue_pal()(length(miss)), miss))
      msg <- list(on = TRUE, same = same, reduction = out$reduction,
                  panels = as.list(stats::setNames(paste0("gg", seq_along(out$value)),
                                                   names(out$value))),
                  xr = range(em[, 1]), yr = range(em[, 2]),
                  region = out$region)   # centre x, y and zoom
      key <- paste(c(out$reduction, out$label, col[lv]), collapse = "|")
      if (!identical(key, live_cells)) {
        b64 <- function(v, size)
          jsonlite::base64_enc(writeBin(v, raw(), size = size, endian = "little"))
        code <- match(grp, lv)
        code[is.na(code)] <- 0L
        msg$cells <- list(x = b64(as.numeric(em[, 1]), 4),
                          y = b64(as.numeric(em[, 2]), 4),
                          g = b64(as.integer(code), 2),
                          col = as.list(unname(col[lv])),
                          # as Seurat::DimPlot() draws them: a raster over
                          # 100,000 cells, else points (dot: their size in px)
                          raster = nrow(em) > 1e5, dot = 3)
        live_cells <<- key
      }
      session$sendCustomMessage("mandala-live", msg)
    }

    # the picker in the sidebar shows the region too, before any render
    shiny::observe({
      shiny::req(identical(input$method, "MagnicMAP"), input$reduction)
      em <- object@reductions[[input$reduction]]@cell.embeddings
      session$sendCustomMessage("mandala-live-range",
                                list(xr = range(em[, 1]), yr = range(em[, 2])))
    })

    shiny::observeEvent(input$go, render_now())

    # The panel grid is rebuilt only when the set of panels changes. A new
    # figure with the same panels (a new magnified region, say) is redrawn in
    # place, so the panels keep their dragged order and their ticks.
    panel_set <- shiny::reactiveVal(NULL)
    shiny::observe({
      r <- result()
      panel_set(if (is.null(r)) NULL
                else if (r$kind == "html") list(kind = "html", value = r$value)
                else list(kind = "plot", panels = names(r$value),
                          method = r$method))
    })

    # Rendered separately, and reading its own value only inside isolate():
    # a renderUI that both creates an input and depends on it re-runs every
    # time the input changes, which loops forever.
    output$panelui <- shiny::renderUI({
      l <- panel_set()
      if (is.null(l) || l$kind != "plot" || length(l$panels) < 2) return(NULL)
      nm  <- l$panels
      lab <- ifelse(nm %in% names(PANEL_LABELS), PANEL_LABELS[nm], nm)
      old <- intersect(shiny::isolate(input$panels), nm)
      shiny::checkboxGroupInput("panels", "Panels", inline = TRUE,
                                choices = stats::setNames(nm, lab),
                                selected = if (length(old)) old else nm)
    })

    output$out <- shiny::renderUI({
      l <- panel_set()
      if (is.null(l))
        return(shiny::div(class = "note",
                          "Choose a grouping column and a method, then Render."))
      if (l$kind == "html")
        return(shiny::tags$iframe(src = file.path("scdvout", basename(l$value)),
                 style = "width:100%;height:90vh;border:1px solid #E2E7EB;"))
      nm <- l$panels   # all panels exist; the ticks set which are shown
      n <- length(nm)
      per_row <- if (n > 2) 2 else 1   # MagnicMAP's four panels go two to a row
      magnic  <- identical(l$method, "MagnicMAP")
      shiny::tagList(
        shiny::uiOutput("panelui"),
        shiny::div(class = "note",
                   if (magnic) "Click the Overview or the Entropy landscape to
                     move the magnified region there, or drag a box on either
                     to magnify that area. On the magnified view, drag a box
                     and double-click inside it to zoom; double-click again to
                     reset."
                   else "Drag a box and double-click inside it to zoom;
                    double-click again to reset.",
                   if (n > 1) shiny::HTML("Drag a panel by its &#9776; handle onto
                               another panel to swap them. Save follows the
                               panels shown, in their order.")),
        shiny::div(class = "mandala-grid", lapply(seq_len(n), function(i) {
          # on these two, clicks and boxes pick the magnified region
          pick <- magnic && nm[i] %in% PICK_PANELS
          plot <- shiny::plotOutput(paste0("gg", i),
                    height = paste0(round(88 / ceiling(n / per_row)), "vh"),
                    click = if (pick) paste0("gg", i, "_click"),
                    brush = shiny::brushOpts(paste0("gg", i, "_brush"),
                                             resetOnNew = TRUE,
                                             # a pick is sent on release
                                             delay = if (pick) 60000 else 300),
                    dblclick = if (!pick) paste0("gg", i, "_dbl"))
          shiny::conditionalPanel(
            condition = if (n == 1) "true" else
              sprintf("input.panels && input.panels.indexOf('%s') > -1", nm[i]),
            class = "mandala-panel", `data-idx` = i,
            style = paste0("flex-basis:", 100 / per_row, "%"),
            if (n > 1) shiny::div(class = "mandala-grip", draggable = "true",
                                  title = "Drag onto another panel to swap",
                                  shiny::HTML("&#9776; move")),
            if (pick) shiny::tagAppendAttributes(plot, class = "mandala-tap")
            else plot)
        }))
      )
    })

    # which panels the ticks leave visible
    panel_keep <- function(r) {
      if (length(r$value) <= 1) return(1L)
      which(names(r$value) %in% input$panels)
    }

    # a size typed in a box; an empty or impossible entry keeps the default
    pos_or <- function(x, default)
      if (length(x) == 1 && is.finite(x) && x > 0) x else default

    # Text sizes are points on the saved page. The panel on screen is drawn at
    # 72 dpi and is usually larger than the page, so the preview's text is
    # enlarged by that ratio to keep the proportion Save writes (never shrunk).
    preview_k <- function(i) {
      w <- session$clientData[[paste0("output_gg", i, "_width")]]
      h <- session$clientData[[paste0("output_gg", i, "_height")]]
      if (!length(w) || !length(h) || !w || !h) return(1)
      max(1, min(w / 72 / pos_or(input$w, 8), h / 72 / pos_or(input$h, 6)))
    }

    # In-plot labels are a geom size, not a theme element, so the theme cannot
    # reach them. Walk the finished plot's text layers instead — the cached
    # original is untouched, since its layers are copied first, so the
    # setting stays live and reversible rather than triggering a re-render.
    # In a layer of labels the smallest is set to `pt` points, and larger ones,
    # such as a lifted type's label, keep their proportion to it. A one-line
    # annotation (the axis arrows' names, a summit's value) is scaled with the
    # legend and axis text by `m` instead.
    scale_layer_text <- function(p, pt, m, bold) {
      if (inherits(p, "patchwork")) return(p)   # no layers of its own
      p$layers <- lapply(p$layers, function(l) ggplot2::ggproto(NULL, l))
      for (i in seq_along(p$layers)) {
        g <- class(p$layers[[i]]$geom)[1]
        if (!grepl("text|label", g, ignore.case = TRUE)) next
        sz  <- p$layers[[i]]$aes_params$size
        one <- is.data.frame(p$layers[[i]]$data) && nrow(p$layers[[i]]$data) == 1
        if (is.numeric(sz) && length(sz) && all(is.finite(sz)) && min(sz) > 0)
          p$layers[[i]]$aes_params$size <-
            if (one) sz * m else sz / min(sz) * pt / ggplot2::.pt
        if (bold) p$layers[[i]]$aes_params$fontface <- "bold"
      }
      p
    }

    # Scaling the base size alone does nothing where a theme sets an element
    # explicitly, which these do, so each of those elements is set as well.
    # Only embedding-like panels can be zoomed: a fixed coordinate ratio or a
    # fixed aspect. MagnicMAP's bar chart of cell counts has neither.
    is_map <- function(p)
      inherits(p$coordinates, "CoordFixed") || !is.null(p$theme$aspect.ratio)

    text_theme <- function(k = 1) {
      m <- pos_or(input$textpt, 9) / 9 * k   # legend and axis text, in points
      f <- if (isTRUE(input$textbold)) "bold" else "plain"
      ggplot2::theme(
        text         = ggplot2::element_text(size = 11 * m, face = f),
        plot.title   = ggplot2::element_text(size = 17 * m, face = f),
        plot.subtitle= ggplot2::element_text(size = 10 * m, face = f),
        axis.text    = ggplot2::element_text(size = 9  * m, face = f),
        axis.title   = ggplot2::element_text(size = 11 * m, face = f),
        legend.text  = ggplot2::element_text(size = 9  * m, face = f),
        legend.title = ggplot2::element_text(size = 10 * m, face = f),
        strip.text   = ggplot2::element_text(size = 10 * m, face = f),
        # legend rows grow with their text (1.2 lines is the themes' default)
        legend.key.size = ggplot2::unit(1.2 * m, "lines"))
    }

    # one renderer and one zoom handler per possible panel
    lapply(1:4, function(i) {
      output[[paste0("gg", i)]] <- shiny::renderPlot({
        r <- result()
        shiny::req(r, r$kind == "plot", length(r$value) >= i)
        p <- r$value[[i]]
        k <- preview_k(i)
        p <- scale_layer_text(p, pos_or(input$labelpt, 9) * k,
                              pos_or(input$textpt, 9) / 9 * k,
                              isTRUE(input$textbold))
        # `&` reaches every panel of a patchwork; `+` would reach only the last
        p <- if (inherits(p, "patchwork")) p & text_theme(k) else p + text_theme(k)
        z <- zoom[[paste0("p", i)]]
        if (!is.null(z) && is_map(p))
          # embeddings: hold the aspect ratio while zooming. The plot's own
          # coordinate system is replaced on purpose, so ggplot2's note on
          # that is not passed on to the console.
          p <- suppressMessages(
            p + ggplot2::coord_fixed(xlim = z$x, ylim = z$y, expand = FALSE))
        # Returned, not printed: Shiny turns clicks and boxes into data
        # coordinates only for a plot it prints itself. With print(p) here,
        # they arrive as fractions of the image instead.
        p
      })

      shiny::observeEvent(input[[paste0("gg", i, "_dbl")]], {
        b <- input[[paste0("gg", i, "_brush")]]
        zoom[[paste0("p", i)]] <-
          if (is.null(b)) NULL else list(x = c(b$xmin, b$xmax),
                                         y = c(b$ymin, b$ymax))
      })

      # on MagnicMAP's overview and entropy landscape, a box is a pick
      shiny::observeEvent(input[[paste0("gg", i, "_brush")]], {
        r <- result()
        if (picks_region(r, i))
          pick_box(input[[paste0("gg", i, "_brush")]], r$reduction, "MagnicMAP")
      })
    })

    # ---- save --------------------------------------------------------------
    shiny::observeEvent(input$palreset, {
      shiny::req(input$label, input$minclass)
      pal(default_palette(level_set(input$label, input$minclass)))
    })

    shiny::observeEvent(input$pickdir, {
      d <- choose_dir()
      if (is.null(d)) {
        shiny::showNotification(
          "No folder chosen. Install the tcltk package if no dialog appeared.",
          type = "warning")
      } else saved(d)
    })

    output$dirnote <- shiny::renderText({
      if (is.null(saved())) "No folder chosen yet." else saved()
    })

    shiny::observeEvent(input$save, {
      r <- result()
      if (is.null(r)) {
        shiny::showNotification("Render something first.", type = "warning")
        return(NULL)
      }
      d <- saved()
      if (is.null(d)) {
        shiny::showNotification("Choose an output folder first.",
                                type = "warning")
        return(NULL)
      }
      dest <- file.path(d, r$name)
      if (r$kind == "html") {
        file.copy(r$value, dest, overwrite = TRUE)
        msg <- dest
      } else {
        nm  <- names(r$value)
        vis <- panel_keep(r)
        if (!length(vis)) {
          shiny::showNotification("Tick at least one panel to save.",
                                  type = "warning")
          return(NULL)
        }
        # follow the order the panels were dragged into, if any
        ord <- as.integer(unlist(input$panel_order))
        if (length(ord) == length(r$value) && setequal(ord, seq_along(r$value)))
          vis <- ord[ord %in% vis]
        prep <- function(i) {
          p <- scale_layer_text(r$value[[i]], pos_or(input$labelpt, 9),
                                pos_or(input$textpt, 9) / 9,
                                isTRUE(input$textbold))
          p <- p + text_theme()
          z <- zoom[[paste0("p", i)]]
          if (!is.null(z) && is_map(p))
            p <- suppressMessages(
              p + ggplot2::coord_fixed(xlim = z$x, ylim = z$y, expand = FALSE))
          p
        }
        # one helper, so every path honours the chosen format
        write_fig <- function(path_noext, p, hmul = 1, wmul = 1) {
          out <- character(0)
          if (input$fmt %in% c("pdf", "both")) {
            f <- paste0(path_noext, ".pdf")
            ggplot2::ggsave(f, p, width = input$w * wmul, height = input$h * hmul,
                            device = grDevices::cairo_pdf)
            out <- c(out, f)
          }
          if (input$fmt %in% c("png", "both")) {
            f <- paste0(path_noext, ".png")
            ggplot2::ggsave(f, p, width = input$w * wmul, height = input$h * hmul,
                            dpi = input$dpi %||% 300, bg = "white")
            out <- c(out, f)
          }
          out
        }
        stem <- sub("\\.pdf$", "", dest)

        if (length(vis) > 1 && requireNamespace("patchwork", quietly = TRUE)) {
          # several panels visible: save them as one figure, laid out as shown,
          # where a panel alone on the last row spans it
          nc  <- if (length(r$value) > 2) 2 else 1
          fig <- if (nc == 2 && length(vis) == 3)
                   patchwork::wrap_plots(lapply(vis, prep), design = "AB\nCC",
                                         widths = c(1, 1))
                 else patchwork::wrap_plots(lapply(vis, prep), ncol = nc)
          f <- write_fig(stem, fig, hmul = ceiling(length(vis) / nc), wmul = nc)
          msg <- paste(basename(f), collapse = ", ")
          shiny::showNotification(paste("Saved:", msg), type = "message",
                                  duration = 8)
          return(NULL)
        }
        files <- unlist(lapply(vis, function(i)
          write_fig(if (length(r$value) == 1) stem else paste0(stem, "_", nm[i]),
                    prep(i))))
        msg <- paste(basename(files), collapse = ", ")
      }
      shiny::showNotification(paste("Saved:", msg), type = "message",
                              duration = 8)
    })

    # ---- ending the session ------------------------------------------------
    # Close MANDALA button: confirm in the app, then stop
    shiny::observeEvent(input$quit, {
      shiny::showModal(shiny::modalDialog(
        title = "Close MANDALA?",
        "This ends the session and hands the R console back. Figures you
         have not saved will be lost.",
        footer = shiny::tagList(
          shiny::modalButton("Cancel"),
          shiny::actionButton("quit_ok", "Close MANDALA", class = "btn-danger",
                              onclick = "mandalaEnded()")),
        easyClose = TRUE))
    })
    shiny::observeEvent(input$quit_ok, {
      last_fig <<- result()
      end_session()
    })

    # The page requests this URL as it closes, after the user has confirmed
    # leaving. With other tabs still open, only the last one stops the app.
    quit_url <- session$registerDataObj("mandala_quit", NULL,
      function(data, req) {
        last_fig <<- shiny::isolate(result())
        if (n_open <= 1L) end_session()
        list(status = 200L, headers = list("Content-Type" = "text/plain"),
             body = "")
      })
    session$sendCustomMessage("mandala-quit-url", quit_url)

    # Backup in case that request never arrives: stop when the last tab's
    # session ends. serve_dir is not deleted here, because other tabs may
    # still use it and a returned viewer path points into it. It sits in
    # tempdir(), so R removes it on exit.
    n_open <<- n_open + 1L
    session$onSessionEnded(function() {
      last_fig <<- shiny::isolate(result())
      n_open <<- n_open - 1L
      if (n_open == 0L) end_session()
    })
  }

  # Positron Desktop shows a localhost address given to browseURL() in its
  # Viewer pane, which stays open when you leave it, so the app would never
  # hear that its page closed. TRUE opens the system browser there instead,
  # as R GUI and RStudio do. Remote and server sessions keep Positron's own.
  if (isTRUE(launch.browser) && identical(Sys.getenv("POSITRON"), "1") &&
      !identical(Sys.getenv("POSITRON_MODE"), "server") &&
      !nzchar(Sys.getenv("SSH_CONNECTION")))
    launch.browser <- system_browser
  shiny::runApp(shiny::shinyApp(ui, server),
                launch.browser = launch.browser, ...)
  message("MANDALA session ended. The R console is ready.")
  invisible(last_fig$value)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# The colour of one type in an interactive viewer's file, after it was picked
# in the viewer's legend, so that reopening or saving the file keeps it. The
# palette sits in the file's data as one flat JSON object.
set_file_colour <- function(path, cl, col) {
  tryCatch({
    html <- readLines(path, warn = FALSE, encoding = "UTF-8")
    i    <- grep("\"palette\":{", html, fixed = TRUE)[1]
    if (is.na(i)) return(invisible(FALSE))
    seg  <- regmatches(html[i], regexpr("\"palette\":\\{[^{}]*\\}", html[i]))
    if (!length(seg)) return(invisible(FALSE))
    p <- jsonlite::fromJSON(sub("^\"palette\":", "", seg))
    if (!is.list(p) || is.null(p[[cl]])) return(invisible(FALSE))
    p[[cl]] <- col
    html[i] <- sub(seg, paste0("\"palette\":",
                               jsonlite::toJSON(p, auto_unbox = TRUE)),
                   html[i], fixed = TRUE)
    writeLines(html, path, useBytes = TRUE)
    invisible(TRUE)
  }, error = function(e) invisible(FALSE))
}

# The system's own browser. Positron sets R's browser option to show
# localhost addresses in its Viewer pane; this goes around it.
system_browser <- function(url) {
  b <- if (.Platform$OS.type == "windows") NULL else Sys.getenv("R_BROWSER")
  if (!is.null(b) && !nzchar(b)) b <- getOption("browser")
  utils::browseURL(url, browser = b)
}
