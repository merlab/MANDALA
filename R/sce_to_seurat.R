#' Read a SingleCellExperiment as a Seurat object
#'
#' Used on entry by every MANDALA function: a SingleCellExperiment (a
#' SpatialExperiment included) becomes a Seurat object holding what MANDALA
#' reads, as described in the SingleCellExperiment section of \code{?MANDALA};
#' anything else is returned untouched.
#'
#' @param object A SingleCellExperiment, or anything else.
#' @return A Seurat object, or \code{object} as it was.
#' @keywords internal
#' @noRd
sce_to_seurat <- function(object) {
  if (!methods::is(object, "SingleCellExperiment")) return(object)
  for (p in c("SummarizedExperiment", "SingleCellExperiment"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("Reading a SingleCellExperiment needs the ", p, " package",
           call. = FALSE)

  # Seurat's own per-cell totals are slow to compute here (half a minute for
  # 400,000 cells), so they are skipped for every assay and added below
  old <- options(Seurat.object.assay.calcn = FALSE)
  on.exit(options(old), add = TRUE)

  notes <- character()                  # renamed or left out, reported at the end
  note  <- function(...) notes <<- c(notes, paste0(...))
  blank <- function(x) is.na(x) | !nzchar(x)

  cells <- colnames(object)
  if (is.null(cells)) cells <- paste0("cell", seq_len(ncol(object)))
  cells <- as.character(cells)
  cells[blank(cells)] <- "cell"
  cells <- make.unique(cells)

  # `x`, changed if needed so that it is not among `taken`
  uniq <- function(x, taken, sep = ".")
    make.unique(c(taken, x), sep = sep)[length(taken) + 1L]
  # the names in use: a Seurat object's assays and reductions share them
  used <- function(so) c(names(so@assays), names(so@reductions))
  # an assay name Seurat accepts: letters and digits, starting with a letter
  clean <- function(x, default) {
    x <- gsub("[^A-Za-z0-9]", "", if (length(x) != 1L || is.na(x)) "" else x)
    if (!nzchar(x)) default else if (grepl("^[A-Za-z]", x)) x else paste0("X", x)
  }
  # a key for the assay or reduction `nm`, not among those of `so`. Seurat's
  # own choice warns, and is random where names differ only by case.
  new_key <- function(nm, so = NULL) {
    k <- tolower(gsub("[^A-Za-z0-9]", "", nm))
    if (!grepl("^[a-z]", k)) k <- paste0("dr", k)
    taken <- if (is.null(so)) character() else
      vapply(c(so@assays, so@reductions), SeuratObject::Key, "")
    paste0(uniq(k, sub("_$", "", taken), sep = ""), "_")
  }

  # any matrix-like assay as a numeric sparse matrix
  as_dgc <- function(m, what) {
    r <- tryCatch(suppressWarnings(
      if (methods::is(m, "dgCMatrix")) m
      else if (is.matrix(m) || is.data.frame(m)) {
        m <- as.matrix(m)
        stopifnot(is.numeric(m) || is.logical(m))
        storage.mode(m) <- "double"
        methods::as(m, "CsparseMatrix")
      } else if (methods::is(m, "Matrix"))
        methods::as(methods::as(methods::as(m, "dMatrix"), "generalMatrix"),
                    "CsparseMatrix")
      else methods::as(m, "dgCMatrix")),        # DelayedArray, SparseArray
      error = function(e) NULL)
    if (!methods::is(r, "dgCMatrix"))
      stop(what, " (class ", class(m)[1], ") cannot be read as a numeric matrix",
           call. = FALSE)
    r
  }

  # a Seurat assay from counts and logcounts (any SummarizedExperiment)
  as_assay <- function(se, where, key) {
    n <- length(SummarizedExperiment::assays(se, withDimnames = FALSE))
    if (!n) stop("No assays to read in ", where, call. = FALSE)
    an <- SummarizedExperiment::assayNames(se)
    if (is.null(an)) an <- rep("", n)
    lab <- ifelse(blank(an), paste(seq_len(n), "(unnamed)"), paste0("'", an, "'"))
    feats <- rownames(se)
    if (is.null(feats)) feats <- paste0("feature", seq_len(nrow(se)))
    feats <- as.character(feats)
    # Seurat's feature names: none empty, no "_" or "|", no duplicates
    ok <- make.unique(gsub("[_|]", "-", ifelse(blank(feats), "feature", feats)))
    if (!identical(ok, feats))
      note(sum(is.na(feats) | ok != feats), " feature name(s) of ", where,
           " changed (\"_\" and \"|\" to \"-\", duplicates numbered)")
    take <- function(i) {
      m <- as_dgc(SummarizedExperiment::assay(se, i, withDimnames = FALSE),
                  paste0("Assay ", lab[i], " of ", where))
      dimnames(m) <- list(ok, cells)
      m
    }
    ic <- match("counts", an)
    il <- match("logcounts", an)
    if (is.na(ic) && is.na(il)) {
      note("no counts or logcounts in ", where, ": assay ", lab[1],
           " read as \"data\"")
      a <- SeuratObject::CreateAssayObject(data = take(1L))
    } else if (is.na(ic)) a <- SeuratObject::CreateAssayObject(data = take(il))
    else {
      a <- SeuratObject::CreateAssayObject(counts = take(ic))
      if (!is.na(il)) a@data <- take(il)
    }
    SeuratObject::Key(a) <- key
    a
  }

  # the reducedDims of `x` (the object, or an alternative experiment) as
  # reductions of the assay `assay`, named as MANDALA's defaults expect
  add_reductions <- function(so, x, assay, where = NULL) {
    rd   <- SingleCellExperiment::reducedDimNames(x)
    done <- skip <- character()
    for (k in seq_along(rd)) {
      em <- tryCatch(as.matrix(SingleCellExperiment::reducedDim(
        x, k, withDimnames = FALSE)), error = function(e) NULL)
      if (!is.numeric(em) || ncol(em) < 2 || nrow(em) != length(cells)) {
        skip <- c(skip, rd[k])
        next
      }
      # make.names() as Seurat applies it on storing, so the note names it right
      nm  <- uniq(make.names(tolower(sub("^X_", "", rd[k]))), used(so))
      key <- new_key(nm, so)
      storage.mode(em) <- "double"
      dimnames(em) <- list(cells, paste0(key, seq_len(ncol(em))))
      so[[nm]] <- SeuratObject::CreateDimReducObject(
        embeddings = em, key = key, assay = assay)
      done <- c(done, nm)
    }
    if (length(done) && !is.null(where))
      note("reductions found in ", where, ": ", paste(done, collapse = ", "))
    if (length(skip))
      note("reducedDims not read (not numeric, or one dimension): ",
           paste(skip, collapse = ", "))
    so
  }

  # the main experiment, as the default assay
  mn <- tryCatch(SingleCellExperiment::mainExpName(object),
                 error = function(e) NULL)
  main <- clean(mn, "RNA")
  if (length(mn) == 1L && !is.na(mn) && !identical(main, mn))
    note("main experiment '", mn, "' read as assay '", main, "'")
  rna <- as_assay(object, "the SingleCellExperiment", new_key(main))

  # colData as meta.data, with all of it that can be a column and its names
  # as they are. `flat` gives the plain columns of one colData column: a
  # nested table or a matrix is split ("outer.inner", as as.data.frame() names
  # them), an S4 vector (Rle, Factor) or a list of single values becomes a
  # plain vector, and what holds no single value per cell is left out.
  dropped <- character()
  flat <- function(col, nm = NULL) {
    sub_nm <- function(x) vapply(x, function(v) paste(c(nm, v), collapse = "."), "")
    if (inherits(col, c("data.frame", "DataFrame", "DFrame")))
      return(unlist(lapply(seq_along(names(col)), function(j)
        flat(col[[j]], sub_nm(names(col)[j]))), recursive = FALSE))
    if (isS4(col)) col <- tryCatch({
      if (requireNamespace("S4Vectors", quietly = TRUE))
        col <- S4Vectors::decode(col)
      if (isS4(col)) as.vector(col) else col
    }, error = function(e) NULL)
    if (is.list(col)) {
      col[lengths(col) == 0L] <- NA
      col <- if (all(lengths(col) == 1L) && all(vapply(col, is.atomic, NA)))
        unlist(col, use.names = FALSE)
    }
    d <- dim(col)
    if (is.atomic(col) && length(d) == 2L && d[1] == length(cells) && d[2] != 1L)
      return(stats::setNames(
        lapply(seq_len(d[2]), function(j) as.vector(col[, j])),
        sub_nm(if (is.null(colnames(col))) seq_len(d[2]) else colnames(col))))
    if ((is.atomic(col) || is.factor(col)) && length(col) == length(cells)) {
      if (!is.null(d)) col <- as.vector(col)
      return(stats::setNames(list(col), nm))
    }
    dropped <<- c(dropped, nm)
    NULL
  }
  cd    <- SummarizedExperiment::colData(object)
  top   <- paste(names(cd))             # an NA name as "NA"
  parts <- lapply(seq_along(top), function(j) flat(cd[[j]], top[j]))
  cols  <- as.list(unlist(parts, recursive = FALSE))
  # on a clash a plain column keeps its name, and one made by flattening is
  # numbered: plain ones first for make.unique()
  o   <- order(!rep(vapply(seq_along(parts), function(j)
    identical(names(parts[[j]]), top[j]), NA), lengths(parts)))
  nms <- as.character(names(cols))
  nms[o] <- make.unique(nms[o])
  if (!identical(nms, as.character(names(cols))))
    note("colData columns renamed because the name was already in use ",
         "(a plain column keeps its name): ", paste0(
      names(cols)[nms != names(cols)], " -> ", nms[nms != names(cols)],
      collapse = ", "))
  names(cols) <- nms
  md <- data.frame(row.names = cells)
  for (j in seq_along(cols)) md[[names(cols)[j]]] <- cols[[j]]
  if (length(dropped))
    note("colData not carried over (no single value per cell): ",
         paste(dropped, collapse = ", "))

  so <- SeuratObject::CreateSeuratObject(counts = rna, assay = main,
                                         meta.data = md)

  # identities from colData's "ident", never from the cell names (which
  # CreateSeuratObject splits on "_")
  has_id <- "ident" %in% colnames(md)
  id <- if (has_id) as.factor(md[["ident"]])
        else factor(rep("all cells", length(cells)))
  if (anyNA(id)) {                        # NA as a level of its own, last
    levels(id) <- union(levels(id), "NA")
    id[is.na(id)] <- "NA"
  }
  SeuratObject::Idents(so) <- stats::setNames(id, cells)
  if (!"orig.ident" %in% colnames(md))
    so@meta.data$orig.ident <- factor(rep("SeuratProject", length(cells)))

  so <- add_reductions(so, object, main)

  # alternative experiments, as assays of their own, with the reductions
  # Seurat::as.SingleCellExperiment() keeps there (those computed on that
  # assay). They come after the main experiment's reductions, so a shared
  # name ("umap") stays with the reduction.
  alt <- SingleCellExperiment::altExpNames(object)
  for (k in seq_along(alt)) {
    ae <- SingleCellExperiment::altExp(object, k)
    nm <- uniq(clean(alt[k], paste0("alt", k)), used(so))
    a  <- tryCatch(as_assay(ae, paste0("altExp '", alt[k], "'"),
                            new_key(nm, so)), error = function(e) e)
    if (inherits(a, "error")) {
      note("altExp '", alt[k], "' not read: ", conditionMessage(a))
      next
    }
    so[[nm]] <- a
    if (!identical(nm, alt[k]))
      note("altExp '", alt[k], "' read as assay '", nm, "'")
    if (methods::is(ae, "SingleCellExperiment"))
      so <- add_reductions(so, ae, nm, paste0("altExp '", alt[k], "'"))
  }

  # per-cell totals from the counts, where colData did not bring them
  for (a in names(so@assays)) {
    cnt <- so@assays[[a]]@counts
    if (!length(cnt)) next
    if (!paste0("nCount_", a) %in% colnames(so@meta.data))
      so@meta.data[[paste0("nCount_", a)]] <- unname(Matrix::colSums(cnt))
    if (!paste0("nFeature_", a) %in% colnames(so@meta.data))
      so@meta.data[[paste0("nFeature_", a)]] <- unname(Matrix::colSums(cnt > 0))
  }

  # a SpatialExperiment's coordinates, as two meta.data columns
  if (methods::is(object, "SpatialExperiment") &&
      requireNamespace("SpatialExperiment", quietly = TRUE)) {
    xy <- as.matrix(SpatialExperiment::spatialCoords(object))
    if (ncol(xy) >= 2) {
      cn <- colnames(xy)[1:2]
      if (is.null(cn)) cn <- c("x", "y")
      cn[blank(cn)] <- c("x", "y")[blank(cn)]
      cn <- make.unique(c(colnames(so@meta.data), cn))[ncol(so@meta.data) + 1:2]
      so@meta.data[[cn[1]]] <- as.numeric(xy[, 1])
      so@meta.data[[cn[2]]] <- as.numeric(xy[, 2])
      so@misc$spatial_coords <- cn
    }
  }

  message("Read the ", class(object)[1], " as a Seurat object: assay ", main,
          " (", if (length(so[[main]]@counts)) "counts, ", "data)",
          if (length(so@assays) > 1)
            paste0(" + ", paste(setdiff(names(so@assays), main), collapse = ", ")),
          if (length(so@reductions))
            paste0("; reductions: ", paste(names(so@reductions), collapse = ", ")),
          if (length(so@misc$spatial_coords))
            paste0("; spatial coordinates: ",
                   paste(so@misc$spatial_coords, collapse = ", ")),
          "; identities: ",
          if (has_id) "colData 'ident'" else "none (one group, \"all cells\")",
          if (length(notes)) paste0("\n  - ", notes, collapse = ""))
  so
}
