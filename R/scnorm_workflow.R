
scnorm_count_depth_plot <- function(dfx, fname) {
    conditions <- rep(c(1), each = dim(dfx)[2])
    if (endsWith(fname, "png")) {
        png(file = fname)
    } else {
        pdf(file = fname)
    }
    plotCountDepth(Data = dfx, NormalizedData = dfx.CPM,
                   Conditions = conditions)
    dev.off()
}


scnorm_normalize <- function(dfx) {
    conditions <- rep(c(1), each = dim(dfx)[2])
    ncx <- if (parallel::detectCores() < 8) {
             1
        } else {
             4
        }
    dfx <- SCnorm::SCnorm(Data = dfx, Conditions = conditions,
                          NCores = ncx)
    dfx <- scater::logNormCounts(dfx)
    dfx
}

scnorm_normalize_dir <- function(out_dir, out_prefix, in_base_dir, dirx,
                                 plot = FALSE, image.option = "png") {
    rdx <- paste(in_base_dir, dirx, sep = "/")
    dfx <- DropletUtils::read10xCounts(rdx)
    cat("Processing ... ", dirx)

    if (plot == TRUE) {
        dfx2 <- scater::logNormCounts(dfx)
        fname <- paste(out_dir, dirx, paste(out_prefix,
                "-seurat-scatter-before.", image.option, sep = ""), sep = "/")
        ctmtx <- SingleCellExperiment::counts(dfx2)
        rownames(ctmtx) <- rownames(dfx2)
        colnames(ctmtx) <- seq_len(dim(dfx2)[2])
        scrj <- Seurat::CreateSeuratObject(counts = ctmtx, project = dirx)
        seurat_fscatter(scrj, fname)
    }

    dfx <- apply_cell_filters(dfx, FALSE)
    dfx <- apply_gene_filters(dfx, FALSE)
    dfx <- scnorm_normalize(dfx)

    if (plot == TRUE) {
        fname <- paste(out_dir, dirx, paste(out_prefix, "-count-depth-after.",
            image.option, sep = ""), sep = "/")
        scnorm_count_depth_plot(dfx, fname)
        fname <- paste(out_dir, dirx, paste(out_prefix,
            "-seurat-scatter-after.", image.option, sep = ""), sep = "/")
        ctmtx <- SingleCellExperiment::counts(dfx)
        rownames(ctmtx) <- rownames(dfx)
        colnames(ctmtx) <- seq_len(dim(dfx)[2])
        scrj <- Seurat::CreateSeuratObject(counts = ctmtx, project = dirx)
        seurat_fscatter(scrj, fname)
    }
    cat("\n")
    dfx
}

#' @export
scnorm_normalize_dirs <- function(in_base_dir, data_file, out_dir,
                                  out_prefix, plot, image_option) {
    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    expt_dir_paths <- data_df[, "dir.paths"]
    # if needed short.names <- data.df$short.names
    # if needed project.names <- data.df$project.names
    plot <- as.logical(plot)

    for (dirx in expt_dir_paths) {
        scnorm_normalize_dir(out_dir, out_prefix, in_base_dir, dirx, plot,
            image_option)
    }
}
