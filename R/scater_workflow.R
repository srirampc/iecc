
scater_variance_plot <- function(dfx, fname) {
    dec <- scater::modelGeneVar(dfx)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    plot(dec$mean, dec$total, xlab = "Mean log-expression", ylab = "Variance")
    curve(metadata(dec)$trend(x), col = "blue", add = TRUE)
    dev.off()
}

scater_normalize <- function(dfx) {
    dfx <- scater::logNormCounts(dfx)
    dfx
}


scater_normalize_dir <- function(out_dir, out_prefix, in_base_dir, dirx,
    plot = FALSE, image.option = "png") {
    rdx <- paste(in_base_dir, dirx, sep = "/")
    dfx <- DropletUtils::read10xCounts(rdx)

    cat("Processing ", dirx)

    if (plot == TRUE) {
        dfx2 <- scater::logNormCounts(dfx)
        fname <- paste(out_dir, dirx, paste(out_prefix, "-variance-before.",
            image.option, sep = ""), sep = "/")
        scater_variance_plot(dfx2, fname)
        fname <- paste(out_dir, dirx, paste(out_prefix,
                "-seurat-scatter-before.", image.option, sep = ""), sep = "/")
        ctmtx <- SingleCellExperiment::counts(dfx2)
        rownames(ctmtx) <- rownames(dfx2)
        #Check if reqd? colnames(ctmtx) <- 1:dim(dfx2)[2]
        colnames(ctmtx) <- SingleCellExperiment::colData(dfx2)[, "Barcode"]
        scrj <- Seurat::CreateSeuratObject(counts = ctmtx, project = dirx)
        seurat_fscatter(scrj, fname)
    }

    dfx <- apply_cell_filters(dfx, F)
    dfx <- apply_gene_filters(dfx, F)
    dfx <- scater_normalize(dfx)

    if (plot == TRUE) {
        fname <- paste(out_dir, dirx, paste(out_prefix, "-variance-after.",
            image.option, sep = ""), sep = "/")
        scater_variance_plot(dfx, fname)
        fname <- paste(out_dir, dirx, paste(out_prefix,
            "-seurat-scatter-after.", image.option, sep = ""), sep = "/")
        ctmtx <- SingleCellExperiment::counts(dfx)
        rownames(ctmtx) <- rownames(dfx)
        #Check if reqd? colnames(ctmtx) <- 1:dim(dfx)[2]
        colnames(ctmtx) <- SingleCellExperiment::colData(dfx2)[, "Barcode"]
        scrj <- Seurat::CreateSeuratObject(counts = ctmtx, project = dirx)
        seurat_fscatter(scrj, fname)
    }
    cat("\n")
    dfx
}

#' @export
scater_normalize_dirs <- function(in_base_dir, data_file, out_dir, out_prefix,
    plot, image_option) {
    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    expt_dir_paths <- data_df[, "dir.paths"]
    # if needed short.names <- data.df$short.names
    # if needed project.names <- data.df$project.names
    plot <- as.logical(plot)

    for (dirx in expt_dir_paths) {
        scater_normalize_dir(out_dir, out_prefix, in_base_dir, dirx, plot,
            image_option)
    }
}
