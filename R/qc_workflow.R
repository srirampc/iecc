
qcstat_dir <- function(dirx) {
    dfx <- DropletUtils::read10xCounts(dirx)
    cxnames <- SingleCellExperiment::colData(dfx)[, "Barcode"]
    stopifnot(dim(dfx)[2] == length(cxnames))
    colnames(dfx) <- cxnames
    per_cell <- scater::perCellQCMetrics(dfx,
                         subset = list(MCG = grep("AT[MC]G", rownames(dfx))))
    per_feat <- scater::perFeatureQCMetrics(dfx)
    libsize_mads <- scater::isOutlier(per_cell$sum, nmads = 3, type = "lower",
                                      log = FALSE)
    genects_mads <- scater::isOutlier(per_cell$detected, nmads = 3,
                                      type = "lower", log = FALSE)

    # Should feat_cell_cts <- per_feat$detected * dim(dfx)[2] / 100
    feat_cell_mean <- per_feat$mean >= 1

    libsize_95p <- per_cell$sum < (quantile(per_cell$sum, 0.95) * 0.05)
    genects_99p <- per_cell$detected < (quantile(per_cell$detected, 0.99) *
                                            0.05)

    mcg_nmads <- scater::isOutlier(per_cell$subsets_MCG_percent, nmads = 3,
                                   typ = "higher")
    mcg_5p <- per_cell$subsets_MCG_percent > 5
    mcg_4p <- per_cell$subsets_MCG_percent > 4
    mcg_3p <- per_cell$subsets_MCG_percent > 3
    c(total_cells = dim(dfx)[2], libsize_mads = sum(libsize_mads),
      genects_mads = sum(genects_mads), libsize_95p = sum(libsize_95p),
      genects_99p = sum(genects_99p), mcg_nmads = sum(mcg_nmads),
      mcg_5p = sum(mcg_5p), mcg_4p = sum(mcg_4p), mcg_3p = sum(mcg_3p),
      total_features = dim(dfx)[1], feat_cell_mean = sum(feat_cell_mean))

}

get_qcstats <- function(outfile, indirs) {
    print(outfile)
    print(indirs)
    qcl <- lapply(indirs, qcstat_dir)
    qdf <- t(as.data.frame(qcl))
    rownames(qdf) <- indirs
    write.table(qdf, outfile, sep = "\t", quote = FALSE)
}


mcg_cell_filter <- function(dfx, print = T) {
    mcg_sub_list <- grep("^AT[MC]G", rownames(dfx))
    if (length(mcg_sub_list) == 0)
        mcg_sub_list <- grep("^MT-", SingleCellExperiment::rowData(dfx)$Symbol)
    if (length(mcg_sub_list) == 0) {
        if (print)
            cat(" ", "no mt cells")
       return(rep(TRUE, dim(dfx)[1]))
    }
    per_cell <- scater::perCellQCMetrics(dfx,
                         subset = list(MCG = mcg_sub_list))
    mcgpct <- per_cell$subsets_MCG_percent
    log_mcg <- log10(mcgpct)
    if (print)
        cat(" ", log_mcg)
    # Backup if required: log_mcgf <- log_mcg
    log_mcg <- log_mcg[log_mcg > -2.3]
    mcg_mad <- mad(log_mcg)
    mcg_med <- median(log_mcg)
    mcg_3madsp <- mcg_med + 3 * mcg_mad
    mcg_threshold <- min(5, 10^mcg_3madsp)
    if (print)
        cat(" ", mcg_threshold)
    (mcgpct > mcg_threshold)
}

ngenes_cell_filter_lb <- function(dfx, print = T) {
    per_cell <- scater::perCellQCMetrics(dfx,
                         subset = list(MCG = grep("AT[MC]G", rownames(dfx))))
    ngenes <- per_cell$detected
    log_ngenes <- log10(ngenes)
    ngenes_mad <- mad(log_ngenes)
    ngenes_med <- median(log_ngenes)
    ngenes_1mads <- ngenes_med - ngenes_mad
    if (print)
        cat(" ", 10^ngenes_1mads)
    (log_ngenes < ngenes_1mads)
}

ngenes_cell_filter_ub <- function(dfx, print = T) {
    per_cell <- scater::perCellQCMetrics(dfx,
                         subset = list(MCG = grep("AT[MC]G", rownames(dfx))))
    ngenes <- per_cell$detected
    log_ngenes <- log10(ngenes)
    ngenes_mad <- mad(log_ngenes)
    ngenes_med <- median(log_ngenes)
    ngenes_3madsp <- ngenes_med + (3 * ngenes_mad)
    if (print)
        cat(" ", 10^ngenes_3madsp)
    (log_ngenes > ngenes_3madsp)
}

logcounts_cell_filter <- function(dfx, print = T) {
    per_cell <- scater::perCellQCMetrics(dfx,
                         subset = list(MCG = grep("AT[MC]G", rownames(dfx))))
    libsize <- per_cell$sum
    log_libsize <- log10(libsize)
    lsize_mad <- mad(log_libsize)
    lsize_med <- median(log_libsize)
    lsize_1mads <- lsize_med - lsize_mad
    if (print)
        cat(" ", 10^lsize_1mads)
    (log_libsize < lsize_1mads)
}

avgcounts_cell_filter <- function(dfx, print = T) {
    per_cell <- scater::perCellQCMetrics(dfx,
                         subset = list(MCG = grep("AT[MC]G", rownames(dfx))))
    libmean <- per_cell$sum / dim(dfx)[2]
    log_libmean <- log10(libmean)
    lmean_mad <- mad(log_libmean)
    lmean_med <- median(log_libmean)
    lmean_1mads <- lmean_med - lmean_mad
    if (print)
        cat(" ", 10^lmean_1mads)
    (log_libmean < lmean_1mads)
}

avg_reads_feat_filter <- function(dfx, print = T) {
    per_feat <- scater::perFeatureQCMetrics(dfx)
    featavg <- per_feat$mean
    log_featavg <- log10(featavg)

    xhist <- hist(log_featavg, breaks = 120, plot = FALSE)

    xrange <- (xhist$mids < -1) & (xhist$mids > -4) & (xhist$density > 0.05)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    if (print)
        cat(" ", 10^xrnmidv)
    (log_featavg <= xrnmidv)
}


apply_cell_filters <- function(dfx, print = T) {
    mcg_drop <- mcg_cell_filter(dfx, print)
    ngenes_lb_drop <- ngenes_cell_filter_lb(dfx, print)
    ngenes_ub_drop <- ngenes_cell_filter_ub(dfx, print)
    # If needed avgcts_drop <- avgcounts_cell_filter(dfx, print)
    logcts_drop <- logcounts_cell_filter(dfx, print)
    all_drop <- mcg_drop | ngenes_lb_drop | ngenes_ub_drop | logcts_drop
    dfx[, !all_drop]
}

apply_gene_filters <- function(dfx, print = T) {
    feat_drop <- avg_reads_feat_filter(dfx, print)
    dfx[!feat_drop, ]
}

apply_qc <- function(expt_full_dir_path, include_genes_file,
                     exclude_genes_file) {
    dfx <- DropletUtils::read10xCounts(expt_full_dir_path)
    print(dfx)
    cat("Read 10x data", dim(dfx)[1], dim(dfx)[2], rownames(dfx)[1:5], "\n")
    cxnames <- SingleCellExperiment::colData(dfx)[, "Barcode"]
    stopifnot(dim(dfx)[2] == length(cxnames))
    colnames(dfx) <- cxnames
    dfx <- apply_cell_filters(dfx, FALSE)
    cat("After cell filters", dim(dfx)[1], dim(dfx)[2], "\n")
    dfx <- apply_gene_filters(dfx, FALSE)
    cat("After gene filters", dim(dfx)[1], dim(dfx)[2], "\n")
    if (!is.null(include_genes_file) && !is.na(include_genes_file)) {
        gnames <- as.character(rownames(dfx))
        inc_df <- read.table(include_genes_file, header = TRUE,
                             stringsAsFactors = FALSE)
        inc_flag <- (gnames %in% inc_df[, "ID"])
        dfx <- dfx[inc_flag, ]
    }
    if (!is.null(exclude_genes_file) && !is.na(exclude_genes_file)) {
        gnames <- as.character(rownames(dfx))
        exc_df <- read.table(exclude_genes_file, header = TRUE,
                             stringsAsFactors = FALSE)
        exc_drop <- !(gnames %in% exc_df[, "ID"])
        dfx <- dfx[exc_drop, ]
    }
    dfx
}

qc_normalize <- function(expt_full_dir_path, include_genes_file,
                         exclude_genes_file, qc_option) {
  if (qc_option == "scnorm") {
        cat("Normalize with scnorm \n")
        scnorm_normalize(apply_qc(expt_full_dir_path, include_genes_file,
                                 exclude_genes_file))
    } else if (qc_option == "scater") {
        cat("Normalize with scater \n")
        scater_normalize(apply_qc(expt_full_dir_path, include_genes_file,
                                exclude_genes_file))
    } else if (qc_option == "scran") {
        cat("Normalize with scran \n")
        scran_normalize(apply_qc(expt_full_dir_path, include_genes_file,
                                exclude_genes_file))
    } else if (qc_option == "edger-rle") {
        cat("Normalize with edger RLE \n")
        edger_rle_normalize(apply_qc(expt_full_dir_path, include_genes_file,
                                exclude_genes_file))
    } else if (qc_option == "edger-tmm") {
        cat("Normalize with edger TMM \n")
        edger_tmm_normalize(apply_qc(expt_full_dir_path, include_genes_file,
                                exclude_genes_file))
    } else if (qc_option == "edger-uq") {
        cat("Normalize with edger UpperQuartile \n")
        edger_uq_normalize(apply_qc(expt_full_dir_path, include_genes_file,
                                exclude_genes_file))
    }
}

apply_qc_matrix <- function(expt_full_dir_path, include_genes_file,
                            exclude_genes_file) {
    dfx <- apply_qc(expt_full_dir_path, include_genes_file, exclude_genes_file)
    ctmtx <- SingleCellExperiment::counts(dfx)
    print(dim(ctmtx))
    rownames(ctmtx) <- rownames(dfx)
    #Check if reqd?: colnames(ctmtx) <- 1:dim(dfx)[2]
    colnames(ctmtx) <- SingleCellExperiment::colData(dfx)[, "Barcode"]
    ctmtx
}

qc_normalize_matrix <- function(expt_full_dir_path, include_genes_file,
    exclude_genes_file, qc_option) {
    dfx <- qc_normalize(expt_full_dir_path, include_genes_file,
                        exclude_genes_file, qc_option)
    ctmtx <- SingleCellExperiment::counts(dfx)
    print(dim(ctmtx))
    rownames(ctmtx) <- rownames(dfx)
    #Check if reqd? colnames(ctmtx) <- 1:dim(dfx)[2]
    colnames(ctmtx) <- SingleCellExperiment::colData(dfx)[, "Barcode"]
    ctmtx
}

#' @export
qc_apply_filter_dirs <- function(out_dir, out_prefix, in_base_dir, in_dirs,
    image_option, inc_file, exc_file) {

    cat("DIR", "NGENES", "NCELLS", "MCG_UB", "MCG_CELLS", "MCG_PCT",
        "NGENES_LB", "NGENES_LB_CELLS", "NGENES_LB_PCT", "NGENES_UB",
        "NGENES_UB_CELLS", "NGENES_UB_PCT", "AVGCTS_LB", "AVGCTS_CELS",
        "AVGCTS_PCT", "ALL_CELLS", "ALL_PCT", "FEAT_FILT", "FEAT_PCT")

    if (!is.null(inc_file) && !is.na(inc_file))
        cat(" ", "CODING_FILT", "CODING_PCT")

    if (!is.null(exc_file) && !is.na(exc_file))
        cat(" ", "PROTOPLAST_FILT", "PROTOPLAST_PCT")

    cat(" ", "NGENES_FINAL", "NCELLS_FINAL", "\n")

    for (dx in in_dirs) {
        dirx <- paste(in_base_dir, dx, sep = "/")
        dfx <- DropletUtils::read10xCounts(dirx)
        cxnames <- SingleCellExperiment::colData(dfx)[, "Barcode"]
        stopifnot(dim(dfx)[2] == length(cxnames))
        colnames(dfx) <- cxnames
        cat(dirx, dim(dfx)[1], dim(dfx)[2])
        nlength <- dim(dfx)[2]
        nfeatures <- dim(dfx)[1]

        plot_cells_hist(dfx, dx, "-before-drop", out_dir, out_prefix,
                        image_option)

        mcg_drop <- mcg_cell_filter(dfx)
        ngenes_lb_drop <- ngenes_cell_filter_lb(dfx)
        ngenes_ub_drop <- ngenes_cell_filter_ub(dfx)
        # If needed avgcts_drop <- avgcounts_cell_filter(dfx)
        logcts_drop <- logcounts_cell_filter(dfx)


        # If needed all_lb_drop = mcg_drop | ngenes_lb_drop | avgcts_drop
        all_drop <- mcg_drop | ngenes_lb_drop | ngenes_ub_drop | logcts_drop

        cat(" ", sum(mcg_drop), sum(mcg_drop) * 100 / nlength)
        cat(" ", sum(ngenes_lb_drop), sum(ngenes_lb_drop) * 100 / nlength)
        cat(" ", sum(ngenes_ub_drop), sum(ngenes_ub_drop) * 100 / nlength)
        # If needed : cat(" ", sum(avgcts_drop), sum(avgcts_drop)*100/nlength)
        cat(" ", sum(logcts_drop), sum(logcts_drop) * 100 / nlength)
        cat(" ", sum(all_drop), sum(all_drop) * 100 / nlength)
        dfx4 <- dfx[, !all_drop]

        feat_drop <- avg_reads_feat_filter(dfx)
        dfx4 <- dfx4[!feat_drop, ]
        plot_cells_hist(dfx4, dx, "-after-all-drop-", out_dir, out_prefix,
            image_option)

        cat(" ", sum(feat_drop), sum(feat_drop) * 100 / nfeatures)

        if (!is.null(inc_file) && !is.na(inc_file)) {
            gnames <- as.character(rownames(dfx4))
            gdf <- read.table(inc_file, header = TRUE, stringsAsFactors = FALSE)
            coding_drop <- !(gnames %in% gdf$ID)
            dfx4 <- dfx4[!coding_drop, ]
            cat(" ", sum(coding_drop), sum(coding_drop) * 100 / nfeatures)
        }

        if (!is.null(exc_file) && !is.na(exc_file)) {
            gnames <- as.character(rownames(dfx4))
            pdf <- read.table(exc_file, header = TRUE, stringsAsFactors = FALSE)
            protoplast_drop <- (gnames %in% pdf$ID)
            dfx4 <- dfx4[!protoplast_drop, ]
            cat(" ", sum(protoplast_drop),
                sum(protoplast_drop) * 100 / nfeatures)
        }
        cat(" ", dim(dfx4)[1], dim(dfx4)[2])

        ncell_list <- 1:nlength
        filter_list <- list(ncell_list[mcg_drop], ncell_list[ngenes_ub_drop |
            ngenes_lb_drop], ncell_list[logcts_drop])
        filter_names <- c("MCG filter", "Genes filter", "Counts filter")
        venn_fname <- paste(out_dir, dx, paste(out_prefix, "-filter-venn.png",
            sep = ""), sep = "/")
        filter_venn(filter_list, filter_names, venn_fname, image_option)

        cat("\n")
    }
}
