
qcstat_dir <- function(dirx) {
    dfx <- DropletUtils::read10xCounts(dirx)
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


plot_mcg_hist <- function(per_cell, dirx, fname) {
    mcgpct <- per_cell$subsets_MCG_percent
    log_mcg <- log10(mcgpct)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    # TODO: Why -2.3 though ?
    log_mcg <- log_mcg[log_mcg > -2.3]
    # Should mcg_nmads <- scater::isOutlier(log_mcg, nmads = 3, typ = "higher")
    mcg_mad <- mad(log_mcg)
    mcg_med <- median(log_mcg)
    mcg_3mads <- mcg_med - 3 * mcg_mad
    mcg_2mads <- mcg_med - 2 * mcg_mad
    mcg_1mads <- mcg_med - mcg_mad
    mcg_3madsp <- mcg_med + 3 * mcg_mad
    mcg_2madsp <- mcg_med + 2 * mcg_mad
    mcg_1madsp <- mcg_med + mcg_mad
    hist(log_mcg, breaks = 200, xlab = expression(Log[10] ~ "MCG %"),
         ylab = "No. cells", main = dirx)
    abline(v = mcg_3mads, col = "red", lwd = 2)
    abline(v = mcg_2mads, col = "blue", lwd = 2)
    abline(v = mcg_1mads, col = "purple", lwd = 2)
    abline(v = mcg_med, col = "darkgreen", lwd = 2)
    abline(v = mcg_3madsp, col = "red", lwd = 2)
    abline(v = mcg_2madsp, col = "blue", lwd = 2)
    abline(v = mcg_1madsp, col = "purple", lwd = 2)
    dev.off()
    10 ^ mcg_3madsp
}

plot_feat_counts_hist <- function(per_feat, dfx, dirx, fname) {
    featcts <- per_feat$detected * dim(dfx)[2] / 100
    log_featcts <- log10(featcts)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(log_featcts, breaks = 120, xlab = expression(Log[10] ~
        "No. cells"), ylab = "No. genes", main = dirx, prob = TRUE)
    lines(density(log_featcts), col = "blue", lwd = 2)
    xrange <- (xhist$mids < 2) & (xhist$mids > 0) & (xhist$counts > 0)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    abline(v = xrnmidv, col = "red", lwd = 2)
    dev.off()

    10 ^ xrnmidv
}

plot_feat_avg_hist <- function(per_feat, dirx, fname, midv = TRUE) {
    featavg <- per_feat$mean
    log_featavg <- log10(featavg)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(log_featavg, breaks = 120, xlab = expression(Log[10] ~
        "Avg. No. Reads"), ylab = "Prob. No. cells", main = dirx, prob = TRUE)
    lines(density(log_featavg), col = "blue", lwd = 2)
    xrange <- (xhist$mids < -1) & (xhist$mids > -4) & (xhist$density >
        0.05)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    if (midv == TRUE) {
        abline(v = xrnmidv, col = "red")
    }
    dev.off()
}

plot_counts_avg_hist <- function(per_cell, dfx, dirx, fname) {
    libmean <- per_cell$sum / dim(dfx)[2]
    png(file = fname)
    libmean <- libmean[libmean <= 10]
    lmean_mad <- mad(libmean)
    lmean_med <- median(libmean)
    lmean_mean <- mean(libmean)
    lmean_dev <- sd(libmean)
    lmean_3mads <- lmean_med - 3 * lmean_mad
    lmean_2mads <- lmean_med - 2 * lmean_mad
    lmean_1mads <- lmean_med - lmean_mad
    lmean_3madsp <- lmean_med + 3 * lmean_mad
    lmean_2madsp <- lmean_med + 2 * lmean_mad
    lmean_1madsp <- lmean_med + lmean_mad
    lmean_3sds <- lmean_mean - 3 * lmean_dev
    lmean_2sds <- lmean_mean - 2 * lmean_dev
    lmean_1sds <- lmean_mean - lmean_dev
    lmean_3sdsp <- lmean_mean + 3 * lmean_dev
    lmean_2sdsp <- lmean_mean + 2 * lmean_dev
    lmean_1sdsp <- lmean_mean + lmean_dev
    hist(libmean, breaks = 120, xlab = expression("Avg. No. Reads < 10"),
        ylab = "No. cells", main = dirx, prob = FALSE)
    abline(v = lmean_3mads, col = "red", lwd = 2)
    abline(v = lmean_2mads, col = "blue", lwd = 2)
    abline(v = lmean_1mads, col = "purple", lwd = 2)
    abline(v = lmean_med, col = "darkgreen", lwd = 2)
    abline(v = lmean_3madsp, col = "red", lwd = 2)
    abline(v = lmean_2madsp, col = "blue", lwd = 2)
    abline(v = lmean_1madsp, col = "purple", lwd = 2)

    # Additional!
    abline(v = lmean_3sds, col = "red", lwd = 2, lty = 2)
    abline(v = lmean_2sds, col = "blue", lwd = 2, lty = 2)
    abline(v = lmean_1sds, col = "purple", lwd = 2, lty = 2)
    abline(v = lmean_mean, col = "darkgreen", lwd = 2, lty = 2)
    abline(v = lmean_3sdsp, col = "red", lwd = 2, lty = 2)
    abline(v = lmean_2sdsp, col = "blue", lwd = 2, lty = 2)
    abline(v = lmean_1sdsp, col = "purple", lwd = 2, lty = 2)
    dev.off()
}

plot_logcounts_hist <- function(per_cell, dfx, dirx, fname,
                                print_values = TRUE) {
    libsize <- per_cell$sum
    log_libsize <- log10(libsize)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    # Backup with log_libsizef <- log_libsize
    # Should log_libsize be log_libsize[log_libsize < 1] ?
    lsize_mad <- mad(log_libsize)
    lsize_med <- median(log_libsize)
    lsize_mean <- mean(log_libsize)
    lsize_dev <- sd(log_libsize)
    lsize_3mads <- lsize_med - 3 * lsize_mad
    lsize_2mads <- lsize_med - 2 * lsize_mad
    lsize_1mads <- lsize_med - lsize_mad
    lsize_3madsp <- lsize_med + 3 * lsize_mad
    lsize_2madsp <- lsize_med + 2 * lsize_mad
    lsize_1madsp <- lsize_med + lsize_mad
    lsize_3sds <- lsize_mean - 3 * lsize_dev
    lsize_2sds <- lsize_mean - 2 * lsize_dev
    lsize_1sds <- lsize_mean - lsize_dev
    lsize_3sdsp <- lsize_mean + 3 * lsize_dev
    lsize_2sdsp <- lsize_mean + 2 * lsize_dev
    lsize_1sdsp <- lsize_mean + lsize_dev
    nlength <- length(log_libsize)
    if (print_values == TRUE) {
        cat("Log Avg counts ", "median : ", 10 ^ lsize_med, 10 ^ lsize_mad,
            "LB avg cts: ", 10 ^ lsize_1mads, "UB avg cts: ", 10 ^ lsize_3madsp,
            "LB ncells:", sum(log_libsizef > lsize_1mads), sum(log_libsizef >
                lsize_1mads) * 100 / nlength, "UB ncells:", sum(log_libsizef <
                lsize_3madsp), sum(log_libsizef < lsize_3madsp) * 100 / nlength,
            "UB+LB ncells:", sum(log_libsizef < lsize_3madsp & log_libsizef >
                lsize_1mads), sum(log_libsizef < lsize_3madsp & log_libsizef >
                lsize_1mads) * 100 / nlength, "\n")
    }
    hist(log_libsize, breaks = 120,
         xlab = expression(Log[10] ~ "Avg. No. Reads"),
         ylab = "No. cells", main = dirx, prob = FALSE)
    abline(v = lsize_3mads, col = "red", lwd = 2)
    abline(v = lsize_2mads, col = "blue", lwd = 2)
    abline(v = lsize_1mads, col = "purple", lwd = 2)
    abline(v = lsize_med, col = "darkgreen", lwd = 2)
    abline(v = lsize_3madsp, col = "red", lwd = 2)
    abline(v = lsize_2madsp, col = "blue", lwd = 2)
    abline(v = lsize_1madsp, col = "purple", lwd = 2)

    # Additional!
    abline(v = lsize_3sds, col = "red", lwd = 2, lty = 2)
    abline(v = lsize_2sds, col = "blue", lwd = 2, lty = 2)
    abline(v = lsize_1sds, col = "purple", lwd = 2, lty = 2)
    abline(v = lsize_mean, col = "darkgreen", lwd = 2, lty = 2)
    abline(v = lsize_3sdsp, col = "red", lwd = 2, lty = 2)
    abline(v = lsize_2sdsp, col = "blue", lwd = 2, lty = 2)
    abline(v = lsize_1sdsp, col = "purple", lwd = 2, lty = 2)
    dev.off()
    lsize_3madsp
}



plot_counts_logavg_hist <- function(per_cell, dfx, dirx, fname,
                                    print_values = TRUE) {
    libmean <- per_cell$sum / dim(dfx)[2]
    log_libmean <- log10(libmean)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    # backup log_libmeanf <- log_libmean
    # Should log_libmean be log_libmean[log_libmean < 1]
    lmean_mad <- mad(log_libmean)
    lmean_med <- median(log_libmean)
    lmean_mean <- mean(log_libmean)
    lmean_dev <- sd(log_libmean)
    lmean_3mads <- lmean_med - 3 * lmean_mad
    lmean_2mads <- lmean_med - 2 * lmean_mad
    lmean_1mads <- lmean_med - lmean_mad
    lmean_3madsp <- lmean_med + 3 * lmean_mad
    lmean_2madsp <- lmean_med + 2 * lmean_mad
    lmean_1madsp <- lmean_med + lmean_mad
    lmean_3sds <- lmean_mean - 3 * lmean_dev
    lmean_2sds <- lmean_mean - 2 * lmean_dev
    lmean_1sds <- lmean_mean - lmean_dev
    lmean_3sdsp <- lmean_mean + 3 * lmean_dev
    lmean_2sdsp <- lmean_mean + 2 * lmean_dev
    lmean_1sdsp <- lmean_mean + lmean_dev
    nlength <- length(log_libmean)
    if (print_values == TRUE) {
        cat("Log Avg counts ", "median : ", 10 ^ lmean_med, 10 ^ lmean_mad,
            "LB avg cts: ", 10 ^ lmean_1mads, "UB avg cts: ", 10 ^ lmean_3madsp,
            "LB ncells:", sum(log_libmeanf > lmean_1mads), sum(log_libmeanf >
                lmean_1mads) * 100 / nlength, "UB ncells:", sum(log_libmeanf <
                lmean_3madsp), sum(log_libmeanf < lmean_3madsp) * 100 / nlength,
            "UB+LB ncells:", sum(log_libmeanf < lmean_3madsp & log_libmeanf >
                lmean_1mads), sum(log_libmeanf < lmean_3madsp & log_libmeanf >
                lmean_1mads) * 100 / nlength, "\n")
    }
    hist(log_libmean, breaks = 120,
         xlab = expression(Log[10] ~ "Avg. No. Reads"),
         ylab = "No. cells", main = dirx, prob = FALSE)
    abline(v = lmean_3mads, col = "red", lwd = 2)
    abline(v = lmean_2mads, col = "blue", lwd = 2)
    abline(v = lmean_1mads, col = "purple", lwd = 2)
    abline(v = lmean_med, col = "darkgreen", lwd = 2)
    abline(v = lmean_3madsp, col = "red", lwd = 2)
    abline(v = lmean_2madsp, col = "blue", lwd = 2)
    abline(v = lmean_1madsp, col = "purple", lwd = 2)

    # Additional!
    abline(v = lmean_3sds, col = "red", lwd = 2, lty = 2)
    abline(v = lmean_2sds, col = "blue", lwd = 2, lty = 2)
    abline(v = lmean_1sds, col = "purple", lwd = 2, lty = 2)
    abline(v = lmean_mean, col = "darkgreen", lwd = 2, lty = 2)
    abline(v = lmean_3sdsp, col = "red", lwd = 2, lty = 2)
    abline(v = lmean_2sdsp, col = "blue", lwd = 2, lty = 2)
    abline(v = lmean_1sdsp, col = "purple", lwd = 2, lty = 2)
    dev.off()
    lmean_3madsp
}

plot_counts_logavg_hist2 <- function(per_cell, lmean_3madsp, dfx, dirx,
    fname) {
    libmean <- per_cell$sum / dim(dfx)[2]
    log_libmean <- log10(libmean)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    log_libmean <- log_libmean[log_libmean < lmean_3madsp]
    lmean_mad <- mad(log_libmean)
    lmean_med <- median(log_libmean)
    lmean_mean <- mean(log_libmean)
    lmean_dev <- sd(log_libmean)
    lmean_3mads <- lmean_med - 3 * lmean_mad
    lmean_2mads <- lmean_med - 2 * lmean_mad
    lmean_1mads <- lmean_med - lmean_mad
    lmean_3madsp <- lmean_med + 3 * lmean_mad
    lmean_2madsp <- lmean_med + 2 * lmean_mad
    lmean_1madsp <- lmean_med + lmean_mad
    lmean_3sds <- lmean_mean - 3 * lmean_dev
    lmean_2sds <- lmean_mean - 2 * lmean_dev
    lmean_1sds <- lmean_mean - lmean_dev
    lmean_3sdsp <- lmean_mean + 3 * lmean_dev
    lmean_2sdsp <- lmean_mean + 2 * lmean_dev
    lmean_1sdsp <- lmean_mean + lmean_dev
    hist(log_libmean, breaks = 120,
         xlab = expression(Log[10] ~ "Avg. No. Reads"),
         ylab = "No. cells", main = dirx, prob = FALSE)
    abline(v = lmean_3mads, col = "red", lwd = 2)
    abline(v = lmean_2mads, col = "blue", lwd = 2)
    abline(v = lmean_1mads, col = "purple", lwd = 2)
    abline(v = lmean_med, col = "darkgreen", lwd = 2)
    abline(v = lmean_3madsp, col = "red", lwd = 2)
    abline(v = lmean_2madsp, col = "blue", lwd = 2)
    abline(v = lmean_1madsp, col = "purple", lwd = 2)

    # additional!
    abline(v = lmean_3sds, col = "red", lwd = 2, lty = 2)
    abline(v = lmean_2sds, col = "blue", lwd = 2, lty = 2)
    abline(v = lmean_1sds, col = "purple", lwd = 2, lty = 2)
    abline(v = lmean_mean, col = "darkgreen", lwd = 2, lty = 2)
    abline(v = lmean_3sdsp, col = "red", lwd = 2, lty = 2)
    abline(v = lmean_2sdsp, col = "blue", lwd = 2, lty = 2)
    abline(v = lmean_1sdsp, col = "purple", lwd = 2, lty = 2)
    dev.off()
}

plot_ngenes <- function(per_cell, dirx, fname, print_values = TRUE) {
    ngenes <- per_cell$detected
    log_ngenes <- log10(ngenes)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    log_ngenesf <- log_ngenes
    # should ngenes_nmad <- scater::isOutlier(log_ngenes, nmads = 3,
    #                                         typ = "higher")
    ngenes_mad <- mad(log_ngenes)
    ngenes_med <- median(log_ngenes)
    ngenes_3mads <- ngenes_med - 3 * ngenes_mad
    ngenes_2mads <- ngenes_med - 2 * ngenes_mad
    ngenes_1mads <- ngenes_med - ngenes_mad
    ngenes_3madsp <- ngenes_med + 3 * ngenes_mad
    ngenes_2madsp <- ngenes_med + 2 * ngenes_mad
    ngenes_1madsp <- ngenes_med + ngenes_mad
    nlength <- length(log_ngenesf)
    if (print_values == TRUE) {
        cat("Log Ngenes : ", "Median:", 10 ^ ngenes_med, 10 ^ ngenes_mad,
            "lB ngenes : ",  10 ^ ngenes_1mads,
            "uB ngenes : ", 10 ^ ngenes_3madsp,
            "LB no. cells", sum(log_ngenesf > ngenes_1mads),
            sum(log_ngenesf > ngenes_1mads) * 100 / nlength,
            "UB no. cells: ", sum(log_ngenesf < ngenes_3madsp),
            sum(log_ngenesf < ngenes_3madsp) * 100 / nlength,
            "LB+UB no. cells: ",
            sum(log_ngenesf < ngenes_3madsp & log_ngenesf > ngenes_1mads),
            sum(log_ngenesf < ngenes_3madsp &
                    log_ngenesf > ngenes_1mads) / nlength,
            "\n")
    }
    hist(log_ngenesf, breaks = 120, xlab = expression(Log[10] ~ "No. genes"),
        ylab = "No. cells", main = dirx, prob = FALSE)
    abline(v = ngenes_3mads, col = "red", lwd = 2)
    abline(v = ngenes_2mads, col = "blue", lwd = 2)
    abline(v = ngenes_1mads, col = "purple", lwd = 2)
    abline(v = ngenes_med, col = "darkgreen", lwd = 2)
    abline(v = ngenes_3madsp, col = "red", lwd = 2)
    abline(v = ngenes_2madsp, col = "blue", lwd = 2)
    abline(v = ngenes_1madsp, col = "purple", lwd = 2)
    dev.off()
}

plot_feat_counts_flip_hist <- function(per_feat, dfx, dirx, fname) {
    featcts <- per_feat$detected * dim(dfx)[2] / 100
    log_featcts <- log10(featcts)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(log_featcts, breaks = 200, plot = FALSE)
    plot(x = xhist$mids, y = xhist$counts, type = "h",
         ylab = expression(Log[10] ~ "No. cells"),
         xlab = "No. genes", main = dirx)
    xrange <- (xhist$mids < 2) & (xhist$mids > 1) & (xhist$counts > 0)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    abline(v = xrnmidv, col = "blue")
    dev.off()
}

plot_counts_flip_hist <- function(per_cell, dirx, fname) {
    libsize <- per_cell$sum
    log_libsize <- log10(libsize)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(log_libsize, breaks = 200, plot = FALSE)
    plot(x = xhist$mids, y = xhist$counts, type = "h", xlab = "No. cells",
        ylab = expression(Log[10] ~ "No. Reads"))
    xrange <- (xhist$mids < 2) & (xhist$mids > 1) & (xhist$counts > 0)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    abline(v = xrnmidv, col = "blue")
    dev.off()
}

plot_cell_ngenes_flip_hist <- function(per_cell, dirx, fname) {
    ngenes <- per_cell$detected
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(ngenes, breaks = 200, plot = FALSE)
    plot(x = xhist$mids, y = xhist$counts, type = "h", xlab = "No. cells",
        ylab = "No. genes")
    dev.off()

}

plot_mcg_flip_hist <- function(per_cell, dirx, fname) {
    mcgpct <- per_cell$subsets_MCG_percent
    log_mcg <- log10(mcgpct)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(log_mcg, breaks = 200, plot = FALSE)
    plot(x = xhist$mids, y = xhist$counts, type = "h", xlab = "No. cells",
        ylab = expression(Log[10] ~ "MCG %"))
    xrange <- (xhist$mids < 2) & (xhist$mids > 1) & (xhist$counts > 0)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    abline(v = xrnmidv, col = "blue")
    dev.off()

}

plot_feat_avg_flip_hist <- function(per_feat, dirx, fname) {
    featavg <- per_feat$mean
    log_favg <- log10(featavg)
    if (endsWith(fname, "png"))
        png(file = fname) else pdf(file = fname)
    xhist <- hist(log10(featavg), breaks = 100, plot = FALSE)
    plot(x = xhist$mids, y = xhist$counts, type = "h",
         ylab = expression(Log[10] ~ "Avg. No. Reads"),
         xlab = "No. cells", main = dirx)
    xrange <- (xhist$mids < -1.5) & (xhist$mids > -2.75) & (xhist$counts > 0)
    xrngcts <- xhist$counts[xrange]
    xrngmids <- xhist$mids[xrange]
    xrnmidv <- xrngmids[which.min(xrngcts)]
    print(xrnmidv)
    abline(v = xrnmidv, col = "blue")
    dev.off()
    log_favg
}


plot_flip_hist <- function(per_cell, per_feat, dfx, dirx, out_dir, out_prefix,
    image_option = "png") {
    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-feat-filp-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_feat_counts_flip_hist(per_feat, dfx, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-counts-flip-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_counts_flip_hist(per_cell, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-ngenes-flip-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_cell_ngenes_flip_hist(per_cell, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-mcgpct-flip-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_mcg_flip_hist(per_cell, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-favg-flip-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_feat_avg_flip_hist(per_feat, dirx, fname)
}


plot_hist <- function(per_cell, per_feat, dfx, dirx, out_dir, out_prefix,
    image_option = "png") {
    cat("Dims: ", dirx, dim(dfx), "\n")

    fname <- paste(out_dir, dirx, paste(out_prefix, "-scater-qc-mcgpct-hist.",
        image_option, sep = ""), sep = "/")
    mcg_threshold <- plot_mcg_hist(per_cell, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-feat-hist.",
                                        image_option, sep = ""), sep = "/")
    feat_cells_threshold <- plot_feat_counts_hist(per_feat, dfx, dirx,
        fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-feats-avg-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_feat_avg_hist(per_feat, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-counts-avg-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_counts_avg_hist(per_cell, dfx, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-counts-logavg-hist.",
                                        image_option, sep = ""), sep = "/")
    lmean_3madsp <- plot_counts_logavg_hist(per_cell, dfx, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-counts-logavg-hist2.",
                                        image_option, sep = ""), sep = "/")
    plot_counts_logavg_hist2(per_cell, lmean_3madsp, dfx, dirx, fname)

    fname <- paste(out_dir, dirx, paste(out_prefix,
                                        "-scater-qc-ngenes-hist.",
                                        image_option, sep = ""), sep = "/")
    plot_ngenes(per_cell, dirx, fname)

    c(mcg = mcg_threshold, feature = feat_cells_threshold)
}

#" @export
plot_qcstats <- function(in_base_dir, in_dirs, out_dir, out_prefix,
                         image_option) {
    outfile <- paste(out_dir, "scater-qc.tsv", sep = "/")
    get_qcstats(outfile, paste(in_base_dir, in_dirs, sep = "/"))
    for (dirx in in_dirs) {
        dfx <- DropletUtils::read10xCounts(paste(in_base_dir, dirx, sep = "/"))
        per_cell <- scater::perCellQCMetrics(dfx, subset = list(
                                        MCG = grep("AT[MC]G", rownames(dfx))))
        per_feat <- scater::perFeatureQCMetrics(dfx)
        all_thrs <- plot_hist(per_cell, per_feat, dfx, dirx, out_dir,
                              out_prefix, image_option)
    }
}


plot_cells_hist <- function(dfx, dirx, name_prefix, out_dir, out_prefix,
    image_option = "png") {
    per_cell <- perCellQCMetrics(dfx, subset = list(MCG = grep("AT[MC]G",
        rownames(dfx))))
    fname <- paste(out_dir, dirx, paste(out_prefix, name_prefix,
            "-scater-qc-logcounts-hist.", image_option, sep = ""), sep = "/")
    plot_logcounts_hist(per_cell, dfx, dirx, fname, FALSE)

    fname <- paste(out_dir, dirx, paste(out_prefix, name_prefix,
        "-scater-qc-counts-logavg-hist.", image_option, sep = ""), sep = "/")
    plot_counts_logavg_hist(per_cell, dfx, dirx, fname, FALSE)

    fname <- paste(out_dir, dirx, paste(out_prefix, name_prefix,
        "-scater-qc-ngenes-hist.", image_option, sep = ""), sep = "/")
    plot_ngenes(per_cell, dirx, fname, FALSE)
}

filter_venn <- function(filter_list, filter_names, fname,
                        image_option = "png") {
    my_colors <- RColorBrewer::brewer.pal(3, "Pastel2")
    VennDiagram::venn.diagram(x = filter_list, category.names = filter_names,
        filename = fname, output = TRUE, imagetype = image_option,
        fill = my_colors)
}


#" @export
seurat_allqc_plot <- function(data_dir, out_dir, out_prefix, img_option) {
    scr_data <- Seurat::Read10X(data_dir = data_dir)
    scrj <- Seurat::CreateSeuratObject(counts = scr_data, project = "SCRNA",
        min.cells = 3, min.features = 200)
    scrj[["percent.mt"]] <- Seurat::PercentageFeatureSet(scrj,
                                                         pattern = "^ATMG")
    p1 <- Seurat::VlnPlot(scrj, features = c("nFeature_RNA", "nCount_RNA",
        "percent.mt"), ncol = 3)
    p2 <- Seurat::FeatureScatter(scrj, feature1 = "nCount_RNA",
                                 feature2 = "percent.mt")
    p3 <- Seurat::FeatureScatter(scrj, feature1 = "nCount_RNA",
                                 feature2 = "nFeature_RNA")
    p4 <- Seurat::CombinePlots(plots = list(p2, p3))
    qfname <- paste(out_dir, "/", out_prefix, "qcvln.", img_option, sep = "")
    ggplot2::ggsave(qfname, p1)
    ggplot2::ggsave(paste(out_dir, "/", out_prefix, " fscatter.", img_option,
        sep = ""), p4, width = 14, height = 7)

    scrj <- Seurat::NormalizeData(scrj, normalization.method = "LogNormalize",
        scale.factor = 10000)
    scrj <- Seurat::FindVariableFeatures(scrj, selection.method = "vst",
        nfeatures = 2000)
    top10 <- head(Seurat::VariableFeatures(scrj), 10)
    p5 <- Seurat::VariableFeaturePlot(scrj)
    p6 <- Seurat::LabelPoints(plot = p5, points = top10, repel = TRUE)
    p7 <- Seurat::CombinePlots(plots = list(p5, p6))
    ggplot2::ggsave(paste(out_dir, "/", out_prefix, "vfeat.", img_option,
        sep = ""), p7, width = 14, height = 7)
    scrj <- Seurat::ScaleData(scrj)
    paste("Data Scaled \n")
    scrj <- Seurat::RunPCA(scrj,
                           features = Seruat::VariableFeatures(object = scrj))
    p8 <- Seurat::DimPlot(scrj, reduction = "pca")
    ggplot2::ggsave(paste(out_dir, "/", out_prefix, "pca.", img_option,
                          sep = ""),
                    p8)
}

seurat_fscatter <- function(scrj, fname) {
    scrj[["percent.mcg"]] <- Seurat::PercentageFeatureSet(scrj,
                                                          pattern = "^AT[MC]G")
    p2 <- Seurat::FeatureScatter(scrj, feature1 = "nCount_RNA",
                                 feature2 = "percent.mcg")
    p3 <- Seurat::FeatureScatter(scrj, feature1 = "nCount_RNA",
                                 feature2 = "nFeature_RNA")
    p4 <- Seurat::CombinePlots(plots = list(p2, p3))
    ggplot2::ggsave(fname, p4, width = 14, height = 7)
}

seurat_ba_qcplot <- function(data_dir, all_thrs, dirx, out_dir, out_prefix,
    image_option = "png") {
    scr_data <- Seurat::Read10X(data_dir = data_dir)
    scrj <- Seurat::CreateSeuratObject(counts = scr_data, project = data_dir)
    scrj[["percent.mcg"]] <- Seurat::PercentageFeatureSet(scrj,
                                                          pattern = "^AT[MC]G")
    fname <- paste(out_dir, dirx, paste(out_prefix, "-seurat-before-qc.",
        image_option, sep = ""), sep = "/")
    seurat_fscatter(scrj, fname)


    mcg_threshold <- all_thrs[1]
    min_cells <- all_thrs[2]
    min_features <- all_thrs[3]
    cat("MCG minc", data_dir, mcg_threshold, min_cells, "\n")
    scrj <- Seurat::CreateSeuratObject(counts = scr_data, project = data_dir,
        min.cells = all_thrs[2], min.features = min_features)
    scrj[["percent.mcg"]] <- Seruat::PercentageFeatureSet(scrj,
                                                          pattern = "^AT[MC]G")
    # srch = subset(pbmc, subset = nCount_RNA > 200 & nFeature_RNA < 2500 &
    # percent.mcg < mcg_threshold)
    # scrj = subset(scrj, subset = nCount_RNA > 200 &
    #               percent.mcg < mcg_threshold)
    expr1 <- Seurat::FetchData(object = scrj, vars = "nFeature_RNA")
    scrj1 <- scrj[, expr1 > 200]
    expr2 <- Seurat::FetchData(object = scrj1, vars = "percent.mcg")
    scrj2 <- scrj1[, expr2 < mcg_threshold]

    fname <- paste(out_dir, dirx, paste(out_prefix, "-seuerat-after-qc.",
        image_option, sep = ""), sep = "/")
    seurat_fscatter(scrj2, fname)
}


dim_plot <- function(sobj, reduce_by, group = "dataset", split = NULL,
    label = FALSE, width = 6, height = 4, out_file = NULL) {
    if (!is.null(out_file)) {
        options(repr.plot.height = height, repr.plot.width = width)
    }
    px <- Seurat::DimPlot(object = sobj, reduction = reduce_by, pt.size = 0.1,
        group.by = group, split.by = split, label = label)
    if (!is.null(out_file)) {
        ggplot2::ggsave(out_file, px, width = width, height = height)
    }
    px
}

violin_plot <- function(sobj, feats, group = "dataset", width = 6, height = 4,
    out_file = NULL) {
    if (!is.null(out_file)) {
        options(repr.plot.height = height, repr.plot.width = width)
    }
    px <- Seurat::VlnPlot(object = sobj, features = feats, group.by = group,
        pt.size = 0.1)
    if (!is.null(out_file)) {
        ggplot2::ggsave(out_file, px, width = width, height = height)
    }
    px
}

dim_violin_plot <- function(sobj, reduce_by, feats, group, out_file = NULL) {
    options(repr.plot.height = 5, repr.plot.width = 12)
    p1 <- dim_plot(sobj, reduce_by, group)
    p2 <- violin_plot(sobj, feats, group)
    p3 <- cowplot::plot_grid(p1, p2)
    if (!is.null(out_file)) {
        ggplot2::ggsave(out_file, p3, width = 12, height = 5)
    }
    p3
}
