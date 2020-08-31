
mcg_cell_filter = function(dfx, print=T){
    per.cell = scater::perCellQCMetrics(dfx,
        subset=list(MCG=grep("AT[MC]G",
                        rownames(dfx))))
    mcgpct = per.cell$subsets_MCG_percent
    log_mcg = log10(mcgpct)
    log_mcgf = log_mcg
    log_mcg = log_mcg[log_mcg > -2.3]
    mcg_mad = mad(log_mcg)
    mcg_med = median(log_mcg)
    mcg_3madsp = mcg_med + 3 * mcg_mad
    mcg_threshold = min(5, 10^mcg_3madsp)
    if (print) cat(" ", mcg_threshold)
    (mcgpct > mcg_threshold)
}

ngenes_cell_filter_lb = function(dfx, print=T){
    per.cell = scater::perCellQCMetrics(dfx,
        subset=list(MCG=grep("AT[MC]G",
                        rownames(dfx))))
    ngenes = per.cell$detected
    log_ngenes = log10(ngenes)
    ngenes_mad = mad(log_ngenes)
    ngenes_med = median(log_ngenes)
    ngenes_1mads = ngenes_med -  ngenes_mad
    if(print) cat(" ", 10^ngenes_1mads)
    (log_ngenes < ngenes_1mads)
}

ngenes_cell_filter_ub = function(dfx, print=T){
    per.cell = scater::perCellQCMetrics(dfx,
        subset=list(MCG=grep("AT[MC]G",
                        rownames(dfx))))
    ngenes = per.cell$detected
    log_ngenes = log10(ngenes)
    ngenes_mad = mad(log_ngenes)
    ngenes_med = median(log_ngenes)
    ngenes_3madsp = ngenes_med + (3*ngenes_mad)
    if(print) cat(" ", 10^ngenes_3madsp)
    (log_ngenes > ngenes_3madsp)
}

logcounts_cell_filter = function(dfx, print=T){
    per.cell = scater::perCellQCMetrics(dfx,
        subset=list(MCG=grep("AT[MC]G",
                        rownames(dfx))))
    libsize = per.cell$sum
    log_libsize = log10(libsize)
    lsize_mad = mad(log_libsize)
    lsize_med = median(log_libsize)
    lsize_1mads = lsize_med - lsize_mad
    if(print) cat(" ", 10^lsize_1mads)
    (log_libsize < lsize_1mads)
}

avgcounts_cell_filter = function(dfx, print=T){
    per.cell = scater::perCellQCMetrics(dfx,
        subset=list(MCG=grep("AT[MC]G",
                        rownames(dfx))))
    libmean = per.cell$sum / dim(dfx)[2]
    log_libmean = log10(libmean)
    lmean_mad = mad(log_libmean)
    lmean_med = median(log_libmean)
    lmean_1mads = lmean_med - lmean_mad
    if (print) cat(" ", 10^lmean_1mads)
    (log_libmean < lmean_1mads)
}

avg_reads_feat_filter = function(dfx, print=T){
    per.feat = scater::perFeatureQCMetrics(dfx)
    featavg = per.feat$mean
    log_featavg = log10(featavg)

    xhist = hist(log_featavg, breaks=120, plot=FALSE)

    xrange = (xhist$mids < -1) & (xhist$mids > -4)  & (xhist$density > 0.05)
    xrngcts =xhist$counts[xrange]
    xrngmids = xhist$mids[xrange]
    xrnmidv = xrngmids[which.min(xrngcts)]
    if (print) cat(" ", 10^xrnmidv)
    (log_featavg <= xrnmidv)
}


apply_cell_filters = function(dfx, print=T){
    mcg_drop = mcg_cell_filter(dfx, print)
    ngenes_lb_drop = ngenes_cell_filter_lb(dfx, print)
    ngenes_ub_drop = ngenes_cell_filter_ub(dfx, print)
    #avgcts_drop = avgcounts_cell_filter(dfx, print)
    logcts_drop = logcounts_cell_filter(dfx, print)
    all_drop = mcg_drop | ngenes_lb_drop | ngenes_ub_drop | logcts_drop
    dfx[,!all_drop]
}

apply_gene_filters = function(dfx, print=T){
    feat_drop = avg_reads_feat_filter(dfx, print)
    dfx[!feat_drop, ]
}

apply_qc = function(expt.full.dir.path,
                    include_genes_file,
                    exclude_genes_file){
    dfx = DropletUtils::read10xCounts(expt.full.dir.path)
    dfx = apply_cell_filters(dfx, F)
    dfx = apply_gene_filters(dfx, F)
    #print(dfx)
    if(!is.null(include_genes_file) && !is.na(include_genes_file)) {
        gnames = as.character(rownames(dfx))
        inc_df = read.table(include_genes_file,
            header=TRUE, stringsAsFactors=FALSE)
        inc_flag = (gnames %in% inc_df[,'ID'])
        dfx = dfx[inc_flag, ]
    }
    if(!is.null(exclude_genes_file) && !is.na(exclude_genes_file)) {
        gnames = as.character(rownames(dfx))
        exc_df = read.table(exclude_genes_file, header=TRUE,
                            stringsAsFactors=FALSE)
        exc_drop = !(gnames %in% exc_df[,'ID'])
        dfx = dfx[exc_drop, ]
    }
    dfx
}

qc_normalize = function(expt.full.dir.path,
                        include_genes_file,
                        exclude_genes_file){
    scran_normalize(apply_qc(
        expt.full.dir.path,
        include_genes_file,
        exclude_genes_file))
}

apply_qc_matrix = function(expt.full.dir.path,
                               include_genes_file,
                               exclude_genes_file){
    dfx = apply_qc(expt.full.dir.path,
                include_genes_file,
                exclude_genes_file)
    ctmtx = counts(dfx)
    print(dim(ctmtx))
    rownames(ctmtx) = rownames(dfx)
    colnames(ctmtx) = 1:dim(dfx)[2]
    ctmtx
}

qc_normalize_matrix = function(expt.full.dir.path,
                               include_genes_file,
                               exclude_genes_file){
    dfx = qc_normalize(expt.full.dir.path,
                       include_genes_file,
                       exclude_genes_file)
    ctmtx = counts(dfx)
    print(dim(ctmtx))
    rownames(ctmtx) = rownames(dfx)
    colnames(ctmtx) = 1:dim(dfx)[2]
    ctmtx
}

#' @export
qc_apply_filter_dirs = function(out_dir, out_prefix, in_base_dir,
                                in_dirs, image_option,
                                inc_file, exc_file){

    cat("DIR", "NGENES", "NCELLS",
        "MCG_UB", "MCG_CELLS", "MCG_PCT",
        "NGENES_LB", "NGENES_LB_CELLS", "NGENES_LB_PCT",
        "NGENES_UB", "NGENES_UB_CELLS", "NGENES_UB_PCT",
        "AVGCTS_LB", "AVGCTS_CELS", "AVGCTS_PCT",
        # "MCGNG_CELLS", "MCGNG_PCT",
        # "ALLLB_CELLS", "ALLLB_PCT",
        "ALL_CELLS", "ALL_PCT",
        "FEAT_FILT", "FEAT_PCT")

    if(!is.null(inc_file) && !is.na(inc_file))
        cat(" ", "CODING_FILT", "CODING_PCT")

    if(!is.null(exc_file) && !is.na(exc_file))
        cat(" ", "PROTOPLAST_FILT", "PROTOPLAST_PCT")

    cat(" ", "NGENES_FINAL", "NCELLS_FINAL", "\n")

    for(dx in in_dirs){
        dirx = paste(in_base_dir, dx, sep="/")
        dfx = read10xCounts(dirx)
        cat(dirx, dim(dfx)[1], dim(dfx)[2])
        nlength = dim(dfx)[2]
        nfeatures = dim(dfx)[1]

        plot_cells_hist(dfx, dx, "-before-drop",
                        out_dir, out_prefix, image_option)

        mcg_drop = mcg_cell_filter(dfx)
        ngenes_lb_drop = ngenes_cell_filter_lb(dfx)
        ngenes_ub_drop = ngenes_cell_filter_ub(dfx)
        #avgcts_drop = avgcounts_cell_filter(dfx)
        logcts_drop = logcounts_cell_filter(dfx)


        #mcg_ngenes_drop = mcg_drop | ngenes_lb_drop | ngenes_ub_drop
        #all_lb_drop = mcg_drop | ngenes_lb_drop | avgcts_drop
        all_drop = mcg_drop | ngenes_lb_drop | ngenes_ub_drop | logcts_drop

        cat(" ", sum(mcg_drop), sum(mcg_drop)*100/nlength)
        cat(" ", sum(ngenes_lb_drop), sum(ngenes_lb_drop)*100/nlength)
        cat(" ", sum(ngenes_ub_drop), sum(ngenes_ub_drop)*100/nlength)
        #cat(" ", sum(avgcts_drop), sum(avgcts_drop)*100/nlength)
        cat(" ", sum(logcts_drop), sum(logcts_drop)*100/nlength)

        # cat(" ", sum(mcg_ngenes_drop), sum(mcg_ngenes_drop)*100/nlength)
        # dfx2 = dfx[, !mcg_ngenes_drop]
        # plot_cells_hist(dfx2, dx, "-after-mcg-ng-drop", out_dir, out_prefix)
        # cat(" ", sum(all_lb_drop), sum(all_lb_drop)*100/nlength)
        # dfx3 = dfx[, !all_lb_drop]
        # plot_cells_hist(dfx3, dx, "-after-all-lb-drop",  out_dir, out_prefix)

        cat(" ", sum(all_drop), sum(all_drop)*100/nlength)
        dfx4 = dfx[, !all_drop]
        #print(dim(dfx4))

        feat_drop = avg_reads_feat_filter(dfx)
        dfx4 = dfx4[!feat_drop, ]
        plot_cells_hist(dfx4, dx, "-after-all-drop-", out_dir, out_prefix, image_option)

        cat(" ", sum(feat_drop), sum(feat_drop)*100/nfeatures)
        #print(gnames[1:4])
        #print(gdf$name[1:4])

        if(!is.null(inc_file) && !is.na(inc_file)) {
            gnames = as.character(rownames(dfx4))
            gdf = read.table(inc_file, header=TRUE, stringsAsFactors=FALSE)
            coding_drop = !(gnames %in% gdf$ID)
            dfx4 = dfx4[!coding_drop, ]
            cat(" ", sum(coding_drop), sum(coding_drop)*100/nfeatures)
        }

        if(!is.null(exc_file) && !is.na(exc_file)) {
            gnames = as.character(rownames(dfx4))
            pdf = read.table(exc_file, header=TRUE, stringsAsFactors=FALSE)
            protoplast_drop = (gnames %in% pdf$ID)
            dfx4 = dfx4[!protoplast_drop, ]
            cat(" ", sum(protoplast_drop), sum(protoplast_drop)*100/nfeatures)
        }
        cat(" ", dim(dfx4)[1], dim(dfx4)[2])

        ncell_list = 1:nlength
        filter_list = list(
            ncell_list[mcg_drop],
            ncell_list[ngenes_ub_drop|ngenes_lb_drop],
            ncell_list[logcts_drop])
        filter_names = c("MCG filter", "Genes filter", "Counts filter")
        venn_fname = paste(out_dir, dx,
                           paste(out_prefix, "-filter-venn.png", sep=""),
                           sep="/"  )
        filter_venn(filter_list, filter_names, venn_fname, image_option)

        cat("\n")
    }
}

