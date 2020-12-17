
combat_combined_umap <- function(seurat_obj, out_dir,
                                reduce_by = "pca",
                                dims = 1:30, clust_algorithm=1,
                                img_option = "png", out_suffix = "") {
    #
    seurat_obj <- cluster_umap_seurat(seurat_obj, reduce_by, 0.5, dims,
                                      clust_algorithm)
    #
    print(seurat_obj@reductions)
    seurat_dim_plot(seurat_obj, reduce_by = "umap", group = "dataset",
        split = "dataset", width = 10, height = 4,
        out_file = paste(out_dir, paste(reduce_by, "-combat-umap-grouped",
            out_suffix, ".", img_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seurat_obj, reduce_by = "umap", group = NULL, label = TRUE,
        width = 6, height = 4,
        out_file = paste(out_dir, paste(reduce_by, "-combat-umap-integrated",
            out_suffix, ".", img_option, sep = ""), sep = "/"))
    seurat_obj
}


combat_combined_tsne <- function(seurat_obj, out_dir, reduce_by = "pca",
                                 dims = 1:30,
                                 clust_algorithm=1,
                                 img_option = "png", out_suffix = "") {
    #
    seurat_obj <- cluster_tsne_seurat(seurat_obj, reduce_by, 0.5, dims,
                                      clust_algorithm)
    #
    print(seurat_obj@reductions)
    seurat_dim_plot(seurat_obj, reduce_by = "tsne", group = "dataset",
         split = "dataset", width = 10, height = 4,
         out_file = paste(out_dir, paste(reduce_by, "-combat-tsne-grouped",
            out_suffix, ".", img_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seurat_obj, reduce_by = "tsne", group = NULL, label = TRUE,
        width = 6, height = 4,
        out_file = paste(out_dir, paste(reduce_by, "-combat-tsne-integrated",
            out_suffix, ".", img_option, sep = ""), sep = "/"))
    seurat_obj
}


combat_integrate <- function(root_dir, data_file, out_dir, qc_option,
                           vis_option, img_option, save_option, save_suffix,
                           inc_list_file, exec_list_file,
                           clust_algorithm) {
    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    athaliana_mlist <- if (!is.na(qc_option)) {
        qcload_10x_matrices_union(root_dir, expt_dir_paths, project_names,
            qc_normalize_matrix, inc_list_file, exec_list_file, qc_option)
    } else {
        load_10x_matrices_union(root_dir, expt_dir_paths, project_names)
    }
    clst <- combined_expr_matrix(athaliana_mlist, short_names)
    athaliana_combmat <- clst[[1]]
    athaliana_batch_names <- clst[[2]]
    # Use combat with parametric estimation, no plots
    pheno <- data.frame(batch = as.matrix(athaliana_batch_names))
    modcombat <- model.matrix(~1, data = pheno)
    edata <- as.matrix(athaliana_combmat)
    athaliana_combmat <- sva::ComBat(dat = edata, batch = pheno$batch,
        mod = modcombat, par.prior = TRUE, prior.plots = FALSE)
    rownames(athaliana_combmat) <- rownames(edata)
    colnames(athaliana_combmat) <- colnames(edata)
    athaliana_combmat <- as.matrix(athaliana_combmat)
    athaliana_combmat[which(athaliana_combmat < 0)] <- 0
    athaliana_combmat[which(is.na(athaliana_combmat))] <- 0
    clst <- list(athaliana_combmat, athaliana_batch_names)

    seurat_dobj <- Seurat::CreateSeuratObject(counts = athaliana_combmat,
                                           project = "ATHSC", min.cells = 5)
    seurat_dobj <- seurat_dobj %>% Seurat::NormalizeData(verbose = FALSE,
                                                normalization.method = "RC")
    seurat_dobj <- seurat_dobj %>% Seurat::ScaleData(verbose = FALSE)
    seurat_dobj <- seurat_dobj %>% Seurat::FindVariableFeatures(
        selection.method = "vst", nfeatures = 5000, verbose = FALSE)
    seurat_dobj <- seurat_dobj %>% Seurat::RunPCA(
        pc.genes = (seurat_dobj)@var.genes, npcs = 30, verbose = FALSE)
    seurat_dobj@meta.data["dataset"] <- athaliana_batch_names
    integrated_sobject <- seurat_dobj

    if (!is.null(clust_algorithm)) {
        if (vis_option == "umap") {
            integrated_sobject <- combat_combined_umap(integrated_sobject,
                          out_dir, "pca", 1:30, clust_algorithm,
                          img_option, save_suffix)
        }
        if (vis_option == "tsne") {
            integrated_sobject <- combat_combined_tsne(integrated_sobject,
                          out_dir, "pca", 1:30, clust_algorithm,
                          img_option, save_suffix)
        }
    }

    if (save_option) {
        save(clst, integrated_sobject, file = paste(out_dir, "/",
            "COMBAT-processing-", save_suffix, ".Rdata", sep = ""))
    }

    integrated_sobject
}

combat_find_markers <- function(integrated_sobject, out_dir, vis_option,
                             img_option, test_option, out_prefix,
                             all_markers_file, dot_markers_file) {
    if (!(is.na(all_markers_file))) {
        cat("Generating All Markers ... \n")
        mkdf <- Seurat::FindAllMarkers(integrated_sobject,
                                       test.use = test_option)
        write.table(mkdf, all_markers_file, row.names = FALSE, sep = "\t")
    }

    if (!is.na(dot_markers_file)) {
        mdf <- read.table(dot_markers_file, stringsAsFactors = F, sep = "\t")
        for (dxf in mdf$V1) {
            gdf <- read.table(dxf, header = T, sep = "\t", stringsAsFactors = F)
            genes_plot <- gdf$ID
            pfx <- gsub("\\.tsv", "", basename(dxf))
            npresent <- genes_plot %in% rownames(integrated_sobject)
            cat(dxf, pfx, sum(npresent), sum(!npresent), genes_plot[!npresent],
                "\n")
            if (sum(npresent) > 0) {
                genes_plot <- genes_plot[npresent]
                dot_fname <- paste(out_dir, paste(pfx,
                                              "-combat-dot-markers-seurat",
                                              out_prefix, ".",
                                              img_option, sep = ""), sep = "/")
                px <- Seurat::DotPlot(integrated_sobject,
                                      features = genes_plot) +
                  ggplot2::ggtitle(pfx)
                ggplot2::ggsave(dot_fname, px, width = 16, height = 8)
            }
        }
    }

}

#' @export
combat_cluster <- function(root_dir, data_file, out_dir, qc_option, vis_option,
                           img_option, test_option, save_option, inc_list_file,
                           exec_list_file, clust_algorithm, robject_file,
                           gen_markers, dot_markers_file,
                           subset_list_file=NA) {

    clust_suffix <- paste("-c", clust_algorithm, sep = "")
    integrated_sobject <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        integrated_sobject
    } else {
        combat_integrate(root_dir, data_file, out_dir, qc_option, vis_option,
           img_option, save_option, clust_suffix,
           inc_list_file, exec_list_file, clust_algorithm)
    }

    all_markers_file <- if (gen_markers) {
     paste(out_dir, paste(vis_option, "-combat-markers.tsv", sep = ""),
           sep = "/")
    } else {
     NA
    }
    combat_find_markers(integrated_sobject, out_dir, vis_option, img_option,
        test_option, clust_suffix,
        all_markers_file, dot_markers_file)

    integrated_sobject
}
