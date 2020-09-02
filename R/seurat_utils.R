seurat_combined_umap <- function(athaliana, out_dir, reduce_by = "pca",
    dims = 1:30, img_option = "png") {
    #
    athaliana <- cluster_umap_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by = "umap", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by,
                "-seurat-umap-grouped.", img_option, sep = ""), sep = "/"))
    #
    dim_plot(athaliana, reduce_by = "umap", group = NULL, label = TRUE,
        width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
            "-seurat-umap-integrated.", img_option, sep = ""), sep = "/"))
    athaliana
}


seurat_combined_tsne <- function(athaliana, out_dir, reduce_by = "pca",
    dims = 1:30, img_option = "png") {
    #
    athaliana <- cluster_tsne_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by = "tsne", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by,
                "-seurat-tsne-grouped.", img_option, sep = ""), sep = "/"))
    #
    dim_plot(athaliana, reduce_by = "tsne", group = NULL, label = TRUE,
        width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
            "-seurat-tsne-integrated.", img_option, sep = ""), sep = "/"))
    athaliana
}

#' @export
seurat_cluster <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                           img_option, include_genes_file, exclude_genes_file,
                           gen_markers, dot_markers_file) {
    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    athaliana_sobj <- if (as.logical(qc_flag)) {
        qcload_10X_seurat_objects(root_dir, expt_dir_paths, project_names,
                                  short_names, qc_normalize_matrix,
                                  include_genes_file, exclude_genes_file)
    } else {
        load_10X_seurat_objects(root_dir, expt_dir_paths, project_names,
                                short_names)
    }

    athaliana_integrated <- integrate_seurat_objects(athaliana_sobj, 16000)
    Seurat::DefaultAssay(athaliana_integrated) <- "integrated"
    print(athaliana_integrated)

    # Run the standard workflow for visualization and clustering
    athaliana_integrated <- Seurat::ScaleData(athaliana_integrated,
                                              verbose = FALSE)
    athaliana_integrated <- Seurat::RunPCA(athaliana_integrated, npcs = 30,
        verbose = FALSE)
    if (vis_option == "umap") {
        athaliana_integrated <- seurat_combined_umap(athaliana_integrated,
            out_dir, "pca", 1:30, img_option)
    }
    if (vis_option == "tsne") {
        athaliana_integrated <- seurat_combined_tsne(athaliana_integrated,
            out_dir, "pca", 1:30, img_option)
    }
    if (gen_markers) {
        mkdf <- Seurat::FindAllMarkers(athaliana_integrated)
        write.table(mkdf, paste(out_dir, paste(vis_option,
             "-seurat-markers.tsv", sep = ""), sep = "/"), row.names = FALSE,
             sep = "\t")
    }

    if (!is.na(dot_markers_file)) {
        mdf <- read.table(dot_markers_file, stringsAsFactors = F, sep = "\t")
        for (dxf in mdf$V1) {
            gdf <- read.table(dxf, header = T, sep = "\t", stringsAsFactors = F)
            genes_plot <- gdf$ID
            pfx <- gsub("\\.tsv", "", basename(dxf))
            npresent <- genes_plot %in% rownames(athaliana_sobj)
            cat(dxf, pfx, sum(npresent), sum(!npresent), "\n")
            if (sum(npresent) > 0) {
                dot_fname <- paste(out_dir, paste(pfx, "dot-markers-seurat.",
                  img_option, sep = ""), sep = "/")
                px <- Seurat::DotPlot(athaliana_integrated,
                                      features = genes_plot) +
                            ggtitle(pfx)
                ggplot2::ggsave(dot_fname, px, width = 10, height = 4)
            }
        }
    }

    athaliana_integrated
}
