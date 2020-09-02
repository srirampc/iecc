
integrate_data_harmony <- function(combo_sobj, dim_name = "dataset") {
    combo_sobj <- combo_sobj %>% harmony::RunHarmony(dim_name)
    harmony_embeddings <- Seurat::Embeddings(combo_sobj, "harmony")
    list(combo_sobj, harmony_embeddings)
}


harmony_combined_umap <- function(seurat_obj, out_dir, reduce_by = "harmony",
    image_option = "png") {
    #
    seurat_obj <- cluster_umap_seurat(seurat_obj, reduce_by, 0.5, 1:20)
    #
    print(seurat_obj@reductions)
    dim_plot(seurat_obj, reduce_by = "umap", group = "dataset",
            split = "dataset", width = 10, height = 4, out_file = paste(out_dir,
                paste(reduce_by, "-umap-grouped.", image_option, sep = ""),
                      sep = "/"))
    #
    dim_plot(seurat_obj, reduce_by = "umap", group = NULL, label = TRUE,
             width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
                    "-umap-integrated.", image_option, sep = ""), sep = "/"))
    seurat_obj
}

harmony_combined_tsne <- function(seurat_obj, out_dir, reduce_by = "harmony",
                                  image_option = "png") {
    #
    seurat_obj <- cluster_tsne_seurat(seurat_obj, reduce_by, 0.5, 1:20)
    #
    dim_plot(seurat_obj, reduce_by = "tsne", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by, "-tsne-grouped.",
                                          image_option, sep = ""), sep = "/"))
    #
    dim_plot(seurat_obj, reduce_by = "tsne", group = NULL, label = TRUE,
             width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
                    "-tsne-integrated.", image_option, sep = ""), sep = "/"))
    seurat_obj
}

combined_pca <- function(seurat_obj, out_dir, image_option = "png") {
    #
    dim_plot(seurat_obj, reduce_by = "pca", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by, "-pca-grouped.",
                                        image_option, sep = ""), sep = "/"))
    #
    dim_plot(seurat_obj, reduce_by = "pca", group = NULL, label = TRUE,
             width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
                        "-pca-combined.", image_option, sep = ""), sep = "/"))
    seurat_obj
}

#' @export
harmony_cluster <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                            img_option, inc_list_file, exec_list_file,
                            gen_markers, dot_markers_file) {
    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    athaliana_mlist <- if (as.logical(qc_flag)) {
        qcload_10X_matrices_union(root_dir, expt_dir_paths, project_names,
                            qc_normalize_matrix, inc_list_file, exec_list_file)
    } else {
        load_10X_matrices(root_dir, expt_dir_paths, project_names)
    }

    athaliana <- combined_seurat_object(athaliana_mlist, short_names)
    if (vis_option == "umap") {
        harmony_combined_umap(athaliana, out_dir, "pca", img_option)
    }
    if (vis_option == "tsne") {
        harmony_combined_tsne(athaliana, out_dir, "pca", img_option)
    }
    #
    dim_violin_plot(athaliana, "pca", "PC_1", "dataset",
                    paste(out_dir, paste("violin-pca-grouped.",
                        img_option, sep = ""), sep = "/"))
    clst <- integrate_data_harmony(athaliana)
    athaliana <- clst[[1]]
    harmony_embeddings <- clst[[2]]
    dim_violin_plot(athaliana, "harmony", "harmony_1", "dataset", paste(out_dir,
        paste("violin-harmony.", img_option, sep = ""), sep = "/"))
    athaliana <- if (vis_option == "umap") {
        harmony_combined_umap(athaliana, out_dir, "harmony", img_option)
    } else {
        if (vis_option == "tsne") {
            harmony_combined_tsne(athaliana, out_dir, "harmony", img_option)
        } else {
            athaliana
        }
    }
    print(athaliana@reductions)

    if (gen_markers) {
        mkdf <- Seurat::FindAllMarkers(athaliana)
        write.table(mkdf, paste(out_dir, "harmony-markers.tsv", sep = "/"),
            row.names = FALSE, sep = "\t")
    }

    if (!is.na(dot_markers_file)) {
        mdf <- read.table(dot_markers_file, stringsAsFactors = F, sep = "\t")
        for (dxf in mdf$V1) {
            gdf <- read.table(dxf, header = T, sep = "\t", stringsAsFactors = F)
            genes_plot <- gdf$ID
            pfx <- gsub("\\.tsv", "", basename(dxf))
            npresent <- genes_plot %in% rownames(athaliana)
            cat(pfx, length(genes_plot), sum(npresent), sum(!npresent), "\n")
            if (sum(npresent) > 0) {
                dot_fname <- paste(out_dir, paste(pfx, "-dot-markers-harmony.",
                                   img_option, sep = ""), sep = "/")
                px <- Seurat::DotPlot(athaliana, features = genes.plot) +
                        ggplot2::ggtitle(dxf)
                ggplot2::ggsave(dot_fname, px, width = 16, height = 8)
            }
        }
    }
    athaliana
}
