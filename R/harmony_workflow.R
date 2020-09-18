
harmony_combined_umap <- function(seurat_obj, out_dir, reduce_by = "harmony",
                        dims=1:20, image_option = "png",  out_suffix = "") {
    #
    seurat_obj <- cluster_umap_seurat(seurat_obj, reduce_by, 0.5, dims)
    #
    print(seurat_obj@reductions)
    seurat_dim_plot(seurat_obj, reduce_by = "umap", group = "dataset",
            split = "dataset", width = 10, height = 4, out_file = paste(out_dir,
                paste(reduce_by, "-umap-grouped", out_suffix, ".",
                      image_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seurat_obj, reduce_by = "umap", group = NULL, label = TRUE,
             width = 6, height = 4, out_file = paste(out_dir,
                paste(reduce_by, "-umap-integrated", out_suffix, ".",
                     image_option, sep = ""), sep = "/"))
    seurat_obj
}

harmony_combined_tsne <- function(seurat_obj, out_dir, reduce_by = "harmony",
                        dims=1:20, image_option = "png", out_suffix = "") {
    #
    seurat_obj <- cluster_tsne_seurat(seurat_obj, reduce_by, 0.5, dims)
    #
    seurat_dim_plot(seurat_obj, reduce_by = "tsne", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by, "-tsne-grouped",
                    out_suffix, ".", image_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seurat_obj, reduce_by = "tsne", group = NULL, label = TRUE,
             width = 6, height = 4,
             out_file = paste(out_dir, paste(reduce_by, "-tsne-integrated",
                    out_suffix, ".", image_option, sep = ""), sep = "/"))
    seurat_obj
}

combined_pca <- function(seurat_obj, out_dir, image_option = "png") {
    #
    seurat_dim_plot(seurat_obj, reduce_by = "pca", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by, "-pca-grouped.",
                                        image_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seurat_obj, reduce_by = "pca", group = NULL, label = TRUE,
             width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
                        "-pca-combined.", image_option, sep = ""), sep = "/"))
    seurat_obj
}

harmony_integrate <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                              img_option, save_option, save_prefix,
                              inc_list_file, exec_list_file) {

    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    athaliana_mlist <- if (as.logical(qc_flag)) {
        qcload_10x_matrices_union(root_dir, expt_dir_paths, project_names,
                        qc_normalize_matrix, inc_list_file, exec_list_file)
    } else {
        load_10x_matrices(root_dir, expt_dir_paths, project_names)
    }
    dim_name="dataset"
    athaliana_integrated <- combined_seurat_object(athaliana_mlist,
                                                  short_names,
                                                  dim_name=dim_name)
    if (!is.na(vis_option)) {
        if (vis_option == "umap") {
            harmony_combined_umap(athaliana_integrated, out_dir,
                                  "pca", 1:20, img_option, save_prefix)
        } else if (vis_option == "tsne") {
            harmony_combined_tsne(athaliana_integrated, out_dir,
                                  "pca", 1:20, img_option, save_prefix)
        }
        #
        seurat_dim_violin_plot(athaliana_integrated, "pca", "PC_1", "dataset",
                    paste(out_dir, paste("violin-pca-grouped",
                        save_prefix, ".", img_option, sep = ""), sep = "/"))
    }

    athaliana_integrated <- athaliana_integrated %>%
                             harmony::RunHarmony(dim_name)
    harmony_embeddings <- Seurat::Embeddings(athaliana_integrated, "harmony")

    if (!is.na(vis_option)) {
        seurat_dim_violin_plot(athaliana_integrated, "harmony", 
            "harmony_1", "dataset",
            paste(out_dir, paste("violin-harmony",
                    save_prefix, ".", img_option, sep = ""), sep = "/"))
        athaliana_integrated <- if (vis_option == "umap") {
            harmony_combined_umap(athaliana_integrated, out_dir, "harmony",
                                  1:20, img_option, save_prefix)
        } else if (vis_option == "tsne") {
            harmony_combined_tsne(athaliana_integrated, out_dir, "harmony",
                                  1:20, img_option, save_prefix)
        } else {
            athaliana_integrated
        }
    }

    if (save_option) {
        save_suffix=""
        save(athaliana_integrated, harmony_embeddings, file = paste(out_dir, "/",
            "Harmony-processing-", save_suffix, ".Rdata", sep = ""))
    }
    athaliana_integrated
}

harmony_find_markers <- function(athaliana_integrated, out_dir, vis_option,
                             img_option, test_option, out_prefix,
                             all_markers_file, dot_markers_file) {
    if (!(is.na(all_markers_file))) {
        cat("Generating All Markers ... \n")
        mkdf <- Seurat::FindAllMarkers(athaliana_integrated,
                                      test.use = test_option)
        write.table(mkdf, all_markers_file, row.names = FALSE, sep = "\t")
    }

    if (!is.na(dot_markers_file)) {
        mdf <- read.table(dot_markers_file, stringsAsFactors = F, sep = "\t")
        for (dxf in mdf$V1) {
            gdf <- read.table(dxf, header = T, sep = "\t", stringsAsFactors = F)
            genes_plot <- gdf$ID
            pfx <- gsub("\\.tsv", "", basename(dxf))
            npresent <- genes_plot %in% rownames(athaliana_integrated)
            cat(dxf, pfx, length(genes_plot), sum(npresent), sum(!npresent),
                "\n")
            if (sum(npresent) > 0) {
                genes_plot <- genes_plot[npresent]
                dot_fname <- paste(out_dir, paste(pfx, "-dot-markers-harmony",
                                   out_prefix, ".", img_option, sep = ""),
                                    sep = "/")
                px <- Seurat::DotPlot(athaliana_integrated, features = genes_plot) +
                        ggplot2::ggtitle(dxf)
                ggplot2::ggsave(dot_fname, px, width = 16, height = 8)
            }
        }
    }
    athaliana_integrated
}

#' @export
harmony_cluster <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                            img_option, test_option, save_option,
                            inc_list_file, exec_list_file, robject_file,
                            gen_markers, dot_markers_file) {

    athaliana_integrated <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        athaliana_integrated
    } else {
        harmony_integrate(root_dir, data_file, out_dir, qc_flag, vis_option,
                          img_option, save_option, "",
                          inc_list_file, exec_list_file)
    }
    print(athaliana_integrated@reductions)

    all_markers_file <- if (gen_markers) {
        paste(out_dir, paste(vis_option, "-harmony-markers.tsv", sep = ""),
              sep = "/")
    } else {
     NA
    }

    harmony_find_markers(athaliana_integrated, out_dir, vis_option, img_option,
        test_option, "", all_markers_file, dot_markers_file)

    athaliana_integrated

}
