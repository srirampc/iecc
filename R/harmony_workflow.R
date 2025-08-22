
harmony_combined_umap <- function(seurat_obj, out_dir, reduce_by = "harmony",
                        dims=1:20, clust_algorithm = 1,
                        image_option = "png",  out_suffix = "") {
    #
    seurat_obj <- cluster_umap_seurat(seurat_obj, reduce_by, 0.5, dims,
                                      clust_algorithm)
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
                        dims=1:20, clust_algorithm = 1,
                        image_option = "png", out_suffix = "") {
    #
    seurat_obj <- cluster_tsne_seurat(seurat_obj, reduce_by, 0.5, dims,
                                      clust_algorithm)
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

harmony_integrate <- function(root_dir, data_file, out_dir, qc_option,
                              vis_option, img_option, save_option, save_suffix,
                              inc_list_file, exec_list_file,
                              clust_algorithm, subset_list=NULL) {

    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    load_start = Sys.time()
    cat("Start loading objects...", format(load_start, "%a %b %d %X %Y"), "\n")
    expr_mat_list <- if (!is.na(qc_option)) {
         qcload_10x_matrices_union(root_dir, expt_dir_paths, project_names,
                        qc_normalize_matrix, inc_list_file, exec_list_file,
                        qc_option)
    } else {
         load_10x_matrices_union(root_dir, expt_dir_paths, project_names)
    }
    dim_name <- "dataset"
    if (!is.null(subset_list)) {
        nmat_list <- length(expr_mat_list)
        tmp_mat_list <- du_lapply(seq_len(nmat_list),
            function(i) {
                cnames <- intersect(colnames(expr_mat_list[[i]]),
                                             subset_list)
                if (length(cnames) > 0) {
                    cat("Subset for ", short_names[i], ": ", 
                        dim(expr_mat_list[[i]]), length(subset_list),
                        length(cnames),
                        dim(expr_mat_list[[i]][, cnames]), "\n")
                    expr_mat_list[[i]][, cnames]
                } else {
                    cat("Subset for ", short_names[i], ": ",
                        length(subset_list), length(cnames),
                        dim(expr_mat_list[[i]]), "\n")
                    expr_mat_list[[i]]
                }
            })
        expr_mat_list <- tmp_mat_list
    }
    integrated_sobject <- combined_seurat_object(expr_mat_list,
                                                  short_names,
                                                  dim_name = dim_name)
    # Comment 
    # if (!is.na(vis_option)) {
    #    if (vis_option == "umap") {
    #        harmony_combined_umap(integrated_sobject, out_dir,
    #                              "pca", 1:20, clust_algorithm,
    #                              img_option, save_suffix)
    #    } else if (vis_option == "tsne") {
    #        harmony_combined_tsne(integrated_sobject, out_dir,
    #                              "pca", 1:20, clust_algorithm,
    #                              img_option, save_suffix)
    #    }
    #    #
    #    seurat_dim_violin_plot(integrated_sobject, "pca", "PC_1", "dataset",
    #                paste(out_dir, paste("violin-pca-grouped",
    #                    save_suffix, ".", img_option, sep = ""), sep = "/"))
    #}
    load_end = Sys.time()
    cat("...End Loading Objects", format(load_end, "%a %b %d %X %Y"), "\n")

    integ_start = Sys.time()
    cat("Start Integ. objects...", format(integ_start, "%a %b %d %X %Y"), "\n")

    integrated_sobject <- integrated_sobject %>%
                             harmony::RunHarmony(dim_name)
    harmony_embeddings <- Seurat::Embeddings(integrated_sobject, "harmony")
    integ_end = Sys.time()
    cat("...End Integrating Objects", format(integ_end, "%a %b %d %X %Y"), "\n")

    pca_start = Sys.time()
    cat("Start Scale & Run PCA...", format(pca_start, "%a %b %d %X %Y"), "\n")

    pca_end = Sys.time()
    cat("...End Scale&PCA", format(pca_end, "%a %b %d %X %Y"), "\n")

    cluster_start = Sys.time()
    cat("Start Clustering...", format(cluster_start, "%a %b %d %X %Y"), "\n")
    if (!is.na(vis_option)) {
        seurat_dim_violin_plot(integrated_sobject, "harmony",
            "harmony_1", "dataset",
            paste(out_dir, paste("violin-harmony",
                    save_suffix, ".", img_option, sep = ""), sep = "/"))
        integrated_sobject <- if (vis_option == "umap") {
            harmony_combined_umap(integrated_sobject, out_dir, "harmony",
                                  1:20, clust_algorithm, img_option,
                                  save_suffix)
        } else if (vis_option == "tsne") {
            harmony_combined_tsne(integrated_sobject, out_dir, "harmony",
                                  1:20, clust_algorithm, img_option,
                                  save_suffix)
        } else {
            integrated_sobject
        }
    }
    cluster_end = Sys.time()
    cat("End Clustering...", format(cluster_end, "%a %b %d %X %Y"), "\n")

    save_start = Sys.time()
    cat("Start Saving...", format(save_start, "%a %b %d %X %Y"), "\n")

    if (save_option) {
        save(integrated_sobject, harmony_embeddings, file = paste(out_dir, "/",
            "Harmony", save_suffix, ".Rdata", sep = ""))
    }
    save_end = Sys.time()
    cat("...End Saving", format(save_end, "%a %b %d %X %Y"), "\n")

    cat("Run time", difftime(load_end, load_start, units="secs"),
                    difftime(integ_end,  integ_start, units="secs"),
                    difftime(pca_end, pca_start, units="secs"),
                    difftime(cluster_end, cluster_start, units="secs"),
                    difftime(save_end, save_start, units="secs"), "\n")
    integrated_sobject
}

harmony_find_markers <- function(integrated_sobject, out_dir, vis_option,
                             img_option, test_option, out_suffix,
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
            cat(dxf, pfx, length(genes_plot), sum(npresent), sum(!npresent),
                "\n")
            if (sum(npresent) > 0) {
                genes_plot <- genes_plot[npresent]
                dot_fname <- paste(out_dir, paste(pfx, "-dot-markers-harmony",
                                   out_suffix, ".", img_option, sep = ""),
                                    sep = "/")
                px <- Seurat::DotPlot(integrated_sobject,
                                      features = genes_plot) +
                        ggplot2::ggtitle(dxf)
                ggplot2::ggsave(dot_fname, px, width = 16, height = 8)
            }
        }
    }
    integrated_sobject
}

#' @export
harmony_cluster <- function(root_dir, data_file, out_dir, qc_option, vis_option,
                            img_option, test_option, save_option,
                            inc_list_file, exec_list_file, clust_algorithm,
                            robject_file, gen_markers, dot_markers_file,
                            subset_list_file=NA) {

    subset_list <- if (is.na(subset_list_file)) {
        NULL
    } else {
        read.table(subset_list_file, header = FALSE,
                   stringsAsFactors = FALSE)$V1
    }

    save_suffix <- paste("-", qc_option, "-c", clust_algorithm, sep = "")
    cat("C", clust_algorithm, save_suffix)
    integrated_sobject <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        integrated_sobject
    } else {
        harmony_integrate(root_dir, data_file, out_dir, qc_option, vis_option,
                      img_option, save_option, save_suffix,
                      inc_list_file, exec_list_file, clust_algorithm,
                      subset_list)
    }
    print(integrated_sobject@reductions)

    all_markers_file <- if (gen_markers) {
        paste(out_dir, paste(vis_option, "-harmony-markers", save_suffix,
                             ".tsv", sep = ""),
              sep = "/")
    } else {
     NA
    }

    harmony_find_markers(integrated_sobject, out_dir, vis_option, img_option,
                         test_option, save_suffix,
                         all_markers_file, dot_markers_file)

    integrated_sobject

}


#' @export
harmony_custom_cluster <- function(root_dir, data_file, out_dir, cluster_file,
                   qc_option, vis_option, img_option, test_option, save_option,
                   inc_list_file, exec_list_file, clust_algorithm,
                   robject_file, gen_markers, dot_markers_file,
                   subset_list_file=NA) {

    subset_list <- if (is.na(subset_list_file)) {
        NULL
    } else {
        read.table(subset_list_file, header = FALSE,
                   stringsAsFactors = FALSE)$V1
    }


    save_suffix <- paste("-custom-", qc_option, "-c", clust_algorithm,
                          sep = "")
    integrated_sobject <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        integrated_sobject
    } else {
        harmony_integrate(root_dir, data_file, out_dir, qc_option, "none",
                       img_option, save_option, save_suffix,
                       inc_list_file, exec_list_file, clust_algorithm,
                       subset_list)
    }
    out_suffix <- ""
    clust_df <- read.table(cluster_file, header = FALSE,
                           stringsAsFactors = FALSE,
                           sep = "\t", col.names = c("Cell", "Cluster"))
    integrated_sobject$cust_grp <- clust_df$Cluster
    seurat_dim_plot(integrated_sobject, reduce_by = "umap", group = "cust_grp",
                    split = "dataset", width = 10, height = 4,
                    out_file = paste(out_dir,
                         paste("Custom-beer-custom-umap-grouped", out_suffix,
                               ".", img_option, sep = ""), sep = "/"))
    Seurat::Idents(integrated_sobject) <- "cust_grp"
    all_markers_file <- if (gen_markers) {
        paste(out_dir, paste(vis_option, "-beer-custom-markers.tsv", sep = ""),
              sep = "/")
    } else {
        NA
    }
    harmony_find_markers(integrated_sobject, out_dir, vis_option, img_option,
                      test_option, save_suffix,
                      all_markers_file, dot_markers_file)

    integrated_sobject

}
