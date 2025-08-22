
beer_combined_umap <- function(seruat_obj, out_dir, reduce_by, dims,
                               clust_algorithm = 1,
                               img_option = "png", out_suffix = "") {
    #
    seruat_obj <- cluster_umap_seurat(seruat_obj, reduce_by, 0.5, dims,
                                      clust_algorithm)
    #
    print(seruat_obj@reductions)
    seurat_dim_plot(seruat_obj, reduce_by = "umap", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir,
                 paste(reduce_by, "-beer-umap-grouped", out_suffix, ".",
                     img_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seruat_obj, reduce_by = "umap", group = NULL, label = TRUE,
             width = 6, height = 4,
             out_file = paste(out_dir,
                 paste(reduce_by, "-beer-umap-integrated", out_suffix, ".",
                       img_option, sep = ""), sep = "/"))
    seruat_obj
}


beer_combined_tsne <- function(seruat_obj, out_dir, reduce_by, dims,
                               clust_algorithm = 1,
                              img_option = "png", out_suffix = "") {
    #
    seruat_obj <- cluster_tsne_seurat(seruat_obj, reduce_by, 0.5, dims,
                                      clust_algorithm)
    #
    print(seruat_obj@reductions)
    seurat_dim_plot(seruat_obj, reduce_by = "tsne", group = "dataset",
             split = "dataset",  width = 10, height = 4,
             out_file = paste(out_dir,
                  paste(reduce_by, "-beer-tsne-grouped", out_suffix, ".",
                        img_option, sep = ""), sep = "/"))
    #
    seurat_dim_plot(seruat_obj, reduce_by = "tsne", group = NULL, label = TRUE,
             width = 6, height = 4,
             out_file = paste(out_dir,
                  paste(reduce_by, "-beer-tnse-integrated",
                        out_suffix, ".", img_option, sep = ""), sep = "/"))
    seruat_obj
}

beer_integrate <- function(root_dir, data_file, out_dir, qc_option, vis_option,
                           img_option, save_option, save_suffix,
                           inc_list_file, exec_list_file,
                           clust_algorithm, subset_list = NULL) {

    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    load_start = Sys.time()
    cat("Start loading objects...", format(load_start, "%a %b %d %X %Y"), "\n")
    athaliana_mlist <- if (!is.na(qc_option)) {
        qcload_10x_matrices_union(root_dir, expt_dir_paths, project_names,
                                  qc_normalize_matrix, inc_list_file,
                                  exec_list_file, qc_option)
    } else {
        load_10x_matrices_union(root_dir, expt_dir_paths, project_names)
    }
    if (!is.null(subset_list)) {
        nmat_list <- length(athaliana_mlist)
        tmp_mat_list <- du_lapply(seq_len(nmat_list),
            function(i) {
                cnames <- intersect(colnames(athaliana_mlist[[i]]),
                                             subset_list)
                if (length(cnames) > 0) {
                    cat("Subset for ", short_names[i], ": ", 
                        dim(athaliana_mlist[[i]]), length(subset_list),
                        length(cnames),
                        dim(athaliana_mlist[[i]][, cnames]), "\n")
                    athaliana_mlist[[i]][, cnames]
                } else {
                    cat("Subset for ", short_names[i], ": ",
                        length(subset_list), length(cnames),
                        dim(athaliana_mlist[[i]]), "\n")
                    athaliana_mlist[[i]]
                }
            })
        athaliana_mlist <- tmp_mat_list
    }
    clst <- combined_expr_matrix(athaliana_mlist, short_names)
    athaliana_combmat <- clst[[1]]
    athaliana_batch_names <- clst[[2]]
    load_end = Sys.time()
    cat("...End Loading Objects", format(load_end, "%a %b %d %X %Y"), "\n")

    integ_start = Sys.time()
    cat("Start Integ. objects...", format(integ_start, "%a %b %d %X %Y"), "\n")
    beer_obj <- BEER::BEER(athaliana_combmat, athaliana_batch_names)
    integrated_sobject <- beer_obj$seurat
    integrated_sobject@meta.data["dataset"] <- athaliana_batch_names
    integ_end = Sys.time()
    cat("...End Integrating Objects", format(integ_end, "%a %b %d %X %Y"), "\n")

    pca_start = Sys.time()
    cat("Start Scale & Run PCA...", format(pca_start, "%a %b %d %X %Y"), "\n")

    pca_end = Sys.time()
    cat("...End Scale&PCA", format(pca_end, "%a %b %d %X %Y"), "\n")

    cluster_start = Sys.time()
    cat("Start Clustering...", format(cluster_start, "%a %b %d %X %Y"), "\n")
    if (!is.null(clust_algorithm)) {
        if (vis_option == "umap") {
            integrated_sobject <- beer_combined_umap(integrated_sobject,
                out_dir, "pca", (beer_obj)$select, clust_algorithm,
                img_option, save_suffix)
        } else if (vis_option == "tsne") {
            integrated_sobject <- beer_combined_tsne(integrated_sobject,
               out_dir, "pca", (beer_obj)$select, clust_algorithm,
               img_option, save_suffix)
        }
    }
    cluster_end = Sys.time()
    cat("End Clustering...", format(cluster_end, "%a %b %d %X %Y"), "\n")

    save_start = Sys.time()
    cat("Start Saving...", format(save_start, "%a %b %d %X %Y"), "\n")
    if (save_option) {
        save(clst, beer_obj, integrated_sobject, file = paste(out_dir, "/",
            "BEER", save_suffix, ".Rdata", sep = ""))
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

beer_find_markers <- function(integrated_sobject, out_dir, vis_option,
                             img_option, test_option, out_prefix,
                             all_markers_file, dot_markers_file) {

    if (!(is.na(all_markers_file))) {
        cat("Generating All Markers ... \n")
        mkdf <- Seurat::FindAllMarkers(integrated_sobject,
                                      test.use = test_option)
        write.table(mkdf, all_markers_file, row.names = FALSE, sep = "\t")
    }

    if (!(is.na(dot_markers_file))) {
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
                  "-beer-dot-markers-seurat", out_prefix, ".",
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
beer_cluster <- function(root_dir, data_file, out_dir, qc_option, vis_option,
                        img_option, test_option, save_option, inc_list_file,
                        exec_list_file, clust_algorithm,
                        robject_file, gen_markers, dot_markers_file,
                        subset_list_file=NA) {

    subset_list <- if (is.na(subset_list_file)) {
        NULL
    } else {
        read.table(subset_list_file, header = FALSE,
                   stringsAsFactors = FALSE)$V1
    }

    save_suffix <- paste("-", qc_option, "-c", clust_algorithm, sep = "")
    integrated_sobject <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        integrated_sobject
    } else {
        beer_integrate(root_dir, data_file, out_dir, qc_option, vis_option,
           img_option, save_option, save_suffix,
           inc_list_file, exec_list_file, clust_algorithm, subset_list)
    }


    all_markers_file <- if (gen_markers) {
     paste(out_dir, paste(vis_option, "-beer-markers.tsv", sep = ""), sep = "/")
    } else {
     NA
    }
    beer_find_markers(integrated_sobject, out_dir, vis_option, img_option,
        test_option, save_suffix,
        all_markers_file, dot_markers_file)

    integrated_sobject
}


beer_cluster_loop <- function(clst, integrated_sobject, subset_list,
                             ambig_function, known_mg_file, ncells, out_dir,
                             vis_option, img_option, test_option, save_option,
                             save_prefix, markers_file, dot_markers_file) {

    for (nround in 2:11) {
        cat("Running round ...", nround, "\n")
        if (length(subset_list) == 0) {
            cat("Empty subset at round ", nround, "\n")
            break
        }
        ematx <- clst[[1]]
        bnames <- clst[[2]]
        athaliana_sub_matrix <- ematx[, !(integrated_sobject@active.ident %in%
            as.character(subset_list))]
        athaliana_sub_bnames <- bnames[!(integrated_sobject@active.ident %in%
            as.character(subset_list))]
        # cat('Sub matrix size : ', nround, dim(athaliana_sub_matrix),
        # length(athaliana_sub_bnames))
        beer_obj <- BEER::BEER(athaliana_sub_matrix, athaliana_sub_bnames)
        integrated_sobject <- beer_obj$seurat
        integrated_sobject@meta.data["dataset"] <- athaliana_sub_bnames

        if (vis_option == "umap") {
            integrated_sobject <- beer_combined_umap(integrated_sobject,
                out_dir, "pca", (beer_obj)$select, img_option,
                paste(save_prefix, as.character(nround), sep = ""))
        }
        if (vis_option == "tsne") {
            integrated_sobject <- beer_combined_tsne(integrated_sobject,
                out_dir, "pca", (beer_obj)$select, img_option,
                paste(save_prefix,  as.character(nround), sep = ""))
        }

        clst <- list(athaliana_sub_matrix, athaliana_sub_bnames)
        if (save_option) {
            save(clst, beer_obj, integrated_sobject, file = paste(out_dir,
                "/", "BEER", save_prefix, nround, ".Rdata",
                sep = ""))
        }

        all_markers_file <- paste(out_dir, paste(vis_option, "-beer-markers-",
            save_prefix, nround, ".tsv", sep = ""), sep = "/")
        cat("Generating All Markers", nround, " ... \n")
        mkdf <- Seurat::FindAllMarkers(integrated_sobject,
                                       test.use = test_option)
        write.table(mkdf, all_markers_file, row.names = FALSE, sep = "\t")
        bdf <- top1_top2_clusters(known_mg_file, all_markers_file)
        print(bdf)
        top2_file <- paste(out_dir, paste("top2-markers-analysis-", save_prefix,
            nround, ".tsv", sep = ""), sep = "/")
        write.table(bdf, top2_file, row.names = FALSE, sep = "\t")
        amblst <- ambig_function(bdf)
        amb_clusters <- amblst[[1]]
        found_types <- amblst[[2]]
        for (ix in seq_len(length(found_types))) {
            ncells[found_types[ix]] <- ncells[found_types[ix]] +
                sum(integrated_sobject@active.ident %in%
                    as.character(amb_clusters[ix]))
        }
        cat("LOOP Matrix size : ", nround,
            length(levels(integrated_sobject@active.ident)),
            length(amb_clusters), paste(amb_clusters, collapse = ","),
            length(found_types), paste(found_types, collapse = ","),
            dim(clst[[1]]), length(clst[[2]]), ncells, "\n", sep = "\t")
        subset_list <- amb_clusters
    }
}

#' @export
beer_cluster_recurse <- function(rdata_file, data_file_csv, known_mg_file,
                                out_dir, qc_option, ambig_function, vis_option,
                                img_option, test_option, save_option,
                                markers_file, dot_markers_file) {
    load(rdata_file)
    print(ls())
    if (is.na(markers_file)) {
        markers_file <- paste(out_dir, paste(vis_option, "-beer-markers.tsv",
            sep = ""), sep = "/")
        cat("Generating markers file...\n")
        beer_find_markers(integrated_sobject, out_dir, vis_option,
                          impg.option, test_option, markers_file, NA)
    }

    bdf <- top1_top2_clusters(known_mg_file, markers_file)
    ntypes <- nrow(as.data.frame(bdf))
    print("NTP ", ntypes)
    ncells <- rep(0, ntypes)
    print(head(bdf))
    amblst <- ambig_function(bdf)
    alltop_lst <- all_top2(bdf)
    all_top1 <- alltop_lst[[1]]
    all_top2 <- alltop_lst[[2]]
    all_assigned <- unique(c(all_top1, all_top2))
    amb_clusters <- amblst[[1]]
    found_types <- amblst[[2]]
    for (ix in seq_len(length(found_types))) {
        ncells[found_types[ix]] <- sum(integrated_sobject@active.ident %in%
            as.character(amb_clusters[ix]))
    }
    nround <- 1
    tx <- read.table(markers_file, header = T, stringsAsFactors = F)
    all_clusters <- as.numeric(unique(tx$cluster))
    unassigned_clusters <- setdiff(all_clusters, all_assigned)
    cat("Matrix assigned clusters:", paste(all_assigned, collapse = ","),
        paste(unassigned_clusters, collapse = ","), "\n", sep = "\t")
    cat("BLOOP Matrix size : ", "ROUND", "NCLUSTERS", "NNONAMBG",
        "NONAMBG_CLUSTERS", "NTYPES", "FOUND_TYPES", "MATRIX_SIZE",
        "NUM_CELLS", "TYPE_CELLS", "\n", sep = "\t")
    cat("BLOOP Matrix size : ", nround,
        length(levels(integrated_sobject@active.ident)),
        length(amb_clusters), paste(amb_clusters, collapse = ","),
        length(found_types), paste(found_types, collapse = ","),
        dim(clst[[1]]), length(clst[[2]]),
        ncells, "\n", sep = "\t")
    save_prefix <- "R1-"
    beer_cluster_loop(clst, integrated_sobject, all_assigned, ambig_function,
        known_mg_file, ncells, out_dir, vis_option, img_option, test_option,
        save_option, save_prefix, markers_file, dot_markers_file)


    save_prefix <- "R2-"
    beer_cluster_loop(clst, integrated_sobject, unassigned_clusters,
        ambig_function, known_mg_file, ncells, out_dir, vis_option, img_option,
        test_option, save_option, save_prefix, markers_file, dot_markers_file)
}

#' @export
beer_custom_cluster <- function(root_dir, data_file, out_dir, cluster_file,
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


    save_suffix <- paste("-custom-", qc_option, "c",
                          clust_algorithm, sep = "")
    integrated_sobject <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        integrated_sobject
    } else {
        beer_integrate(root_dir, data_file, out_dir, qc_option, "none",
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
    beer_find_markers(integrated_sobject, out_dir, vis_option, img_option,
                      test_option, save_suffix,
                      all_markers_file, dot_markers_file)

    integrated_sobject

}
