
beer_combined_umap <- function(seruat_obj, out_dir, reduce_by, dims,
                              img_option = "png", out_suffix = "") {
    #
    seruat_obj <- cluster_umap_seurat(seruat_obj, reduce_by, 0.5, dims)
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
                              img_option = "png", out_suffix = "") {
    #
    seruat_obj <- cluster_tsne_seurat(seruat_obj, reduce_by, 0.5, dims)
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

beer_integrate <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                           img_option, save_option, save_suffix,
                           inc_list_file, exec_list_file) {

    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    athaliana_mlist <- if (as.logical(qc_flag)) {
        qcload_10x_matrices_union(root_dir, expt_dir_paths, project_names,
                                  qc_normalize_matrix, inc_list_file,
                                  exec_list_file)
    } else {
        load_10x_matrices(root_dir, expt_dir_paths, project_names)
    }
    clst <- combined_expr_matrix(athaliana_mlist, short_names)
    athaliana_combmat <- clst[[1]]
    athaliana_batch_names <- clst[[2]]
    beer_obj <- BEER::BEER(athaliana_combmat, athaliana_batch_names)
    athalina_integrated <- beer_obj$seurat
    athalina_integrated@meta.data["dataset"] <- athaliana_batch_names

    if (vis_option == "umap") {
        athalina_integrated <- beer_combined_umap(athalina_integrated,
            out_dir, "pca", (beer_obj)$select, img_option, save_suffix)
    } else if (vis_option == "tsne") {
        athalina_integrated <- beer_combined_tsne(athalina_integrated,
           out_dir, "pca", (beer_obj)$select, img_option, save_suffix)
    }

    if (save_option) {
        save(clst, beer_obj, athalina_integrated, file = paste(out_dir, "/",
            "BEER-processing-", save_suffix, ".Rdata", sep = ""))
    }
    athalina_integrated
}

beer_find_markers <- function(athalina_integrated, out_dir, vis_option,
                             img_option, test_option, out_prefix,
                             all_markers_file, dot_markers_file) {

    if (!(is.na(all_markers_file))) {
        cat("Generating All Markers ... \n")
        mkdf <- Seurat::FindAllMarkers(athalina_integrated,
                                      test.use = test_option)
        write.table(mkdf, all_markers_file, row.names = FALSE, sep = "\t")
    }

    if (!(is.na(dot_markers_file))) {
        mdf <- read.table(dot_markers_file, stringsAsFactors = F, sep = "\t")
        for (dxf in mdf$V1) {
            gdf <- read.table(dxf, header = T, sep = "\t", stringsAsFactors = F)
            genes_plot <- gdf$ID
            pfx <- gsub("\\.tsv", "", basename(dxf))
            npresent <- genes_plot %in% rownames(athalina_integrated)
            cat(dxf, pfx, sum(npresent), sum(!npresent), genes_plot[!npresent],
                "\n")
            if (sum(npresent) > 0) {
                genes_plot <- genes_plot[npresent]
                dot_fname <- paste(out_dir, paste(pfx,
                  "-beer-dot-markers-seurat", out_prefix, ".",
                   img_option, sep = ""), sep = "/")
                px <- Seurat::DotPlot(athalina_integrated,
                                     features = genes_plot) +
                  ggplot2::ggtitle(pfx)
                ggplot2::ggsave(dot_fname, px, width = 16, height = 8)
            }
        }
    }

}

#' @export
beer_cluster <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                        img_option, test_option, save_option, inc_list_file,
                        exec_list_file, robject_file, gen_markers,
                        dot_markers_file) {

    athalina_integrated <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        athalina_integrated
    } else {
        beer_integrate(root_dir, data_file, out_dir, qc_flag, vis_option,
           img_option, save_option, "", inc_list_file, exec_list_file)
    }


    all_markers_file <- if (gen_markers) {
     paste(out_dir, paste(vis_option, "-beer-markers.tsv", sep = ""), sep = "/")
    } else {
     NA
    }
    beer_find_markers(athalina_integrated, out_dir, vis_option, img_option,
        test_option, "", all_markers_file, dot_markers_file)

    athalina_integrated
}


beer_cluster_loop <- function(clst, athalina_integrated, subset_list,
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
        athaliana_sub_matrix <- ematx[, !(athalina_integrated@active.ident %in%
            as.character(subset_list))]
        athaliana_sub_bnames <- bnames[!(athalina_integrated@active.ident %in%
            as.character(subset_list))]
        # cat('Sub matrix size : ', nround, dim(athaliana_sub_matrix),
        # length(athaliana_sub_bnames))
        beer_obj <- BEER(athaliana_sub_matrix, athaliana_sub_bnames)
        athalina_integrated <- beer_obj$seurat
        athalina_integrated@meta.data["dataset"] <- athaliana_sub_bnames

        if (vis_option == "umap") {
            athalina_integrated <- beer_combined_umap(athalina_integrated,
                out_dir, "pca", (beer_obj)$select, img_option,
                paste(save_prefix, as.character(nround), sep = ""))
        }
        if (vis_option == "tsne") {
            athalina_integrated <- beer_combined_tsne(athalina_integrated,
                out_dir, "pca", (beer_obj)$select, img_option,
                paste(save_prefix,  as.character(nround), sep = ""))
        }

        clst <- list(athaliana_sub_matrix, athaliana_sub_bnames)
        if (save_option) {
            save(clst, beer_obj, athalina_integrated, file = paste(out_dir,
                "/", "BEER-processing-", save_prefix, nround, ".Rdata",
                sep = ""))
        }

        all_markers_file <- paste(out_dir, paste(vis_option, "-beer-markers-",
            save_prefix, nround, ".tsv", sep = ""), sep = "/")
        cat("Generating All Markers", nround, " ... \n")
        mkdf <- Seurat::FindAllMarkers(athalina_integrated,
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
                sum(athalina_integrated@active.ident %in%
                    as.character(amb_clusters[ix]))
        }
        cat("LOOP Matrix size : ", nround,
            length(levels(athalina_integrated@active.ident)),
            length(amb_clusters), paste(amb_clusters, collapse = ","),
            length(found_types), paste(found_types, collapse = ","),
            dim(clst[[1]]), length(clst[[2]]), ncells, "\n", sep = "\t")
        subset_list <- amb_clusters
    }
}

#' @export
beer_cluster_recurse <- function(rdata_file, data_file_csv, known_mg_file,
                                out_dir, ambig_function, vis_option,
                                img_option, test_option, save_option,
                                markers_file, dot_markers_file) {
    load(rdata_file)
    print(ls())
    if (is.na(markers_file)) {
        markers_file <- paste(out_dir, paste(vis_option, "-beer-markers.tsv",
            sep = ""), sep = "/")
        cat("Generating markers file...\n")
        beer_find_markers(athalina_integrated, out_dir, vis_option,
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
        ncells[found_types[ix]] <- sum(athalina_integrated@active.ident %in%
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
        length(levels(athalina_integrated@active.ident)),
        length(amb_clusters), paste(amb_clusters, collapse = ","),
        length(found_types), paste(found_types, collapse = ","),
        dim(clst[[1]]), length(clst[[2]]),
        ncells, "\n", sep = "\t")
    save_prefix <- "R1-"
    beer_cluster_loop(clst, athalina_integrated, all_assigned, ambig_function,
        known_mg_file, ncells, out_dir, vis_option, img_option, test_option,
        save_option, save_prefix, markers_file, dot_markers_file)


    save_prefix <- "R2-"
    beer_cluster_loop(clst, athalina_integrated, unassigned_clusters,
        ambig_function, known_mg_file, ncells, out_dir, vis_option, img_option,
        test_option, save_option, save_prefix, markers_file, dot_markers_file)
}
