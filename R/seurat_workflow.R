#' @importFrom magrittr "%>%"

create_seurat_object <- function(data_combmat, data_batch_names,
                     normalize = TRUE, project = "ATHSC", dim_name = "dataset",
                     mincells = 5, nfeat = 2000, npcs = 20) {
    data_sobj <- Seurat::CreateSeuratObject(counts = data_combmat,
                               project = project, min.cells = mincells)
    data_sobj@meta.data[dim_name] <- data_batch_names
    if (normalize == TRUE) {
        data_sobj <- data_sobj %>% Seurat::NormalizeData(verbose = FALSE)
    }
    data_sobj <- data_sobj %>% Seurat::ScaleData(verbose = FALSE)
    data_sobj <- data_sobj %>% Seurat::FindVariableFeatures(
        selection.method = "vst", nfeatures = nfeat, verbose = FALSE)
    #
    if (npcs > 0) {
        data_sobj <- data_sobj %>% Seurat::RunPCA(
            pc.genes = (data_sobj)@var.genes, npcs = npcs, verbose = FALSE)
    }
    data_sobj
}


create_seurat_objects_list <- function(mat10x_list, data_names,
                           short_names, dim_name = "dataset", normalize = TRUE,
                           min_cells = 3,  min_feats = 200, nfeats = 2000) {

    du_lapply(seq_len(length(mat10x_list)), function(i) {
        cmatx <- mat10x_list[[i]]
        colnames(cmatx) <- stringr::str_c(short_names[i], 1:dim(cmatx)[2],
                                          sep = "_")
        sobj <- Seurat::CreateSeuratObject(counts = cmatx,
                    project = data_names[i], min.cells = min_cells,
                    min.features = min_feats)
        if (normalize) {
            sobj <- Seurat::NormalizeData(sobj)
        }
        sobj <- Seurat::FindVariableFeatures(sobj, selection.method = "vst",
                    nfeatures = nfeats)
        sobj@meta.data[dim_name] <- c(rep(short_names[i], ncol(cmatx)))
        sobj
    })
}

load_10x_seurat_objects <- function(base_dir, dir_paths, data_names,
                        short_names, dim_name = "dataset", min_cells = 3,
                        min_feats = 200, nfeats = 2000) {

    mat10x_list <- load_10x_matrices(base_dir, dir_paths, data_names)
    mat10x_sobjects <- create_seurat_objects_list(
                        mat10x_list, data_names, short_names, dim_name, TRUE,
                        min_cells, min_feats, nfeats)
    cat("Seurat Objects loaded for all datasets\n")
    mat10x_sobjects
}

load_10x_seurat_objects_union <- function(base_dir, dir_paths, data_names,
                        short_names, dim_name = "dataset", min_cells = 3,
                        min_feats = 200, nfeats = 2000) {

    mat10x_list <- load_10x_matrices_union(base_dir, dir_paths, data_names)
    mat10x_sobjects <- create_seurat_objects_list(
                        mat10x_list, data_names, short_names, dim_name, TRUE,
                        min_cells, min_feats, nfeats)
    cat("Seurat Objects loaded for all datasets\n")
    mat10x_sobjects
}

qcload_10x_seurat_objects <- function(base_dir, dir_paths, data_names,
     short_names, qc_function, inc_list_file, exc_list_file,
     dim_name = "dataset", nfeats = 2000, min.cells = 2, min.feats = 200) {

    mat10x_list <- qcload_10x_matrices(base_dir, dir_paths, data_names,
                                qc_function, inc_list_file, exc_list_file)

    # Should Normalize ? sobj = NormalizeData(sobj)
    mat10x_sobjects <- create_seurat_objects_list(
                        mat10x_list, data_names, short_names, dim_name, FALSE,
                        min_cells, min_feats, nfeats)
    cat("Seurat Objects loaded for all datasets\n")
    mat10x_sobjects
}

qcload_10x_seurat_objects_union <- function(base_dir, dir_paths, data_names,
     short_names, qc_function, inc_list_file, exc_list_file,
     dim_name = "dataset", nfeats = 2000, min.cells = 2, min.feats = 200) {

    mat10x_list <- qcload_10x_matrices_union(base_dir, dir_paths, data_names,
                                qc_function, inc_list_file, exc_list_file)

    # Should Normalize ? sobj = NormalizeData(sobj)
    mat10x_sobjects <- create_seurat_objects_list(
                        mat10x_list, data_names, short_names, dim_name, FALSE,
                        min_cells, min_feats, nfeats)
    cat("Seurat Objects loaded for all datasets\n")
    mat10x_sobjects
}

combined_seurat_object <- function(data_mlist, short_names, normalize = TRUE,
                                project = "ATHSC", dim_name = "dataset",
                                mincells = 5, nfeat = 2000, npcs = 20) {
    clst <- combined_expr_matrix(data_mlist, short_names)
    data_combmat <- clst[[1]]
    data_batch_names <- clst[[2]]
    create_seurat_object(data_combmat, data_batch_names, normalize, project,
        dim_name, mincells, nfeat, npcs)
}


integrate_seurat_objects <- function(athaliana_sobj, anc_feat, ndims = 1:30) {
    athaliana_anchors <- Seurat::FindIntegrationAnchors(
        object.list = athaliana_sobj, anchor.features = anc_feat, dims = ndims)
    Seurat::IntegrateData(anchorset = athaliana_anchors, dims = ndims)
}

cluster_umap_seurat <- function(data_sobj, reduce_by, resolution = 0.5,
                                dims = 1:20) {
    data_sobj <- data_sobj %>% Seurat::RunUMAP(reduction = reduce_by,
                                               dims = dims)
    data_sobj <- data_sobj %>% Seurat::FindNeighbors(reduction = reduce_by,
                                                    dims = dims)
    data_sobj <- data_sobj %>% Seurat::FindClusters(resolution = resolution)
    data_sobj <- data_sobj %>% identity()
    data_sobj
}


cluster_tsne_seurat <- function(data_sobj, reduce_by, resolution = 0.5,
                                dims = 1:20) {
    data_sobj <- data_sobj %>% Seurat::RunTSNE(reduction = reduce_by,
                                               dims = dims)
    data_sobj <- data_sobj %>% Seurat::FindNeighbors(reduction = reduce_by,
                                                    dims = dims)
    data_sobj <- data_sobj %>% Seurat::FindClusters(resolution = resolution)
    data_sobj <- data_sobj %>% identity()
    data_sobj
}



seurat_combined_umap <- function(athaliana, out_dir, reduce_by = "pca",
                        dims = 1:30, img_option = "png", out_suffix = "") {
    #
    athaliana <- cluster_umap_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by = "umap", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by,
                "-seurat-umap-grouped", out_suffix, ".",
                     img_option,  sep = ""), sep = "/"))
    #
    dim_plot(athaliana, reduce_by = "umap", group = NULL, label = TRUE,
        width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
            "-seurat-umap-integrated", out_suffix, ".",
                     img_option,  sep = ""), sep = "/"))
    athaliana
}


seurat_combined_tsne <- function(athaliana, out_dir, reduce_by = "pca",
    dims = 1:30, img_option = "png", out_suffix = "") {
    #
    athaliana <- cluster_tsne_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by = "tsne", group = "dataset",
             split = "dataset", width = 10, height = 4,
             out_file = paste(out_dir, paste(reduce_by,
                "-seurat-tsne-grouped", out_suffix, ".",
                     img_option,  sep = ""), sep = "/"))
    #
    dim_plot(athaliana, reduce_by = "tsne", group = NULL, label = TRUE,
        width = 6, height = 4, out_file = paste(out_dir, paste(reduce_by,
            "-seurat-tsne-integrated.", out_suffix, ".",
                     img_option,  sep = ""), sep = "/"))
    athaliana
}

seurat_integrate <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                           img_option, save_option, save_suffix,
                           inc_list_file, exec_list_file) {
    data_df <- read.csv(data_file, header = TRUE, stringsAsFactors = FALSE)
    print(head(data_df))
    expt_dir_paths <- data_df[, "dir.paths"]
    short_names <- data_df[, "short.names"]
    project_names <- data_df[, "project.names"]

    athaliana_sobj <- if (as.logical(qc_flag)) {
        qcload_10x_seurat_objects_union(root_dir, expt_dir_paths,
                            project_names, short_names, qc_normalize_matrix,
                            include_genes_file, exclude_genes_file)
    } else {
        load_10x_seurat_objects(root_dir, expt_dir_paths, project_names,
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

    if (!is.na(vis_option)) {
        if (vis_option == "umap") {
            athaliana_integrated <- seurat_combined_umap(athaliana_integrated,
                out_dir, "pca", 1:30, img_option, save_suffix)
        } else if (vis_option == "tsne") {
            athaliana_integrated <- seurat_combined_tsne(athaliana_integrated,
                out_dir, "pca", 1:30, img_option, save_suffix)
        }
    }
    if (save_option) {
        save(athalina_integrated, file = paste(out_dir, "/",
            "Seurat-processing-", save_suffix, ".Rdata", sep = ""))
    }
    athaliana_integrated
}

seurat_find_markers <- function(athalina_integrated, out_dir, vis_option,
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
            npresent <- genes_plot %in% rownames(athalina_integrated)
            cat(dxf, pfx, sum(npresent), sum(!npresent), "\n")
            if (sum(npresent) > 0) {
                dot_fname <- paste(out_dir, paste(pfx, "-dot-markers-seurat.",
                            out_prefix, ".", img_option, sep = ""), sep = "/")
                px <- Seurat::DotPlot(athaliana_integrated,
                                      features = genes_plot) +
                            ggtitle(pfx)
                ggplot2::ggsave(dot_fname, px, width = 16, height = 8)
            }
        }
    }


}

#' @export
seurat_cluster <- function(root_dir, data_file, out_dir, qc_flag, vis_option,
                           img_option, test_option, save_option,
                           include_genes_file, exclude_genes_file, robject_file,
                           gen_markers, dot_markers_file) {
    athalina_integrated <- if (!is.na(robject_file)) {
        cat("Loading object file ", robject_file, "...\n")
        load(robject_file)
        athalina_integrated
    } else {
        seurat_integrate(root_dir, data_file, out_dir, qc_flag, vis_option,
                         img_option, save_option, "",
                         inc_list_file, exec_list_file)
    }
    print(athalina_integrated@reductions)

    all_markers_file <- if (gen_markers) {
         paste(out_dir, paste(vis_option, "-seurat-markers.tsv", sep = ""),
               sep = "/")
    } else {
     NA
    }

    seurat_find_markers(athalina_integrated, out_dir, vis_option, img_option,
        test_option, "", all_markers_file, dot_markers_file)

    athalina_integrated
}
