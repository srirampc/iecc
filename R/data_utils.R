
#' @importFrom magrittr "%>%"

du_lapply <- function(x, fun, ...) {
    if (future::nbrOfWorkers() == 1) {
        lapply(x, fun, ...)
    } else {
        cat("Run in parallel \n")
        future.apply::future_lapply(x, fun, ...)
    }
}

load_10x_matrices <- function(base_dir, dir_paths, data_names) {
    mat10x_list <- du_lapply(seq_len(length(dir_paths)), function(i) {
        mtx <- Seurat::Read10X(paste(base_dir, dir_paths[i], sep = ""))
        mtx
    })
    names(mat10x_list) <- data_names
    print(sapply(mat10x_list, dim))

    common_gene_names <- rownames(mat10x_list[[1]])
    if (length(mat10x_list) > 1) {
        for (i in 2:length(mat10x_list)) {
            common_gene_names <- intersect(common_gene_names,
                                           rownames(mat10x_list[[i]]))
        }
    }

    for (i in seq_len(length(mat10x_list))) {
        mat10x_list[[i]] <- mat10x_list[[i]][common_gene_names, ]
    }
    print(sapply(mat10x_list, dim))
    mat10x_list
}

load_10x_matrices_union <- function(base_dir, dir_paths, data_names) {
    mat10x_list <- du_lapply(seq_len(length(dir_paths)), function(i) {
        mtx <- Seurat::Read10X(paste(base_dir, dir_paths[i], sep = ""))
        mtx
    })
    names(mat10x_list) <- data_names
    print(sapply(mat10x_list, dim))

    all_gene_names <- rownames(mat10x_list[[1]])
    if (length(mat10x_list) > 1) {
        for (i in 2:length(mat10x_list)) {
           all_gene_names <- union(all_gene_names, rownames(mat10x_list[[i]]))
        }
    }

    for (i in seq_len(length(mat10x_list))) {
        missing_genes <- setdiff(all_gene_names, rownames(mat10x_list[[i]]))
        mtx1 <- as.matrix(mat10x_list[[i]])
        mtx2 <- matrix(rep(0, dim(mtx1[2]) * length(missing_genes)),
                  nrow = length(missing_genes), ncol = dim(mtx1[2]))
        rownames(mtx2) <- missing_genes
        mtx <- rbind(mtx1, mtx2)
        mat10x_list[[i]] <- mtx[all_gene_names, ]
    }
    print(sapply(mat10x_list, dim))
    mat10x_list
}

load_10x_seurat_objects <- function(base_dir, dir_paths, data_names,
                        short_names, dim_name = "dataset", min_cells = 3,
                        min_feats = 200, nfeats = 2000) {

    mat10x_list <- load_10X_matrices(base_dir, dir_paths, data_names)
    mat10x_sobjects <- du_lapply(seq_len(length(mat10x_list)), function(i) {
        cmatx <- mat10x_list[[i]]
        sobj <- Seurat::CreateSeuratObject(counts = cmatx,
                    project = data_names[i], min.cells = min_cells,
                    min.features = min_feats)
        sobj <- Seurat::NormalizeData(sobj)
        sobj <- Seurat::FindVariableFeatures(sobj, selection.method = "vst",
                    nfeatures = nfeats)
        sobj@meta.data[dim_name] <- c(rep(short_names[i], ncol(cmatx)))
        sobj
    })
    cat("Objects loaded and Normalized")
    mat10x_sobjects
}


integrate_seurat_objects <- function(athaliana_sobj, anc_feat, ndims = 1:30) {
    athaliana_anchors <- Seurat::FindIntegrationAnchors(
        object.list = athaliana_sobj, anchor.features = anc_feat, dims = ndims)
    Seurat::IntegrateData(anchorset = athaliana_anchors, dims = ndims)
}


combined_expr_matrix <- function(data_mlist, short_names) {
    data_batch_names <- lapply(seq_len(length(data_mlist)), function(i) {
        c(rep(short_names[i], ncol(data_mlist[[i]])))
    })
    data_unames <- lapply(seq_len(length(data_mlist)), function(i) {
      stringr::str_c(short_names[i], seq_len(ncol(data_mlist[[i]])), sep = "-")
    })
    data_batch_names <- do.call("c", data_batch_names)
    data_unames <- do.call("c", data_unames)
    data_combmat <- do.call("cbind", data_mlist)
    rownames(data_combmat) <- rownames(data_mlist[[1]])
    colnames(data_combmat) <- data_unames
    list(data_combmat, data_batch_names)
}

matrix_seurat_object <- function(data_combmat, data_batch_names,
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

combined_seurat_object <- function(data_mlist, short_names, normalize = TRUE,
                                project = "ATHSC", dim_name = "dataset",
                                mincells = 5, nfeat = 2000, npcs = 20) {
    clst <- combined_expr_matrix(data_mlist, short_names)
    data_combmat <- clst[[1]]
    data_batch_names <- clst[[2]]
    matrix_seurat_object(data_combmat, data_batch_names, normalize, project,
        dim_name, mincells, nfeat, npcs)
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

qcload_10x_matrices <- function(base_dir, dir_paths, data_names, qc_function,
                        inc_list_file, exc_list_file) {
    mat10x_list <- du_lapply(seq_len(length(dir_paths)), function(i) {
        cat("Loading ", dir_paths[i], "...\n")
        qc_function(paste(base_dir, dir_paths[i], sep = "/"), inc_list_file,
            exc_list_file)
    })
    names(mat10x_list) <- data_names
    print(sapply(mat10x_list, dim))

    common_gene_names <- rownames(mat10x_list[[1]])
    if (length(mat10x_list) > 1) {
        for (i in 2:length(mat10x_list)) {
            common_gene_names <- intersect(common_gene_names,
                                           rownames(mat10x_list[[i]]))
        }
    }

    for (i in seq_len(length(mat10x_list))) {
        mat10x_list[[i]] <- mat10x_list[[i]][common_gene_names, ]
    }
    cat("Matrix Objects loaded for all datasets", sapply(mat10x_list, dim),
        "\n")

    mat10x_list
}


qcload_10x_matrices_union <- function(base_dir, dir_paths, data_names,
                                  qc_function, inc_list_file, exc_list_file) {
    mat10x_list <- du_lapply(seq_len(length(dir_paths)), function(i) {
        cat("Loading ", dir_paths[i], "...\n")
        qc_function(paste(base_dir, dir_paths[i], sep = "/"), inc_list_file,
            exc_list_file)
    })
    names(mat10x_list) <- data_names
    print(sapply(mat10x_list, dim))

    all_gene_names <- rownames(mat10x_list[[1]])
    if (length(mat10x_list) > 1) {
        for (i in 2:length(mat10x_list)) {
            all_gene_names <- union(all_gene_names, rownames(mat10x_list[[i]]))
        }
    }

    for (i in seq_len(length(mat10x_list))) {
        missing_genes <- setdiff(all_gene_names, rownames(mat10x_list[[i]]))
        mtx1 <- as.matrix(mat10x_list[[i]])
        mtx2 <- matrix(rep(0, dim(mtx1)[2] * length(missing_genes)),
                      nrow = length(missing_genes), ncol = dim(mtx1)[2])
        rownames(mtx2) <- missing_genes
        mtx <- rbind(mtx1, mtx2)
        mat10x_list[[i]] <- mtx[all_gene_names, ]
    }
    cat("Matrix Objects loaded for all datasets", sapply(mat10x_list, dim),
        "\n")

    mat10x_list
}

qcload_10x_seurat_objects <- function(base_dir, dir_paths, data_names,
     short_names, qc_function, inc_list_file, exc_list_file,
     dim_name = "dataset", nfeats = 2000, min.cells = 2, min.feats = 200) {

    mat10x_sobjects <- du_lapply(seq_len(length(dir_paths)), function(i) {
        cat("Loading ", dir_paths[i], "...\n")
        cmatx <- qc_function(paste(base_dir, dir_paths[i], sep = "/"),
                             inc_list_file, exc_list_file)
        colnames(cmatx) <- stringr::str_c(short_names[i], 1:dim(cmatx)[2],
                                          sep = "_")
        sobj <- Seurat::CreateSeuratObject(counts = cmatx,
                            project = data_names[i], min.cells = min.cells,
                            min.features = min.feats)
        # Should Normalize ? sobj = NormalizeData(sobj)
        sobj <- Seurat::FindVariableFeatures(sobj, selection.method = "vst",
            nfeatures = nfeats)
        sobj@meta.data[dim_name] <- c(rep(short_names[i], ncol(cmatx)))
        sobj
    })
    cat("Seurat Objects loaded for all datasets\n")
    mat10x_sobjects
}
