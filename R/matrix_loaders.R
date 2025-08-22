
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
        mtx <- Seurat::Read10X(paste(base_dir, dir_paths[i], sep = "/"))
        colnames(mtx) <- stringr::str_c(data_names[i], colnames(mtx), sep = "-")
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
        mtx <- Seurat::Read10X(paste(base_dir, dir_paths[i], sep = "/"))
        colnames(mtx) <- stringr::str_c(data_names[i], colnames(mtx), sep = "-")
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

combined_expr_matrix <- function(data_mlist, short_names) {
    data_batch_names <- lapply(seq_len(length(data_mlist)), function(i) {
        c(rep(short_names[i], ncol(data_mlist[[i]])))
    })
    data_unames <- lapply(seq_len(length(data_mlist)), function(i) {
        if (is.na(colnames(data_mlist[[i]])) ||
          (length(colnames(data_mlist[[i]])) != dim(data_mlist[[i]])[2])) {
              stop(paste(short_names[i], "matrix has bad  colnames",
                   length(colnames(data_mlist[[i]])), " ",
                   dim(data_mlist[[i]])[2], "\n"))
        }
        #Q?  stringr::str_c(short_names[i], seq_len(ncol(data_mlist[[i]])),
        #Q??   sep = "-")
        #Q?  stringr::str_c(short_names[i], colnames(data_mlist[[i]]),
        #Q?? sep = "-")
        colnames(data_mlist[[i]])
    })
    data_batch_names <- do.call("c", data_batch_names)
    data_unames <- do.call("c", data_unames)
    data_combmat <- do.call("cbind", data_mlist)
    rownames(data_combmat) <- rownames(data_mlist[[1]])
    colnames(data_combmat) <- data_unames
    stopifnot(length(unique(data_unames)) == dim(data_combmat)[2])
    list(data_combmat, data_batch_names)
}

qcload_10x_matrices <- function(base_dir, dir_paths, data_names, qc_function,
                                inc_list_file, exc_list_file, qc_option) {
    mat10x_list <- du_lapply(seq_len(length(dir_paths)), function(i) {
        cat("Loading ", dir_paths[i], "...\n")
        mtx <- qc_function(paste(base_dir, dir_paths[i], sep = "/"),
                  inc_list_file, exc_list_file, qc_option)
        colnames(mtx) <- stringr::str_c(data_names[i], colnames(mtx), sep = "-")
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
    cat("Matrix Objects loaded for all datasets", sapply(mat10x_list, dim),
        "\n")

    mat10x_list
}


qcload_10x_matrices_union <- function(base_dir, dir_paths, data_names,
                                      qc_function, inc_list_file,
                                      exc_list_file, qc_option) {
    mat10x_list <- du_lapply(seq_len(length(dir_paths)), function(i) {
        cat("Loading ", dir_paths[i], "...\n")
        mtx <- qc_function(paste(base_dir, dir_paths[i], sep = "/"),
                           inc_list_file, exc_list_file, qc_option)
        colnames(mtx) <- stringr::str_c(data_names[i], colnames(mtx), sep = "-")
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
