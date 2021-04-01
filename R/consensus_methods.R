
read_cluster_data <- function(en_files) {
    df_lst <- lapply(en_files, function(fx) {
        df <- read.table(fx, stringsAsFactors = FALSE)
        colnames(df) <- c("Cell", "Cluster")
        rownames(df) <- as.character(df[, "Cell"])
        cat("RD ", fx, nrow(df), "\n")
        # print(head(df))
        df
    })
    frow_names <- df_lst[[1]][, "Cell"]
    lapply(df_lst, function(dfx) {
        rdfx <- dfx[frow_names, ]
        # print(head(rdfx))
        cat("RD 2: ", nrow(rdfx), "\n")
        rdfx
    })
}

euc_dist <- function(m) {
    cat("M Data : ", dim(m), sum(m > 0), sum(m < 0),
        max(m), min(m), "\n")
    mtm <- Matrix::tcrossprod(m)
    sq <- rowSums(m * m)
    otmx <- outer(sq, sq, "+") - 2 * mtm
    cat("OTMX : ", dim(otmx), sum(otmx > 0), sum(otmx < 0),
        max(otmx), min(otmx), "\n")
    otmx[otmx < 0] <- 0
    sqrt(otmx)
}

cspa_consensus_avg <- function(cons_mat_lst) {
    nsolutions <- length(cons_mat_lst)
    rx <- Reduce(`+`, cons_mat_lst)
    cat("Reduced consensus !", dim(rx), sum(is.na(rx)), "\n")
    rx <- magrittr::divide_by(rx, nsolutions)
    cat("Prepared consensus !", dim(rx), sum(is.na(rx)), "\n")
    rx
}

cspa_consensus_dist <- function(cons_mat_lst) {
    rx <- cspa_consensus_avg(cons_mat_lst)
    #Alt. 1 : rx <- stats::dist(rx)
    #Reqd ? : rx <- wordspace::dist.matrix(rx)
    rx <- euc_dist(rx)
    cat("Dist matrix constructed!", dim(rx), max(rx), min(rx),
        sum(is.na(rx)), str(rx), "\n")
    rx
}

cspa_consensus_hctree <- function(cons_mat_lst) {
    rx <- cspa_consensus_dist(cons_mat_lst)
    hx <- fastcluster::hclust(as.dist(rx), method = "average")
    hx
}

min_cluster_count <- function(df_list) {
    amx <- sapply(df_list, function(df) {
        x <- df[, "Cluster"]
        ifelse(!all(is.na(x)), max(x, na.rm = TRUE) + 1, 0)
    })
    #Should i ? print(amx)
    min(amx)
}

#' @export
cspa_consensus_ensembles <- function(en_files, out_file,
                                     save_option = FALSE,
                                     out_mat_file = NA,
                                     nk = NULL) {
    cat("EN files : ", en_files, "\n")
    df_list <- read_cluster_data(en_files)
    nk <- if (is.null(nk)) {
        min_cluster_count(df_list)
    } else {
        nk
    }
    cat("No. of clusters :", nk, "\n")

    cons_mat_lst <- lapply(df_list, function(dfx) {
        diceR::consensus_matrix(dfx[, "Cluster"])
    })
    cat("DiceR Matrix :", sapply(cons_mat_lst, dim), "\n")

    #Testing: cons_avg
    cons_avg <- cspa_consensus_avg(cons_mat_lst)
    if (!is.na(out_mat_file)) {
         rxn <- df_list[[1]][, "Cell"]
         rownames(cons_avg) <- colnames(cons_avg) <- rxn
         rsh_df <- reshape2::melt(cons_avg)
         levels(rsh_df$Var1) <- stringr::str_replace(levels(rsh_df$Var2),
                                                     stringr::fixed("."), "-")
         cat("Writing Matrix..", nrow(rsh_df),
             sum(levels(rsh_df$Var1) == levels(rsh_df$Var2)))
         rsh_df <- rsh_df[as.integer(rsh_df$Var1) < as.integer(rsh_df$Var2), ]
         rsh_df <- rsh_df[rsh_df$value > 0, ]
         write.table(rsh_df, out_mat_file, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
    }

    cons_dist <- euc_dist(cons_avg)
    cat("Dist matrix constructed!", dim(cons_dist), max(cons_dist),
         min(cons_dist), sum(is.na(cons_dist)), str(cons_dist), "\n")

    cons_cluster_tree <- fastcluster::hclust(as.dist(cons_dist),
                                             method = "average")
    cat("Tree constructed : ", as.character(str(cons_cluster_tree)), "\n")
    if (save_option) {
        base_dir <- dirname(out_file)
        data_file <- paste(base_dir, "PCSA-Consensus-Tree.Rdata", sep = "/")
        save(cons_cluster_tree, file = data_file)
        cat("Tree saved : ", as.character(str(cons_cluster_tree)), "\n")
    }
    nk <- ifelse(nk < nrow(cons_cluster_tree$merge), nk, 2)
    cat("Updated No. of clusters :", nk, "\n")
    cons_cluster <-  as.integer(stats::cutree(cons_cluster_tree, nk))
    cell_names <- df_list[[1]][, "Cell"]
    write.table(data.frame(Cell = cell_names, Cluster = cons_cluster),
                out_file, sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = FALSE)
}
