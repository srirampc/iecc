
read_cluster_data <- function(en_files) {
    lapply(en_files, function(fx) {
        df <- read.table(fx, stringsAsFactors = F)
        colnames(df) <- c("Cell", "Cluster")
        df
    })
}

pcsa_consensus_htree <- function(df_list) {
    cons_mat_lst %>%
        Reduce(`+`, .) %>%
        magrittr::divide_by(2) %>%
        stats::dist() %>%
        stats::hc(k = nk)
}

#' @export
pcsa_consensus_ensembles <- function(en_files, out_file,
                                     save_option = FALSE,
                                     nk = NULL) {
    print(en_files)
    df_list <- read_cluster_data(en_files)
    nk <- if (is.null(nk)) {
        Reduce(min, sapply(df_list, function(df) {
            max(df[, "Cluster"]) + 1
        }))
    } else {
        nk
    }

    cons_mat_lst <- lapply(df_list, function(dfx) {
        diceR::consensus_matrix(dfx[, "Cluster"])
    })
    cons_cluster_tree <- pcsa_consensus_htree(df_list)

    if (save_option) {
        base_dir <- dirname(out_file)
        data_file <- paste(base_dir, "PCSA-Consensus-Tree.Rdata", sep="/")
        save(cons_cluster_tree, file = data_file) 
    }
    cons_cluster =  as.integer(stats::cutree(cons_cluster_tree, k))
    cell_names <- df_list[[1]][, "Cell"]
    write.table(data.frame(Cell = cell_names, Cluster = cons_cluster))
}
