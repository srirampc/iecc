
read_cluster_data <- function(files) {
    lapply(files, function(fx) {
        df <- read.table(fx, stringsAsFactors = F)
        colnames(df) <- c("Cell", "Cluster")
    })
}

pcsa_consensus <- function(df_list, nk = NULL) {
    nk <- if (is.null(nk)) {
        Reduce(min, sapply(df_list, function(df) {
            max(df[, "Cluster"]) + 1
        }))
    } else {
        nk
    }
    cons_mat_lst <- lapply(df_list, function(df) {
        diceR::consensus_matrix(df_list[, "Cluster"])
    })
    cons_mat_lst %>%
        Reduce(`+`, .) %>%
        magrittr::divide_by(2) %>%
        stats::dist() %>%
        mclust::hc(k = nk)
}

#' @export
pcsa_consensus_ensembles <- function(en_files, out_file) {
    df_list <- read_cluster_data(en_files)
    cons_cluster <- pcsa_consensus(df_list)
    cell_names <- df_list[[1]][, "Cell"]
    write.table(data.frame(Cell = cell_names, Cluster = cons_cluster))
}
