
generate_scsa_input <- function(genes_table, in_tsv, out_csv) {

    dfx2 <- read.table(genes_table, sep = "\t", stringsAsFactors = F)
    colnames(dfx2) <- c("gene_id", "gene")
    dfx <- read.table(in_tsv, sep = "\t", header = T,
                      stringsAsFactors = F)
    colnames(dfx) <- c("p_val", "avg_logFC", "pct.1", "pct.2", "p_val_adj",
                       "cluster", "gene_id")
    dfx3 <- merge(dfx, dfx2)
    dfx3 <- dfx3[, c("p_val", "avg_logFC", "pct.1", "pct.2", "p_val_adj",
                     "cluster", "gene")]
    write.csv(dfx3, out_csv, row.names = F)
}

scsa_auto_clusters <- function(log_file, clust_file, out_file) {

    lcon <- file(log_file, "r")
    llines <- readLines(lcon)
    close(lcon)
    clusters_list <- lapply(llines, function(lx) {
        lx <- stringr::str_trim(lx)
        if (stringr::str_length(lx) > 1 &&
            stringr::str_starts(lx, stringr::fixed("[")) &&
            stringr::str_detect(lx, stringr::fixed(","))) {
             relts <- lx %>%
                      stringr::str_replace(stringr::fixed("["), "") %>%
                      stringr::str_replace_all(stringr::fixed("'"), "") %>%
                      stringr::str_split(stringr::fixed(","))
            if (length(relts) > 0 && length(relts[[1]]) > 2) {
                cid <- stringr::str_trim(relts[[1]][1])
                status <- stringr::str_trim(relts[[1]][2])
                tissue <- stringr::str_trim(relts[[1]][3])
                c(cluster = cid, status = status, tissue = tissue)
            } else {
                c(cluster = NA, status = NA, tissue = NA)
            }
        } else {
            c(cluster = NA, status = NA, tissue = NA)
        }
    })
    names(clusters_list) <- seq_len(length(clusters_list))
    gdf <- data.frame(t(as.data.frame(clusters_list)), stringsAsFactors = F)
    gdf <- gdf[!is.na(gdf$status), ]
    ngood <- sum(gdf$status == "Good")
    if (ngood > 0) {
      good_clusters <- gdf[gdf$status == "Good", "cluster"]
      cdf <- read.table(clust_file, sep = "\t", stringsAsFactors = FALSE,
                        col.names = c("cell", "cluster"))
      cfxout <- cdf[cdf$cluster %in% good_clusters, ]
      cfxin <- cdf[!(cdf$cluster %in% good_clusters), ]
      cat("GC : ", good_clusters, dim(cdf), dim(cfxin), dim(cfxout), "\n")
      write.table(cfxin[, "cell"], out_file, sep = "\t", row.names = FALSE,
                  col.names = FALSE, quote = FALSE)
    }

}
