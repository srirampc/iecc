
edger_normalize <- function(dfx, method_name){
    ei <- as.matrix(SingleCellExperiment::counts(dfx))
    size_fac <- edgeR::calcNormFactors(ei, method = method_name)
    if(sum(is.na(size_fac))) {
       cat("Failed to normalize due to NAs \n")    
    } else {
        cat("Dim : ", dim(ei), "\n")
        scales <- (colSums(ei) * size_fac)
        eo <- t(t(ei) * mean(scales) / scales)
        SingleCellExperiment::counts(dfx) <- eo
    }
    dfx
}

edger_uq_normalize <- function(dfx) {
    edger_normalize(dfx, "upperquartile")
}

edger_tmm_normalize <- function(dfx) {
    edger_normalize(dfx, "TMM")
}

edger_rle_normalize <- function(dfx){
    edger_normalize(dfx, "RLE")
}
