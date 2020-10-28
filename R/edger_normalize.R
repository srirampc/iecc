

edger_uq_normalize <- function(dfx) {
    size_fac <- edgerR::calcNormFactors(ei, method = "upperquartile")
    scales <- (colSums(dfx) * size_fac)
    eo <- t(t(dfx) * mean(scales) / scales)
    return(eo)
}

edger_tmm_normalize <- function(dfx) {
    size_fac <- edgerR::calNormFactors(dfx, method = "TMM")
    scales <- (colSums(dfx) * size_fac)
    eo <- t(t(dfx) * mean(scales) / scales)
    return(eo)
}

edger_rle_normalize <- function(dfx){
    size_fac <- edgerR::calNormFactors(dfx, method = "RLE")
    scales <- (colSums(dfx) * size_fac)
    eo <- t(t(dfx) * mean(scales) / scales)
    return(eo)
}
