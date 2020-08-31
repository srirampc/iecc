
order_rows = function(otx){
    if("p_val_adj" %in% colnames(otx)){
       otx[order(otx$p_val_adj), ]
    } else {
      if("myAUC" %in% colnames(otx)){
         otx[order(otx$myAUC, decreasing = T), ]
      } else {
          NULL
      }
    }
}

top2_max_clusters <- function(known_mg_file, predict_mg_file, nmax=500) {
    vx = read.table(known_mg_file, header=T, stringsAsFactors=F)
    tx = read.table(predict_mg_file, header=T, stringsAsFactors=F)
    cxnames = unique(tx$cluster)
    vxnames = unique(vx$Type)

    type_fx = Vectorize(
        function(x){
            nrow(vx[vx$Type == as.character(x), ])
        })
    cluster_fx = Vectorize(
        function(x){
            nrow(tx[tx$cluster == as.numeric(x), ] )
        })
    common_fx = Vectorize(
        function(x, y){
            vxgenes = vx[vx$Type == x, "Gene"] ;
            tx2 = tx[tx$cluster == y,]
            tx2 = order_rows(tx2) #tx2[order(tx2$p_val_adj), ];
            maxl = min(nmax, nrow(tx2));
            cxgenes = tx2[1:maxl, "gene"];
            common_genes = intersect(vxgenes, cxgenes)
            length(common_genes)
        })
    common_fx_top2 = Vectorize(
        function(x, y, z){
            vxgenes = vx[vx$Type == x, "Gene"];

            ty = tx[tx$cluster == y,]
            ty = order_rows(ty) #ty[order(ty$p_val_adj), ];
            maxly = min(nmax, nrow(ty));
            cxgenesy = ty[1:maxly, "gene"];

            tz = tx[tx$cluster == z,]
            tz = order_rows(tz) # tz[order(tz$p_val_adj), ];
            maxlz = min(nmax, nrow(tz));
            cxgenesz = tz[1:maxlz, "gene"];

            cxgenes = union(cxgenesy, cxgenesz)
            length(intersect(vxgenes, cxgenes))
        })

    cluster_name = function(x, y){
        ncx = length(x)
        rpairs =  sapply(1:ncx,
            function(i){
                if(x[i] < y[i]){
                    paste(as.character(x[i]),  as.character(y[i]), sep=",")
            	} else {
                    paste(as.character(y[i]),  as.character(x[i]), sep=",")
                }
            })
        paste(unique(rpairs), collapse=";")
    }

    adf = tidyr::crossing(data.frame(Type=vxnames),
                   data.frame(Cluster1=cxnames),
                   data.frame(Cluster2=cxnames)) %>%
        dplyr::mutate(TypeSize = type_fx(Type)) %>%
        dplyr::mutate(Cluster1Size = cluster_fx(Cluster1)) %>%
        dplyr::mutate(Cluster2Size = cluster_fx(Cluster2)) %>%
        dplyr::mutate(Cluster1Common = common_fx(Type, Cluster1)) %>%
        dplyr::mutate(Cluster2Common = common_fx(Type, Cluster2)) %>%
        dplyr::mutate(CommonGenes = common_fx_top2(Type, Cluster1, Cluster2))
   bdf = adf %>% dplyr::group_by(Type) %>%
            dplyr::summarize(
                T2KnwonMarkersSize = max(TypeSize),
                T2MaxMarkerGenes = max(CommonGenes),
                T2NoClusters = length(
                  which(CommonGenes == max(CommonGenes)))/2,
                # MaxClusters1 = paste(
                #   Cluster1[which(CommonGenes == max(CommonGenes))],
                #   collapse = ", "),
                # MaxClusters2 = paste(
                #   Cluster2[which(CommonGenes == max(CommonGenes))],
                #   collapse = ", ")
                T2Clusters = cluster_name(
                  Cluster1[which(CommonGenes == max(CommonGenes))],
                  Cluster2[which(CommonGenes == max(CommonGenes))]),
            )
   bdf
}


top_max_cluster <- function(known_mg_file, predict_mg_file, nmax=500) {
    vx = read.table(known_mg_file, header=T, stringsAsFactors=F)
    tx = read.table(predict_mg_file, header=T, stringsAsFactors=F)
    cxnames = unique(tx$cluster)
    vxnames = unique(vx$Type)

    type_fx = Vectorize(
        function(x){
            nrow(vx[vx$Type == as.character(x), ] )
        })
    cluster_fx = Vectorize(
        function(x){
            nrow(tx[tx$cluster == as.numeric(x), ] )
        })
    common_fx = Vectorize(
        function(x, y){
            vxgenes = vx[vx$Type == x, "Gene"] ;
            tx2 = tx[tx$cluster == y,]
            tx2 = order_rows(tx2) #tx2[order(tx2$p_val_adj), ];
            maxl = min(nmax, nrow(tx2));
            cxgenes = tx2[1:maxl, "gene"];
            common_genes = intersect(vxgenes, cxgenes)
            length(common_genes)
        })

#    for(i in 1:length(vxnames)) {
#        vxgenes = vx[vx$Type == vxnames[i], "Gene"] ;
#        for(j in 1:length(cxnames)) {
#            #cxgenes = tx[tx$cluster == cxnames[j], "gene"];
#            tx2 = tx[tx$cluster == cxnames[j],]
#            tx2 = tx2[order( tx2$p_val_adj), ];
#            maxl = min(nmax, nrow(tx2));
#            cxgenes = tx2[1:maxl, "gene"];
#            common_genes = intersect(vxgenes, cxgenes)
#            cat(vxnames[i], cxnames[j],
#                length(vxgenes), length(cxgenes),
#                length(common_genes), "\n")
#        }
#    }
    adf = tidyr::crossing(data.frame(Type=vxnames), data.frame(Cluster=cxnames)) %>%
         dplyr::mutate(TypeSize = type_fx(Type)) %>%
         dplyr::mutate(ClusterSize = cluster_fx(Cluster)) %>%
         dplyr::mutate(CommonGenes = common_fx(Type, Cluster))
    # head(adf)
    bdf = adf %>% dplyr::group_by(Type) %>%
        dplyr::summarize(
               KnownMarkersSize = max(TypeSize),
               T1MaxMarkerGenes = max(CommonGenes),
               T1Clusters = paste(
                  Cluster[which(CommonGenes == max(CommonGenes))],
                  collapse = ","),
               T1NoClusters = length(
                  Cluster[which(CommonGenes == max(CommonGenes))]),
               T1ClusterNoGenes = paste(
                  ClusterSize[which(CommonGenes == max(CommonGenes))],
                  collapse = ",")
             )
    bdf
}

#' @export
top1_top2_clusters = function(known_mg_file, predict_mg_file, nmax=500) {
   bdf1 = top_max_cluster(known_mg_file, predict_mg_file, nmax)
   bdf2 = top2_max_clusters(known_mg_file, predict_mg_file, nmax)
   bdf1 %>% inner_join(bdf2)
}

list_filter = function(lst, jx, nfilter=3){
    unlist(lapply(1:length(lst), function(ix){
        if(length(lst[[ix]]) < nfilter && ix != jx) {
            unlist(lst[[ix]])
        } else {
            NA
        }
    }))
}

all_top2 = function(bdf){
    df = as.data.frame(bdf)
    ntypes = nrow(df)
    vx = lapply(stringr::str_split(df$T2Clusters, ";"),
                function(x){
                    lapply(str_split(x, ","), as.numeric)
                })
    vx = lapply(vx,
                function(rx){
                    lapply(rx,
                           function(x){
                               if (x[1] < x[2]){ x } else {c(x[2], x[1])}
                           })
                })
    vx = lapply(lapply(vx, unique),unlist)
    sx = lapply(stringr::str_split(df$T1Clusters  , ";"),
                function(x){
                    lapply(str_split(x, ","), as.numeric)
                })
    sx = lapply(lapply(sx, unique),unlist)
    all_top2 = c()
    all_top1 = c()
    for(ix in 1:ntypes){
        t1mx = unlist(sx[[ix]])
        t2mx = unlist(vx[[ix]])
        all_top1 = c(all_top1, t1mx)
        all_top2 = c(all_top1, t1mx)
    }
    list(unique(all_top1), unique(all_top2))
}

#' @export
ambiguous_cluster_one = function(bdf){
    df = as.data.frame(bdf)
    ntypes = nrow(df)
    vx = lapply(stringr::str_split(df$T2Clusters, ";"),
                function(x){
                    lapply(str_split(x, ","), as.numeric)
                })
    vx = lapply(vx,
                function(rx){
                    lapply(rx,
                           function(x){
                               if (x[1] < x[2]){ x } else {c(x[2], x[1])}
                           })
                })
    vx = lapply(lapply(vx, unique),unlist)
    sx = lapply(stringr::str_split(df$T1Clusters  , ";"),
                function(x){
                    lapply(str_split(x, ","), as.numeric)
                })
    sx = lapply(lapply(sx, unique),unlist)

    accept_clusters = c()
    found_types = c()
    for(ix in 1:ntypes){
        cat("AMB ONE TYPE->CLUSTER", ix, length(sx[[ix]]), unlist(sx[[ix]]),
            length(vx[[ix]]), unlist(vx[[ix]]), " " )
        t1mx = unlist(sx[[ix]])
        t2mx = unlist(vx[[ix]])
        if(length(sx[[ix]]) < 2 && length(vx[[ix]]) < 3 &&
           t1mx %in% t2mx){
            otfx = list_filter(sx, ix)
            if(t1mx %in% otfx) {
                cat(" FILTERED \n")
            } else {
                accept_clusters = c(accept_clusters, t1mx)
                found_types = c(found_types, ix)
                cat(" ACCEPT \n")
            }
        } else {
            cat(" FILTERED \n")
        }
    }
    list(accept_clusters, found_types)
}

#' @export
ambiguous_cluster_two = function(bdf){

    # df = read.table("testc.tsv", header=T, stringsAsFactors=F)
    df = as.data.frame(bdf)
    ntypes = nrow(df)
    vx = lapply(stringr::str_split(df$T2Clusters, ";"),
                function(x){
                    lapply(str_split(x, ","), as.numeric)
                })
    vx = lapply(vx,
                function(rx){
                    lapply(rx,
                           function(x){
                               if (x[1] < x[2]){ x } else {c(x[2], x[1])}
                           })
                })
    vx = lapply(lapply(vx, unique),unlist)
    sx = lapply(stringr::str_split(df$T1Clusters  , ";"),
                function(x){
                    lapply(str_split(x, ","), as.numeric)
                })
    sx = lapply(lapply(sx, unique),unlist)

    accept_clusters = c()
    found_types = c()
    for(ix in 1:ntypes){
        cat("AMB ONE TYPE->CLUSTER", ix, length(sx[[ix]]), unlist(sx[[ix]]),
            length(vx[[ix]]), unlist(vx[[ix]]), " " )
        t1mx = unlist(sx[[ix]])
        t2mx = unlist(vx[[ix]])
        if(length(sx[[ix]]) < 2 && length(vx[[ix]]) < 3 &&
           t1mx %in% t2mx){
            otfx = list_filter(vx, ix)
            if(t1mx %in% otfx) {
                cat(" FILTERED \n")
            } else {
                accept_clusters = c(accept_clusters, t1mx)
                found_types = c(found_types, ix)
                cat(" ACCEPT \n")
            }
        } else {
            cat(" FILTERED \n")
        }
    }
    list(accept_clusters, found_types)
}

