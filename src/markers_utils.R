shhh <- suppressPackageStartupMessages # It's a library, so shhh!
shhh(library(argparser, quietly=TRUE))
shhh(library(tidyr))
shhh(library(dplyr))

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
            maxl = min(500, nrow(tx2));  
            cxgenes = tx2[1:maxl, "gene"];
            common_genes = intersect(vxgenes, cxgenes)
            length(common_genes)
        })
    common_fx_top2 = Vectorize(
        function(x, y, z){
            vxgenes = vx[vx$Type == x, "Gene"];
            
            ty = tx[tx$cluster == y,] 
            ty = order_rows(ty) #ty[order(ty$p_val_adj), ]; 
            maxly = min(500, nrow(ty));  
            cxgenesy = ty[1:maxly, "gene"];
            
            tz = tx[tx$cluster == z,] 
            tz = order_rows(tz) # tz[order(tz$p_val_adj), ]; 
            maxlz = min(500, nrow(tz));  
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
     
    adf = crossing(data.frame(Type=vxnames), 
                   data.frame(Cluster1=cxnames),
                   data.frame(Cluster2=cxnames)) %>% 
            mutate(TypeSize = type_fx(Type)) %>% 
            mutate(Cluster1Size = cluster_fx(Cluster1)) %>%
            mutate(Cluster2Size = cluster_fx(Cluster2)) %>%
            mutate(Cluster1Common = common_fx(Type, Cluster1)) %>%
            mutate(Cluster2Common = common_fx(Type, Cluster2)) %>%
            mutate(CommonGenes = common_fx_top2(Type, Cluster1, Cluster2))
   bdf = adf %>% group_by(Type) %>%
            summarize(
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
            maxl = min(500, nrow(tx2));  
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
     adf = crossing(data.frame(Type=vxnames), data.frame(Cluster=cxnames)) %>% 
            mutate(TypeSize = type_fx(Type)) %>% 
            mutate(ClusterSize = cluster_fx(Cluster)) %>%
            mutate(CommonGenes = common_fx(Type, Cluster))
    # head(adf)
    bdf = adf %>% group_by(Type) %>%
            summarize(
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


top1_top2_clusters = function(known_mg_file, predict_mg_file, nmax=500) {
   bdf1 = top_max_cluster(known_mg_file, predict_mg_file, nmax)
   bdf2 = top2_max_clusters(known_mg_file, predict_mg_file, nmax)
   bdf1 %>% inner_join(bdf2)
}
