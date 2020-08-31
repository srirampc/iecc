shhh <- suppressPackageStartupMessages # It's a library, so shhh!
shhh(library(Seurat, quietly=TRUE))
shhh(library(cowplot, quietly=TRUE))
shhh(library(ggplot2, quietly=TRUE))
shhh(library(sva, quietly=TRUE))
source("BEER.R")
source("data_utils.R")
source("qc_utils.R")
source("plot_utils.R")

combined_umap = function(athaliana, out.dir, reduce_by,
                         dims, img.option="png", rnd.suffix=""){
    #
    athaliana = cluster_umap_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by="umap",group="dataset", split="dataset",
         width=10, height=4,
         out_file=paste(out.dir, 
                paste(reduce_by, "-beer-umap-grouped", rnd.suffix, 
                      ".", img.option, sep=""), 
                sep="/"))
    #
    dim_plot(athaliana, reduce_by="umap",group=NULL, label=TRUE,
         width=6, height=4,
         out_file=paste(out.dir, 
                paste(reduce_by, "-beer-umap-integrated", rnd.suffix,
                      ".", img.option, sep=""), 
                sep="/"))
    athaliana
}


combined_tsne = function(athaliana, out.dir, reduce_by, 
                         dims, img.option="png", rnd.suffix=""){
    #
    athaliana = cluster_tsne_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by="tsne",group="dataset", split="dataset",
         width=10, height=4,
         out_file=paste(out.dir, 
                paste(reduce_by, "-beer-tsne-grouped", rnd.suffix, 
                      ".", img.option, sep=""), 
                sep="/"))
    #
    dim_plot(athaliana, reduce_by="tsne",group=NULL, label=TRUE,
         width=6, height=4,
         out_file=paste(out.dir, 
                paste(reduce_by, "-beer-tnse-integrated", rnd.suffix,
                      ".", img.option, sep=""), 
                sep="/"))
    athaliana
}

beer_integrate = function(root.dir, data.file, out.dir, 
                        qc.flag, vis.option, img.option,
                        test.option, save.option,
			inc_list_file, exec_list_file){
    data.df = read.csv(data.file, header=TRUE, stringsAsFactors=FALSE)
    print(head(data.df))
    expt.dir.paths = data.df[,'dir.paths']
    short.names = data.df[,'short.names']
    project.names = data.df[, 'project.names']
    
    athaliana.mlist = if(as.logical(qc.flag)){
        qcload_10X_matrices_union(root.dir, expt.dir.paths,
                            project.names, qc_normalize_matrix,
                            inc_list_file, exec_list_file)
    } else {
        load_10X_matrices(root.dir, expt.dir.paths,
                           project.names)
    }
    clst = combined_expr_matrix(athaliana.mlist, short.names)
    athaliana.combmat = clst[[1]]
    athaliana.batch_names = clst[[2]]
    beer.obj = BEER(athaliana.combmat, athaliana.batch_names)
    athaliana.integrated = beer.obj$seurat
    athaliana.integrated@meta.data["dataset"] = athaliana.batch_names

    if(vis.option == "umap"){
        athaliana.integrated = combined_umap(athaliana.integrated, out.dir,
                                             "pca", (beer.obj)$select, img.option)
    }
    if(vis.option == "tsne"){
        athaliana.integrated = combined_tsne(athaliana.integrated, out.dir, 
                                             "pca", (beer.obj)$select, img.option)
    }

    if(save.option) {
        save(clst, beer.obj, athaliana.integrated, 
            file=paste(out.dir, "/", "BEER-processing.Rdata", sep=""))
    }
    athaliana.integrated
}

beer_find_markers = function(athaliana.integrated, 
                             out.dir, vis.option, img.option,
                             test.option, all_markers_file, dot_markers_file){

    if(!(is.na(all_markers_file))) {
        cat("Generating All Markers ... \n")
        mkdf = FindAllMarkers(athaliana.integrated, test.use=test.option)
        write.table(mkdf, all_markers_file, row.names=FALSE, sep="\t")
    }
    
    if(!(is.na(dot_markers_file))){
        mdf = read.table(dot_markers_file, stringsAsFactors=F, sep="\t")
        for(dxf in mdf$V1){
          gdf = read.table(dxf, header=T, 
                           sep="\t", stringsAsFactors=F)
          genes.plot = gdf$ID
          pfx = gsub("\\.tsv", "" , basename(dxf))
          npresent = genes.plot %in% rownames(athaliana.integrated)
          cat(dxf, pfx, sum(npresent), sum(!npresent), 
	      genes.plot[!npresent], "\n")
          if(sum(npresent) > 0) {
             genes.plot = genes.plot[npresent]
             dot_fname = paste(out.dir, 
                            paste(pfx, "-beer-dot-markers-seurat.", 
                               img.option, sep=""), 
                         sep="/")
             px = DotPlot(athaliana.integrated, features=genes.plot) +
                      ggtitle(pfx)
             ggsave(dot_fname, px, width=16, height=8)
          }
        }
    }

}

beer_cluster = function(root.dir, data.file, out.dir, 
                        qc.flag, vis.option, img.option,
                        test.option, save.option,
			inc_list_file, exec_list_file,
                        robject_file, gen_markers, dot_markers_file){


    athaliana.integrated = if(!is.na(robject_file)){
	    cat("Loading object file ", robject_file, "...\n")
            load(robject_file)
            athaliana.integrated
        } else {
	    beer_integrate(root.dir, data.file, out.dir, 
                        qc.flag, vis.option, img.option,
                        test.option, save.option,
                        inc_list_file, exec_list_file)
	}


    all_markers_file = if(gen_markers) {
            paste(out.dir, paste(vis.option, "-beer-markers.tsv", sep=""),
                  sep="/")
        } else { 
            NA
        }
    beer_find_markers(athaliana.integrated, 
                      out.dir, vis.option, img.option,
                      test.option, all_markers_file, dot_markers_file)

    athaliana.integrated
}

