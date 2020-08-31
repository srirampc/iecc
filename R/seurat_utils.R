seurat_combined_umap = function(athaliana, out.dir, reduce_by="pca",
                         dims=1:30, img.option="png"){
    #
    athaliana = cluster_umap_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by="umap",group="dataset", split="dataset",
             width=10, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-seurat-umap-grouped.",
                                  img.option, sep=""),
                            sep="/"))
    #
    dim_plot(athaliana, reduce_by="umap",group=NULL, label=TRUE,
             width=6, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-seurat-umap-integrated.",
                                  img.option, sep=""),
                            sep="/"))
    athaliana
}


seurat_combined_tsne = function(athaliana, out.dir, reduce_by="pca",
                         dims=1:30, img.option="png"){
    #
    athaliana = cluster_tsne_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by="tsne",group="dataset", split="dataset",
             width=10, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-seurat-tsne-grouped.",
                                  img.option, sep=""),
                            sep="/"))
    #
    dim_plot(athaliana, reduce_by="tsne",group=NULL, label=TRUE,
             width=6, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-seurat-tsne-integrated.",
                                  img.option, sep=""),
                            sep="/"))
    athaliana
}

#' @export
seurat_cluster = function(root.dir, data.file, out.dir, qc.flag,
                          vis.option, img.option, include_genes_file,
                          exclude_genes_file,
                          gen_markers, dot_markers_file) {
    data.df = read.csv(data.file, header=TRUE, stringsAsFactors=FALSE)
    expt.dir.paths = data.df$dir.paths
    short.names = data.df$short.names
    project.names = data.df$project.names

    athaliana.sobj = if(as.logical(qc.flag)){
        qcload_10X_seurat_objects(root.dir, expt.dir.paths, project.names,
                                  short.names, qc_normalize_matrix,
                                  include_genes_file, exclude_genes_file)
    } else {
        load_10X_seurat_objects(root.dir, expt.dir.paths,
                                project.names, short.names)
    }

    athaliana.integrated = integrate_seurat_objects(athaliana.sobj, 16000)
    DefaultAssay(athaliana.integrated) <- "integrated"
    print(athaliana.integrated)

    # Run the standard workflow for visualization and clustering
    athaliana.integrated <- Seurat::ScaleData(athaliana.integrated, verbose = FALSE)
    athaliana.integrated <- Seurat::RunPCA(athaliana.integrated, npcs = 30, verbose = FALSE)
    if(vis.option == "umap"){
        athaliana.integrated = seurat_combined_umap(athaliana.integrated, out.dir,
                                             "pca", 1:30, img.option)
    }
    if(vis.option == "tsne"){
        athaliana.integrated = seurat_combined_tsne(athaliana.integrated, out.dir,
                                             "pca", 1:30, img.option)
    }
    if(gen_markers) {
        mkdf = Seurat::FindAllMarkers(athaliana.integrated)
        write.table(mkdf, paste(out.dir, paste(vis.option, "-seurat-markers.tsv",
                                               sep=""),
                                sep="/"),
                    row.names=FALSE, sep="\t")
    }

    if(!is.na(dot_markers_file)){
        mdf = read.table(dot_markers_file, stringsAsFactors=F, sep="\t")
        for(dxf in mdf$V1){
            gdf = read.table(dxf, header=T,
                             sep="\t", stringsAsFactors=F)
            genes.plot = gdf$ID
            pfx = gsub("\\.tsv", "" , basename(dxf))
            npresent = genes.plot %in% rownames(athaliana)
            cat(dxf, pfx, sum(npresent), sum(!npresent), "\n")
            if(sum(npresent) > 0) {
                dot_fname = paste(out.dir,
                                  paste(pfx, "dot-markers-seurat.",
                                        img.option, sep=""),
                                  sep="/")
                px = Seurat::DotPlot(athaliana.integrated, features=genes.plot) +
                    ggtitle(pfx)
                ggsave(dot_fname, px, width=10, height=4)
            }
        }
    }

    athaliana.integrated
}
