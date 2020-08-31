
combat_combined_umap = function(athaliana, out.dir, reduce_by="pca",
                                dims=1:30, img.option="png"){
    #
    athaliana = cluster_umap_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by="umap",group="dataset", split="dataset",
             width=10, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-combat-umap-grouped.",
                                  img.option, sep=""),
                            sep="/"))
    #
    dim_plot(athaliana, reduce_by="umap",group=NULL, label=TRUE,
             width=6, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-combat-umap-integrated.",
                                  img.option, sep=""),
                            sep="/"))
    athaliana
}


combat_combined_tsne = function(athaliana, out.dir, reduce_by="pca",
                                dims=1:30, img.option="png"){
    #
    athaliana = cluster_tsne_seurat(athaliana, reduce_by, 0.5, dims)
    #
    print(athaliana@reductions)
    dim_plot(athaliana, reduce_by="tsne",group="dataset", split="dataset",
             width=10, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-combat-tsne-grouped.",
                                  img.option, sep=""),
                            sep="/"))
    #
    dim_plot(athaliana, reduce_by="tsne",group=NULL, label=TRUE,
             width=6, height=4,
             out_file=paste(out.dir,
                            paste(reduce_by, "-combat-tsne-integrated.",
                                  img.option, sep=""),
                            sep="/"))
    athaliana
}


#' @export
combat_cluster = function(root.dir, data.file, out.dir,
                          qc.flag, vis.option, img.option,
                          inc_list_file, exec_list_file,
                          gen_markers, dot_markers_file){
    data.df = read.csv(data.file, header=TRUE, stringsAsFactors=FALSE)
    print(head(data.df))
    expt.dir.paths = data.df[,'dir.paths']
    short.names = data.df[,'short.names']
    project.names = data.df[, 'project.names']

    athaliana.mlist = if(as.logical(qc.flag)){
        qcload_10X_matrices(root.dir, expt.dir.paths,
                            project.names, qc_normalize_matrix,
                            inc_list_file, exec_list_file)
    } else {
        load_10X_matrices(root.dir, expt.dir.paths,
                          project.names)
    }
    clst = combined_expr_matrix(athaliana.mlist, short.names)
    athaliana.combmat = clst[[1]]
    athaliana.batch_names = clst[[2]]
    # Use combat with parametric estimation, no plots
    pheno = data.frame(batch=as.matrix(athaliana.batch_names))
    modcombat = model.matrix(~1, data=pheno)
    edata = as.matrix(athaliana.combmat)
    athaliana.combmat = sva::ComBat(dat=edata,
                               batch=pheno$batch,
                               mod=modcombat, par.prior=TRUE, prior.plots=FALSE)
    rownames(athaliana.combmat)=rownames(edata)
    colnames(athaliana.combmat)=colnames(edata)
    athaliana.combmat=as.matrix(athaliana.combmat)
    athaliana.combmat[which(athaliana.combmat<0)]=0
    athaliana.combmat[which(is.na(athaliana.combmat))]=0

    data.sobj = Seurat::CreateSeuratObject(counts = athaliana.combmat,
                                          project = "ATHSC", min.cells = 5)
    data.sobj = data.sobj %>% Seurat::NormalizeData(verbose = FALSE,
                                                    normalization.method="RC")
    data.sobj = data.sobj %>% Seurat::ScaleData(verbose = FALSE)
    data.sobj = data.sobj %>% Seurat::FindVariableFeatures(
                                                   selection.method = "vst",
                                                   nfeatures = 5000,
                                                   verbose=FALSE)
    data.sobj = data.sobj %>% Seurat::RunPCA(pc.genes = (data.sobj)@var.genes,
                                     npcs = 30,
                                     verbose = FALSE)
    data.sobj@meta.data["dataset"] = athaliana.batch_names
    athaliana.integrated = data.sobj

    if(vis.option == "umap"){
        athaliana.integrated = combat_combined_umap(athaliana.integrated,
                                                out.dir,
                                             "pca", 1:30, img.option)
    }
    if(vis.option == "tsne"){
        athaliana.integrated = combat_combined_tsne(athaliana.integrated, out.dir,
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
            npresent = genes.plot %in% rownames(athaliana.integrated)
            cat(dxf, pfx, sum(npresent), sum(!npresent),
                genes.plot[!npresent], "\n")
            if(sum(npresent) > 0) {
                genes.plot = genes.plot[npresent]
                dot_fname = paste(out.dir,
                                  paste(pfx, "-combat-dot-markers-seurat.",
                                        img.option, sep=""),
                                  sep="/")
                px = Seurat::DotPlot(athaliana.integrated, features=genes.plot) +
                        ggtitle(pfx)
                ggsave(dot_fname, px, width=16, height=8)
            }
        }
    }

    athaliana.integrated
}
