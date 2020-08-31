
beer_combined_umap = function(athaliana, out.dir, reduce_by,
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


beer_combined_tsne = function(athaliana, out.dir, reduce_by,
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
        athaliana.integrated = beer_combined_umap(athaliana.integrated, out.dir,
                                             "pca", (beer.obj)$select, img.option)
    }
    if(vis.option == "tsne"){
        athaliana.integrated = beer_combined_tsne(athaliana.integrated, out.dir,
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

#' @export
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


beer_cluster_loop = function(clst, athaliana.integrated, subset_list,
                             ambig_function, known_mg_file, ncells, out.dir,
                             vis.option, img.option, test.option,
                             save.option, save.prefix,
                             markers_file, dot_markers_file){

    for(nround in 2:11) {
        cat("Running round ...", nround, "\n")
        if(length(subset_list) == 0) {
            cat("Empty subset at round ", nround, "\n")
            break
        }
        ematx = clst[[1]]
        bnames = clst[[2]]
        athaliana.sub_matrix = ematx[, !(athaliana.integrated@active.ident %in% as.character(subset_list))]
        athaliana.sub_bnames = bnames[!(athaliana.integrated@active.ident %in% as.character(subset_list))]
        #cat("Sub matrix size : ", nround, dim(athaliana.sub_matrix), length(athaliana.sub_bnames))
        beer.obj = BEER(athaliana.sub_matrix, athaliana.sub_bnames)
        athaliana.integrated = beer.obj$seurat
        athaliana.integrated@meta.data["dataset"] = athaliana.sub_bnames

        if(vis.option == "umap"){
            athaliana.integrated = beer_combined_umap(athaliana.integrated, out.dir,
                                                 "pca", (beer.obj)$select, img.option,
                                                 paste(save.prefix,
                                                       as.character(nround), sep=""))
        }
        if(vis.option == "tsne"){
            athaliana.integrated = beer_combined_tsne(athaliana.integrated, out.dir,
                                                 "pca", (beer.obj)$select, img.option,
                                                 paste(save.prefix,
                                                       as.character(nround), sep=""))
        }

        clst = list(athaliana.sub_matrix, athaliana.sub_bnames)
        if(save.option) {
            save(clst, beer.obj, athaliana.integrated,
                 file=paste(out.dir, "/", "BEER-processing-", save.prefix,
                            nround, ".Rdata", sep=""))
        }

        all_markers_file = paste(out.dir, paste(vis.option, "-beer-markers-",
                                                save.prefix, nround, ".tsv", sep=""),
                                 sep="/")
        cat("Generating All Markers", nround, " ... \n")
        mkdf = Seurat::FindAllMarkers(athaliana.integrated, test.use=test.option)
        write.table(mkdf, all_markers_file, row.names=FALSE, sep="\t")
        bdf = top1_top2_clusters(known_mg_file, all_markers_file)
        print(bdf)
        top2_file = paste(out.dir, paste( "top2-markers-analysis-",
                                          save.prefix, nround, ".tsv", sep=""),
                          sep="/")
        write.table(bdf, top2_file, row.names=FALSE, sep="\t")
        amblst = ambig_function(bdf)
        amb_clusters = amblst[[1]]
        found_types = amblst[[2]]
        for(ix in 1:length(found_types)){
            ncells[found_types[ix]] = ncells[found_types[ix]] +
                sum(athaliana.integrated@active.ident %in% as.character(amb_clusters[ix]))
        }
        cat("LOOP Matrix size : ", nround,
            length(levels(athaliana.integrated@active.ident)),
            length(amb_clusters), paste(amb_clusters, collapse=","),
            length(found_types), paste(found_types, collapse=","),
            dim(clst[[1]]), length(clst[[2]]), ncells, "\n", sep="\t")
        subset_list = amb_clusters
    }
}

#' @export
beer_cluster_recurse = function(rdata_file, data_file_csv, known_mg_file, out.dir,
                                ambig_function, vis.option, img.option, test.option,
                                save.option, markers_file, dot_markers_file){
    load(rdata_file)
    print(ls())
    if(is.na(markers_file)){
        markers_file = paste(out.dir, paste(vis.option, "-beer-markers.tsv", sep=""),
                             sep="/")
        cat("Generating markers file...\n")
        beer_find_markers(athaliana.integrated,
                          out.dir, vis.option, impg.option,
                          test.option, markers_file, NA)
    }

    bdf = top1_top2_clusters(known_mg_file, markers_file)
    ntypes = nrow(as.data.frame(bdf))
    print("NTP ", ntypes)
    ncells = rep(0, ntypes)
    print(head(bdf))
    amblst = ambig_function(bdf)
    alltop_lst = all_top2(bdf)
    all_top1 = alltop_lst[[1]]
    all_top2 = alltop_lst[[2]]
    all_assigned = unique(c(all_top1, all_top2))
    amb_clusters = amblst[[1]]
    found_types = amblst[[2]]
    for(ix in 1:length(found_types)){
        ncells[found_types[ix]] =
            sum(athaliana.integrated@active.ident %in% as.character(amb_clusters[ix]))
    }
    nround = 1
    tx = read.table(markers_file, header=T, stringsAsFactors=F)
    all_clusters = as.numeric(unique(tx$cluster))
    unassigned_clusters = setdiff(all_clusters, all_assigned)
    cat("Matrix assigned clusters:",  paste(all_assigned, collapse=","),
        paste(unassigned_clusters, collapse=","), "\n", sep="\t")
    cat("BLOOP Matrix size : ", "ROUND",
        "NCLUSTERS",
        "NNONAMBG", "NONAMBG_CLUSTERS",
        "NTYPES", "FOUND_TYPES",
        "MATRIX_SIZE", "NUM_CELLS", "TYPE_CELLS", "\n", sep="\t")
    cat("BLOOP Matrix size : ", nround,
        length(levels(athaliana.integrated@active.ident)),
        length(amb_clusters), paste(amb_clusters, collapse=","),
        length(found_types), paste(found_types, collapse=","),
        dim(clst[[1]]), length(clst[[2]]), ncells, "\n", sep="\t")
    save.prefix = "R1-"
    beer_cluster_loop(clst, athaliana.integrated, all_assigned,
                      ambig_function, known_mg_file, ncells,
                      out.dir, vis.option, img.option, test.option,
                      save.option, save.prefix, markers_file, dot_markers_file)


    save.prefix = "R2-"
    beer_cluster_loop(clst, athaliana.integrated, unassigned_clusters,
                      ambig_function, known_mg_file, ncells,
                      out.dir, vis.option, img.option, test.option,
                      save.option, save.prefix, markers_file, dot_markers_file)
}

