shhh <- suppressPackageStartupMessages # It's a library, so shhh!
shhh(library(argparser, quietly=TRUE))
# Create a parser
p <- arg_parser("Pre-process, Normalize, Integrate w. BEER and Cluster")

# Add command line arguments
p <- add_argument(p, "beer_object", help="BEER Objects File saved from Round 1", type="character")
p <- add_argument(p, "data_file_csv", 
                  help="CSV file with dataset info (See ath.control.csv for example)",
                  type="character")
p <- add_argument(p, "known_mg_file", 
                  help="Tidy format of all the known marker genes", 
                  type="character")
p <- add_argument(p, "out_dir", help="Output directory", type="character")
p <- add_argument(p, "--ambig_algorithm", help="Ambiguous Cluster Algo. should be 1/2 ", 
          short='-a', default='2')
p <- add_argument(p, "--vis", help="Visualization option should be tsne/umap /none", 
          short='-v', default='umap')
p <- add_argument(p, "--img", help="Output image option should be one png/pdf ", 
          short='-g', default='pdf')
p <- add_argument(p, "--test", help="Output image option should be one wilcox/roc ", 
          short='-t', default='wilcox')
p <- add_argument(p, "--save", help="Save Intermediate Objects", 
          short='-s', flag=TRUE) 
p <- add_argument(p, "--markers_file", help="Markers generated in the first round", 
          short='-m',  type='character', default=NA)
p <- add_argument(p, "--dot_markers [mfile]", 
          help="Generate marker dot plots for each list of markers list in mfile. Each line in mfile is location for a list of markers", 
          short='-d', default=NA)

# Parse the command line arguments
argv <- parse_args(p)

if(!((argv$vis == "tsne" || argv$vis == "umap") && 
    (argv$img == "png" || argv$img == "pdf"))) {
    print("Invalid image/visualization option.")
    print(p)
    q()
}
if(!(argv$ambig_algorithm == "1" || argv$ambig_algorithm == "2")){
    print("Invalid algorithm option : should be 1 or 2")
    print(p)
    q()
}

cat("",
    "Load Objects from file : ", argv$beer_object, "\n",
    "Data file              : ", argv$data_file_csv, "\n",
    "Data file              : ", argv$known_mg_file, "\n",
    "Output dir             : ", argv$out_dir, "\n",
    "Ambig. Option          : ", argv$ambig_algorithm, "\n",
    "Visualization Opt      : ", argv$vis, "\n",
    "Image Option           : ", argv$img, "\n",
    "Test Option            : ", argv$test, "\n",
    "Save BEER Objects      : ", argv$save, "\n",
    "Markers File           : ", argv$markers_file, "\n",
    "Dot Markers List file  : ", argv$dot_markers, "\n")

MAXSIZE_LIMIT=4096*1024^2
WORKERS_LIMIT=28
shhh(library(future))
options(future.globals.maxSize=MAXSIZE_LIMIT)
plan("multiprocess", workers = WORKERS_LIMIT)

shhh(library(stringr, quietly=TRUE))
source("beer_wflow.R")
source("markers_utils.R")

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
    vx = lapply(str_split(df$T2Clusters, ";"), 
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
    sx = lapply(str_split(df$T1Clusters  , ";"), 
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

ambiguous_cluster_one = function(bdf){
    df = as.data.frame(bdf)
    ntypes = nrow(df)
    vx = lapply(str_split(df$T2Clusters, ";"), 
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
    sx = lapply(str_split(df$T1Clusters  , ";"), 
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

ambiguous_cluster_two = function(bdf){

    # df = read.table("testc.tsv", header=T, stringsAsFactors=F)
    df = as.data.frame(bdf)
    ntypes = nrow(df)
    vx = lapply(str_split(df$T2Clusters, ";"), 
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
    sx = lapply(str_split(df$T1Clusters  , ";"), 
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
            athaliana.integrated = combined_umap(athaliana.integrated, out.dir,
                                          "pca", (beer.obj)$select, img.option,
                                          paste(save.prefix, 
                                                as.character(nround), sep=""))
        }
        if(vis.option == "tsne"){
            athaliana.integrated = combined_tsne(athaliana.integrated, out.dir, 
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
        mkdf = FindAllMarkers(athaliana.integrated, test.use=test.option)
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

beer_cluster_recurse = function(rdata_file, data_file_csv, known_mg_file, out.dir,
                                 ambig_algorithm, vis.option, img.option, test.option,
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
    ambig_function = if(as.numeric(ambig_algorithm) == 1){
	    print("SELECT Algo 1")
        ambiguous_cluster_one
    } else {
	    print("SELECT Algo 2")
        ambiguous_cluster_two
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

beer_cluster_recurse(argv$beer_object, argv$data_file_csv,
                     argv$known_mg_file, argv$out_dir,  argv$ambig_algorithm,
                     argv$vis, argv$img, argv$test, argv$save,
                     argv$markers_file, argv$dot_markers)
