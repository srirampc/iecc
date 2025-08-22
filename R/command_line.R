
g_maxsize_limit <- 4096 * (1024 ^ 2)

#' @export
run_cluster_analysis <- function(in_args = NULL) {
    # Create a parser
    p <- argparser::arg_parser("Percentage Genes")
    p <- argparser::add_argument(p, "known_mg_file",
                      help = "Tidy format of all the known marker genes",
                      type = "character")
    p <- argparser::add_argument(p, "predict_mg_file",
                      help = "Predicted marker genes",
                      type = "character")
    p <- argparser::add_argument(p, "out_file",
                      help = "Output file",
                      type = "character")
    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
            commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)
    # Run top1 and top2 clusters
    bdf <- top1_top2_clusters(argv$known_mg_file, argv$predict_mg_file)
    head(bdf)
    write.table(as.data.frame(bdf),  argv$out_file, sep = "\t", row.names = F)
    one_lx <- ambiguous_cluster_one(bdf)
    two_lx <- ambiguous_cluster_two(bdf)
    cat("One : ", one_lx[[1]], "\t,", one_lx[[2]], "\n")
    cat("Two : ", two_lx[[1]], "\t,", two_lx[[2]], "\n")
}

build_workflow_argparser <- function() {
    # Create a parser
    cmd_desc <- "Pre-process, Normalize, Integrate w. BEER and Cluster"
    p <- argparser::arg_parser(cmd_desc)

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
            help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
            help = "CSV file with dataset info (See for eg. ath.control.csv)",
            type = "character")
    p <- argparser::add_argument(p, "out_dir",
           help = "Output directory", type = "character")
    integ_help <- paste("Integratation method: one of ", "beer", "harmony",
                        "seurat")
    p <- argparser::add_argument(p, "integ", help = integ_help,
                                type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--clust_algorithm",
            help = "Clust. Algorithm",
            short = "-c", type = "integer", default = 1)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
            help = paste(
            "Generate marker dot plots for each list of markers list in mfile.",
            "Each line in mfile is location for a list of markers", sep = ""),
            short = "-d", type = "character", default = NA)
    p <- argparser::add_argument(p, "--img",
            help = "Output image option should be one png/pdf ",
            short = "-g", default = "png")
    p <- argparser::add_argument(p, "--exc [glist]",
            help = "File containing list of inc. genes (default:None)",
            short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
            help = "File containing list of exc. genes (default:None)",
            short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--load", help = "Load Objects from File",
            short = "-l", type = "character", default = NA)
    p <- argparser::add_argument(p, "--gen_markers",
            help = "Flag to indicate to genreate all markers",
            short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--qc", help = qc_help,
            short = "-q", type = "character", default = NA)
    p <- argparser::add_argument(p, "--vis",
            help = "Visualization option should be tsne/umap/none",
            short = "-v", default = "umap")
    p <- argparser::add_argument(p, "--test",
            help = "Markers test option should be one wilcox/roc ",
            short = "-t", default = "wilcox")
    p <- argparser::add_argument(p, "--save",
            help = "Save Intermediate Objects",
            short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--subset_list_file",
            help = "List of cells to be subsetted",
            short = "-u", default = NA)
    p <- argparser::add_argument(p, "--workers", help = "No. of workers",
            short = "-w", type = "integer", default = 1)

    p
}

validate_integ_option <- function(argv) {
  integ_options <- c("beer", "harmony", "seurat")
  argv$integ %in% integ_options
}

validate_vis_option <- function(argv) {
  vis_options <- c("tsne", "umap", "none")
  argv$vis %in% vis_options
}

validate_img_option <- function(argv) {
  img_options <- c("png", "pdf")
  argv$img %in% img_options
}

validate_qc_option <- function(argv) {
  qc_options <- c("scran", "scnorm", "scater",
                  "edger-rle", "edger-tmm", "edger-uq")
  is.na(argv$qc)  || (argv$qc %in% qc_options)
}

validate_workflow_args <- function(p, argv) {
    valid_integ_option <- validate_integ_option(argv)
    valid_vis_option <- validate_vis_option(argv)
    valid_img_option <- validate_img_option(argv)
    valid_qc_option <- validate_qc_option(argv)
    valid_in_options <- valid_integ_option && valid_vis_option &&
                          valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid integ/image/visualization/qc option.")
        print(p)
        stop(paste("Invalid integ/image/visualization/qc option : ",
                   argv$integ, "/", argv$img, "/", argv$vis, "/", argv$qc,
                   sep = ""))
    }
}

print_workflow_args <- function(argv) {
    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "Integration Method     : ", argv$integ, "\n",
        "QC Flag                : ", argv$qc, "\n",
        "Visualization Opt      : ", argv$vis, "\n",
        "Image Option           : ", argv$img, "\n",
        "Test Option            : ", argv$test, "\n",
        "Save BEER Objects      : ", argv$save, "\n",
        "Included Genes list    : ", argv$inc, "\n",
        "Execluded Genes list   : ", argv$exc, "\n",
        "Load Objects from file : ", argv$load, "\n",
        "Clustering Algorithm   : ", argv$clust_algorithm, "\n",
        "Generate Markers Flag  : ", argv$gen_markers, "\n",
        "Dot Markers List file  : ", argv$dot_markers, "\n",
        "Subset List File       : ", argv$subset_list_file, "\n",
        "Workers Limit          : ", argv$workers, "\n")
}

#' @export
run_integ_workflow <- function(in_args=NULL) {
    p <- build_workflow_argparser()
    # Parse the command line arguments
    print(in_args)
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    print(in_args)
    argv <- argparser::parse_args(p, in_args)

    validate_workflow_args(p, argv)
    print_workflow_args(argv)

    workflow_function <- if (argv$integ == "beer") {
        beer_cluster
    } else if (argv$integ == "harmony") {
        harmony_cluster
    } else if (argv$integ == "seurat") {
        seurat_cluster
    } else if (argv$integ == "combat") {
        combat_cluster
    } else {
        NA
    }

    if (argv$workers > 1) {
       options(future.globals.maxSize = g_maxsize_limit)
       future::plan("multiprocess", workers = argv$workers)
    }

    if (!is.na(workflow_function)) {
        workflow_function(argv$root_dir, argv$data_file_csv,
                    argv$out_dir, argv$qc, argv$vis, argv$img, argv$test,
                    argv$save, argv$inc, argv$exc, argv$clust_algorithm,
                    argv$load, argv$gen_markers, argv$dot_markers,
                    argv$subset_list_file)
    }
}

#' @export
run_beer_cluster_recurse <- function(in_args=NULL) {
    # Create a parser
    prog_desc <- "Pre-process, Normalize, Integrate w. BEER and Cluster"
    p <- argparser::arg_parser(prog_desc)

    # Add command line arguments
    p <- argparser::add_argument(p, "beer_object",
          help = "BEER Objects File saved from Round 1", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
          help = "CSV file with dataset info (See ath.control.csv for example)",
          type = "character")
    p <- argparser::add_argument(p, "known_mg_file",
          help = "Tidy format of all the known marker genes",
          type = "character")
    p <- argparser::add_argument(p, "out_dir",
          help = "Output directory", type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc", help = qc_help, short = "-q",
                                 type = "character", default = NA)
    p <- argparser::add_argument(p, "--ambig_algorithm",
          help = "Ambiguous Cluster Algo. should be 1/2 ",
          short = "-a", default = "2")
    p <- argparser::add_argument(p, "--vis",
          help = "Visualization option should be tsne/umap /none",
          short = "-v", default = "umap")
    p <- argparser::add_argument(p, "--img",
          help = "Output image option should be one png/pdf ",
          short = "-g", default = "pdf")
    p <- argparser::add_argument(p, "--test",
            help = "Markers test option should be one wilcox/roc ",
            short = "-t", default = "wilcox")
    p <- argparser::add_argument(p, "--save",
          help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--markers_file",
          help = "Markers generated in the first round",
          short = "-m",  type = "character", default = NA)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
          help = paste(
            "Generate marker dot plots for each list of markers list in mfile.",
            "Each line in mfile is location for a list of markers", sep = ""),
          short = "-d", default = NA)

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    valid_vis_option <- validate_vis_option(argv)
    valid_img_option <- validate_img_option(argv)
    valid_qc_option <- validate_qc_option(argv)
    valid_ambig_option <- (argv$ambig_algorithm == "1" ||
                           argv$ambig_algorithm == "2")
    valid_in_options <- valid_vis_option && valid_img_option &&
                        valid_qc_option && valid_ambig_option

    if (!valid_in_options) {
        print("Invalid image/visualization/qc/ambig option.")
        print(p)
        stop(paste("Invalid image/visualization/qc/ambig option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, "/", argv$ambig_algorithm,
                   sep = ""))
    }

    cat("",
        "Load Objects from file : ", argv$beer_object, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Data file              : ", argv$known_mg_file, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "QC Option              : ", argv$qc, "\n",
        "Ambig. Option          : ", argv$ambig_algorithm, "\n",
        "Visualization Opt      : ", argv$vis, "\n",
        "Image Option           : ", argv$img, "\n",
        "Test Option            : ", argv$test, "\n",
        "Save BEER Objects      : ", argv$save, "\n",
        "Markers File           : ", argv$markers_file, "\n",
        "Dot Markers List file  : ", argv$dot_markers, "\n")

    options(future.globals.maxSize = g_maxsize_limit)
    future::plan("multiprocess", workers = WORKERS_LIMIT)

    ambig_function <- if (as.numeric(argv$ambig_algorithm) == 1) {
        print("SELECT Algo 1")
        ambiguous_cluster_one
    } else {
        print("SELECT Algo 2")
        ambiguous_cluster_two
    }

    beer_cluster_recurse(argv$beer_object, argv$data_file_csv,
                         argv$known_mg_file, argv$out_dir, argv$qc,
                         ambig_function, argv$vis, argv$img, argv$test,
                        argv$save, argv$markers_file, argv$dot_markers)
}

#' @export
run_qc_workflow <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Run quality control workflow to generate qc plots and  qc stats")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
             help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
             help = "CSV file with dataset info (See ath.control.csv for eg.)",
             type = "character")
    p <- argparser::add_argument(p, "out_dir",
             help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "out_prefix",
             help = "Output Prefix", type = "character")
    p <- argparser::add_argument(p, "--img",
             help = "Output image option should be one png/pdf ",
             short = "-g", default = "png")
    p <- argparser::add_argument(p, "--exc [glist]",
             help = "File containing list of inc. genes (default:None)",
             short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
             help = "File containing list of exc. genes (default:None)",
             short = "-i", type = "character", default = NA)

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    if (argv$img == "png" || argv$img == "pdf") {
        print(argv$inc)
        data_df <- read.csv(argv$data_file_csv, header = TRUE,
                           stringsAsFactors = FALSE)
        expt_dir_paths <- data_df[, "dir.paths"]
        qc_apply_filter_dirs(argv$out_dir, argv$out_prefix, argv$root_dir,
                             expt_dir_paths, argv$img,
                             argv$inc, argv$exc)
    } else {
        print("Invalid image/visualization option.")
        print(p)
        stop(paste("Invalid image/visualization option : ", argv$img,
                   "/", arg$vis, sep = ""))
    }

}


#' @export
run_scater_plot <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Run quality control workflow to generate qc plots and  qc stats")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
             help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
             help = "CSV file with dataset info (See ath.control.csv for eg.)",
             type = "character")
    p <- argparser::add_argument(p, "out_dir",
             help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "out_prefix",
             help = "Output Prefix", type = "character")
    p <- argparser::add_argument(p, "--img",
             help = "Output image option should be one png/pdf ",
             short = "-g", default = "png")
    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    if (argv$img == "png" || argv$img == "pdf") {
        data_df <- read.csv(argv$data_file_csv,
                           header = TRUE, stringsAsFactors = FALSE)
        print(head(data_df))
        in_dirs <- data_df[, "dir.paths"]
        plot_qcstats(argv$root_dir, in_dirs,
                     argv$out_dir, argv$out_prefix, argv$img)
    } else {
        print("Invalid image/visualization option.")
        print(p)
        stop(paste("Invalid image/visualization option : ", argv$img,
                   "/", arg$vis, sep = ""))
    }

}

#' @export
run_scran_normalize <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Run quality control workflow to generate qc plots and  qc stats")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
             help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
             help = "CSV file with dataset info (See ath.control.csv for eg.)",
             type = "character")
    p <- argparser::add_argument(p, "out_dir",
             help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "out_prefix",
             help = "Output Prefix", type = "character")
    p <- add_argument(p, "--plot",
             help = "Flag if generate plots or not TRUE/FALSE (default: FALSE)",
             short = "-t", flag = TRUE)
    p <- argparser::add_argument(p, "--img",
             help = "Output image option should be one png/pdf ",
             short = "-g", default = "png")
    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    if (!(argv$img == "png" || argv$img == "pdf")) {
        print("Invalid image/visualization option.")
        print(p)
        stop(paste("Invalid image/visualization option : ", argv$img,
                   "/", arg$vis, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "Output prefix          : ", argv$out_prefix, "\n",
        "Plot Option            : ", argv$plot, "\n",
        "Image Option           : ", argv$img, "\n")

    scran_normalize_dirs(argv$root_dir, argv$data_file_csv, argv$out_dir,
                         argv$out_prefix, argv$plot, argv$img)
}

#' @export
run_scnorm_normalize <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Run quality control workflow to generate qc plots and  qc stats")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
             help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
             help = "CSV file with dataset info (See ath.control.csv for eg.)",
             type = "character")
    p <- argparser::add_argument(p, "out_dir",
             help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "out_prefix",
             help = "Output Prefix", type = "character")
    p <- add_argument(p, "--plot",
              help = "Flag if generate plots or not TRUE/FALSE (default: TRUE)",
              short = "-t", flag = TRUE)
    p <- argparser::add_argument(p, "--img",
             help = "Output image option should be one png/pdf ",
             short = "-g", default = "png")
    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    if (!(argv$img == "png" || argv$img == "pdf")) {
        print("Invalid image/visualization option.")
        print(p)
        stop(paste("Invalid image/visualization option : ", argv$img,
                   "/", arg$vis, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "Output prefix          : ", argv$out_prefix, "\n",
        "Plot Option            : ", argv$plot, "\n",
        "Image Option           : ", argv$img, "\n")

    scnorm_normalize_dirs(argv$root_dir, argv$data_file_csv, argv$out_dir,
                          argv$out_prefix, argv$plot, argv$img)
}

#' @export
run_scater_normalize <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Run quality control workflow to generate qc plots and  qc stats")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
             help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
             help = "CSV file with dataset info (See ath.control.csv for eg.)",
             type = "character")
    p <- argparser::add_argument(p, "out_dir",
             help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "out_prefix",
             help = "Output Prefix", type = "character")
    p <- add_argument(p, "--plot",
              help = "Flag if generate plots or not TRUE/FALSE (default: TRUE)",
              short = "-t", flag = TRUE)
    p <- argparser::add_argument(p, "--img",
             help = "Output image option should be one png/pdf ",
             short = "-g", default = "png")
    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    if (!(argv$img == "png" || argv$img == "pdf")) {
        print("Invalid image/visualization option.")
        print(p)
        stop(paste("Invalid image/visualization option : ", argv$img,
                   "/", arg$vis, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "Output prefix          : ", argv$out_prefix, "\n",
        "Plot Option            : ", argv$plot, "\n",
        "Image Option           : ", argv$img, "\n")

    scater_normalize_dirs(argv$root_dir, argv$data_file_csv, argv$out_dir,
                          argv$out_prefix, argv$plot, argv$img)
}


#' @export
run_seurat_qc <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Generate Seurat qc plots for a given dataset.")
    p <- argparser::add_argument(p, "in_dir",
                    help = "Input directory of a dataset", type = "character")
    p <- argparser::add_argument(p, "out_dir",
                    help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "out_prefix",
                    help = "Output Prefix", type = "character")
    p <- argparser::add_argument(p, "--img",
                    help = "Output image option should be one png/pdf ",
                    short = "-g", default = "png")
    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    if ((argv$vis == "tsne" || argv$vis == "umap") &&
        (argv$img == "png" || argv$img == "pdf")) {
        seurat_allqc_plot(argv$in_dir,  argv$out_dir, argv$out_prefix, argv$img)
    } else {
        print("Invalid image/visualization option.")
        print(p)
        stop(paste("Invalid image/visualization option : ", argv$img,
                   "/", arg$vis, sep = ""))
    }
}

#' @export
run_subset_market <- function(in_args=NULL) {
    gen_subset <- function(matrix_file, cols_file, rows_file,
                           filter_col_file, output_file) {
        mx <- Matrix::readMM(matrix_file)
        cxdf <- read.table(cols_file, stringsAsFactors = F, header = F)
        rxdf <- read.table(rows_file, stringsAsFactors = F, header = F)
        mdf <- as.data.frame(as.matrix(mx))
        rownames(mdf) <- rxdf$V1
        colnames(mdf) <- cxdf$V1
        fndf <- read.table(filter_col_file, stringsAsFactors = F, header = F)
        if (dim(fndf)[1] > 0) {
            fxdf <- mdf[,  colnames(mdf) %in% fndf$V1]
            write.csv(fxdf, output_file)
        } else {
            print("Failed to complete")
        }
    }

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }

    if (length(in_args) == 5) {
        gen_subset(in_args[1], in_args[2], in_args[3], in_args[4], in_args[5])
    } else{
        stop(paste("Required args: matrix_file, cols_file, rows_file,",
                   "filter_col_file, output_file"))
    }

}

#' @export
run_subset_market_sparse <- function(in_args=NULL) {
    gen_subset <- function(matrix_file, cols_file, rows_file,
                           filter_col_file, output_file) {
        mx <- Matrix::readMM(matrix_file)
        cxdf <- read.table(cols_file, stringsAsFactors = F, header = F)
        rxdf <- read.table(rows_file, stringsAsFactors = F, header = F)
        mdf <- as.data.frame(as.matrix(mx))
        print("Dimensions of Matrix, COLS, ROWS, DATA.FRAME",
              dim(mx), dim(cxdf), dim(rxdf), dim(mdf))
        rownames(mdf) <- rxdf$V1
        colnames(mdf) <- cxdf$V1
        fndf <- read.table(filter_col_file, stringsAsFactors = F, header = F)
        fxdf <- mdf[,  colnames(mdf) %in% fndf$V1]
        print(dim(fxdf))
        fxmx <- data.matrix(fxdf)
        fxsp <- Matrix::Matrix(fxmx, sparse = TRUE)
        Matrix::writeMM(fxsp, output_file)
    }

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }

    if (length(in_args) == 5) {
        gen_subset(in_args[1], in_args[2], in_args[3], in_args[4], in_args[5])
    } else {
        stop(paste("Required args: matrix_file, cols_file, rows_file,",
                   "filter_col_file, output_file"))
    }

}

#' @export
run_consensus_cluster <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
      "Generate consensus.")
    p <- argparser::add_argument(p, "output_file",
                                 help = "Output Prefix", type = "character")
    p <- argparser::add_argument(p, "input_file_list",
                                 help = "Input file with a list of files",
                                 type = "character")
    p <- argparser::add_argument(p, "--save",
              help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--write_matrix [out_file]",
             help = "Output File to write the consensus matrix",
             short = "-w", type = "character", default = NA)
    p <- argparser::add_argument(p, "--k_param", short="-k",
             help = "K parameters", type = "integer", default=NULL)

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
      commandArgs(trailingOnly = TRUE)
    } else {
      in_args
    }
    argv <- argparser::parse_args(p, in_args)

    cat("",
        "Output file           : ", argv$output_file, "\n",
        "Input file list       : ", argv$input_file_list, "\n",
        "Save Flag             : ", argv$save, "\n",
        "Parameter K           : ", argv$k_param, "\n")


    df <- read.table(argv$input_file_list, stringsAsFactors = FALSE,
                     header = FALSE)
    file_names <- df[, 1]
    cspa_consensus_ensembles(file_names, argv$output_file,
                             argv$save, argv$write_matrix, argv$k_param)
}


build_cust_wflow_argparser <- function() {
    # Create a parser
    cmd_desc <- paste("Pre-process, Normalize, Integrate w.",
                      "BEER/Harmony/Seurat with custom Cluster solution")
    p <- argparser::arg_parser(cmd_desc)

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
             help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
             help = "CSV file with dataset info (See for eg. ath.control.csv)",
             type = "character")
    p <- argparser::add_argument(p, "out_dir",
             help = "Output directory", type = "character")
    p <- argparser::add_argument(p, "clust_file",
             help = "Clustering file ",
             type = "character")
    integ_help <- paste("Integratation method: one of ", "beer", "harmony",
                        "seurat")
    p <- argparser::add_argument(p, "integ", help = integ_help,
                                type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc",
             help = qc_help,
             short = "-q", type = "character", default = NA)
    p <- argparser::add_argument(p, "--vis",
             help = "Visualization option should be tsne/umap /none",
             short = "-v", default = "umap")
    p <- argparser::add_argument(p, "--img",
             help = "Output image option should be one png/pdf ",
             short = "-g", default = "png")
    p <- argparser::add_argument(p, "--test",
             help = "Markers test option should be one wilcox/roc ",
             short = "-t", default = "wilcox")
    p <- argparser::add_argument(p, "--save",
             help = "Save Intermediate Objects",
             short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--load",
             help = "Load Objects from File",
             short = "-l", type = "character", default = NA)
    p <- argparser::add_argument(p, "--exc [glist]",
             help = "File containing list of inc. genes (default:None)",
             short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
             help = "File containing list of exc. genes (default:None)",
             short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--clust_algorithm",
             help = "Clust. Algorithm", short = "-c",
             type = "character", default = NULL)
    p <- argparser::add_argument(p, "--gen_markers",
             help = "Flag to indicate to genreate all markers",
             short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
             help = paste(
              "Generate marker dot plots for each list of markers in mfile.",
              "Each line in mfile is location for a list of markers", sep = ""),
             short = "-d", type = "character", default = NA)
    p <- argparser::add_argument(p, "--workers", help = "No. of workers",
            short = "-w", type = "integer", default = 1)
    p <- argparser::add_argument(p, "--subset_list_file",
            help = "List of cells to be subsetted",
            short = "-u", default = NA)
    p
}

validate_cust_wflow_args <- function(p, argv) {
    valid_integ_option <- validate_integ_option(argv)
    valid_vis_option <- validate_vis_option(argv)
    valid_img_option <- validate_img_option(argv)
    valid_qc_option <- validate_qc_option(argv)
    valid_in_options <- valid_integ_option && valid_vis_option &&
                        valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
    }

}

print_cust_wflow_args <- function(argv) {
    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "Clustering Resuts File : ", argv$clust_file, "\n",
        "Integration Method     : ", argv$integ, "\n",
        "QC Flag                : ", argv$qc, "\n",
        "Visualization Opt      : ", argv$vis, "\n",
        "Image Option           : ", argv$img, "\n",
        "Test Option            : ", argv$test, "\n",
        "Save BEER Objects      : ", argv$save, "\n",
        "Included Genes list    : ", argv$inc, "\n",
        "Execluded Genes list   : ", argv$exc, "\n",
        "Load Objects from file : ", argv$load, "\n",
        "Clustering Algorithm   : ", argv$clust_algorithm, "\n",
        "Generate Markers Flag  : ", argv$gen_markers, "\n",
        "Dot Markers List file  : ", argv$dot_markers, "\n",
        "Subset List File       : ", argv$subset_list_file, "\n",
        "No. Workers            : ", argv$workers, "\n")

}

#' @export
run_custom_integ_workflow <- function(in_args=NULL) {
    p <- build_cust_wflow_argparser()
    # Parse the command line arguments
    print(in_args)
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    print(in_args)
    argv <- argparser::parse_args(p, in_args)

    validate_cust_wflow_args(p, argv)
    print_cust_wflow_args(argv)

    workflow_function <- if (argv$integ == "beer") {
        beer_custom_cluster
    } else if (argv$integ == "harmony") {
        harmony_custom_cluster
    } else if (argv$integ == "seurat") {
        seurat_custom_cluster
    } else {
        NA
    }

    if (argv$workers > 1) {
       options(future.globals.maxSize = g_maxsize_limit)
       future::plan("multiprocess", workers = argv$workers)
    }

    if (!is.na(workflow_function)) {
        workflow_function(argv$root_dir, argv$data_file_csv,
                 argv$out_dir, argv$clust_file, argv$qc, argv$vis, argv$img,
                 argv$test, argv$save, argv$inc, argv$exc, argv$clust_algorithm,
                 argv$load, argv$gen_markers, argv$dot_markers,
                 argv$subset_list_file)
    }

}

#'@export
emit_seurat_clusters <- function(in_args=NULL) {
    # Create a parser
    cmd_desc <- paste("Write Cluster table from Seurat Object File")
    p <- argparser::arg_parser(cmd_desc)

    # Add command line arguments
    p <- argparser::add_argument(p, "integ_seurat_obj_file",
             help = "Seurat Object File", type = "character")
    p <- argparser::add_argument(p, "clust_file",
             help = "Output Cluster File", type = "character")

    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    # Parse the command line arguments
    argv <- argparser::parse_args(p, in_args)
    #
    load(argv$integ_seurat_obj_file)
    tdf = integrated_sobject@active.ident
    ctx = table(tdf)
    cat("NCLUSTER", "MAX_CLUSTER", "MIN_CLUSTER", "AVG", "MEDIAN", "CTX", "\n")
    cat(length(unique(tdf)), max(ctx), min(ctx),
        mean(ctx), median(ctx), paste(ctx, collapse=","), "\n")
    write.table(tdf, argv$clust_file, sep = "\t",
                quote = FALSE, col.names = FALSE)
}

#'@export
make_scsa_csv <- function(in_args=NULL) {
    # Create a parser
    cmd_desc <- paste("Make csv input file SCSA")
    p <- argparser::arg_parser(cmd_desc)

    # Add command line arguments
    p <- argparser::add_argument(p, "genes_table",
           help = "Input : list of genes file(genes.tsv file from 10X data)",
           type = "character")
    p <- argparser::add_argument(p, "in_file",
           help = "Input : TSV File generated from FindAllMarkers",
           type = "character")
    p <- argparser::add_argument(p, "out_file",
           help = "Output : UMAP csv File generated from SCSA py",
           type = "character")

    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    # Parse the command line arguments
    argv <- argparser::parse_args(p, in_args)

    generate_scsa_input(argv$genes_table, argv$in_file, argv$out_file)
}

#'@export
parse_scsa_log <- function(in_args=NULL) {
    # Create a parser
    cmd_desc <- paste("Parse SCSA output file")
    p <- argparser::arg_parser(cmd_desc)

    # Add command line arguments
    p <- argparser::add_argument(p, "log_file",
           help = "Input : Output from SCSA.py run (written on std output)",
           type = "character")
    p <- argparser::add_argument(p, "clust_file",
           help = "Input : Cluster file (eg. O/P from emit_seurat_clusters ) ",
           type = "character")
    p <- argparser::add_argument(p, "out_file",
           help = "Output : Data frame of clusters and their SCSA analysis ",
           type = "character")

    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    # Parse the command line arguments
    argv <- argparser::parse_args(p, in_args)

    scsa_auto_clusters(argv$log_file, argv$clust_file, argv$out_file)
}
