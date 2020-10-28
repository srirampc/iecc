
MAXSIZE_LIMIT <- 4096 * (1024 ^ 2)
WORKERS_LIMIT <- 16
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

#' @export
run_beer_cluster <- function(in_args=NULL) {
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
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc", help = qc_help, short = "-q",
                                 type = "character", default = NA)
    p <- argparser::add_argument(p, "--vis",
            help = "Visualization option should be tsne/umap/none",
            short = "-v", default = "umap")
    p <- argparser::add_argument(p, "--img",
            help = "Output image option should be one png/pdf ",
            short = "-g", default = "png")
    p <- argparser::add_argument(p, "--test",
            help = "Markers test option should be one wilcox/roc ",
            short = "-t", default = "wilcox")
    p <- argparser::add_argument(p, "--save",
            help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--load", help = "Load Objects from File",
            short = "-l", type = "character", default = NA)
    p <- argparser::add_argument(p, "--exc [glist]",
            help = "File containing list of inc. genes (default:None)",
            short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
            help = "File containing list of exc. genes (default:None)",
            short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--clust_algorithm",
            help = "Clust. Algorithm", short = "-c",
            type = "integer", default = 1)
    p <- argparser::add_argument(p, "--gen_markers",
            help = "Flag to indicate to genreate all markers",
            short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
            help = paste(
            "Generate marker dot plots for each list of markers list in mfile.",
            "Each line in mfile is location for a list of markers", sep = ""),
            short = "-d", type = "character", default = NA)

    # Parse the command line arguments
    print(in_args)
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    print(in_args)
    argv <- argparser::parse_args(p, in_args)

    valid_vis_option <- (argv$vis == "tsne" || argv$vis == "umap" ||
                         argv$vis == "none")
    valid_img_option <- (argv$img == "png" || argv$img == "pdf")
    valid_qc_option <- is.na(argv$qc)  || argv$qc == "scran" ||
                       argv$qc == "scnorm" || argv$qc == "scater"  ||
                       argv$qc == "edger-rle" || argv$qc == "edger-tmm" ||
                       argv$qc == "edger-uq"
    valid_in_options <- valid_vis_option && valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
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
        "Dot Markers List file  : ", argv$dot_markers, "\n")

    options(future.globals.maxSize = MAXSIZE_LIMIT)
    future::plan("multiprocess", workers = WORKERS_LIMIT)

    beer_cluster(argv$root_dir, argv$data_file_csv,
                argv$out_dir, argv$qc, argv$vis, argv$img,
                argv$test, argv$save, argv$inc, argv$exc, argv$clust_algorithm,
                argv$load, argv$gen_markers, argv$dot_markers)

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

    valid_vis_option <- (argv$vis == "tsne" || argv$vis == "umap" ||
                         argv$vis == "none")
    valid_img_option <- (argv$img == "png" || argv$img == "pdf")
    valid_qc_option <- is.na(argv$qc)  || argv$qc == "scran" ||
                       argv$qc == "scnorm" || argv$qc == "scater"  ||
                       argv$qc == "edger-rle" || argv$qc == "edger-tmm" ||
                       argv$qc == "edger-uq"
    valid_ambig_option <- (argv$ambig_algorithm == "1" ||
                           argv$ambig_algorithm == "2")
    valid_in_options <- valid_vis_option && valid_img_option && valid_qc_option

    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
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

    options(future.globals.maxSize = MAXSIZE_LIMIT)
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
run_combat_cluster <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
            "Pre-process, Normalize, Integrate w. Combat and Cluster")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
          help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
          help = "CSV file with dataset info (See ath.control.csv for example)",
          type = "character")
    p <- argparser::add_argument(p, "out_dir",
          help = "Output directory", type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc", help = qc_help, short = "-q",
                                 type = "character", default = NA)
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
          help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--exc [glist]",
          help = "File containing list of inc. genes (default:None)",
          short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
          help = "File containing list of exc. genes (default:None)",
          short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--gen_markers",
          help = "Flag to indicate to genreate all markers",
          short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
          help = paste(
            "Generate marker dot plots for each list of markers list in mfile.",
            "Each line in mfile is location for a list of markers", sep = ""),
          short = "-d", type = "character", default = NA)

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    valid_vis_option <- (argv$vis == "tsne" || argv$vis == "umap" ||
                         argv$vis == "none")
    valid_img_option <- (argv$img == "png" || argv$img == "pdf")
    valid_qc_option <- is.na(argv$qc)  || argv$qc == "scran" ||
                       argv$qc == "scnorm" || argv$qc == "scater" ||
                       argv$qc == "edger-rle" || argv$qc == "edger-tmm" ||
                       argv$qc == "edger-uq"
    valid_in_options <- valid_vis_option && valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "QC Flag                : ", argv$qc, "\n",
        "Visualization Opt      : ", argv$vis, "\n",
        "Image Option           : ", argv$img, "\n",
        "Test Option            : ", argv$test, "\n",
        "Save BEER Objects      : ", argv$save, "\n",
        "Included Genes list    : ", argv$inc, "\n",
        "Execluded Genes list   : ", argv$exc, "\n",
        "Load Objects from file : ", argv$load, "\n",
        "Generate Markers Flag  : ", argv$gen_markers, "\n",
        "Dot Markers List file  : ", argv$dot_markers, "\n")

    options(future.globals.maxSize = MAXSIZE_LIMIT)
    future::plan("multiprocess", workers = WORKERS_LIMIT)

    # (root_dir, data_file, out_dir, qc_flag, vis_option,
    #          img_option, test_option, save_option, inc_list_file,
    #   exec_list_file, gen_markers,
    #   dot_markers_file)
    combat_cluster(argv$root_dir, argv$data_file_csv,
                    argv$out_dir, argv$qc, argv$vis, argv$img,
                    argv$test, argv$save, argv$inc, argv$exec,
                    argv$gen_markers, argv$dot_markers)


}

#' @export
run_harmony_cluster <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Pre-process, Normalize, Integrate w. Harmony and Cluster")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
           help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
           help = "CSV file with dataset info (See ath.control.csv for eg.)",
           type = "character")
    p <- argparser::add_argument(p, "out_dir",
           help = "Output directory", type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc", help = qc_help, short = "-q",
                                 type = "character", default = NA)
    p <- argparser::add_argument(p, "--vis",
           help = "Visualization option should be tsne/umap /none",
           short = "-v", default = "umap")
    p <- argparser::add_argument(p, "--img",
           help = "Output image option should be one png/pdf ",
          short = "-g", default = "png")
    p <- argparser::add_argument(p, "--test",
            help = "Output image option should be one wilcox/roc ",
            short = "-t", default = "roc")
    p <- argparser::add_argument(p, "--save",
            help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--load", help = "Load Objects from File",
            short = "-l", type = "character", default = NA)
    p <- argparser::add_argument(p, "--exc [glist]",
          help = "File containing list of inc. genes (default:None)",
          short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
          help = "File containing list of exc. genes (default:None)",
          short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--clust_algorithm",
                 help = "Clust. Algorithm", short = "-c",
                 type = "integer", default = 1)
    p <- argparser::add_argument(p, "--gen_markers",
          help = "Flag to indicate to genreate all markers",
          short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
           help = paste(
            "Generate marker dot plots for each list of markers list in mfile.",
            "Each line in mfile is location for a list of markers", sep = ""),
           short = "-d", type = "character", default = NA)

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    valid_vis_option <- (argv$vis == "tsne" || argv$vis == "umap" ||
                         argv$vis == "none")
    valid_img_option <- (argv$img == "png" || argv$img == "pdf")
    valid_qc_option <- is.na(argv$qc)  || argv$qc == "scran" ||
                       argv$qc == "scnorm" || argv$qc == "scater"  ||
                       argv$qc == "edger-rle" || argv$qc == "edger-tmm" ||
                       argv$qc == "edger-uq"
    valid_in_options <- valid_vis_option && valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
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
        "Dot Markers List file  : ", argv$dot_markers, "\n")

    options(future.globals.maxSize = MAXSIZE_LIMIT)
    future::plan("multiprocess", workers = WORKERS_LIMIT)

    harmony_cluster(argv$root_dir, argv$data_file_csv, argv$out_dir, argv$qc,
            argv$vis, argv$img, argv$test, argv$save, argv$inc, argv$exec,
            argv$clust_algorithm, argv$load, argv$gen_markers, argv$dot_markers)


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
run_seurat_cluster <- function(in_args=NULL) {
    # Create a parser
    p <- argparser::arg_parser(
        "Pre-process, Normalize, Integrate w. Seurat and Cluster")

    # Add command line arguments
    p <- argparser::add_argument(p, "root_dir",
           help = "Root directory of datasets", type = "character")
    p <- argparser::add_argument(p, "data_file_csv",
           help = "CSV file with dataset info (See ath.control.csv for eg.)",
           type = "character")
    p <- argparser::add_argument(p, "out_dir",
           help = "Output directory", type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc", help = qc_help, short = "-q",
                                 type = "character", default = NA)
    p <- argparser::add_argument(p, "--vis",
           help = "Visualization option should be tsne/umap /none",
           short = "-v", default = "umap")
    p <- argparser::add_argument(p, "--img",
           help = "Output image option should be one png/pdf ",
           short = "-g", default = "png")
    p <- argparser::add_argument(p, "--test",
            help = "Output image option should be one wilcox/roc ",
            short = "-t", default = "roc")
    p <- argparser::add_argument(p, "--save",
            help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--load", help = "Load Objects from File",
             short = "-l", type = "character", default = NA)
    p <- argparser::add_argument(p, "--exc [glist]",
           help = "File containing list of inc. genes (default:None)",
           short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
           help = "File containing list of exc. genes (default:None)",
           short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--clust_algorithm",
             help = "Clust. Algorithm", short = "-c",
             type = "integer", default = 1)
    p <- argparser::add_argument(p, "--gen_markers",
           help = "Flag to indicate to genreate all markers",
           short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
           help = paste(
            "Generate marker dot plots for each list of markers list in mfile.",
            "Each line in mfile is location for a list of markers", sep = ""),
           short = "-d", type = "character", default = NA)

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    argv <- argparser::parse_args(p, in_args)

    valid_vis_option <- (argv$vis == "tsne" || argv$vis == "umap" ||
                         argv$vis == "none")
    valid_img_option <- (argv$img == "png" || argv$img == "pdf")
    valid_qc_option <- is.na(argv$qc)  || argv$qc == "scran" ||
                       argv$qc == "scnorm" || argv$qc == "scater"  ||
                       argv$qc == "edger-rle" || argv$qc == "edger-tmm" ||
                       argv$qc == "edger-uq"
    valid_in_options <- valid_vis_option && valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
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
        "Dot Markers List file  : ", argv$dot_markers, "\n")

    options(future.globals.maxSize = MAXSIZE_LIMIT)
    future::plan("multiprocess", workers = WORKERS_LIMIT)

    seurat_cluster(argv$root_dir, argv$data_file_csv,
                   argv$out_dir, argv$qc, argv$vis, argv$img,
                   argv$test, argv$save, argv$inc, argv$exc,
                   argv$clust_algorithm,
                   argv$load, argv$gen_markers, argv$dot_markers)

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

    # Parse the command line arguments
    in_args <- if (is.null(in_args)) {
      commandArgs(trailingOnly = TRUE)
    } else {
      in_args
    }
    argv <- argparser::parse_args(p, in_args)
    df <- read.table(argv$input_file_list, stringsAsFactors = FALSE,
                     header = FALSE)
    file_names <- df[, 1]
    cspa_consensus_ensembles(file_names, argv$output_file,
                             argv$save, argv$write_matrix)
}

#' @export
run_beer_custom_cluster <- function(in_args=NULL) {
    # Create a parser
    cmd_desc <- "Pre-process, Normalize, Integrate w. BEER with custom Cluster"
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
             help = "Subset ",
             type = "character")
    qc_help <- paste("QC option to indicate to preform qc : one of ", "scran",
                "scnorm", "scater", "edger-rle", "edger-tmm", "edger-uq")
    p <- argparser::add_argument(p, "--qc", help = qc_help, short = "-q",
                                 type = "character", default = NA)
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
             help = "Save Intermediate Objects", short = "-s", flag = TRUE)
    p <- argparser::add_argument(p, "--load", help = "Load Objects from File",
             short = "-l", type = "character", default = NA)
    p <- argparser::add_argument(p, "--exc [glist]",
             help = "File containing list of inc. genes (default:None)",
             short = "-e", type = "character", default = NA)
    p <- argparser::add_argument(p, "--inc [glist]",
             help = "File containing list of exc. genes (default:None)",
             short = "-i", type = "character", default = NA)
    p <- argparser::add_argument(p, "--clust_algorithm",
             help = "Clust. Algorithm", short = "-c",
             type = "character", default = 1)
    p <- argparser::add_argument(p, "--gen_markers",
             help = "Flag to indicate to genreate all markers",
             short = "-m", flag = TRUE)
    p <- argparser::add_argument(p, "--dot_markers [mfile]",
             help = paste(
              "Generate marker dot plots for each list of markers in mfile.",
              "Each line in mfile is location for a list of markers", sep = ""),
             short = "-d", type = "character", default = NA)

    # Parse the command line arguments
    print(in_args)
    in_args <- if (is.null(in_args)) {
        commandArgs(trailingOnly = TRUE)
    } else {
        in_args
    }
    print(in_args)
    argv <- argparser::parse_args(p, in_args)

    valid_vis_option <- (argv$vis == "tsne" || argv$vis == "umap" ||
                         argv$vis == "none")
    valid_img_option <- (argv$img == "png" || argv$img == "pdf")
    valid_qc_option <- is.na(argv$qc)  || argv$qc == "scran" ||
                       argv$qc == "scnorm" || argv$qc == "scater"  ||
                       argv$qc == "edger-rle" || argv$qc == "edger-tmm" ||
                       argv$qc == "edger-uq"
    valid_in_options <- valid_vis_option && valid_img_option && valid_qc_option
    if (!valid_in_options) {
        print("Invalid image/visualization/qc option.")
        print(p)
        stop(paste("Invalid image/visualization/qc option : ", argv$img,
                   "/", arg$vis, "/", argv$qc, sep = ""))
    }

    cat("",
        "Root dir               : ", argv$root_dir, "\n",
        "Data file              : ", argv$data_file_csv, "\n",
        "Output dir             : ", argv$out_dir, "\n",
        "Clustering Resuts File : ", argv$clust_file, "\n",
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
        "Dot Markers List file  : ", argv$dot_markers, "\n")

    options(future.globals.maxSize = MAXSIZE_LIMIT)
    future::plan("multiprocess", workers = WORKERS_LIMIT)

    beer_custom_cluster(argv$root_dir, argv$data_file_csv,
                 argv$out_dir, argv$clust_file, argv$qc, argv$vis, argv$img,
                 argv$test, argv$save, argv$inc, argv$exc, argv$clust_algorithm,
                 argv$load, argv$gen_markers, argv$dot_markers)
}
