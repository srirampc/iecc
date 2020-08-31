#!/usr/bin/Rscript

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
#source("beer_wflow.R")
#source("markers_utils.R")

ambig_function = if(as.numeric(argv$ambig_algorithm) == 1){
    print("SELECT Algo 1")
    ambiguous_cluster_one
} else {
    print("SELECT Algo 2")
    ambiguous_cluster_two
}

iecc::beer_cluster_recurse(argv$beer_object, argv$data_file_csv,
                     argv$known_mg_file, argv$out_dir,  ambig_function,
                     argv$vis, argv$img, argv$test, argv$save,
                     argv$markers_file, argv$dot_markers)
