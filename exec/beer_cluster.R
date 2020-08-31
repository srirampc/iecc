#!/usr/bin/Rscript

shhh <- suppressPackageStartupMessages # It's a library, so shhh!
shhh(library(argparser, quietly=TRUE))

# Create a parser
p <- arg_parser("Pre-process, Normalize, Integrate w. BEER and Cluster")

# Add command line arguments
p <- add_argument(p, "root_dir", help="Root directory of datasets", type="character")
p <- add_argument(p, "data_file_csv",
                  help="CSV file with dataset info (See ath.control.csv for example)",
                  type="character")
p <- add_argument(p, "out_dir", help="Output directory", type="character")
p <- add_argument(p, "--qc", help="Flag to indicate to preform qc", flag=TRUE, short='-q')
p <- add_argument(p, "--vis", help="Visualization option should be tsne/umap /none",
		  short='-v', default='umap')
p <- add_argument(p, "--img", help="Output image option should be one png/pdf ",
		  short='-g', default='png')
p <- add_argument(p, "--test", help="Output image option should be one wilcox/roc ",
		  short='-t', default='roc')
p <- add_argument(p, "--save", help="Save Intermediate Objects",
		  short='-s', flag=TRUE)
p <- add_argument(p, "--load", help="Load Objects from File", short='-l',
		  type="character", default=NA)
p <- add_argument(p, "--exc [glist]", help="File containing list of inc. genes (default:None)",
		  short='-e', type='character', default=NA)
p <- add_argument(p, "--inc [glist]", help="File containing list of exc. genes (default:None)",
		  short='-i', type='character', default=NA)
p <- add_argument(p, "--gen_markers", help="Flag to indicate to genreate all markers",
		  short='-m', flag=TRUE)
p <- add_argument(p, "--dot_markers [mfile]",
		  help="Generate marker dot plots for each list of markers list in mfile. Each line in mfile is location for a list of markers",
		  short='-d', type='character', default=NA)

# Parse the command line arguments
argv <- parse_args(p)

if(!((argv$vis == "tsne" || argv$vis == "umap") &&
     (argv$img == "png" || argv$img == "pdf"))){
    print("Invalid image/visualization option.")
    print(p)
    q()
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

MAXSIZE_LIMIT=4096*1024^2
WORKERS_LIMIT=28
shhh(library(future))
options(future.globals.maxSize=MAXSIZE_LIMIT)
plan("multiprocess", workers = WORKERS_LIMIT)
#source("beer_wflow.R")

iecc::beer_cluster(argv$root_dir, argv$data_file_csv,
                 argv$out_dir, argv$qc, argv$vis, argv$img,
                 argv$test, argv$save, argv$inc, argv$exc,
                 argv$load, argv$gen_markers, argv$dot_markers)

