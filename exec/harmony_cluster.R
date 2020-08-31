#!/usr/bin/Rscript
library(argparser, quietly=TRUE)

# Create a parser
p <- arg_parser("Pre-process, Normalize, Integrate w. Harmony and Cluster")

# Add command line arguments
p <- add_argument(p, "root_dir", help="Root directory of datasets", type="character")
p <- add_argument(p, "data_file_csv",
                  help="CSV file with dataset info (See ath.control.csv for example)",
                  type="character")
p <- add_argument(p, "out_dir", help="Output directory", type="character")
p <- add_argument(p, "--qc", help="Flag to indicate to preform qc", short='-q', default=TRUE)
p <- add_argument(p, "--vis", help="Visualization option should be tsne/umap ", short='-v', default='umap')
p <- add_argument(p, "--img", help="Output image option should be one png/pdf ", short='-g', default='png')
p <- add_argument(p, "--exc [glist]", help="File containing list of inc. genes (default:None)", short='-e', default=NULL)
p <- add_argument(p, "--inc [glist]", help="File containing list of exc. genes (default:None)", short='-i', default=NULL)
p <- add_argument(p, "--gen_markers", help="Flag to indicate to genreate all markers", short='-m', default=FALSE)
p <- add_argument(p, "--dot_markers [mfile]", help="Generate marker dot plots for each list of markers list in mfile. Each line in mfile is location for a list of markers", short='-d', default=NULL)

# Parse the command line arguments
argv <- parse_args(p)

if((argv$vis == "tsne" || argv$vis == "umap") &&
   (argv$img == "png" || argv$img == "pdf")) {
  iecc::harmony_cluster(argv$root_dir, argv$data_file_csv,
                argv$out_dir, argv$qc, argv$vis, argv$img,
                argv$inc, argv$exec,
                argv$gen_markers, argv$dot_markers)

} else {
    print("Invalid image/visualization option.")
    print(p)
}

