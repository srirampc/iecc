library(argparser, quietly=T)
l
# Create a parser
p <- arg_parser("Normalize with scran and generate variance plots")

# Add command line arguments
p <- add_argument(p, "root_dir", help="Root directory of datasets", type="character")
p <- add_argument(p, "data_file_csv",
                  help="CSV file with dataset info (See ath.control.csv for example)",
                  type="character")
p <- add_argument(p, "out_dir", help="Output directory", type="character")
p <- add_argument(p, "out_prefix", help="Output Prefix", type="character")
p <- add_argument(p, "--plot", help="Flag if generate plots or not TRUE/FALSE (default: TRUE)", short='-t', default=TRUE)
p <- add_argument(p, "--img", help="Output image option should be one png/pdf (default:png)", short='-g', default='png')

# Parse the command line arguments
argv <- parse_args(p)

if(argv$img == "png" || argv$img == "pdf") {
    scran_normalize_dirs(argv$root_dir, argv$data_file_csv, argv$out_dir,
              argv$out_prefix, argv$plot, argv$img)
} else {
    print("Invalid image option.")
    print(p)
}

