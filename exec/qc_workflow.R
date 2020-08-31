library(argparser, quietly=TRUE)



qcwf_main = function(in_base_dir, data.file,
                    out_dir, out_prefix, image_option,
                    include_genes_file, exclude_genes_file){
    data.df = read.csv(data.file, header=TRUE, stringsAsFactors=FALSE)
    expt_dir_paths = data.df$dir.paths
    qc_apply_filter_dirs(out_dir, out_prefix, in_base_dir,
                      expt_dir_paths, image_option,
                      include_genes_file, exclude_genes_file)

}

# Create a parser
p <- arg_parser("Run quality control workflow to generate qc plots and  qc stats")

# Add command line arguments
p <- add_argument(p, "root_dir", help="Root directory of datasets", type="character")
p <- add_argument(p, "data_file_csv",
                  help="CSV file with dataset info (See ath.control.csv for example)",
                  type="character")
p <- add_argument(p, "out_dir", help="Output directory", type="character")
p <- add_argument(p, "out_prefix", help="Output Prefix", type="character")
p <- add_argument(p, "--img",
                  help="Output image option should be one png/pdf (default:png)", short='-g', default='png')
p <- add_argument(p, "--exc", help="File containing list of genes to be included eg. protien coding (default:None)", short='-e', default=NULL)
p <- add_argument(p, "--inc", help="File containing list of genes to be excluded eg. protoplast (default:None)", short='-i', default=NULL)

# Parse the command line arguments
argv <- parse_args(p)

if(argv$img == "png" || argv$img == "pdf") {
	print(argv$inc)
    qcwf_main(argv$root_dir, argv$data_file_csv,
        argv$out_dir, argv$out_prefix,
        argv$img, argv$inc, argv$exc)
} else {
    print("Invalid image option.")
    print(p)
}

