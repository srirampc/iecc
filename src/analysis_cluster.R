source("markers_utils.R")

main <- function(known_mg_file, predict_mg_file, out_file) {
   bdf1 = top_max_cluster(known_mg_file, predict_mg_file)
   bdf2 = top2_max_clusters(known_mg_file, predict_mg_file)
   bdf = bdf1 %>% inner_join(bdf2)
   head(bdf)
   write.table(as.data.frame(bdf),  out_file, sep="\t", row.names=F)
}

# Create a parser
p <- arg_parser("Percentage Genes")
p <- add_argument(p, "known_mg_file", 
                  help="Tidy format of all the known marker genes", 
                  type="character")
p <- add_argument(p, "predict_mg_file", 
                  help="Predicted marker genes", 
                  type="character")
p <- add_argument(p, "out_file", 
                  help="Output file", 
                  type="character")

# Parse the command line arguments
argv <- parse_args(p)
main(argv$known_mg_file, argv$predict_mg_file, argv$out_file)
