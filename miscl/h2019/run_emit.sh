method=$1
qc_method=$2
clust_algo=$3
round=$4
base_dir=$HOME/data2/scRNAseq/iecc/runs_h2019
io_dir=$base_dir/harmony2019/analysis/figure4/${method}_${qc_method}_c${clust_algo}/r$round 
rdata_file=`ls ${io_dir}/*.Rdata`
clust_file=${io_dir}/clusters.tsv
if [ -f $rdata_file ]; then 
  echo 'Rscript -e "devtools::load_all('..')" -e "emit_seurat_clusters()"  $rdata_file $clust_file'
  Rscript -e "devtools::load_all('..')" -e "emit_seurat_clusters()"  $rdata_file $clust_file
fi
