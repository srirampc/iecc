method=$1
qc_method=$2
clust_algo=$3
round=$4
base_dir=$HOME/data2/scRNAseq/iecc/runs_h2019
io_dir=$base_dir/harmony2019/analysis/figure4/${method}_${qc_method}_c${clust_algo}/r$round 
in_file=${io_dir}/umap-markers-gene.csv
out_file=${io_dir}/scsa.txt 
log_file=${io_dir}/scsa.log
genes_file=$base_dir/genes.tsv
markers_file=`ls ${io_dir}/umap*.tsv` 
if [ -f $markers_file ]; then
      echo Rscript make_umap_csv.R $genes_file $markers_file $in_file    
	  Rscript make_umap_csv.R $genes_file $markers_file $in_file
fi
if [ -f $in_file ]; then 
    echo  "Start           : " `date`  > ${log_file}
    echo  "Integration     :" ${method} >> ${log_file}
    echo  "QC Method       :" ${qc_method} >> ${log_file} 
    echo  "Clustering Algo :" ${clust_algo} >> ${log_file} 
    echo  "Input dir.      :" ${io_dir} >> ${log_file} 
    echo  "Output dir.     :" ${io_dir} >> ${log_file} 
    echo  "Input file      :" ${in_file} >> ${log_file} 
    echo  "Output file     :" ${out_file} >> ${log_file} 
    echo  "Log file name   :" ${log_file} >> ${log_file} 
    echo "python3 SCSA/SCSA.py -d SCSA/whole.db -s seurat -i $in_file -k All -E -g Human -p 0.05 -f 1.2 -m txt -o $out_file >> $log_file"
    echo python3 SCSA/SCSA.py -d SCSA/whole.db -s seurat -i $in_file -k All -E -g Human -p 0.05 -f 1.2 -m txt -o $out_file >> $log_file
    python3 SCSA/SCSA.py -d SCSA/whole.db -s seurat -i $in_file -k All -E -g Human -p 0.05 -f 1.2 -m txt -o $out_file >> $log_file
    echo  "End           : " `date`  >> ${log_file}
fi
