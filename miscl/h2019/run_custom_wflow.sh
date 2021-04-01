method=$1
qc_method=$2
clust_algo=$3
round=$4
clust_file=$5
base_dir=$HOME/data2/scRNAseq/iecc/runs_h2019/harmony2019
in_file=$base_dir/pbmc.h19.csv
in_dir=$base_dir/data/
out_dir=$base_dir/analysis/figure4/${method}_${qc_method}_c${clust_algo}/r$round
log_file=$out_dir/wflow_${method}_${qc_method}_c${clust_algo}.log
mkdir -p ${out_dir}
echo  "Start           : " `date`  > ${log_file}
echo  "Integration     :" ${method} >> ${log_file}
echo  "QC Method       :" ${qc_method} >> ${log_file} 
echo  "Clustering Algo :" ${clust_algo} >> ${log_file} 
echo  "Log file name   :" ${log_file} >> ${log_file} 
echo  "Input file      :" ${in_file} >> ${log_file} 
echo  "Input dir.      :" ${in_dir} >> ${log_file} 
echo  "Output dir.     :" ${out_dir} >> ${log_file} 
echo 'Rscript -e "devtools::load_all('..')" -e "run_custom_integ_workflow()"' \
    ${in_dir} ${in_file} ${out_dir} ${clust_file} ${method} -q ${qc_method} -s \
    -c ${clust_algo} -g pdf- -m '>>' ${log_file} 

Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()" \
    ${in_dir} ${in_file} ${out_dir} ${clust_file} ${method} -q ${qc_method} -s \
    -c ${clust_algo} -g pdf -u $clust_subset_file \
    -m >> ${log_file} 2>&1 
echo  "End           : " `date`  >> ${log_file}

