method=$1
qc_method=$2
clust_algo=$3
round=$4
if [ "$#" -ne 5 ]; then 
    prev_round=NA
else
    if [ $5 == "-" ]; then 
        prev_round=$((round-1))
    else
        prev_round=$5
    fi
fi
base_dir=$HOME/data2/scRNAseq/iecc/runs_h2019/harmony2019
in_file=$base_dir/pbmc.h19.csv
in_dir=$base_dir/data/
out_dir=$base_dir/analysis/figure4/${method}_${qc_method}_c${clust_algo}/r$round 
echo $out_dir
if [ $prev_round == "NA" ] ; then 
    subset_file=NA
else
    prev_dir=$base_dir/analysis/figure4/${method}_${qc_method}_c${clust_algo}/r$prev_round 
    subset_file=$prev_dir/ambig_clusters.txt
fi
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
echo  "Subset file.    :" ${subset_file} >> ${log_file} 
if [ $subset_file == "NA" ] ; then 
  echo 'Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()"' \
    ${in_dir} ${in_file} ${out_dir} ${method} -q ${qc_method} -s \
    -c ${clust_algo} -g pdf -m >>  $log_file
  echo 'Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()"' \
    ${in_dir} ${in_file} ${out_dir} ${method} -q ${qc_method} -s \
    -c ${clust_algo} -g pdf -m '>>' ${log_file} 
  Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()" \
     ${in_dir} ${in_file} ${out_dir} ${method} -q ${qc_method} -s \
     -c ${clust_algo} -g pdf -m >> ${log_file} 2>&1 
else
  echo 'Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()"' \
    ${in_dir} ${in_file} ${out_dir} ${method} -q ${qc_method} -s \
    -c ${clust_algo} -g pdf -u $subset_file -m >> $log_file 
  echo 'Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()"' \
    ${in_dir} ${in_file} ${out_dir} ${method} -q ${qc_method} -s \
    -c ${clust_algo} -g pdf -u $subset_file -m '>>' ${log_file}
  Rscript -e "devtools::load_all('..')" -e "run_integ_workflow()" \
     ${in_dir} ${in_file} ${out_dir} ${method} -q ${qc_method} -s \
     -c ${clust_algo} -g pdf -u $subset_file -m >> ${log_file} 2>&1 
fi
echo  "End           : " `date`  >> ${log_file}


rdata_file=`ls ${out_dir}/*.Rdata`
clust_file=${out_dir}/clusters.tsv
if [ -f $rdata_file ] ; then 
    #echo Rscript emit_clusters.R $rdata_file $clust_file
    #Rscript emit_clusters.R $rdata_file $clust_file
    echo 'Rscript -e "devtools::load_all('..')" -e emit_seurat_clusters()"'  $rdata_file $clust_file
    Rscript -e "devtools::load_all('..')" -e "emit_seurat_clusters()"  $rdata_file $clust_file
fi

