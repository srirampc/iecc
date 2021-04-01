method=$1
qc_method=$2
clust_algo=$3
round=$4

base_dir=$HOME/data2/scRNAseq/iecc/runs_h2019
io_dir=$base_dir/harmony2019/analysis/figure4/${method}_${qc_method}_c${clust_algo}/r$round

genes_file=$base_dir/genes.tsv
markers_csv=${io_dir}/umap-markers-gene.csv
markers_file=`ls ${io_dir}/umap*.tsv` 

if [ -f $markers_file ]
then
      #echo Rscript make_umap_csv.R $genes_file $markers_file $markers_csv    
	  #Rscript make_umap_csv.R $genes_file $markers_file $markers_csv
      echo 'Rscript -e "devtools::load_all('..')" -e "make_scsa_csv()"' $genes_file $markers_file $markers_csv
      Rscript -e "devtools::load_all('..')" -e "make_scsa_csv()" $genes_file $markers_file $markers_csv
fi


scsa_out_file=${io_dir}/scsa.txt 
scsa_log_file=${io_dir}/scsa.log
if [ -f $markers_csv ] ; then 
    echo  "Start           : " `date`  > ${scsa_log_file}
    echo  "Integration     :" ${method} >> ${scsa_log_file}
    echo  "QC Method       :" ${qc_method} >> ${scsa_log_file} 
    echo  "Clustering Algo :" ${clust_algo} >> ${scsa_log_file} 
    echo  "Input dir.      :" ${io_dir} >> ${scsa_log_file} 
    echo  "Output dir.     :" ${io_dir} >> ${scsa_log_file} 
    echo  "Input file      :" ${markers_csv} >> ${scsa_log_file} 
    echo  "Output file     :" ${scsa_out_file} >> ${scsa_log_file} 
    echo  "Log file name   :" ${scsa_log_file} >> ${scsa_log_file} 
    echo "python3 SCSA/SCSA.py -d SCSA/whole.db -s seurat -i $markers_csv -k All -E -g Human -p 0.05 -f 1.2 -m txt -o $scsa_out_file >> $scsa_log_file"
    echo python3 SCSA/SCSA.py -d SCSA/whole.db -s seurat -i $markers_csv -k All -E -g Human -p 0.05 -f 1.2 -m txt -o $scsa_out_file >> $scsa_log_file
    #ls  $markers_csv $scsa_out_file $scsa_log_file
    python3 SCSA/SCSA.py -d SCSA/whole.db -s seurat -i $markers_csv -k All -E -g Human -p 0.05 -f 1.2 -m txt -o $scsa_out_file >> $scsa_log_file
    echo  "End           : " `date`  >> ${scsa_log_file}
fi

clust_file=${io_dir}/clusters.tsv
ambig_cells_file=${io_dir}/ambig_clusters.txt
if [ -f $clust_file ] && [ -f $scsa_log_file ] ; then
    # echo python parse_scsa_log.py $scsa_log_file $clust_file $ambig_cells_file
    # python parse_scsa_log.py $scsa_log_file $clust_file $ambig_cells_file
    #echo Rscript parse_scsa_log.R $scsa_log_file $clust_file $ambig_cells_file
    #Rscript parse_scsa_log.R $scsa_log_file $clust_file $ambig_cells_file
    echo Rscript -e "devtools::load_all('..')" -e "parse_scsa_log()" $scsa_log_file $clust_file $ambig_cells_file
    Rscript -e "devtools::load_all('..')" -e "parse_scsa_log()" $scsa_log_file $clust_file $ambig_cells_file
fi
