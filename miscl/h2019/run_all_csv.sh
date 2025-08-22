if [ "$#" -ne 1 ]; then
    round=1
else
    round=$1
fi

declare -a qc_methods
declare -a integ_methods
declare -a clust_algos

integ_methods=( beer harmony seurat )
qc_methods=( scran scater edger-tmm )
clust_algos=( 1 2 3 )

for x in ${integ_methods[@]} ; do
	for y in ${qc_methods[@]} ; do
		for z in ${clust_algos[@]} ; do 
            io_dir=./harmony2019/analysis/figure4/${x}_${y}_c${z}/r${round}
            genes_file="genes.tsv"
            markers_file=`ls ${io_dir}/umap*.tsv` 
            markers_csv=${io_dir}/umap-markers-gene.csv
            if [ -d $io_dir ] ; then 
			 #echo Rscript make_umap_csv.R $genes_file $markers_file $markers_csv
			 #Rscript make_umap_csv.R $genes_file $markers_file $markers_csv
             echo 'Rscript -e "devtools::load_all('..')" -e "make_scsa_csv()" $genes_file $markers_file $markers_csv'
             Rscript -e "devtools::load_all('..')" -e "make_scsa_csv()" $genes_file $markers_file $markers_csv
            fi
		done
	done
done
