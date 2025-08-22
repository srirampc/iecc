integ_methods=( beer harmony seurat )
qc_methods=( scran scater edger-tmm )
clust_algos=( 1 2 3 )
method=$x
for x in ${integ_methods[@]} ; do
	for y in ${qc_methods[@]} ; do
		for z in ${clust_algos[@]} ; do 
        done
    done
done
./run_wflow.sh harmony scran 1 1
./run_ambig_subset.sh harmony scran 1 1
./run_wflow.sh harmony scran 1 2 -
./run_ambig_subset.sh harmony scran 1 2
./run_wflow.sh harmony scran 1 3 -
