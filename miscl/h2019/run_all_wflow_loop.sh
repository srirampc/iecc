
declare -a qc_methods
declare -a integ_methods
declare -a clust_algos

integ_methods=( beer harmony seurat )
qc_methods=( scran scater edger-tmm )
clust_algos=( 1 2 3 )
for x in ${integ_methods[@]} ; do
	for y in ${qc_methods[@]} ; do
		for z in ${clust_algos[@]} ; do 
			echo ./run_wflow_loop.sh $x $y $z 
			./run_wflow_loop.sh $x $y $z 
		done
	done
done
