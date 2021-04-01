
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
			echo ./run_wflow.sh $x $y $z $round
			./run_wflow.sh $x $y $z $round
		done
	done
done
