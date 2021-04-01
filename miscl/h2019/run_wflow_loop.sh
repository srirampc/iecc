method=$1
qc_method=$2
clust_algo=$3
base_dir=$HOME/data2/scRNAseq/iecc/runs_h2019
round=1
echo $round
echo ./run_wflow.sh $method $qc_method $clust_algo $round
./run_wflow.sh $method $qc_method $clust_algo $round
echo ./run_scsa_ambig.sh $method $qc_method $clust_algo $round
./run_scsa_ambig.sh $method $qc_method $clust_algo $round

root_dir=$base_dir/harmony2019/analysis/figure4/${method}_${qc_method}_c${clust_algo}/
ambig_file=${root_dir}/r$round/ambig_clusters.txt
echo $ambig_file
while [ -f $ambig_file ] 
do
    round=$((round+1))
    echo $round
    echo ./run_wflow.sh $method $qc_method $clust_algo $round -
    ./run_wflow.sh $method $qc_method $clust_algo $round -
    echo ./run_scsa_ambig.sh $method $qc_method $clust_algo $round
    ./run_scsa_ambig.sh $method $qc_method $clust_algo $round
     ambig_file=${root_dir}/r$round/ambig_clusters.txt
     echo $ambig_file
done
