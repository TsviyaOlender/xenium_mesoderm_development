save.dir='/home/labs/olenderlab/lvzvia/zelzer/Mor_grinshtein/analysis/Neural_tube_26/run2_no_cc_pca'
pca.num=30
res.num=0.8
normalization.method <- 'RNA'
folder.1 <- '1_QC'
folder.2<-'2_markers'
folder.3<-'3_automatic_annotation'
folder.4<-'4_comparison_across_conditions'
object.reduction="pca"
plot_users_genes=0
test_conditions=0
###############
csv_files_path="/home/labs/olenderlab/lvzvia/zelzer/Mor_grinshtein/data/subregions/example_26"
metadata_all<-read.csv(file="example_info.csv",header=T)
experiment_name="Neural_stage_example" #for saving the object
#
