Codes included: kmeans, mle, em.
Packages required: lm, lgsl, lgslcblas, lRmath, lpng (required later).

Data files included here: data_RGB_snedecorMural.txt and snedecormural_v1_png_image_normalized.txt [Both are data files obtained from same image <SnedecorMural Image>; While the former was obtained via R commands, the latter was obtained via C code using libpng package]. [Code to be included later].

For the time being, run the codes assuming K=16 components.

Step-1: First run K-means Clustering Algorithm.

$./testkmeans_v1 -d ./<data file name> -k <Number of Components > 0>

./testkmeans_v1 -d ./data_RGB_snedecorMural.txt -k 16

The output will generate three files - one random seed, one file to denote cluster indicators <data_file_cluster.out> and Kmeans cluster means <data_file_K-cluster.out>


Step-2: Next run the Kmeans-MLE code.

$ ./kmle -d <data file name> -k <data_file_cluster.out>

$ ./kmle -d ./data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_cluster.out

This code will generate the following files: i) <data_file>_Kmeans_partition_data_component_io[1-16].out, ii) data_RGB_snedecorMural_Kmeans_Pars_Values_io.out [MLE estimates that will serve as input to EM], iii) data_RGB_snedecorMural_Kmeans_Pi_values_io.out [Will be an input to em regarding \pi_g input], iv)  data_RGB_snedecorMural_Kmeans_Initial_Pars_Values_io.out [Initial values used to obtain Joint MLE for K components].

Step - 3: Run the EM algorithm either based on K-means MLE output, OR, based on Random initialization process.


*** Running EM algorithm based on K-means MLE output. ****
$ ./em -d ./<data_file> -k <data_file_Kmeans_Pars_Values_io.out> -p <data_file_Kmeans_Pi_values_io.out>
Example:
$ ./em -d ./data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_Kmeans_Pars_Values_io.out -p ./data_RGB_snedecorMural_Kmeans_Pi_values_io.out

Output generated: data_RGB_snedecorMural_EM_Pars_result.out [Final estimates], data_RGB_snedecorMural_EM_Prob_Matrix.out [Final pmat], data_RGB_snedecorMural_EM_Prob_Component.out [Final \pi_g], data_RGB_snedecorMural_EM_cluster_Indicators.out [Cluster Indicators based on Probability Matrix].

*** Running EM algorithm based on Random Initialization Process. ***
$ ./em -d ./<data_file>

Example: ./em -d ./data_RGB_snedecorMural.txt

Here, output generated, are: data_RGB_snedecorMural_EM_Pars_result.out [Final estimates], data_RGB_snedecorMural_EM_Prob_Matrix.out [Final pmat], data_RGB_snedecorMural_EM_Prob_Component.out [Final \pi_g], data_RGB_snedecorMural_EM_cluster_Indicators.out [Cluster Indicators based on Probability Matrix], <data_file>_EM_Initial_Pars_result.out [Initial parameter values for use in final EM obtained through Random Initialization Process], <data_file>_EM_Initial_Prob_Component.out [Initial Component Probability vector to use in Final EM obtained through Random Initialization Process].

Problems with EM execution.

In the first case with Kmeans MLE, some \pi_g = 0 right from Iteration=1.

And, in the second case of EM through Random Initialization, it is taking a lot of time (~1+ hour) to complete EM for short-run of each sample, as part of random initialization process.


