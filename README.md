# Model-based Color Quantization Project_STAT6800_Fall2024_Fall2025


## Name
Model-based color-quantization Project using Gaussian Copula Model with Kumaraswamy Distribution as Marginal Distribution. 

## Description
This is a coursework project of the course STAT6800 at ISU, concerning building a computational model on quantizing color images based on the Gaussian Copula Model with Kumaraswamy Distribution as the Marginal distribution.


## Installation

- **Packages required: lm, lgsl, lgslcblas, lRmath, lpng.**

- **Data files included here: data_RGB_snedecorMural.txt and snedecormural_v1_png_image_normalized.txt**
[_Both are data files obtained from same image <SnedecorMural Image>; While the former was obtained via R commands, the latter was obtained via C code using libpng package]._

- _For the time being, run the codes assuming K=16 components._

- **For installation or compilation, run the following command.**

```
$ make
```

- _For removing object files and executables, use the following command._Both

```
$ make clean
```

**On compilation, ignore the following types of warnings.**

`warning: unused parameter ‘p’ [-Wunused-parameter]`

`warning: comparison of integer expressions of different signedness: ‘size_t’ {aka ‘long unsigned int’} and ‘int’ [-Wsign-compare]`

`warning: comparison of integer expressions of different signedness: ‘size_t’ {aka ‘long unsigned int’} and ‘int’ [-Wsign-compare]`




## Usage

### Step-1: First run K-means Clustering Algorithm.

**Syntax**

$./testkmeans_v1 -d ./\<data file name\> -k \<Number of Components strictly Positive Integer\>

**Example**

```
./testkmeans_v1 -d ./data_RGB_snedecorMural.txt -k 16
```

**Output**

The above code will generate three files:  
1. one random seed named \<random.seed\>,  
2. one file to denote cluster indicators <data_file_K_\<k value\>_cluster.out>,  
3. and Kmeans cluster means <data_file_K_\<k value\>_K-cluster_means.out>


### Step-2: Next run the Kmeans-MLE code.

**Syntax**

$ ./kmle -d <data file name> -k <data_file_cluster.out>

**Example**

```
$ ./kmle -d ./data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_cluster.out
```

**Output**

This code will generate the following files:
1. <data_file>_Kmeans_partition_data_component[1-16].out, [Separate data subset files for each component.] 
2. <data_file>_Kmeans_Pars_Values.out [MLE estimates that will serve as input to EM],
3. <data_file>_Kmeans_Pi_values.out [Will be an input to em regarding \pi_g input],
4. <data_file>_Kmeans_Initial_Pars_Values.out [Initial values used to obtain Joint MLE for K components].


### Step - 3: Run the EM algorithm either based on K-means MLE output, OR, based on Random initialization process.

**Running EM algorithm based on K-means MLE output.**  

**Syntax**

$ ./em -d ./<data_file> -k <data_file_Kmeans_Pars_Values_io.out> -p <data_file_Kmeans_Pi_values.out>  

**Example:**  

```
$ ./em -d ./data_RGB_snedecorMural.txt -k ./data_RGB_snedecorMural_Kmeans_Pars_Values.out -p ./data_RGB_snedecorMural_Kmeans_Pi_values.out
```

**Output**  

The em code will generate the following output.  

1. data_RGB_snedecorMural_EM_Pars_result.out [Final estimates],  
2. data_RGB_snedecorMural_EM_Prob_Matrix.out [Final pmat],  
3. data_RGB_snedecorMural_EM_Prob_Component.out [Final \pi_g],  
4. data_RGB_snedecorMural_EM_cluster_Indicators.out [Cluster Indicators based on Probability Matrix].  


**Running EM algorithm based on Random Initialization Process.**  

**Syntax**  

$ ./em -d ./<data_file>  

**Example**

```
$ ./em -d ./data_RGB_snedecorMural.txt
```

**Output**  

Following is the output generated in the case of random initialization process for EM.  

1. <data_file>_EM_Pars_result.out [Final estimates],  
2. <data_file>_EM_Prob_Matrix.out [Final pmat],  
3. <data_file>_EM_Prob_Component.out [Final \pi_g],  
4. <data_file>_EM_cluster_Indicators.out [Cluster Indicators based on Probability Matrix],
5. <data_file>_EM_Initial_Pars_result.out [Initial parameter values for use in final EM obtained through Random Initialization Process], 
6. <data_file>_EM_Initial_Prob_Component.out [Initial Component Probability vector to use in Final EM obtained through Random Initialization Process].  


## Issues

**Problems with EM execution.**

1. In the first case with initialization from Kmeans MLE, in case of snedecorMural Image, some \pi_g = 0 right from Iteration=1.  

2. In the case of Baboon Image, based on Initialization from Kmeans MLE, for g=1, \pi_g = 0, from iteration 20 onwards, and prior to that, very close to ZERO, from iteration 1 to iteration 19.  
3. With constraint marginal parameter spaces from 1 to 5 or 6, the VIF score obtained from EM results weren't that good as was the case after K-means MLE, in the case of snedecorMural Image.
4. The real challenge, in terms of speed of computation, is the optimization step during M-step of EM algorithm. Even with reduced relative tolerance value, and by changing the deafult constants of Nelder-Mead function, still in many case it took around 20-40 minutes.
5. Unrestricted marginal parameter spaces, in case of snedecorMural Image, led to huge values for marginal parameters, which sometimes, might have led to tends-to-zero values for some components, in probability matrix during E-step of EM.
6. In the second case of EM through Random Initialization, it is taking a lot of time (~1+ hour), or, even a minimum of 20 mins when reducing relative tolerance of NM = 1e-4, to complete EM for short-run of each sample, as part of random initialization process, but, so far, 100 repetitions have not been completed because of the high amount of time taken for each sample.

**Problems with Kmeans MLE execution.**

1. VIF obtained from Kmeans MLE estimates in the case of Baboon Image, is not close to the VIF obtained from Means of Kmeans Clustering algorithm, where Kmeans MLE had no constraints on the upper bound of marginal parameter space. Such was not the case, in the case of Snedecor Mural Image.  


## ToDo List.

1. Modify Kmeans MLE by adding constraint for getting parameter estimates from symmetric marginal distribution.  

2. Simplify the Objective function called by Nelder-Mead function to reduce the computation time.

3. Complete the Random Initialization Process for initializaing EM, by reducing number of repetitions and tolerances.

4. Alternatively, also attempt 2kmeans or 3kmeans, and from there choose(L,k), where L = 2k or 3k, and those components will serve as entry points for random initialization process of EM. Then, run the EM for short-run for 10 iterations, and irrespective whether it has converged or not, note down the observed data llhood and \pi_g values. Finally, select the top K \pi_g components to serve as initial values for EM.

5. And another way of initialization of EM: Use the Kmeans MLE estimates and use the L-Kmeans (L=2K or 3K) \pi_g or use \pi_g = 1/L, and, run those through EM for 1 to 2 or 10 iterations, and then, select the top K \pi_g values to select the components for the final EM algorithm.


<!-- ## Contributing
ou are open to contributions and what your requirements are for accepting them.

For people who want to make changes to your project, it's helpful to have some documentation on how to get started. Perhaps there is a script that they should run or some environment variables that they need to set. Make these steps explicit. These instructions could also be useful to your future self.

You can also document commands to lint the code or run tests. These steps help to ensure high code quality and reduce the likelihood that the changes inadvertently break something. Having instructions for running tests is especially helpful if it requires external setup, such as starting a Selenium server for testing in a browser.
-->


## Authors and acknowledgment
Samipan Majumder and Dr. Ranjan Maitra.


<!-- ## License -->


## Project status
Development in-progress as on Sep 7, 2025.
