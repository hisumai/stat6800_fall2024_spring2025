# Model-based Color Quantization Project 


## Name
Model-based color-quantization Project using Gaussian Copula Model with Kumaraswamy Distribution as Marginal Distribution. 

## Description
This is a coursework project of the course STAT6800 at Iowa State University (ISU), from Fall 2024 to Spring 2026 term, concerning building a computational model on quantizing color images based on the Gaussian Copula Model with Kumaraswamy Distribution as the Marginal distribution.


## Installation

- **Packages required: lm, lgsl, lgslcblas, lRmath, lpng.**

- **Data files included here: Here, it means image files in .png format, such as "SnedecorMural.png", "Baboon.png", etc.**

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

### Run the code using the following command.

**Syntax**

$ ./mainPNGcq2 <imagefile.png> <Number of components "K">0 >  

**Example:**  

```
$ ./mainPNGcq2 ./snedecormural.png 2  
```

**Output**  

The above code will generate the following output.  

1. quantized_image.png based on k-means mle.
2. quantized_image.png based on em results.
3. <imagename>_EM_Pars_result.out [Final EM estimates],  
4. <imagename>_EM_Prob_Matrix.out [Final pmat],  
5. <imagename>_EM_Prob_Component.out [Final \pi_g],  
6. <imagename>_EM_cluster_Indicators.out [Cluster Indicators based on EM results].
7. k-means-mle pars.out
8. k-means-pi.out 

### For debugging purposes for memory leak or any other error using valgrind or using gdb, use the following.

**Example:**  

```
$ ./mainPNGcq2g ./snedecormural.png 2  
```

**Running EM algorithm based on Random Initialization Process.**  

Even though, in this updated version of code, the random Initialization EM is coded in source file, it is not called from ```main``` function. To initial random initialize EM, call the function ```getInitialValues``` from the main function, with the appropriate prarameters.



## Issues

**Problems with EM execution.**

1. The VIF of quantized image from EM is LESS than that from K-means MLE, and the difference increases with increasing values of $K$ components.

2. The Computation time of EM signficantly increases with image size and with increasing $K$ components.

<!-- 1. In the first case with initialization from Kmeans MLE, in case of snedecorMural Image, some \pi_g = 0 right from Iteration=1.  

2. In the case of Baboon Image, based on Initialization from Kmeans MLE, for g=1, \pi_g = 0, from iteration 20 onwards, and prior to that, very close to ZERO, from iteration 1 to iteration 19.  
3. With constraint marginal parameter spaces from 1 to 5 or 6, the VIF score obtained from EM results weren't that good as was the case after K-means MLE, in the case of snedecorMural Image.
4. The real challenge, in terms of speed of computation, is the optimization step during M-step of EM algorithm. Even with reduced relative tolerance value, and by changing the deafult constants of Nelder-Mead function, still in many case it took around 20-40 minutes.
5. Unrestricted marginal parameter spaces, in case of snedecorMural Image, led to huge values for marginal parameters, which sometimes, might have led to tends-to-zero values for some components, in probability matrix during E-step of EM.
6. In the second case of EM through Random Initialization, it is taking a lot of time (~1+ hour), or, even a minimum of 20 mins when reducing relative tolerance of NM = 1e-4, to complete EM for short-run of each sample, as part of random initialization process, but, so far, 100 repetitions have not been completed because of the high amount of time taken for each sample.

**Problems with Kmeans MLE execution.**

1. VIF obtained from Kmeans MLE estimates in the case of Baboon Image, is not close to the VIF obtained from Means of Kmeans Clustering algorithm, where Kmeans MLE had no constraints on the upper bound of marginal parameter space. Such was not the case, in the case of Snedecor Mural Image.  -->


## ToDo List.

1. Apply the Symmetric constraints on parameters during the maximization step of complete data log-likelihood in EM. Symmetric constraints can be of the form of the difference in the method of moments of the marginal distribution.


<!-- 1. Modify Kmeans MLE by adding constraint for getting parameter estimates from symmetric marginal distribution.  

2. Simplify the Objective function called by Nelder-Mead function to reduce the computation time.

3. Complete the Random Initialization Process for initializaing EM, by reducing number of repetitions and tolerances.

4. Alternatively, also attempt 2kmeans or 3kmeans, and from there choose(L,k), where L = 2k or 3k, and those components will serve as entry points for random initialization process of EM. Then, run the EM for short-run for 10 iterations, and irrespective whether it has converged or not, note down the observed data llhood and \pi_g values. Finally, select the top K \pi_g components to serve as initial values for EM.

5. And another way of initialization of EM: Use the Kmeans MLE estimates and use the L-Kmeans (L=2K or 3K) \pi_g or use \pi_g = 1/L, and, run those through EM for 1 to 2 or 10 iterations, and then, select the top K \pi_g values to select the components for the final EM algorithm. -->


<!-- ## Contributing
ou are open to contributions and what your requirements are for accepting them.

For people who want to make changes to your project, it's helpful to have some documentation on how to get started. Perhaps there is a script that they should run or some environment variables that they need to set. Make these steps explicit. These instructions could also be useful to your future self.

You can also document commands to lint the code or run tests. These steps help to ensure high code quality and reduce the likelihood that the changes inadvertently break something. Having instructions for running tests is especially helpful if it requires external setup, such as starting a Selenium server for testing in a browser.
-->


## Authors and acknowledgment
Samipan Majumder and Dr. Ranjan Maitra.


<!-- ## License -->


## Project status
Latest update as on May 20, 2026.
