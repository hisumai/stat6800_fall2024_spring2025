/**
 * @file util.c
 * @author Karin Dorman
 * @date Last updated
 *   in $Revision$
 *   on $Date$
 *   by $Author$
 */

#include <math.h>
#include <stdio.h>
#include <stdarg.h>
#include <errno.h>
#include <string.h>
#include <float.h>
#include <limits.h>
#include <sys/resource.h>

#include "util.h"

/**
 * Determine if a selected rows in a matrix is distinct from previously
 * selected rows.
 *
 * @param y indices of selected rows
 * @param i index of newest row
 * @param d data object with data matrix and number of columns
 * @return 1/0 for TRUE/FALSE unique
 */
int
unique_points(SIZE_T *y, SIZE_T i, void *d)
{
	struct data_obj *dobj = (struct data_obj *)d;
	SIZE_T j;

	for (j = 0; j < i; j++) {
		if (sqdist(dobj->x[y[i]], dobj->x[y[j]], dobj->p)
			< DBL_EPSILON)
			return 0;
	}

	return 1;
} /* unique_points */


/**
 * Generate random permutation of set of indices.  Note, will work with size_t
 * indices so long as they do not exceed RAND_MAX.  It issues an error if this
 * constraint is not satisfied.
 *
 * [TODO] Write non-rand() version that is not restricted to type int.
 *
 * @param indices indices to permute
 * @param n length of array
 * @return error condition
 */
int
shuffle(SIZE_T *indices, SIZE_T in_n) {
	SIZE_T l;
	int n = (int) in_n;
	int i;
	int j;
	int lim = RAND_MAX - RAND_MAX % n;

	/* check error conditions: cannot handle super large datasets */
	if (in_n > RAND_MAX)
		return error(INTERNAL_ERROR, NO_EXIT, __FILE__, __func__,
			__LINE__, "Permutation code only works for datasets "
			"with fewer than %u observations.",
			MIN(INT_MAX, RAND_MAX));


	for (i = n - 1; i > 0; i--) {

		/* generate integer ~ Unif(0, i) without modulus bias */
		lim = RAND_MAX - RAND_MAX % (i + 1);
		do {
			j = rand();
		} while (j >= lim);
		j = j % (i + 1);

		/* swap array elements */
		l = indices[j];
		indices[j] = indices[i];
		indices[i] = l;
	}

	return NO_ERROR;
} /* shuffle */




/**
 * Human description of errors.
 */
const char *error_string[NUMBER_OF_ERRORS] = {
	"Warning",
	"Memory allocation error",
	"Invalid command line",
	"File not found",
	"Invalid input file format",
	"File write error",
	"Underflow error",
	"Singular matrix error",
	"Internal error",
};


/**
 * Compute squared Euclidean distance between two p-vectors.
 *
 * @param x vector of length p
 * @param y vector of length p
 * @param p length of vector
 * @return squared distance between two vectors
 */
double
sqdist(double *x, double *y, SIZE_T p)
{
	double sum = 0;
	SIZE_T i;

	for (i = 0; i < p; i++)
		sum += SQ(x[i] - y[i]);
	return sum;
} /* sqdist */


/**
 * Compute L1 distance.
 *
 * @param x vector of length p
 * @param y vector of length p
 * @param p length of vector
 * @return L1 distance
 */
double
l1norm(double *x, double *y, SIZE_T p)
{
	double sum = 0;
	SIZE_T i;

	for (i = 0; i < p; i++)
		sum += fabs(x[i] - y[i]);

	return sum;
} /* l1norm */


/** Compute squared norm of a p-vector.
 *
 * @param vec array of length p
 * @param p length of vector
 * @return squared norm
 */
double
sq_norm(double *vec, SIZE_T p)
{
	SIZE_T i;
	double sum = 0;
	for (i = 0; i < p; i++)
		sum += vec[i] * vec[i];
	return sum;
} /* sq_norm */


/**
 * Compute Euclidian distance between two p-vectors.
 *
 * @param x vector of length p
 * @param y vector of length p
 * @param p length of vector
 * @return distance between two vectors
 */
double
dist(double *x, double *y, SIZE_T p)
{
	return sqrt(sqdist(x, y, p));
} /* dist */


/**
 * Compute normalized distance for Cao, Liang, and Liang (2009).
 *
 * @param x vector of length p
 * @param y vector of length p
 * @param omega vector of length p with maximum value in each dimension
 * @param p length of the vectors
 * @return normalize distance
 */
double
normalized_dist(double *x, double *y, double *omega, SIZE_T p)
{
	SIZE_T i;
	double sum = 0;

	for (i = 0; i < p; i++)
		sum += SQ((x[i] - y[i])/omega[i]);

	return sqrt(sum);
} /* normalized_dist */


/**
 * Estimate average pairwise distance using Monte Carlo sampling.
 *
 * @param dist a distance function
 * @param n number of data points
 * @param max_iter maximum number of Monte Carlo iterations
 * @param epsilon maximum relative error
 * @param obj pointer to additional memory needed by distance function
 * @return compute distance
 */
double estimate_average_pairwise_distance(object_distance_function dist,
	SIZE_T n, SIZE_T max_iter, double epsilon, void *obj)
{
	SIZE_T n_iter = 0;
	SIZE_T nm1 = n - 1;
	SIZE_T i, j, l;
	double avg_dis1 = 0;
	double avg_dis2 = 0;

	if (!max_iter)
		max_iter = 1e6;

	/* more efficient to compute actual average! */
	if (n * (n - 1) <= 30 * max_iter) {
		for (i = 0; i < nm1; i++)
			for (j = i + 1; j < n; j++)
				avg_dis1 += dist(i, j, obj);
		return 2 * avg_dis1 / (n * (n-1));
	}

	if (epsilon == 0)
		epsilon = 1e-12;

	do {
		for (l = 0; l < 30; l++) {
			i = n * STD_UNIF;
			j = n * STD_UNIF;
			avg_dis1 += dist(i, j, obj);
		}
		for (l = 0; l < 30; l++) {
			i = n * STD_UNIF;
			j = n * STD_UNIF;
			avg_dis2 += dist(i, j, obj);
		}
		n_iter += 30;
	} while (fabs(avg_dis1 - avg_dis2)/(avg_dis1 + avg_dis2)*2
		> epsilon && n_iter < max_iter);

	return (avg_dis1 + avg_dis2)/(2*n_iter);
} /* estimate_average_pairwise_distance */


/**
 * Find the index of the minimum element in an array.
 *
 * @param x array of doubles
 * @param length of array
 * @return index of minimum value
 */
SIZE_T
minindex(double *x, SIZE_T n)
{
	SIZE_T i, s1 = 0;
	double d1 = x[0];

	for (i = 1; i < n; i++)
		if (x[i] < d1) {
			d1 = x[i];
			s1 = i;
		}

	return s1;
} /* minindex */


/**
 * Propose a candidate and store a better K-means solution.
 *
 * This auxiliary function checks if the K-means solution in wss, iclass,
 * nclass is better than the one that yielded min_wss.  If so, update min_wss
 * and return TRUE.  Also, if the solution is better than global_min_wss, update
 * global_min_wss and store solution in bestwss, besticlass, and bestnclass.
 * The point of the double check is to work within an iteration of an iterative
 * algorithm, like HK05.
 *
 * If any of bestwss, besticlass, or bestnclass is NULL, do not copy.
 *
 * @param n number of observations
 * @param k number of clusters
 * @param global_min_wss current global minimum within-sum-of-squares (may be updated)
 * @param min_wss current minimum within-sum-of-squares (may be updated)
 * @param wss candidate within-sum-of-squares per cluster
 * @param iclass candidate assignment of observations to clusters
 * @param nclass candidate cluster sizes
 * @param bestwss current best wss
 * @param besticlass current best iclass
 * @param bestnclass current best nclass
 * @param return 1 if a better solution is found
 */
int
check_wss(SIZE_T n, SIZE_T k, double *global_min_wss, double *min_wss,
	double *wss, SIZE_T *iclass, SIZE_T *nclass, double *bestwss,
	 SIZE_T *besticlass, SIZE_T *bestnclass)
{
	SIZE_T i;
	double total_wss = wss[0];

	/* compute proposed within-sum-of-squares */
	for (i = 1; i < k; i++)
		total_wss += wss[i];

	/* this is a better solution */
	if (global_min_wss && *global_min_wss > total_wss) {
		*global_min_wss = total_wss;
		if (min_wss)
			*min_wss = total_wss;
		/* copy solution */
		if (besticlass)
			memcpy(besticlass, iclass, n * sizeof *iclass);
		if (bestnclass)
			memcpy(bestnclass, nclass, k * sizeof *nclass);
		if (bestwss)
			memcpy(bestwss, wss, k * sizeof *wss);
		return 1;
	} else if (min_wss && *min_wss > total_wss)
		*min_wss = total_wss;
	return 0;
} /* check_wss */


/**
 * Error function, prints message and exits.
 *
 * @param errnum error number
 * @param message error message
 * @return error number
 */
int
error(int errnum, int do_exit, const char *filename, const char *fxn_name,
	int line_no, const char *message, ...)
{
	va_list args;

	errnum
		? fprintf(stderr, "\n[ERROR]")
		: fprintf(stderr, "[DEBUG]");
	fprintf(stderr, " at %s:%s():%d: ", filename, fxn_name, line_no);
	if (message) {
		va_start(args, message);
		vfprintf(stderr, message, args);
		va_end(args);
		if (errnum < NUMBER_OF_ERRORS)
		        fprintf(stderr, " (%s)\n", error_string[errnum]);
		else if (errno)
			fprintf(stderr, " (%s)\n", strerror(errno));
	} else if(errnum < NUMBER_OF_ERRORS)
	        fprintf(stderr, " %s.\n", error_string[errnum]);
	else if(errno)
		fprintf(stderr, " %s.\n", strerror(errno));
	else
		putc('\n', stderr);
	fflush(stderr);
	if (do_exit)
		exit(errnum);
	return errnum;
} /* error */


/**
 * Reset within-sums-of-squares.
 */
void
reset_wss(double *w, SIZE_T k)
{
	SIZE_T i;
	for (i = 0; i < k; i++)
		w[i] = DBL_MAX;
} /* reset_wss */


/**
 * Return filename with path.
 * Note, this function allocates memory for the string, and the caller
 * is responsible for freeing the memory.
 *
 * @param path path to file
 * @param name name of file
 * @return string containing full filename with path.
 */
char *
make_full_filename(const char *path, const char *name)
{
	const char *fxn_name = "make_full_filename";
	char *full_filename = malloc(((path ? strlen(path) : 0)
		+ strlen(name) + 2) * sizeof *full_filename);
	if (!full_filename) {
		free(full_filename);
		error(MEMORY_ALLOCATION_ERROR, NO_EXIT, __FILE__, fxn_name,
			__LINE__, NULL);
		return NULL;
	}
	strcpy(full_filename, "");
	if (path) {
		strcpy(full_filename, path);
		strcat(full_filename, "/");
	}
	strcat(full_filename, name);
	return full_filename;
} /* make_full_filename */


/**
 * Check proposed seeds against a dataset for null clusters and remove null
 * cluster seeds.
 *
 * @param x dataset
 * @param seed proposed seeds, reordered to have non=null seeds first
 * @param n number of observations
 * @param p dimension of dataset
 * @param K number of seeds
 * @param dis distance matrix (upper triangle in vector) [optional]
 * @param sd_idx index of seeds in data [optional]
 * @param key (if 1, then free dis and sd_idx; if 2, then only check first seed)
 * @return number of remaining seeds
 */
SIZE_T
null_cluster_downgrade(double **x, double **seed, SIZE_T n, SIZE_T p, SIZE_T K,
	double *dis, SIZE_T *sd_idx, int key)
{
	double d, *dptr;
	SIZE_T i, k, s=0;
	double dmin;		/* minimum distance to seed */
	SIZE_T newK;		/* number of non-null clusters */
	SIZE_T *nc = NULL;	/* number of observations per cluster */
	int err = NO_ERROR;	/* error status */

	newK = K;

	/* we only need to know that the first cluster is non-null */
	if (key == 2)
		for (i = 0; i < n; i++) {
			dmin = INFINITY;
			for (k = 0; k < K; k++) {
				if (dis && sd_idx)
					d = dis[VINDEX(n, i, sd_idx[k])];
				else
					d = sqdist(x[i], seed[k], p);
				if (d < dmin) {
					dmin = d;
					s = k;
				}
			}
			if (!s)
				goto RETURN;
		}

	CMAKE_VECTOR(nc, K);
	if (!nc) {
		err = MEMORY_ALLOCATION_ERROR;
		goto RETURN;
	}

	/* count number in each cluster */
	for (i = 0; i < n; i++) {
		dmin = INFINITY;
		for (k = 0; k < K; k++) {
			if (dis && sd_idx)
				d = dis[VINDEX(n, i, sd_idx[k])];
			else
				d = sqdist(x[i], seed[k], p);
			if (d < dmin) {
				dmin = d;
				s = k;
			}
		}
		nc[s]++;
	}

	/* check for null clusters */
	for (k = 0; k < newK; k++) {
		if (!nc[k]) {
			do {
				newK--;
			} while (k < newK && !nc[newK]);
			if (newK == k)
				break;
			s = nc[newK];
			nc[newK] = nc[k];
			nc[k] = s;
			dptr = seed[newK];
			seed[newK] = seed[k];
			seed[k] = dptr;
		}
	}

RETURN:
	FREE_VECTOR(nc);
	if (key == 1) {
		if (dis)
			FREE_VECTOR(dis);
		if (sd_idx)
			FREE_VECTOR(sd_idx);
	}
	return err ? 0 : newK;
} /* null_cluster_downgrade */


/**
 * Verify there are no non-blank characters before next newline.
 * It is a reasonable way to check for the expected file format.
 *
 * @param finp open file for reading
 * @param filename name of file opened for reading
 * @param file name of coding file calling this function
 * @param fxn_name name of function calling this funciton
 * @param line_no line number calling this function
 * @return 1 if there is an error
 */
int
check_newline(FILE *finp, const char *filename, const char *file,
	 const char *fxn_name, int line_no)
{
	char c;
	do {
		if (!fscanf(finp, "%c", &c)) {
			error(FILE_FORMAT_ERROR, 0, file, fxn_name, line_no,
				"Failed to read data file '%s'", filename);
			return 1;
		}
		if (c != ' ' && c != '\n') {
			error(FILE_FORMAT_ERROR, 0, file, fxn_name, line_no,
				"Invalid format in data file '%s' (%c).  Are your dimensions correct?",
				filename, c);
			return 1;
		}
	} while (c != '\n');
	return 0;
} /* check_newline */


/**
 * Remove path from a filename including full path.
 *
 * This function is from the optlist library, available on the
 * <a href="http://michael.dipperstein.com/optlist/">web</a>.
 *
 * @param full_path name of file including full path
 * @return name of file without full path
 */
const char *
remove_path(const char *full_path)
{
	int i;
	const char *start, *tmp;		/* start of file name */
	const char delim[3] = {'\\', '/', ':'};	/* path deliminators */

	start = full_path;

	/* find the first character after all file path delimiters */
	for (i = 0; i < 3; i++) {
		tmp = strrchr(start, delim[i]);

		if (tmp != NULL)
			start = tmp + 1;
	}

	return start;
} /* remove_path */


/**
 * Copy a string, allocating space.  The caller is responsible for 
 * freeing the memory.
 *
 * @param str the string to copy
 * @return newly allocated string
 */
char *
string_copy(const char *str)
{
	char *str_cpy = malloc((strlen(str)+1) * sizeof *str_cpy);
	strcpy(str_cpy, str);
	return str_cpy;
} /* string_copy */

/**
 * Compute mean.
 *
 * @param x data matrix
 * @param mu mean
 * @param n number of rows
 * @param p number of columns
 */
void compute_global_mean(double *mu, double **x, SIZE_T n, SIZE_T p)
{
	SIZE_T i, j;

	for (j = 0; j < p; j++)
		mu[j] = 0;
	for (i = 0; i < n; i++)
		for (j = 0; j < p; j++)
			mu[j] += x[i][j];
	for (j = 0; j < p; j++)
		mu[j] /= n;
} /* compute_mean */

/**
 * Compute means.  Compute the means of a partition.
 *
 * @param means will hold the computed means (K x p)
 * @param x data matrix (n x p)
 * @param iclass class assignments (n x 1)
 * @param nclass space to compute size of each class (K x 1)
 * @param n size of data
 * @param K number of clusters
 * @param p dimension of data
 */
void
compute_means(double **mu, double **x, SIZE_T *iclass, SIZE_T *nclass,
	SIZE_T n, SIZE_T K, SIZE_T p)
{
	SIZE_T i, j;

	for (i = 0; i < K; i++) {
		nclass[i] = 0;
		for (j = 0; j < p; j++)
			mu[i][j] = 0;
	}
	for (i = 0; i < n; i++) {
		if (iclass[i] >= K)
			continue;
		nclass[iclass[i]]++;
		for (j = 0; j < p; j++)
			mu[iclass[i]][j] += x[i][j];
	}
	for (i = 0; i < K; i++)
		for (j = 0; j < p; j++)
			mu[i][j] /= nclass[i];
} /* compute_means */

/**
 * Unstandardize data.
 *
 * @param x data matrix
 * @param n number of rows
 * @param p number of columns
 * @param mu pre-computed mean vector
 * @param sd pre-computed standard deviation along each dimension
 * @return error status
 */
int
unstandardize_data(double **x, SIZE_T n, SIZE_T p, double *mu, double *sd)
{
	SIZE_T i, j;

	if (!mu && !sd)
		return NO_ERROR;
	
	for (i = 0; i < n; i++)
		for (j = 0; j < p; j++)
			x[i][j] = x[i][j] * (sd ? sd[j] : 1) + (mu ? mu[j] : 0);

	return NO_ERROR;
} /* unstandardize_data */

SIZE_T
subsample_size(SIZE_T n, SIZE_T k, SIZE_T max_n, double cluster_size_fraction, double detect_prob)
{
	int debug = 0;
	SIZE_T n_ss, i;

	if (debug)
		fprintf(stderr, "Subsample size: max_n = %zu\n", max_n);

	if (max_n > n)
		return n;

	i = (int) (cluster_size_fraction * n / k);
	n_ss = k;
	while (pow((1.0-(double)i/n), n_ss) > 1 - detect_prob) n_ss += k;

	if (debug)
		fprintf(stderr, "Subsample size: %zu -> %zu (%f)\n", n_ss, MAX(max_n, n_ss), detect_prob);

	n_ss = MAX(max_n, n_ss);

	return(MIN(n_ss, n));
} /* subsample_size */

/**
 * Compute (normalized) mutual information.
 *
 * @param iclass_assigned inferred class assignment in {0,...,k} (n x 1)
 * @param iclass_true true class assignment in {0,...,k} (n x 1)
 * @param n dimension of first two arguments
 * @param k_assigned number of assigned classes
 * @param k_true number of true classes
 * @param mi_variant what type of mutual information
 * @param normalization what type of normalization
 * @return (normalized) mutual information
 */
double
mutual_information(SIZE_T *iclass_assigned, SIZE_T *iclass_true, SIZE_T n,
	SIZE_T k_assigned, SIZE_T k_true, int mi_variant, int normalization)
{
	SIZE_T i, j;
	double ht = 0, ha = 0, hab = 0, mi = 0;
	SIZE_T *pt = NULL, *pa = NULL;
	SIZE_T **pta = NULL;

	CMAKE_VECTOR(pt, k_true);
	CMAKE_VECTOR(pa, k_assigned);
	CMAKE_MATRIX(pta, k_true, k_assigned);

	if (!pt || !pa || !pta) {
		error(MEMORY_ALLOCATION_ERROR, NO_EXIT, __FILE__, __func__,
			__LINE__, NULL);
		goto MI_RETURN;
	}

	for (i = 0; i < n; i++) {
		pt[iclass_true[i]]++;
		pa[iclass_assigned[i]]++;
		pta[iclass_true[i]][iclass_assigned[i]]++;
	}

	if (mi_variant) {
		for (j = 0; j < k_true; j++)
			ht += pt[j] * (log(n) - log(pt[j])) / n;

		for (j = 0; j < k_assigned; j++)
			ha += pa[j] * (log(n) - log(pa[j])) / n;
	}

	for (i = 0; i < k_true; i++)
		for (j = 0; j < k_assigned; j++) {
			if (pta[i][j])
				mi += pta[i][j] * (log(n) + log(pta[i][j]) - log(pt[i]) - log(pa[j])) / n;
			if (pta[i][j] && normalization == JOINT_ENTROPY_SCALING)
				hab += pta[i][j] * (log(n) - log(pta[i][j])) / n;
		}

MI_RETURN:
	FREE_VECTOR(pt);
	FREE_VECTOR(pa);
	FREE_MATRIX(pta);

	if (mi_variant == MUTUAL_INFORMATION)
		return (mi);
	else if (mi_variant == VARIATION_OF_INFORMATION)
		return (ht + ha - 2*mi);
	else if (mi_variant == NORMALIZED_MUTUAL_INFORMATION
		&& normalization == MIN_SCALING)
		return (mi / MIN(ht, ha));
	else if (mi_variant == NORMALIZED_MUTUAL_INFORMATION
		&& normalization == GEOMETRIC_MEAN_SCALING)
		return (mi / sqrt(ht*ha));
	else if (mi_variant == NORMALIZED_MUTUAL_INFORMATION
		&& normalization == MEAN_SCALING)
		return (2 * mi / (ht + ha));
	else if (mi_variant == NORMALIZED_MUTUAL_INFORMATION
		&& normalization == MAX_SCALING)
		return (mi / MAX(ht, ha));
	else if (mi_variant == NORMALIZED_MUTUAL_INFORMATION
		&& normalization == JOINT_ENTROPY_SCALING)
		return (mi / hab);
	else if (mi_variant == ADJUSTED_MUTUAL_INFORMATION)
		error(INTERNAL_ERROR, NO_EXIT, __FILE__, __func__, __LINE__, 
		"Adjusted mutual information not implemented.");
	else if (mi_variant == STANDARDIZED_MUTUAL_INFORMATION)
		error(INTERNAL_ERROR, NO_EXIT, __FILE__, __func__, __LINE__, 
		"Standarized mutual information not implemented.");

	return -1;
} /* mutual_information */

/**
 * Compute biological homogeneity index (bhi) [Datta & Datta (2006)].
 * Notice, this index is NAN if any cluster has 0 or 1 members.
 *
 * @param iclass inferred class assignments in {0, ..., K-1} (n x 1)
 * @param iclass_true true class assignments in {0, ..., K-1} (n x 1)
 * @param n dimension of first two arguments
 * @param k_inferred number of classes
 * @return bhi
 */
double
bhi(SIZE_T *iclass_inferred, SIZE_T *iclass_true, SIZE_T n, SIZE_T k_inferred)
{
	SIZE_T k, i, j, ncnt;
	SIZE_T nm1 = n - 1;
	SIZE_T nmatch;
	double bhi = 0;
//fprintf(stderr, "%s: n=%zu, k=%zu\n", __func__, n, k_inferred);
	if (!iclass_true || !iclass_inferred)
		return -1;

	for (k = 0; k < k_inferred; k++) {
		nmatch = 0;
		ncnt = (iclass_inferred[n-1] == k);
		for (i = 0; i < nm1; i++) {
			if (iclass_inferred[i] == k)
				ncnt++;
			else
				continue;
			for (j = i + 1; j < n; j++)
				if (iclass_inferred[i] == iclass_inferred[j]
					&& iclass_true[i] == iclass_true[j])
					nmatch++;
		}
//fprintf(stderr, "%s: %zu / %zu\n", __func__, nmatch, ncnt);
		if (ncnt > 1)
			bhi += 2.0 * nmatch / ncnt / (ncnt-1);
	}
	return(bhi / k_inferred);
} /* bhi */

double
adj_rand(SIZE_T *iclass_inferred, SIZE_T *iclass_true, SIZE_T n,
	SIZE_T k_inferred, SIZE_T k_true, int rand_type)
{
	SIZE_T i, k, j;
	SIZE_T *ninf = NULL, *ntru = NULL, **nij = NULL;
	SIZE_T ninf_sq = 0, ntru_sq = 0, ninf_sq_x_ntru_sq = 0;
	double tmpa, tmpb;
	double sumsq = 0, sumprs = 0, sumnrpr = 0, sumncpr = 0;
	double rtn;

	CMAKE_VECTOR(ninf, k_inferred);
	CMAKE_VECTOR(ntru, k_true);
	CMAKE_MATRIX(nij, k_inferred, k_true);

	if (!ninf || !ntru || !nij) {
		error(MEMORY_ALLOCATION_ERROR, NO_EXIT, __FILE__, __func__, __LINE__,
			"Could not allocate memory for counts");
		goto RETURN_ADJ_RAND;
	}

	for (i = 0; i < n; i++) {
		ninf[iclass_inferred[i]]++;
		ntru[iclass_true[i]]++;
		nij[iclass_inferred[i]][iclass_true[i]]++;
	}

	for (k = 0; k < k_inferred; k++) {
		tmpa = ninf[k] * ninf[k];
		ninf_sq += tmpa;
		for (j = 0; j < k_true; j++) {
			tmpb = ntru[j] * ntru[j];
			if (!k)
				ntru_sq += tmpb;
			ninf_sq_x_ntru_sq += tmpa * tmpb;
		}
	}


	if (rand_type == E_INDEX) {
		rtn = ninf_sq_x_ntru_sq / (n * (n-1) + n * n / (n-1)) - (ninf_sq + ntru_sq) / (n-1);
		rtn /= n * (n-1) / 2.0;
		return (rtn);
	}

	for (k = 0; k < k_inferred; k++) {
		sumnrpr += ninf[k] * (ninf[k] - 1) / 2.0;
		for (j = 0; j < k_true; j++) {
			sumsq += nij[k][j] * nij[k][j];
			sumprs += nij[k][j] * (nij[k][j] - 1) / 2.0;
			if (!k)
				sumncpr += ntru[j] * (ntru[j] - 1) / 2.0;
		}
	}

	if (rand_type == RAND_INDEX) {
		rtn = 1.0 - (2.0 * sumsq - ninf_sq - ntru_sq) / (n * (n-1));
		return(rtn);
	}

	if (rand_type == ADJUSTED_RAND_INDEX) {
		tmpa = 2.0 * sumnrpr * sumncpr / (n * (n-1));
		rtn = (sumprs - tmpa) / ((sumnrpr + sumncpr)/2.0 - tmpa);
		return(rtn);
	}

RETURN_ADJ_RAND:
	FREE_VECTOR(ninf);
	FREE_VECTOR(ntru);
	FREE_MATRIX(nij);

	return NAN;
} /* adj_rand */
