python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_means_1May2025_v0.tif 1 9
0.21508427386185452
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_means_1May2025_v0.tif 1 3
0.19832963533493667
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_cluster_Ind_1May2025_v0.png 1 3
0.007716157330591502
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_cluster_Ind_1May2025_v0.tif 1 3
0.010837179171829862
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_means_1May2025_v1.tif 1 3
0.06309739507983632
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_means_1May2025_v2.tif 1 3
0.0022452283619122655
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_median_1May2025_v1.tif 1 3
0.003971177306348723
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_mode_1May2025_v1.tif 1 3
0.0005743005926433967
python3 ./Visual-Information-Fidelity---Python3/test.py snedecormural.tif snedecorMural_output_means_7May2525_v0.tif 1 3
0.06309739507983632
Thu 26 Jun 2025 11:01:10 AM CDT
VIF Output of Quantized Images obtained using Nelder-Mead GSL optimizer
python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural_v1.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_NM_GSL.png 1 5
0.4460447766665736

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural_v1.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_GSL.png 1 5
0.6401786461543827

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural_v1.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 5
0.6456626887785507

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 5
0.6456626887785507

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 5
0.6456626887785507

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 10
0.6746575013201023

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 11
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 19, in <module>
    vif_score = vifvec(imref, imdist, sigmasq, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 36, in vifvec
    ssarr, larr, cuarr = refparams_vecgsm(org, subbands, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 165, in refparams_vecgsm
    ss = inv(cu) @ temp
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 608, in inv
    ainv = _umath_linalg.inv(a, signature=signature)
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 104, in _raise_linalgerror_singular
    raise LinAlgError("Singular matrix")
numpy.linalg.LinAlgError: Singular matrix
1

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 15
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 19, in <module>
    vif_score = vifvec(imref, imdist, sigmasq, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 36, in vifvec
    ssarr, larr, cuarr = refparams_vecgsm(org, subbands, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 165, in refparams_vecgsm
    ss = inv(cu) @ temp
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 608, in inv
    ainv = _umath_linalg.inv(a, signature=signature)
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 104, in _raise_linalgerror_singular
    raise LinAlgError("Singular matrix")
numpy.linalg.LinAlgError: Singular matrix
1

date
Thu 26 Jun 2025 02:51:03 PM CDT

echo VIF Output of Quantized Images obtained using Nelder-Mead RR new optimizer
VIF Output of Quantized Images obtained using Nelder-Mead RR new optimizer

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_NM_RR_new.png 1 5
0.3517109849743685

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_NM_RR_new.png 1 5
0.3517109849743685

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_RR_new.png 1 5
0.12241639488178008

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_RR_new.png 1 5
0.3580669412991698

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_RR_new.png 1 5
0.3580669412991698

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_RR_new.png 1 10
0.39225070224470143

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_RR_new.png 1 11
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 19, in <module>
    vif_score = vifvec(imref, imdist, sigmasq, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 36, in vifvec
    ssarr, larr, cuarr = refparams_vecgsm(org, subbands, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 165, in refparams_vecgsm
    ss = inv(cu) @ temp
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 608, in inv
    ainv = _umath_linalg.inv(a, signature=signature)
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 104, in _raise_linalgerror_singular
    raise LinAlgError("Singular matrix")
numpy.linalg.LinAlgError: Singular matrix
1

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_RR_new.png 1 15
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 19, in <module>
    vif_score = vifvec(imref, imdist, sigmasq, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 36, in vifvec
    ssarr, larr, cuarr = refparams_vecgsm(org, subbands, M)
  File "/home/user123/STAT6800_F24_Codes/Project/Visual-Information-Fidelity---Python3/vifvec.py", line 165, in refparams_vecgsm
    ss = inv(cu) @ temp
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 608, in inv
    ainv = _umath_linalg.inv(a, signature=signature)
  File "/home/user123/.local/lib/python3.9/site-packages/numpy/linalg/_linalg.py", line 104, in _raise_linalgerror_singular
    raise LinAlgError("Singular matrix")
numpy.linalg.LinAlgError: Singular matrix
1

echo VIF Output based on Quantized Image on K-means Cluster Indicators
VIF Output based on Quantized Image on K-means Cluster Indicators

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_cluster_indicator_color_quantized_image.png 1 5
0.6325121280196329

date
Fri 27 Jun 2025 08:06:47 PM CDT

echo VIF Output of Quantized Images obtained using Nelder-Mead optimizer's C-version of R-optim function
./append_file.sh: eval: line 53: unexpected EOF while looking for matching `''
./append_file.sh: eval: line 54: syntax error: unexpected end of file
2

echo VIF Output of Quantized Images obtained using Nelder-Mead optimizer\'s C-version of R-optim function
VIF Output of Quantized Images obtained using Nelder-Mead optimizer's C-version of R-optim function

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_R_optim.png 1 5
0.6486126878425292

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_R_optim.png 1 5
0.6443987219595049

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_NM_R_optim.png 1 5
0.6394577126556534

date
Fri 27 Jun 2025 08:46:19 PM CDT

echo VIF Output of Quantized Images obtained using Nelder-Mead GSL optimizer
VIF Output of Quantized Images obtained using Nelder-Mead GSL optimizer

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_NM_GSL.png 1 5
0.43569559221017684

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_GSL.png 1 5
0.4398043474570441

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_GSL.png 1 5
0.4442957580507975

date
Fri 27 Jun 2025 10:13:56 PM CDT

echo VIF Output of Quantized Images obtained using Nelder-Mead RR new optimizer
VIF Output of Quantized Images obtained using Nelder-Mead RR new optimizer

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_NM_RR_new.png 1 5
0.3517109849743685

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_NM_RR_new.png 1 5
0.3580669412991698

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_NM_RR_new.png 1 5
0.12241639488178008

date
Sun 29 Jun 2025 09:35:18 PM CDT

echo VIF Output of Quantized Images obtained with modified constraints using original Nelder-Mead optimizer\'s C-version of R-optim function
VIF Output of Quantized Images obtained with modified constraints using original Nelder-Mead optimizer's C-version of R-optim function

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image_mod_constr_NM_R_optim_org.png 1 5
0.6031694113403756

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image_mod_constr_NM_R_optim_org.png 1 5
0.6227609935891683

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image_mod_constr_NM_R_optim_org.png 1 5
0.6568415755600309

date
Tue 01 Jul 2025 10:45:20 PM CDT

echo VIF Results based on K-means MLE using NM C-version of R-optim
VIF Results based on K-means MLE using NM C-version of R-optim

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image.png 1 5
0.6066815179461637

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image.png 1 5
0.6291566780031843

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image.png 1 5
0.6164373176126774

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_cluster_indicator_color_quantized_image.png 1 5
0.6325121280196329

date
Tue 08 Jul 2025 08:58:45 PM CDT

echo VIF results of new_download_256x256 image based on K-means MLE using NM C-version-R-optim optimizer
VIF results of new_download_256x256 image based on K-means MLE using NM C-version-R-optim optimizer

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_cluster_indicator_color_quantized_image.png 1 5
0.5635065659189669

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_Kmeans_Means_color_quantized_image.png 1 5
0.5196533820208333

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_Kmeans_Median_color_quantized_image.png 1 5
0.5351251740954711

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_Kmeans_Mode_color_quantized_image.png 1 5
0.3828315890122745

date
Fri 11 Jul 2025 08:56:47 PM CDT

echo VIF of Quantized Images from EM algorithm using C-version of R-optim optimizer having both NM and Iteration tolerances = 1e-3
VIF of Quantized Images from EM algorithm using C-version of R-optim optimizer having both NM and Iteration tolerances = 1e-3

NOTE: fail=0 for most components and iterations; Relatively faster computation, but, still took 62 minutes to complete 38 iterations within 1e-3 tolerance limit.
./append_file.sh: line 53: NOTE:: command not found
./append_file.sh: line 53: Relatively: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_EM_Mode_color_quantized_image_both_1e-3.png 1 5
0.3082542579720849

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_EM_Median_color_quantized_image_both_1e-3.png 1 5
0.3035971664423421

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_EM_Means_color_quantized_image_both_1e-3.png 1 5
0.2955062979039066

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_EM_Means_cluster_indicator_quantized_image_both_1e-3.png 1 5
0.30813966568610096

date
Fri 11 Jul 2025 09:21:16 PM CDT

echo VIF of Quantized Images of SnedecorMural Image from EM algorithm using C-version of R-optim optimizer having both NM and Iteration tolerances = 1e-3
VIF of Quantized Images of SnedecorMural Image from EM algorithm using C-version of R-optim optimizer having both NM and Iteration tolerances = 1e-3

echo NOTE: fail=0 for most components and iterations; Relatively faster computation, but, took around 29/30 minutes to complete 21 iterations within 1e-3 tolerance limit.
NOTE: fail=0 for most components and iterations
./append_file.sh: line 53: Relatively: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Mode_color_quantized_image_both_1e-3.png 1 5
0.22381004355912382

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Median_color_quantized_image_both_1e-3.png 1 5
0.2226080367083442

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image_both_1e-3.png 1 5
0.2214620984552247

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_cluster_indicator_quantized_image_both_1e-3.png 1 5
0.23304272265878576

date
Fri 11 Jul 2025 09:29:35 PM CDT

echo VIF of Quantized Images of SnedecorMural Image from EM algorithm using C-version of R-optim optimizer having NM tolerance = 1e-10 and Iteration tolerance = 1e-3
VIF of Quantized Images of SnedecorMural Image from EM algorithm using C-version of R-optim optimizer having NM tolerance = 1e-10 and Iteration tolerance = 1e-3

echo note\: fail = 0 for most components and iterations\; Initially slow, but subsequently relatively faster computation\; But still, took around 6.09 hours to complete around 62 iterations within 1e-3 iteration tolerance limit.
note: fail = 0 for most components and iterations; Initially slow, but subsequently relatively faster computation; But still, took around 6.09 hours to complete around 62 iterations within 1e-3 iteration tolerance limit.

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image_NM_1e-10_tol_1e-3.png 1 5
0.23537193312735635

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_cluster_indicator_quantized_image_NM_1e-10_tol_1e-3.png 1 5
0.23274189013902216

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Median_color_quantized_image_NM_1e-10_tol_1e-3.png 1 5
0.24112527283708254

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Mode_color_quantized_image_NM_1e-10_tol_1e-3.png 1 5
0.250425383815337

date
Thu 21 Aug 2025 03:45:15 PM CDT

echo Latest execution of Kmeans Clustering algorithm on SnedecorMural Image Data using abstol=infinity of NM C-version of R-optim
Latest execution of Kmeans Clustering algorithm on SnedecorMural Image Data using abstol=infinity of NM C-version of R-optim

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image.png
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 8, in <module>
    sigmasq = float(sys.argv[3])
IndexError: list index out of range
1

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image.png
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 8, in <module>
    sigmasq = float(sys.argv[3])
IndexError: list index out of range
1

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image.png
Traceback (most recent call last):
  File "/home/user123/STAT6800_F24_Codes/Project/./Visual-Information-Fidelity---Python3/test.py", line 8, in <module>
    sigmasq = float(sys.argv[3])
IndexError: list index out of range
1

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Means_color_quantized_image.png 1 5
0.6012448692797446

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Median_color_quantized_image.png 1 5
0.629176065725133

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_Kmeans_Mode_color_quantized_image.png 1 5
0.6164599895758137

date
Fri 22 Aug 2025 12:53:33 PM CDT

echo VIF values of EM Results on SnedecorMural Image with NM C-optim optimizer with both tol=1e-4
VIF values of EM Results on SnedecorMural Image with NM C-optim optimizer with both tol=1e-4

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.16053752599766222

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Median_color_quantized_image.png 1 5
0.1608312664203889

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Mode_color_quantized_image.png 1 5
0.16293553584150902

date
Sat 23 Aug 2025 10:23:54 AM CDT

echo VIF values on quantized SnedecorMural Image based on EM algorithm results using Maximum Absolute relative convergence of parameters as stopping condition with rel tole=1e-4;Max Iteration Reached without Convergence.
VIF values on quantized SnedecorMural Image based on EM algorithm results using Maximum Absolute relative convergence of parameters as stopping condition with rel tole=1e-4
append_file.sh: line 53: Max: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.1577264175356289

date
Mon 25 Aug 2025 11:41:49 PM CDT

echo VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=joint-log-lhood
VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=joint-log-lhood

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.20299701249436422

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Median_color_quantized_image.png 1 5
0.2079228441678835

date
Tue 26 Aug 2025 07:07:27 AM CDT

VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, support-for-VLA-arrays
append_file.sh: line 53: VIF: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.16053752599766222

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Median_color_quantized_image.png 1 5
0.1608312664203889

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Mode_color_quantized_image.png 1 5
0.16293553584150902

date
Thu 28 Aug 2025 12:29:04 PM CDT

echo VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof\. Maitra\'s MLE code, 7 Iterations, Relative Convergence of obs-lhood is negative at convergence
VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof. Maitra's MLE code, 7 Iterations, Relative Convergence of obs-lhood is negative at convergence

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.25825487789904594

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Median_color_quantized_image.png 1 5
0.26093186610260044

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Mode_color_quantized_image.png 1 5
0.2605254235054694

date
Fri 29 Aug 2025 03:31:18 PM CDT

echo VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof. Maitra's MLE code, 7 Iterations, Relative Convergence of obs-lhood is negative at convergence, Kmeans-MLE-constr-1-6, EM-constr-1-6
./append_file.sh: eval: line 53: unexpected EOF while looking for matching `''
./append_file.sh: eval: line 54: syntax error: unexpected end of file
2

echo python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.16616097236794483

date
Sat 30 Aug 2025 07:21:29 PM CDT

echo VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol=1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof. Maitra's MLE code, 35 Iterations, Relative Convergence of obs-lhood is positive=0.000092 at convergence, Kmeans-MLE-constr-a1-5,b1-6, EM-constr-1-6, pmat-func-modified-with-check-on-rowSum
./append_file.sh: eval: line 53: unexpected EOF while looking for matching `''
./append_file.sh: eval: line 54: syntax error: unexpected end of file
2

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.19796493429444667

date
Mon 01 Sep 2025 05:55:13 AM CDT

VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol optim=1e-4, iter tol = 1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, log-pi-g excluded from component data llhood, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof.Maitra's MLE code, 20 Iterations, Absolute Relative Convergence of obs-lhood is Used; In the final iteration, obs-llhood reduced from previous iteration; and, fluctuation in obs-llhood happened in previous iterations, as well; Component Density function = log(density), followed by exp(log(density)); 1e-162 criteria used in component density function; Kmeans-MLE-constr-ab<1e-5;fabs(rho)>0.99; EM-constr-ab<1e-5;fabs(rho)>0.99, pmat-func-modified-with-check-on-rowSum


python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_EM_Median_color_quantized_image.png 1 5
0.18743978046848256

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.jpg ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.18358460506525356


date
Mon 01 Sep 2025 10:12:06 AM CDT

VIF of Quantized image SnedecorMural with NM C-version of R-optim, rel tol optim=1e-4, iter tol = 1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, log-pi-g excluded from component data llhood, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof.Maitra's MLE code, 36 Iterations, Absolute Relative Convergence of obs-lhood is Used; In the final iteration, obs-llhood increased from previous iteration; Component Density function = log(density), followed by exp(log(density)); 1e-162 criteria used in component density function; Kmeans-MLE-constr-ab<1-6;fabs(rho)>0.99; EM-constr-ab<1e-5;fabs(rho)>0.99, pmat-func-modified-with-check-on-rowSum


python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.25301725787514884

date
Tue 02 Sep 2025 01:26:45 PM CDT

VIF of Quantized image SnedecorMural from EM with NM C-version of R-optim, rel tol optim=1e-4, iter tol = 1e-4, transposed data 3-by-n, m-step-2=complete-data-lhood-component-wise, log-pi-g excluded from component data llhood, support-for-VLA-arrays, Estep Mstep obslhood modfied by Prof.Maitra's MLE code, 69 Iterations, Absolute Relative Convergence of obs-lhood is Used; In the final iteration, obs-llhood increased from previous iteration; Component Density function = log(density), followed by exp(log(density)); 1e-162 criteria used in component density function; Kmeans-MLE-constr-a:1-5,b:1-6;fabs(rho)>0.95; EM-constr-min(a,b)<1e-5;fabs(rho)>0.99, pmat-func-modified-with-check-on-rowSum




python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_EM_Means_color_quantized_image.png 1 5
0.21276158958986624

date
Sun 07 Sep 2025 09:38:19 PM CDT

VIF of Quantized Image of SnedecorMural Image based on K-means MLE, using the code in MLE_new_v1.c, NM-r-optim rel tol=1e-20; and Kmeans MLE constraints: alpha [1-5], beta [1-6], rho[-0.95,0.95].

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_Kmeans_Mode_color_quantized_image.png 1 5
0.6164599895758137

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.629176065725133

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_Kmeans_Means_color_quantized_image.png 1 5
0.6012448692797446

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_cluster_means.out_cluster_indicator_color_quantized_image.png 1 5
0.6325350298468314

date
Sun 07 Sep 2025 10:36:13 PM CDT

VIF of Quantized Image of SnedecorMural Image based on K-means MLE, using the code in findKswamyGaussCopula3DNMM_v1.c, NM-r-optim rel tol=1e-20; and Kmeans MLE constraints: min(alpha,beta)<1e-5 rho[-0.99,0.99].

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_Kmeans_Mode_color_quantized_image.png 1 5
0.23497935715000562

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.22386928294459194

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_Kmeans_Means_color_quantized_image.png 1 5
0.2213169806226087

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./data_RGB_snedecorMural_K_16_cluster_indicator_color_quantized_image.png 1 5
0.6325350298468314

date
Mon 08 Sep 2025 12:07:57 PM CDT

VIF of Quantized Image of Baboon Image based on K-means MLE, using the code in MLE_new_v1.c, NM-r-optim rel tol=1e-20; and Kmeans MLE constraints: alpha [1-5], beta [1-6], rho[-0.95,0.95].

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Means_color_quantized_image.png 1 5
0.5581681130720068

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.5656824331500452

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Mode_color_quantized_image.png 1 5
0.5240289668928376

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_cluster_indicator_color_quantized_image.png 1 5
0.5893696805191793

date
Mon 08 Sep 2025 04:40:32 PM CDT

VIF of Quantized Image of Baboon Image based on K-means MLE, using the code in findKswamyGaussCopula3DNMM_v1.c, NM-r-optim rel tol=1e-20; and Kmeans MLE constraints: min(alpha,beta)<1e-5 rho[-0.99,0.99].

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Means_color_quantized_image.png 1 5
0.3307783959057132

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.335254360166571

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Mode_color_quantized_image.png 1 5
0.3432241271364476

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_cluster_indicator_color_quantized_image.png 1 5
0.5893696805191793

date
Sun 28 Dec 2025 09:40:18 PM CST

k-means MLE result based on Maitra code
./append_file.sh: line 53: k-means: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./codes/baboon.png ./codes/baboon_result_k_16.png 1 5
0.5898301508863129

date
Mon 29 Dec 2025 02:12:49 PM CST

kmeans mle results based on self-written code.
./append_file.sh: line 53: kmeans: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.5841242441402412

date
Tue 30 Dec 2025 09:53:55 PM CST

VIF values based on K-means MLE using Maitra code
./append_file.sh: line 53: VIF: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./codes/baboon.png ./codes/baboon_result_k_4.png 1 5
0.34006809749562705

python3 ./Visual-Information-Fidelity---Python3/test.py ./codes/baboon.png ./codes/baboon_result_k_8.png 1 5
0.4889782521364638

VIF values based on K-means MLE using self code
./append_file.sh: line 53: VIF: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_4_Kmeans_Median_color_quantized_image.png 1 5
0.34051532411341773

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_8_Kmeans_Median_color_quantized_image.png 1 5
0.4849987853109198

date
Tue 30 Dec 2025 10:15:24 PM CST

 VIF values based on K-means MLE using Maitra code
./append_file.sh: line 53: VIF: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./codes/new_download_256x256.png ./codes/new_download_256x256_result_k_4.png 1 5
0.43355624616831573

python3 ./Visual-Information-Fidelity---Python3/test.py ./codes/new_download_256x256.png ./codes/new_download_256x256_result_k_8.png 1 5
0.43981340191788165

vif values based on k-means mle using self code
./append_file.sh: line 53: vif: command not found
127

vif values based on k-means mle using self code
./append_file.sh: line 53: vif: command not found
127

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_4_Kmeans_Median_color_quantized_image.png 1 5
0.4306007749418984

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_8_Kmeans_Median_color_quantized_image.png 1 5
0.4421368657859314

date
Wed 31 Dec 2025 06:48:04 PM CST

echo vif values of baboon image based on EM results initiated by k-means mle using self code
vif values of baboon image based on EM results initiated by k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_4_EM_Median_color_quantized_image.png 1 5
0.23374964354972114

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_8_EM_Median_color_quantized_image.png 1 5
0.17747803345564175

date
Wed 31 Dec 2025 08:17:11 PM CST

echo vif values of new-download-256by256 image based on EM results initiated by k-means mle using self code
vif values of new-download-256by256 image based on EM results initiated by k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_4_EM_Median_color_quantized_image.png 1 5
0.24632450693195285

date
Wed 31 Dec 2025 11:02:24 PM CST

echo vif values of new-download-256by256 image based on updated k-means mle using self code
vif values of new-download-256by256 image based on updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_8_Kmeans_Median_color_quantized_image.png 1 5
0.4423897545626988

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_4_Kmeans_Median_color_quantized_image.png 1 5
0.4306007749418984

date
Wed 31 Dec 2025 11:39:27 PM CST

echo vif values of new-download-256by256 image based on EM results initiated by updated k-means mle using self code
vif values of new-download-256by256 image based on EM results initiated by updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_8_EM_Median_color_quantized_image.png 1 5
0.12962700942278124

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_4_EM_Median_color_quantized_image.png 1 5
0.24632450693195285

date
Thu 01 Jan 2026 12:34:13 AM CST

echo vif values of baboon image using updated k-means mle using self code
vif values of baboon image using updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.5841242441402412

date
Thu 01 Jan 2026 05:45:22 AM CST

echo vif values of baboon image from EM algorithm initated using updated k-means mle using self code
vif values of baboon image from EM algorithm initated using updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_16_EM_Median_color_quantized_image.png 1 5
0.22772303359816298

date
Thu 01 Jan 2026 06:42:25 AM CST

echo vif values of snedecormural image using updated k-means mle using self code
vif values of snedecormural image using updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_4_Kmeans_Median_color_quantized_image.png 1 5
0.4244425418910455

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_8_Kmeans_Median_color_quantized_image.png 1 5
0.5430270328863472

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.6418545553094241

date
Thu 01 Jan 2026 02:43:12 PM CST

echo vif values of snedecormural image from EM algorithm initated using updated k-means mle using self code
vif values of snedecormural image from EM algorithm initated using updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_4_EM_Median_color_quantized_image.png 1 5
0.29989607883265584

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_8_EM_Median_color_quantized_image.png 1 5
0.2750513775232623

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_16_EM_Median_color_quantized_image.png 1 5
0.29273657348857673

date
Thu 01 Jan 2026 07:46:29 PM CST

echo vif values of new-download-256by256 image based on EM results initiated by updated k-means mle using self code
vif values of new-download-256by256 image based on EM results initiated by updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_16_EM_Median_color_quantized_image.png 1 5
0.170547670719261

date
Thu 01 Jan 2026 07:55:18 PM CST

echo vif values of new-download-256by256 image based on updated k-means mle using self code
vif values of new-download-256by256 image based on updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_16_Kmeans_Median_color_quantized_image.png 1 5
0.5606765978032531

date
Thu 01 Jan 2026 11:02:34 PM CST

echo vif values of baboon image from updated k-means mle using self code
vif values of baboon image from updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_4_Kmeans_Median_color_quantized_image.png 1 5
0.34051532411341773

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_8_Kmeans_Median_color_quantized_image.png 1 5
0.4849987853109198

date
Thu 01 Jan 2026 11:05:48 PM CST

echo vif values of baboon image from EM algorithm initiated using updated k-means mle using self code
vif values of baboon image from EM algorithm initiated using updated k-means mle using self code

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_4_EM_Median_color_quantized_image.png 1 5
0.23374964354972114

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_8_EM_Median_color_quantized_image.png 1 5
0.17747803345564175

date
Tue Mar 10 11:35:19 PM CDT 2026

echo VIF of quantized images for K\=32 done on NOVA during 9-10 March 2026.
VIF of quantized images for K=32 done on NOVA during 9-10 March 2026.

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_32_Kmeans_Median_color_quantized_image.png 1 5
0.6941765782690188

python3 ./Visual-Information-Fidelity---Python3/test.py ./baboon.png ./baboon_png_image_normalized_K_32_EM_Median_color_quantized_image.png 1 5
0.2500864698911509

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_32_Kmeans_Median_color_quantized_image.png 1 5
0.7374948833490405

python3 ./Visual-Information-Fidelity---Python3/test.py ./snedecormural.png ./snedecormural_png_image_normalized_K_32_EM_Median_color_quantized_image.png 1 5
0.07285681973111176

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_32_Kmeans_Median_color_quantized_image.png 1 5
0.5725475511320924

python3 ./Visual-Information-Fidelity---Python3/test.py ./new_download_256x256.png ./new_download_256x256_png_image_normalized_K_32_EM_Median_color_quantized_image.png 1 5
0.11186019404769129


