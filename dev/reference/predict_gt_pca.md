# Predict scores of a PCA

Predict the PCA scores for a
[`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
either for the original data or projecting new data.

## Usage

``` r
# S3 method for class 'gt_pca'
predict(
  object,
  new_data = NULL,
  project_method = c("least_squares", "simple", "plink", "OADP", "none"),
  lsq_pcs = NULL,
  block_size = NULL,
  n_cores = tidypopgen_cores(),
  as_matrix = TRUE,
  ...
)
```

## Arguments

- object:

  the
  [`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  object

- new_data:

  a gen_tibble (of diploid or pseudohaploid individuals) if scores are
  requested for a new dataset

- project_method:

  the projection method: `"least_squares"` (the default, as done by
  smartpca), `"simple"`, `"plink"` (as PLINK 1.9), `"OADP"` (Online
  Augmentation, Decomposition, and Procrustes projection) or `"none"`;
  see Details.

- lsq_pcs:

  a vector of the indices of the principal components to use for the
  least squares fitting (and to return). Only relevant if
  `project_method = "least_squares"`. It defaults to all the components
  of the PCA.

- block_size:

  number of loci read simultaneously (larger values will speed up
  computation, but require more memory); by default, blocks of about 128
  MB.

- n_cores:

  the number of cores used to read and project the genotypes, and the
  most threads of the BLAS during the call (the OADP projection runs on
  one core). `0` uses all the available cores (see
  [`tidypopgen_cores()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/tidypopgen_cores.md)).

- as_matrix:

  logical, whether to return the result as a matrix (default) or a
  tibble.

- ...:

  no used

## Value

a matrix of predictions (in line with predict using a prcomp object) or
a tibble, with samples as rows and components as columns. The number of
components depends on how many were estimated in the
[`gt_pca`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
object.

## Details

New individuals are projected on the loadings of the PCA, with their
genotypes centred and scaled as those of the PCA. As for
[`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md),
they must be diploid or pseudohaploid (see
[`gt_pseudohaploid()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pseudohaploid.md)):
the scaling is that of diploid genotypes, so other ploidies give an
error. The methods differ in how they deal with missing genotypes:

- `"least_squares"` (the default): for each individual, the least
  squares fit of its standardised genotypes on the loadings of the loci
  genotyped in that individual (as `lsqproject` in smartpca).
  Individuals with many missing genotypes are not shrunk towards the
  centre of the PCA. With complete genotypes, it gives the same scores
  as `"simple"`. Individuals with too few genotyped loci to fit the
  components get `NA`, with a warning. As with `"simple"` and `"OADP"`,
  imputed genotypes are used only if the `gen_tibble` is set to use them
  (see
  [`gt_set_imputed()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_set_imputed.md)).

- `"simple"`: the product of the standardised genotypes, with missing
  genotypes set to 0 (the mean), by the loadings. An individual with a
  proportion f of missing genotypes is shrunk towards 0 by a factor of
  about 1 - f (e.g. to a fifth of its distance with 80% missing
  genotypes), so it should only be used with complete or imputed data.

- `"plink"`: the simple projection divided by the proportion of loci
  genotyped in each individual, which is how PLINK 1.9 projects the
  individuals outside the clusters of `--pca-cluster-names` (or
  `--pca-clusters`). It removes most of the shrinkage of `"simple"`.
  PLINK standardises the genotypes with the allele frequencies of all
  the individuals in its run, reference and projected, whereas
  [`predict()`](https://rdrr.io/r/stats/predict.html) uses those of the
  PCA (see
  [`gt_pca()`](https://evolecolgroup.github.io/tidypopgen/dev/reference/gt_pca.md)
  to choose them): the scores are the same as PLINK's when the PCA uses
  the same frequencies, and PLINK's `.eigenvec` values are these scores
  divided by the singular values (`object$d`). Individuals with no
  genotyped locus get `NA`.

- `"OADP"`: the Online Augmentation, Decomposition, and Procrustes
  projection (Zhang et al. 2020), which corrects the shrinkage of
  projections with many more loci than individuals; missing genotypes
  are set to 0, as for `"simple"`, with the same shrinkage.

- `"none"`: the product of the genotypes by the loadings with
  [`bigstatsr::big_prodMat()`](https://privefl.github.io/bigstatsr/reference/big_prodMat.html);
  it needs complete or imputed genotypes (and uses imputed genotypes
  automatically).

In a simulation of individuals with 20-80% missing genotypes projected
on complete reference individuals, `"least_squares"` had no shrinkage
and the smallest error, `"simple"` and `"OADP"` shrank individuals by
their proportion of missing genotypes, and imputing the genotypes (by
their mode) before a simple projection only halved the shrinkage.
`"plink"` was close to `"least_squares"` with the frequencies of the
reference individuals, and had a larger error with those of all the
individuals, as PLINK does.

## References

Zhang et al (2020). Fast and robust ancestry prediction using principal
component analysis. Bioinformatics 36(11): 3439–3446.

Patterson N., Price A.L. and Reich D. (2006) Population structure and
eigenanalysis. PLoS Genetics 2: e190.

Privé F., Luu K., Blum M.G.B., McGrath J.J. and Vilhjálmsson B.J. (2020)
Efficient toolkit implementing best practices for principal component
analysis of population genetic data. Bioinformatics 36: 4449-4457 (for
the implementation of OADP in bigsnpr, which `"OADP"` uses).

## Examples

``` r
# Create a gen_tibble of lobster genotypes
bed_file <-
  system.file("extdata", "lobster", "lobster.bed", package = "tidypopgen")
lobsters <- gen_tibble(bed_file,
  backingfile = tempfile("lobsters"),
  quiet = TRUE
)

# Remove monomorphic loci and impute
lobsters <- lobsters %>% select_loci_if(loci_maf(genotypes) > 0)
lobsters <- gt_impute_simple(lobsters, method = "mode")

# Subset into two datasets: one original and one to predict
original_lobsters <- lobsters[c(1:150), ]
new_lobsters <- lobsters[c(151:176), ]

# Create PCA object
pca <- gt_pca(original_lobsters)

# Predict
predict(pca, new_data = new_lobsters, project_method = "simple")
#>             .PC1       .PC2        .PC3        .PC4        .PC5       .PC6
#> Vig11 -0.5815697  1.3949174  1.15434582  0.09829654 -1.60849378 -1.1701379
#> Vig12  0.1723288  1.2386836  1.03031408  0.86421992  0.36101162  1.2534479
#> Vig13 -0.5305156 -0.4753477  0.48568320  0.35233632  1.31975999  0.3879979
#> Vig14  1.8997121  1.9947815  1.58033667  2.72899056  0.26995468  0.7155079
#> Vig15 -2.0538504  1.0129185 -0.03689648  1.10890114  0.03151173  0.6505421
#> Vig16  1.6452366 -0.3333224 -0.56698320  0.23181400 -0.58367843  0.4842597
#> Vig17  1.1154137  3.0050789 -0.20465638 -1.76315114  0.07383864 -2.1224382
#> Vig18 -0.3718556  5.7945144 -0.28626294 -0.20721396 -0.73503087  0.6252993
#> Vig19  1.2502753  2.2675431  0.90715070  1.21633640 -0.53357856  0.4291910
#> Vig20  1.3487250  2.2262393  0.49576604  1.92065837  1.52600856 -1.0803314
#> Vig21 -1.0229436  3.6102880  0.03214604 -0.97971366 -0.77651217  0.6699093
#> Vig22 -2.3916980  5.0274513  1.00177157  1.48872944 -0.88282923 -0.6546084
#> Vig23  1.7154883  1.9063942 -0.36408211  0.62872417  1.30159955 -0.6387368
#> Vig24 -0.9718270  0.2874249 -0.04585205  0.58741732  0.07290026 -1.3399256
#> Vig25  2.2672837 -0.8276803  0.48583396  1.11712209  1.06223498  0.2043248
#> Vig26  1.0209807  3.6529499  2.04967021 -0.79870007  0.86026649  0.1329393
#> Vig27 -1.5318968  0.2961336  1.16432209  0.11698365 -0.77837006  0.2598791
#> Vig28  0.4042053  1.0652599  1.26822857  1.16196124  0.30055938 -1.3249304
#> Vig29  1.6554123  0.6875990  2.20225176  1.75100666  0.33668785 -0.4681176
#> Vig30 -0.2457561  0.9247500  0.19932350  0.77862938  0.05179596  0.4670966
#> Vig31  0.2447041  5.9496796  0.65146286  0.74192546 -1.71591175 -1.2503766
#> Vig32  1.0941561  1.9901909  0.77156252  0.75655469 -0.06876870  1.5885239
#> Vig33  0.6132366  3.2210044  0.73338056 -0.22853957 -0.90297678  0.5900024
#> Vig34  0.7720338  6.2308363 -0.65156061 -0.26441940  0.74700409 -1.3962427
#> Vig35  2.1396671 -1.0907191 -0.69189457 -0.90074226  0.03205287  1.4183095
#> Vig36 -0.9453429  4.3779272  1.40996809  2.64642635 -0.00930630 -0.2158901
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  2.6823419  0.2414752 -0.768042071 -0.5720100
#> Vig12 -0.5239342  0.4928165 -1.969819423  0.7271263
#> Vig13 -1.7353034  1.0115540  0.264819439  1.0588100
#> Vig14 -0.9591966  0.1760595 -2.785948671 -0.7617250
#> Vig15  2.4476736  0.4528875 -0.667923841  0.8764398
#> Vig16  0.8239380  1.2857314  1.659962391  0.6551637
#> Vig17  1.8938627  1.7484703 -0.123169557 -0.7576646
#> Vig18  1.1487575 -0.9593055 -2.016477344 -0.1599779
#> Vig19 -0.6657489 -0.1694778 -1.381856822  1.3342079
#> Vig20  1.3954413  0.4953304 -1.371469670  1.9643173
#> Vig21  1.9412218  0.5552014 -1.222881863  2.1125752
#> Vig22  1.0087281 -1.3954267 -1.310099044  0.4271159
#> Vig23  1.4507155  2.6342843 -1.516560668 -0.6192481
#> Vig24 -0.4611761  2.2850262 -0.043471736  0.3862880
#> Vig25 -0.2720805  0.8359454  0.831893721  0.3335536
#> Vig26 -0.8997225  0.2158474 -0.006012332 -0.6230222
#> Vig27  2.1516074  1.4931673 -1.340320392  0.1153586
#> Vig28  1.3413179  0.3581109 -1.487274384 -0.5984281
#> Vig29  0.5833636 -1.1377562  0.335103607  0.4492312
#> Vig30  0.1468727 -0.7570597 -0.117021741  0.4421604
#> Vig31  0.6909042  0.2634830 -0.315337529  0.8582580
#> Vig32 -0.6207506  0.3861519 -0.831541161 -0.3676399
#> Vig33 -0.4844636  1.0014936 -1.618236260  1.1343365
#> Vig34  0.5141001  0.9536331 -0.328293936 -0.1050004
#> Vig35  0.2599272  0.3931723 -0.198269546  0.3228134
#> Vig36  1.8324940  0.7387201 -1.967453220  0.9392406

# Predict as PLINK 1.9
predict(pca, new_data = new_lobsters, project_method = "plink")
#>             .PC1       .PC2        .PC3        .PC4        .PC5       .PC6
#> Vig11 -0.5815697  1.3949174  1.15434582  0.09829654 -1.60849378 -1.1701379
#> Vig12  0.2062723  1.4826667  1.23325473  1.03444506  0.43211997  1.5003391
#> Vig13 -0.5305156 -0.4753477  0.48568320  0.35233632  1.31975999  0.3879979
#> Vig14  1.8997121  1.9947815  1.58033667  2.72899056  0.26995468  0.7155079
#> Vig15 -2.0538504  1.0129185 -0.03689648  1.10890114  0.03151173  0.6505421
#> Vig16  1.6452366 -0.3333224 -0.56698320  0.23181400 -0.58367843  0.4842597
#> Vig17  1.1297139  3.0436056 -0.20728018 -1.78575564  0.07478529 -2.1496490
#> Vig18 -0.3718556  5.7945144 -0.28626294 -0.20721396 -0.73503087  0.6252993
#> Vig19  1.2502753  2.2675431  0.90715070  1.21633640 -0.53357856  0.4291910
#> Vig20  1.3487250  2.2262393  0.49576604  1.92065837  1.52600856 -1.0803314
#> Vig21 -1.0229436  3.6102880  0.03214604 -0.97971366 -0.77651217  0.6699093
#> Vig22 -2.3916980  5.0274513  1.00177157  1.48872944 -0.88282923 -0.6546084
#> Vig23  1.7154883  1.9063942 -0.36408211  0.62872417  1.30159955 -0.6387368
#> Vig24 -0.9718270  0.2874249 -0.04585205  0.58741732  0.07290026 -1.3399256
#> Vig25  2.2672837 -0.8276803  0.48583396  1.11712209  1.06223498  0.2043248
#> Vig26  1.0209807  3.6529499  2.04967021 -0.79870007  0.86026649  0.1329393
#> Vig27 -1.5318968  0.2961336  1.16432209  0.11698365 -0.77837006  0.2598791
#> Vig28  0.4093874  1.0789171  1.28448792  1.17685818  0.30441270 -1.3419167
#> Vig29  1.6554123  0.6875990  2.20225176  1.75100666  0.33668785 -0.4681176
#> Vig30 -0.2489068  0.9366057  0.20187893  0.78861180  0.05246001  0.4730850
#> Vig31  0.2447041  5.9496796  0.65146286  0.74192546 -1.71591175 -1.2503766
#> Vig32  1.0941561  1.9901909  0.77156252  0.75655469 -0.06876870  1.5885239
#> Vig33  0.6132366  3.2210044  0.73338056 -0.22853957 -0.90297678  0.5900024
#> Vig34  0.7819317  6.3107189 -0.65991396 -0.26780939  0.75658106 -1.4141432
#> Vig35  2.1670988 -1.1047027 -0.70076502 -0.91229024  0.03246380  1.4364930
#> Vig36 -0.9453429  4.3779272  1.40996809  2.64642635 -0.00930630 -0.2158901
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  2.6823419  0.2414752 -0.768042071 -0.5720100
#> Vig12 -0.6271333  0.5898864 -2.357814158  0.8703482
#> Vig13 -1.7353034  1.0115540  0.264819439  1.0588100
#> Vig14 -0.9591966  0.1760595 -2.785948671 -0.7617250
#> Vig15  2.4476736  0.4528875 -0.667923841  0.8764398
#> Vig16  0.8239380  1.2857314  1.659962391  0.6551637
#> Vig17  1.9181430  1.7708866 -0.124748654 -0.7673783
#> Vig18  1.1487575 -0.9593055 -2.016477344 -0.1599779
#> Vig19 -0.6657489 -0.1694778 -1.381856822  1.3342079
#> Vig20  1.3954413  0.4953304 -1.371469670  1.9643173
#> Vig21  1.9412218  0.5552014 -1.222881863  2.1125752
#> Vig22  1.0087281 -1.3954267 -1.310099044  0.4271159
#> Vig23  1.4507155  2.6342843 -1.516560668 -0.6192481
#> Vig24 -0.4611761  2.2850262 -0.043471736  0.3862880
#> Vig25 -0.2720805  0.8359454  0.831893721  0.3335536
#> Vig26 -0.8997225  0.2158474 -0.006012332 -0.6230222
#> Vig27  2.1516074  1.4931673 -1.340320392  0.1153586
#> Vig28  1.3585143  0.3627020 -1.506342004 -0.6061002
#> Vig29  0.5833636 -1.1377562  0.335103607  0.4492312
#> Vig30  0.1487556 -0.7667656 -0.118522020  0.4478291
#> Vig31  0.6909042  0.2634830 -0.315337529  0.8582580
#> Vig32 -0.6207506  0.3861519 -0.831541161 -0.3676399
#> Vig33 -0.4844636  1.0014936 -1.618236260  1.1343365
#> Vig34  0.5206912  0.9658592 -0.332502833 -0.1063465
#> Vig35  0.2632596  0.3982130 -0.200811463  0.3269521
#> Vig36  1.8324940  0.7387201 -1.967453220  0.9392406

# Predict with OADP
predict(pca, new_data = new_lobsters, project_method = "OADP")
#>             .PC1       .PC2        .PC3       .PC4        .PC5       .PC6
#> Vig11 -0.6125780  1.5415359  1.39063961  0.1211488 -2.02806867 -1.4838062
#> Vig12  0.1791564  1.3339998  1.18047115  1.0062034  0.42706296  1.4886771
#> Vig13 -0.5627049 -0.5324798  0.60044235  0.4471539  1.71943177  0.5088379
#> Vig14  1.9643093  2.1262549  1.77684597  3.1110318  0.31198301  0.8297255
#> Vig15 -2.1666666  1.1226269 -0.04468142  1.3746790  0.03998784  0.8303758
#> Vig16  1.7312493 -0.3675566 -0.67964986  0.2840462 -0.73100770  0.6098247
#> Vig17  1.1811175  3.3566276 -0.25191943 -2.2272709  0.09572657 -2.7695790
#> Vig18 -0.3923091  6.4257707 -0.34738537 -0.2575368 -0.93560171  0.8007061
#> Vig19  1.3043101  2.4585637  1.05279467  1.4368448 -0.64148327  0.5182544
#> Vig20  1.4037484  2.4032884  0.57094370  2.2495073  1.81742894 -1.2920255
#> Vig21 -1.0721121  3.9511130  0.03801104 -1.1822693 -0.95623044  0.8291477
#> Vig22 -2.4764704  5.3734762  1.13205610  1.7067820 -1.02667959 -0.7639838
#> Vig23  1.7935188  2.0761581 -0.42639644  0.7504914  1.58338774 -0.7807074
#> Vig24 -1.0276466  0.3200281 -0.05601685  0.7354860  0.09354378 -1.7299750
#> Vig25  2.3599304 -0.8933777  0.55886259  1.3064261  1.26270810  0.2438788
#> Vig26  1.0737425  4.0242379  2.45308553 -0.9769594  1.07535921  0.1670837
#> Vig27 -1.5876845  0.3170269  1.31920102  0.1345038 -0.90802639  0.3042669
#> Vig28  0.4240745  1.1679046  1.50366763  1.4062570  0.37125998 -1.6449822
#> Vig29  1.7398035  0.7564358  2.62831615  2.1349742  0.41936057 -0.5861810
#> Vig30 -0.2567721  1.0054790  0.23244006  0.9246764  0.06263204  0.5673686
#> Vig31  0.2513033  6.2588418  0.71451979  0.8224951 -1.92242263 -1.4045390
#> Vig32  1.1337779  2.1296437  0.87322205  0.8687134 -0.08010089  1.8568957
#> Vig33  0.6400849  3.4962279  0.85305885 -0.2706726 -1.08876513  0.7145841
#> Vig34  0.8183325  6.9742790 -0.80515873 -0.3354772  0.97308435 -1.8309065
#> Vig35  2.2519762 -1.2031214 -0.82962817 -1.1039808  0.04015182  1.7864118
#> Vig36 -0.9878746  4.7644549  1.64998860  3.1565085 -0.01131245 -0.2636764
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  3.4253524  0.3094582 -0.999708978 -0.7585273
#> Vig12 -0.6253015  0.5896093 -2.382185284  0.8906544
#> Vig13 -2.2943064  1.3429020  0.357958021  1.4624408
#> Vig14 -1.1169815  0.2054532 -3.281187083 -0.9070053
#> Vig15  3.1469233  0.5843904 -0.875754155  1.1713253
#> Vig16  1.0445987  1.6356156  2.143432528  0.8611895
#> Vig17  2.4912459  2.3093374 -0.165607950 -1.0407405
#> Vig18  1.4818932 -1.2421133 -2.653991304 -0.2147151
#> Vig19 -0.8082506 -0.2063139 -1.702352572  1.6671057
#> Vig20  1.6774745  0.5969835 -1.671763333  2.4269197
#> Vig21  2.4176930  0.6936532 -1.549068408  2.7205074
#> Vig22  1.1824270 -1.6393140 -1.553956079  0.5124393
#> Vig23  1.7835246  3.2481371 -1.894189173 -0.7854033
#> Vig24 -0.5999569  2.9840500 -0.057733232  0.5234433
#> Vig25 -0.3263825  1.0053166  1.011557651  0.4109518
#> Vig26 -1.1384013  0.2740302 -0.007746847 -0.8170751
#> Vig27  2.5303279  1.7599229 -1.595312012  0.1389106
#> Vig28  1.6758403  0.4488441 -1.890216935 -0.7732851
#> Vig29  0.7353058 -1.4388492  0.429986238  0.5865097
#> Vig30  0.1793937 -0.9272751 -0.145096788  0.5562793
#> Vig31  0.7785901  0.2974038 -0.358460355  0.9838287
#> Vig32 -0.7288057  0.4543695 -0.987915055 -0.4417993
#> Vig33 -0.5899961  1.2230354 -2.000345340  1.4225933
#> Vig34  0.6796748  1.2659757 -0.443797756 -0.1450624
#> Vig35  0.3295965  0.5002486 -0.256047390  0.4243538
#> Vig36  2.2512039  0.9101833 -2.455578727  1.1904266

# Predict with least squares (the default), on the first three components
predict(pca, new_data = new_lobsters, lsq_pcs = c(1, 2, 3))
#>             .PC1       .PC2       .PC3
#> Vig11 -0.8068603  1.5187426  1.5172517
#> Vig12  0.2399696  1.6465067  1.2870772
#> Vig13 -0.8546896 -0.6057552  0.6851860
#> Vig14  2.5219350  2.5106663  1.6104661
#> Vig15 -2.6227127  0.8981281  0.3131182
#> Vig16  2.2635747 -0.1767071 -0.9798147
#> Vig17  2.1314704  3.6072842 -0.5126955
#> Vig18  0.2699635  6.5496944 -0.2713239
#> Vig19  1.8012944  2.7388764  0.8996131
#> Vig20  1.9994679  2.7030320  0.3788962
#> Vig21 -0.9295653  3.9831358  0.2256618
#> Vig22 -2.7575174  5.4290389  1.6531966
#> Vig23  2.6006305  2.3822558 -0.7379449
#> Vig24 -1.2598914  0.2064806  0.1129175
#> Vig25  2.8542255 -0.6596238  0.1999138
#> Vig26  1.4678063  4.2904826  2.3413523
#> Vig27 -2.2196243  0.1499502  1.6912719
#> Vig28  0.4540132  1.2655003  1.4863562
#> Vig29  1.9243118  0.9938037  2.4107307
#> Vig30 -0.2478255  1.0244851  0.2863843
#> Vig31  0.9537990  6.8052328  0.7701209
#> Vig32  1.5809541  2.4034149  0.7599810
#> Vig33  1.0952681  3.7448100  0.7996541
#> Vig34  1.9152712  7.2415819 -0.9032940
#> Vig35  2.8559873 -0.9914379 -1.2233154
#> Vig36 -0.9688407  4.8701497  1.9007090

# Return a tibble
predict(pca, new_data = new_lobsters, as_matrix = FALSE)
#> # A tibble: 26 × 11
#>    id      .PC1   .PC2    .PC3   .PC4    .PC5   .PC6   .PC7     .PC8   .PC9
#>    <chr>  <dbl>  <dbl>   <dbl>  <dbl>   <dbl>  <dbl>  <dbl>    <dbl>  <dbl>
#>  1 Vig11 -0.998  1.48   1.37    0.207 -1.72   -1.20   3.14   0.296   -0.743
#>  2 Vig12  0.122  1.28   1.51    0.825  0.441   1.72  -0.734  0.320   -2.43 
#>  3 Vig13 -0.850 -0.682  0.694   0.216  1.32    0.389 -2.07   1.09     0.165
#>  4 Vig14  2.26   2.10   1.30    2.91   0.412   0.760 -0.844  0.00620 -2.70 
#>  5 Vig15 -2.85   0.764  0.260   1.39   0.0748  0.885  2.99   0.641   -0.823
#>  6 Vig16  2.23  -0.186 -1.12    0.430 -0.663   0.384  0.858  1.41     1.84 
#>  7 Vig17  2.07   3.85  -0.430  -2.06   0.461  -2.42   2.24   1.56     0.325
#>  8 Vig18  0.201  6.56  -0.0645 -0.604 -0.234   0.559  1.59  -1.47    -1.68 
#>  9 Vig19  1.65   2.53   0.869   1.00  -0.492   0.303 -0.867 -0.414   -1.24 
#> 10 Vig20  1.96   2.73   0.410   1.82   2.11   -1.15   1.69   0.183   -1.04 
#> # ℹ 16 more rows
#> # ℹ 1 more variable: .PC10 <dbl>

# Adjust block.size
predict(pca, new_data = new_lobsters, block_size = 10)
#>             .PC1        .PC2        .PC3       .PC4        .PC5        .PC6
#> Vig11 -0.9980022  1.48330090  1.36503058  0.2071117 -1.71707527 -1.19659342
#> Vig12  0.1221419  1.28343762  1.50859035  0.8247118  0.44136323  1.71923543
#> Vig13 -0.8497402 -0.68218153  0.69378406  0.2162331  1.32351547  0.38884392
#> Vig14  2.2606804  2.10378571  1.29944376  2.9115486  0.41238002  0.76045233
#> Vig15 -2.8468346  0.76365694  0.25985706  1.3939284  0.07478407  0.88506629
#> Vig16  2.2334251 -0.18631329 -1.11971250  0.4303132 -0.66270271  0.38388952
#> Vig17  2.0749801  3.85416816 -0.43000687 -2.0575545  0.46133003 -2.41629876
#> Vig18  0.2006762  6.55719762 -0.06450403 -0.6039073 -0.23351899  0.55909617
#> Vig19  1.6487163  2.52894007  0.86941917  1.0012930 -0.49180778  0.30267692
#> Vig20  1.9553480  2.73348111  0.41032194  1.8152686  2.10701537 -1.15221989
#> Vig21 -1.1423864  3.94382340  0.51105339 -1.4502461 -0.54716889  0.66692920
#> Vig22 -2.8164042  5.39841314  1.63016828  1.3189509 -0.72799269 -0.77891380
#> Vig23  2.3916640  2.27105538 -0.95646621  0.8603786  1.65494069 -0.69719887
#> Vig24 -1.4793129 -0.01089315 -0.26750331  0.8932636 -0.46372757 -1.60277751
#> Vig25  2.9394542 -0.62623021  0.11621192  1.1863927  1.36551156  0.20855284
#> Vig26  1.7061344  4.54008400  2.61426054 -1.6220346  1.73028750  0.05161415
#> Vig27 -2.6030140 -0.11124509  1.54181583  0.3043636 -0.99922619  0.45787478
#> Vig28  0.3401078  1.21643016  1.33098461  1.2878335  0.51152272 -1.36455060
#> Vig29  2.1111876  1.16094887  2.45998285  1.5274434  0.90724708 -0.43479328
#> Vig30 -0.2284569  1.01450067  0.35686890  0.7572993  0.23500551  0.52073331
#> Vig31  0.8765981  6.78867452  0.62850412  0.4473202 -1.67858285 -1.75200885
#> Vig32  1.4754853  2.21967686  0.71141671  0.6574784  0.17139727  1.65263199
#> Vig33  0.8353693  3.50031701  0.81401006 -0.6063373 -0.94404152  0.41818276
#> Vig34  2.0559768  7.47256696 -0.82533392 -0.7539742  1.47302038 -1.76583243
#> Vig35  2.8012026 -0.98712481 -1.04472888 -1.0156018  0.22326396  1.58650356
#> Vig36 -1.2624327  4.62248022  1.67130888  2.7616573  0.22351118 -0.23204987
#>             .PC7        .PC8        .PC9      .PC10
#> Vig11  3.1372862  0.29560072 -0.74251910 -0.8356109
#> Vig12 -0.7340717  0.32012900 -2.42814711  1.1261646
#> Vig13 -2.0668778  1.08774470  0.16483698  1.3451489
#> Vig14 -0.8441853  0.00620276 -2.70153614 -0.9591249
#> Vig15  2.9900262  0.64071535 -0.82287879  0.5829103
#> Vig16  0.8575463  1.41382849  1.84079398  0.5072091
#> Vig17  2.2350529  1.55865369  0.32518846 -0.9196576
#> Vig18  1.5922690 -1.46931267 -1.67901104 -0.3047337
#> Vig19 -0.8666991 -0.41384887 -1.23751990  1.4904637
#> Vig20  1.6876449  0.18311575 -1.03970001  1.8395538
#> Vig21  2.1486132  0.33988618 -1.12150135  2.2268645
#> Vig22  1.3573110 -1.66959807 -1.16493430  0.3623623
#> Vig23  1.9118928  2.70558374 -1.24980813 -1.0469839
#> Vig24 -0.7214330  2.82049395 -0.15883623  0.4228700
#> Vig25 -0.2331802  0.71510440  1.04378790  0.2448538
#> Vig26 -0.7305248 -0.52946379  0.45988775 -0.4316420
#> Vig27  2.5175072  1.80071721 -1.61155875 -0.0566251
#> Vig28  1.6743756  0.27415869 -1.41225074 -0.8417857
#> Vig29  0.8530702 -1.67571482  0.64656460  0.4014109
#> Vig30  0.2584413 -0.93512545 -0.08335997  0.4168417
#> Vig31  0.7388639 -0.01225716  0.17012225  0.8720488
#> Vig32 -0.5071078  0.16443122 -0.69916293 -0.4328291
#> Vig33 -0.7062432  0.85447763 -1.50394454  1.3623458
#> Vig34  0.7738525  0.51977181  0.34578504 -0.1651292
#> Vig35  0.2240939  0.29411478 -0.15657943  0.3315145
#> Vig36  2.3680398  0.65189057 -1.82248547  0.6576915
```
