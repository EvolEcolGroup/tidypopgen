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
#>             .PC1       .PC2        .PC3        .PC4         .PC5       .PC6
#> Vig11 -0.5815697  1.3949174  1.15434588  0.09829654 -1.608493929 -1.1701379
#> Vig12  0.1723288  1.2386836  1.03031407  0.86421990  0.361011816  1.2534480
#> Vig13 -0.5305156 -0.4753477  0.48568316  0.35233635  1.319760095  0.3879978
#> Vig14  1.8997121  1.9947816  1.58033664  2.72899057  0.269954702  0.7155081
#> Vig15 -2.0538504  1.0129184 -0.03689646  1.10890120  0.031511784  0.6505418
#> Vig16  1.6452366 -0.3333224 -0.56698318  0.23181396 -0.583678314  0.4842595
#> Vig17  1.1154137  3.0050790 -0.20465633 -1.76315110  0.073838612 -2.1224385
#> Vig18 -0.3718556  5.7945144 -0.28626292 -0.20721404 -0.735030757  0.6252995
#> Vig19  1.2502753  2.2675431  0.90715067  1.21633636 -0.533578534  0.4291913
#> Vig20  1.3487250  2.2262393  0.49576601  1.92065848  1.526008334 -1.0803317
#> Vig21 -1.0229436  3.6102880  0.03214611 -0.97971369 -0.776511917  0.6699092
#> Vig22 -2.3916980  5.0274513  1.00177157  1.48872941 -0.882829475 -0.6546082
#> Vig23  1.7154883  1.9063942 -0.36408209  0.62872419  1.301599685 -0.6387372
#> Vig24 -0.9718270  0.2874249 -0.04585206  0.58741737  0.072900151 -1.3399257
#> Vig25  2.2672837 -0.8276803  0.48583393  1.11712218  1.062235017  0.2043246
#> Vig26  1.0209807  3.6529499  2.04967022 -0.79870005  0.860266705  0.1329392
#> Vig27 -1.5318968  0.2961336  1.16432212  0.11698365 -0.778369912  0.2598790
#> Vig28  0.4042053  1.0652599  1.26822857  1.16196132  0.300559125 -1.3249305
#> Vig29  1.6554123  0.6875990  2.20225172  1.75100672  0.336687661 -0.4681176
#> Vig30 -0.2457561  0.9247500  0.19932348  0.77862942  0.051795915  0.4670967
#> Vig31  0.2447041  5.9496796  0.65146284  0.74192537 -1.715911930 -1.2503763
#> Vig32  1.0941561  1.9901909  0.77156251  0.75655465 -0.068768439  1.5885240
#> Vig33  0.6132366  3.2210044  0.73338058 -0.22853966 -0.902976552  0.5900026
#> Vig34  0.7720338  6.2308364 -0.65156060 -0.26441940  0.747004028 -1.3962429
#> Vig35  2.1396671 -1.0907191 -0.69189453 -0.90074229  0.032053188  1.4183094
#> Vig36 -0.9453429  4.3779272  1.40996807  2.64642643 -0.009306407 -0.2158902
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  2.6823418  0.2414747 -0.768042154 -0.5720103
#> Vig12 -0.5239340  0.4928166 -1.969819400  0.7271263
#> Vig13 -1.7353031  1.0115542  0.264819481  1.0588101
#> Vig14 -0.9591966  0.1760597 -2.785948589 -0.7617251
#> Vig15  2.4476738  0.4528872 -0.667923806  0.8764397
#> Vig16  0.8239383  1.2857314  1.659962398  0.6551636
#> Vig17  1.8938628  1.7484698 -0.123169644 -0.7576648
#> Vig18  1.1487575 -0.9593057 -2.016477279 -0.1599778
#> Vig19 -0.6657489 -0.1694777 -1.381856800  1.3342080
#> Vig20  1.3954412  0.4953300 -1.371469707  1.9643172
#> Vig21  1.9412220  0.5552013 -1.222881868  2.1125749
#> Vig22  1.0087277 -1.3954269 -1.310099093  0.4271160
#> Vig23  1.4507159  2.6342839 -1.516560593 -0.6192482
#> Vig24 -0.4611758  2.2850262 -0.043471800  0.3862879
#> Vig25 -0.2720804  0.8359454  0.831893772  0.3335537
#> Vig26 -0.8997225  0.2158474 -0.006012288 -0.6230221
#> Vig27  2.1516076  1.4931669 -1.340320378  0.1153586
#> Vig28  1.3413178  0.3581105 -1.487274434 -0.5984282
#> Vig29  0.5833633 -1.1377563  0.335103657  0.4492311
#> Vig30  0.1468726 -0.7570597 -0.117021754  0.4421604
#> Vig31  0.6909041  0.2634829 -0.315337542  0.8582579
#> Vig32 -0.6207504  0.3861521 -0.831541121 -0.3676401
#> Vig33 -0.4844633  1.0014938 -1.618236239  1.1343366
#> Vig34  0.5141002  0.9536328 -0.328293923 -0.1050002
#> Vig35  0.2599274  0.3931724 -0.198269485  0.3228133
#> Vig36  1.8324940  0.7387198 -1.967453302  0.9392406

# Predict as PLINK 1.9
predict(pca, new_data = new_lobsters, project_method = "plink")
#>             .PC1       .PC2        .PC3        .PC4         .PC5       .PC6
#> Vig11 -0.5815697  1.3949174  1.15434588  0.09829654 -1.608493929 -1.1701379
#> Vig12  0.2062723  1.4826667  1.23325472  1.03444503  0.432120204  1.5003392
#> Vig13 -0.5305156 -0.4753477  0.48568316  0.35233635  1.319760095  0.3879978
#> Vig14  1.8997121  1.9947816  1.58033664  2.72899057  0.269954702  0.7155081
#> Vig15 -2.0538504  1.0129184 -0.03689646  1.10890120  0.031511784  0.6505418
#> Vig16  1.6452366 -0.3333224 -0.56698318  0.23181396 -0.583678314  0.4842595
#> Vig17  1.1297139  3.0436056 -0.20728013 -1.78575560  0.074785261 -2.1496493
#> Vig18 -0.3718556  5.7945144 -0.28626292 -0.20721404 -0.735030757  0.6252995
#> Vig19  1.2502753  2.2675431  0.90715067  1.21633636 -0.533578534  0.4291913
#> Vig20  1.3487250  2.2262393  0.49576601  1.92065848  1.526008334 -1.0803317
#> Vig21 -1.0229436  3.6102880  0.03214611 -0.97971369 -0.776511917  0.6699092
#> Vig22 -2.3916980  5.0274513  1.00177157  1.48872941 -0.882829475 -0.6546082
#> Vig23  1.7154883  1.9063942 -0.36408209  0.62872419  1.301599685 -0.6387372
#> Vig24 -0.9718270  0.2874249 -0.04585206  0.58741737  0.072900151 -1.3399257
#> Vig25  2.2672837 -0.8276803  0.48583393  1.11712218  1.062235017  0.2043246
#> Vig26  1.0209807  3.6529499  2.04967022 -0.79870005  0.860266705  0.1329392
#> Vig27 -1.5318968  0.2961336  1.16432212  0.11698365 -0.778369912  0.2598790
#> Vig28  0.4093874  1.0789171  1.28448791  1.17685826  0.304412447 -1.3419168
#> Vig29  1.6554123  0.6875990  2.20225172  1.75100672  0.336687661 -0.4681176
#> Vig30 -0.2489068  0.9366057  0.20187891  0.78861185  0.052459965  0.4730851
#> Vig31  0.2447041  5.9496796  0.65146284  0.74192537 -1.715911930 -1.2503763
#> Vig32  1.0941561  1.9901909  0.77156251  0.75655465 -0.068768439  1.5885240
#> Vig33  0.6132366  3.2210044  0.73338058 -0.22853966 -0.902976552  0.5900026
#> Vig34  0.7819317  6.3107189 -0.65991394 -0.26780940  0.756581003 -1.4141434
#> Vig35  2.1670988 -1.1047027 -0.70076497 -0.91229027  0.032464126  1.4364929
#> Vig36 -0.9453429  4.3779272  1.40996807  2.64642643 -0.009306407 -0.2158902
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  2.6823418  0.2414747 -0.768042154 -0.5720103
#> Vig12 -0.6271331  0.5898865 -2.357814131  0.8703481
#> Vig13 -1.7353031  1.0115542  0.264819481  1.0588101
#> Vig14 -0.9591966  0.1760597 -2.785948589 -0.7617251
#> Vig15  2.4476738  0.4528872 -0.667923806  0.8764397
#> Vig16  0.8239383  1.2857314  1.659962398  0.6551636
#> Vig17  1.9181431  1.7708861 -0.124748742 -0.7673784
#> Vig18  1.1487575 -0.9593057 -2.016477279 -0.1599778
#> Vig19 -0.6657489 -0.1694777 -1.381856800  1.3342080
#> Vig20  1.3954412  0.4953300 -1.371469707  1.9643172
#> Vig21  1.9412220  0.5552013 -1.222881868  2.1125749
#> Vig22  1.0087277 -1.3954269 -1.310099093  0.4271160
#> Vig23  1.4507159  2.6342839 -1.516560593 -0.6192482
#> Vig24 -0.4611758  2.2850262 -0.043471800  0.3862879
#> Vig25 -0.2720804  0.8359454  0.831893772  0.3335537
#> Vig26 -0.8997225  0.2158474 -0.006012288 -0.6230221
#> Vig27  2.1516076  1.4931669 -1.340320378  0.1153586
#> Vig28  1.3585142  0.3627017 -1.506342055 -0.6061003
#> Vig29  0.5833633 -1.1377563  0.335103657  0.4492311
#> Vig30  0.1487556 -0.7667656 -0.118522033  0.4478291
#> Vig31  0.6909041  0.2634829 -0.315337542  0.8582579
#> Vig32 -0.6207504  0.3861521 -0.831541121 -0.3676401
#> Vig33 -0.4844633  1.0014938 -1.618236239  1.1343366
#> Vig34  0.5206912  0.9658589 -0.332502819 -0.1063464
#> Vig35  0.2632598  0.3982130 -0.200811402  0.3269519
#> Vig36  1.8324940  0.7387198 -1.967453302  0.9392406

# Predict with OADP
predict(pca, new_data = new_lobsters, project_method = "OADP")
#>             .PC1       .PC2        .PC3       .PC4        .PC5       .PC6
#> Vig11 -0.6125780  1.5415359  1.39063968  0.1211488 -2.02806885 -1.4838062
#> Vig12  0.1791564  1.3339998  1.18047115  1.0062034  0.42706319  1.4886772
#> Vig13 -0.5627049 -0.5324798  0.60044230  0.4471539  1.71943191  0.5088377
#> Vig14  1.9643093  2.1262549  1.77684594  3.1110318  0.31198304  0.8297257
#> Vig15 -2.1666666  1.1226269 -0.04468140  1.3746791  0.03998791  0.8303755
#> Vig16  1.7312493 -0.3675566 -0.67964983  0.2840462 -0.73100756  0.6098244
#> Vig17  1.1811175  3.3566277 -0.25191937 -2.2272709  0.09572653 -2.7695794
#> Vig18 -0.3923091  6.4257707 -0.34738534 -0.2575369 -0.93560157  0.8007063
#> Vig19  1.3043101  2.4585638  1.05279464  1.4368448 -0.64148324  0.5182548
#> Vig20  1.4037484  2.4032884  0.57094367  2.2495074  1.81742868 -1.2920259
#> Vig21 -1.0721121  3.9511130  0.03801111 -1.1822693 -0.95623013  0.8291476
#> Vig22 -2.4764705  5.3734762  1.13205610  1.7067820 -1.02667987 -0.7639836
#> Vig23  1.7935188  2.0761581 -0.42639641  0.7504914  1.58338791 -0.7807079
#> Vig24 -1.0276466  0.3200281 -0.05601686  0.7354860  0.09354364 -1.7299751
#> Vig25  2.3599304 -0.8933777  0.55886255  1.3064262  1.26270814  0.2438785
#> Vig26  1.0737425  4.0242379  2.45308553 -0.9769593  1.07535948  0.1670837
#> Vig27 -1.5876845  0.3170269  1.31920107  0.1345038 -0.90802622  0.3042668
#> Vig28  0.4240745  1.1679046  1.50366762  1.4062571  0.37125967 -1.6449824
#> Vig29  1.7398035  0.7564358  2.62831610  2.1349742  0.41936034 -0.5861810
#> Vig30 -0.2567721  1.0054790  0.23244004  0.9246764  0.06263198  0.5673686
#> Vig31  0.2513033  6.2588418  0.71451978  0.8224950 -1.92242283 -1.4045387
#> Vig32  1.1337779  2.1296437  0.87322204  0.8687134 -0.08010058  1.8568959
#> Vig33  0.6400849  3.4962279  0.85305887 -0.2706727 -1.08876485  0.7145843
#> Vig34  0.8183325  6.9742790 -0.80515872 -0.3354772  0.97308427 -1.8309068
#> Vig35  2.2519762 -1.2031214 -0.82962812 -1.1039809  0.04015222  1.7864116
#> Vig36 -0.9878746  4.7644549  1.64998858  3.1565086 -0.01131258 -0.2636765
#>             .PC7       .PC8        .PC9      .PC10
#> Vig11  3.4253522  0.3094577 -0.99970909 -0.7585276
#> Vig12 -0.6253012  0.5896094 -2.38218526  0.8906543
#> Vig13 -2.2943062  1.3429023  0.35795808  1.4624409
#> Vig14 -1.1169815  0.2054533 -3.28118699 -0.9070054
#> Vig15  3.1469235  0.5843900 -0.87575411  1.1713252
#> Vig16  1.0445991  1.6356156  2.14343254  0.8611894
#> Vig17  2.4912460  2.3093368 -0.16560807 -1.0407408
#> Vig18  1.4818931 -1.2421135 -2.65399122 -0.2147149
#> Vig19 -0.8082506 -0.2063137 -1.70235254  1.6671059
#> Vig20  1.6774744  0.5969831 -1.67176338  2.4269196
#> Vig21  2.4176933  0.6936530 -1.54906842  2.7205070
#> Vig22  1.1824266 -1.6393142 -1.55395614  0.5124394
#> Vig23  1.7835250  3.2481366 -1.89418908 -0.7854033
#> Vig24 -0.5999565  2.9840499 -0.05773332  0.5234432
#> Vig25 -0.3263823  1.0053166  1.01155771  0.4109519
#> Vig26 -1.1384013  0.2740302 -0.00774679 -0.8170750
#> Vig27  2.5303283  1.7599226 -1.59531200  0.1389105
#> Vig28  1.6758401  0.4488436 -1.89021700 -0.7732852
#> Vig29  0.7353055 -1.4388494  0.42998630  0.5865097
#> Vig30  0.1793936 -0.9272752 -0.14509680  0.5562792
#> Vig31  0.7785900  0.2974037 -0.35846037  0.9838286
#> Vig32 -0.7288055  0.4543697 -0.98791501 -0.4417995
#> Vig33 -0.5899958  1.2230356 -2.00034531  1.4225935
#> Vig34  0.6796749  1.2659753 -0.44379774 -0.1450622
#> Vig35  0.3295968  0.5002486 -0.25604731  0.4243536
#> Vig36  2.2512039  0.9101828 -2.45557883  1.1904266

# Predict with least squares (the default), on the first three components
predict(pca, new_data = new_lobsters, lsq_pcs = c(1, 2, 3))
#>             .PC1       .PC2       .PC3
#> Vig11 -0.8068603  1.5187426  1.5172517
#> Vig12  0.2399696  1.6465067  1.2870772
#> Vig13 -0.8546896 -0.6057552  0.6851860
#> Vig14  2.5219350  2.5106663  1.6104661
#> Vig15 -2.6227127  0.8981281  0.3131182
#> Vig16  2.2635747 -0.1767071 -0.9798146
#> Vig17  2.1314703  3.6072842 -0.5126955
#> Vig18  0.2699635  6.5496944 -0.2713239
#> Vig19  1.8012944  2.7388764  0.8996131
#> Vig20  1.9994679  2.7030320  0.3788962
#> Vig21 -0.9295654  3.9831358  0.2256619
#> Vig22 -2.7575175  5.4290389  1.6531966
#> Vig23  2.6006305  2.3822558 -0.7379449
#> Vig24 -1.2598914  0.2064806  0.1129175
#> Vig25  2.8542255 -0.6596238  0.1999138
#> Vig26  1.4678063  4.2904825  2.3413523
#> Vig27 -2.2196243  0.1499502  1.6912719
#> Vig28  0.4540132  1.2655003  1.4863562
#> Vig29  1.9243118  0.9938037  2.4107307
#> Vig30 -0.2478255  1.0244851  0.2863843
#> Vig31  0.9537990  6.8052328  0.7701209
#> Vig32  1.5809541  2.4034149  0.7599810
#> Vig33  1.0952680  3.7448100  0.7996541
#> Vig34  1.9152712  7.2415819 -0.9032940
#> Vig35  2.8559873 -0.9914379 -1.2233153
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
#>             .PC1       .PC2        .PC3       .PC4        .PC5        .PC6
#> Vig11 -0.9980022  1.4833009  1.36503064  0.2071117 -1.71707540 -1.19659348
#> Vig12  0.1221419  1.2834376  1.50859035  0.8247117  0.44136350  1.71923559
#> Vig13 -0.8497402 -0.6821815  0.69378402  0.2162331  1.32351559  0.38884383
#> Vig14  2.2606804  2.1037857  1.29944371  2.9115486  0.41238002  0.76045247
#> Vig15 -2.8468345  0.7636569  0.25985710  1.3939284  0.07478422  0.88506598
#> Vig16  2.2334251 -0.1863133 -1.11971248  0.4303132 -0.66270263  0.38388932
#> Vig17  2.0749800  3.8541682 -0.43000682 -2.0575544  0.46132992 -2.41629920
#> Vig18  0.2006761  6.5571976 -0.06450399 -0.6039074 -0.23351893  0.55909624
#> Vig19  1.6487163  2.5289401  0.86941915  1.0012930 -0.49180780  0.30267720
#> Vig20  1.9553480  2.7334811  0.41032191  1.8152687  2.10701508 -1.15222036
#> Vig21 -1.1423864  3.9438234  0.51105347 -1.4502460 -0.54716863  0.66692904
#> Vig22 -2.8164042  5.3984131  1.63016830  1.3189509 -0.72799296 -0.77891366
#> Vig23  2.3916640  2.2710554 -0.95646617  0.8603786  1.65494083 -0.69719939
#> Vig24 -1.4793129 -0.0108931 -0.26750331  0.8932636 -0.46372767 -1.60277753
#> Vig25  2.9394542 -0.6262302  0.11621187  1.1863928  1.36551156  0.20855257
#> Vig26  1.7061344  4.5400840  2.61426054 -1.6220345  1.73028764  0.05161393
#> Vig27 -2.6030140 -0.1112451  1.54181590  0.3043636 -0.99922593  0.45787468
#> Vig28  0.3401078  1.2164302  1.33098459  1.2878336  0.51152244 -1.36455082
#> Vig29  2.1111876  1.1609489  2.45998280  1.5274435  0.90724686 -0.43479339
#> Vig30 -0.2284569  1.0145006  0.35686887  0.7572994  0.23500545  0.52073333
#> Vig31  0.8765981  6.7886745  0.62850411  0.4473201 -1.67858315 -1.75200860
#> Vig32  1.4754853  2.2196768  0.71141668  0.6574784  0.17139751  1.65263206
#> Vig33  0.8353693  3.5003170  0.81401011 -0.6063374 -0.94404133  0.41818298
#> Vig34  2.0559768  7.4725669 -0.82533389 -0.7539741  1.47302020 -1.76583281
#> Vig35  2.8012026 -0.9871248 -1.04472884 -1.0156018  0.22326428  1.58650344
#> Vig36 -1.2624327  4.6224802  1.67130888  2.7616574  0.22351106 -0.23205008
#>             .PC7         .PC8        .PC9       .PC10
#> Vig11  3.1372860  0.295600230 -0.74251917 -0.83561109
#> Vig12 -0.7340714  0.320129170 -2.42814709  1.12616453
#> Vig13 -2.0668775  1.087744984  0.16483703  1.34514888
#> Vig14 -0.8441853  0.006202879 -2.70153606 -0.95912507
#> Vig15  2.9900264  0.640714924 -0.82287872  0.58291023
#> Vig16  0.8575466  1.413828498  1.84079397  0.50720899
#> Vig17  2.2350529  1.558653111  0.32518836 -0.91965774
#> Vig18  1.5922688 -1.469312901 -1.67901099 -0.30473353
#> Vig19 -0.8666992 -0.413848717 -1.23751990  1.49046386
#> Vig20  1.6876448  0.183115308 -1.03970005  1.83955375
#> Vig21  2.1486135  0.339885977 -1.12150135  2.22686419
#> Vig22  1.3573106 -1.669598323 -1.16493434  0.36236240
#> Vig23  1.9118932  2.705583278 -1.24980805 -1.04698391
#> Vig24 -0.7214326  2.820493938 -0.15883628  0.42286994
#> Vig25 -0.2331801  0.715104368  1.04378794  0.24485392
#> Vig26 -0.7305249 -0.529463804  0.45988778 -0.43164188
#> Vig27  2.5175075  1.800716831 -1.61155870 -0.05662513
#> Vig28  1.6743754  0.274158256 -1.41225079 -0.84178573
#> Vig29  0.8530699 -1.675715035  0.64656465  0.40141087
#> Vig30  0.2584412 -0.935125496 -0.08335999  0.41684165
#> Vig31  0.7388638 -0.012257258  0.17012222  0.87204879
#> Vig32 -0.5071077  0.164431382 -0.69916291 -0.43282929
#> Vig33 -0.7062430  0.854477782 -1.50394453  1.36234594
#> Vig34  0.7738525  0.519771452  0.34578503 -0.16512899
#> Vig35  0.2240941  0.294114852 -0.15657938  0.33151430
#> Vig36  2.3680398  0.651890090 -1.82248554  0.65769155
```
