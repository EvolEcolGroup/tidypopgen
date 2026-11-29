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
#> Vig11 -0.5815697  1.3949174  1.15434591  0.09829627 -1.608492731 -1.1701393
#> Vig12  0.1723288  1.2386836  1.03031396  0.86422021  0.361010542  1.2534481
#> Vig13 -0.5305156 -0.4753477  0.48568318  0.35233655  1.319759471  0.3879992
#> Vig14  1.8997121  1.9947816  1.58033651  2.72899075  0.269953954  0.7155079
#> Vig15 -2.0538504  1.0129185 -0.03689651  1.10890106  0.031511390  0.6505417
#> Vig16  1.6452366 -0.3333224 -0.56698318  0.23181393 -0.583678825  0.4842596
#> Vig17  1.1154138  3.0050789 -0.20465614 -1.76315163  0.073840432 -2.1224381
#> Vig18 -0.3718556  5.7945145 -0.28626305 -0.20721398 -0.735031190  0.6252985
#> Vig19  1.2502753  2.2675431  0.90715065  1.21633638 -0.533579113  0.4291905
#> Vig20  1.3487250  2.2262393  0.49576600  1.92065838  1.526009044 -1.0803306
#> Vig21 -1.0229436  3.6102880  0.03214610 -0.97971374 -0.776512667  0.6699086
#> Vig22 -2.3916980  5.0274514  1.00177148  1.48872936 -0.882828767 -0.6546095
#> Vig23  1.7154883  1.9063942 -0.36408205  0.62872397  1.301600039 -0.6387360
#> Vig24 -0.9718269  0.2874249 -0.04585193  0.58741707  0.072900948 -1.3399253
#> Vig25  2.2672838 -0.8276803  0.48583388  1.11712219  1.062234688  0.2043256
#> Vig26  1.0209807  3.6529499  2.04967018 -0.79869993  0.860266672  0.1329401
#> Vig27 -1.5318968  0.2961337  1.16432219  0.11698350 -0.778370075  0.2598784
#> Vig28  0.4042053  1.0652599  1.26822859  1.16196125  0.300560350 -1.3249304
#> Vig29  1.6554124  0.6875990  2.20225158  1.75100678  0.336688032 -0.4681175
#> Vig30 -0.2457560  0.9247500  0.19932337  0.77862948  0.051795595  0.4670965
#> Vig31  0.2447041  5.9496796  0.65146285  0.74192513 -1.715910994 -1.2503780
#> Vig32  1.0941561  1.9901910  0.77156238  0.75655487 -0.068769900  1.5885239
#> Vig33  0.6132366  3.2210044  0.73338054 -0.22853960 -0.902977288  0.5900019
#> Vig34  0.7720339  6.2308364 -0.65156057 -0.26441969  0.747005035 -1.3962421
#> Vig35  2.1396672 -1.0907191 -0.69189461 -0.90074221  0.032052000  1.4183097
#> Vig36 -0.9453429  4.3779273  1.40996794  2.64642630 -0.009306186 -0.2158907
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  2.6823419  0.2414741 -0.768042180 -0.5720102
#> Vig12 -0.5239341  0.4928164 -1.969819383  0.7271262
#> Vig13 -1.7353030  1.0115546  0.264819673  1.0588106
#> Vig14 -0.9591968  0.1760600 -2.785948526 -0.7617249
#> Vig15  2.4476738  0.4528864 -0.667924257  0.8764400
#> Vig16  0.8239390  1.2857308  1.659962336  0.6551640
#> Vig17  1.8938632  1.7484699 -0.123169707 -0.7576646
#> Vig18  1.1487570 -0.9593063 -2.016477345 -0.1599785
#> Vig19 -0.6657490 -0.1694778 -1.381856926  1.3342077
#> Vig20  1.3954412  0.4953296 -1.371469789  1.9643174
#> Vig21  1.9412220  0.5552001 -1.222882291  2.1125749
#> Vig22  1.0087272 -1.3954270 -1.310098936  0.4271151
#> Vig23  1.4507165  2.6342838 -1.516560880 -0.6192474
#> Vig24 -0.4611752  2.2850267 -0.043471602  0.3862886
#> Vig25 -0.2720801  0.8359455  0.831893506  0.3335543
#> Vig26 -0.8997224  0.2158477 -0.006011899 -0.6230232
#> Vig27  2.1516079  1.4931664 -1.340320738  0.1153588
#> Vig28  1.3413178  0.3581105 -1.487274295 -0.5984281
#> Vig29  0.5833630 -1.1377565  0.335103480  0.4492313
#> Vig30  0.1468723 -0.7570597 -0.117021879  0.4421600
#> Vig31  0.6909042  0.2634826 -0.315337521  0.8582584
#> Vig32 -0.6207504  0.3861521 -0.831541045 -0.3676399
#> Vig33 -0.4844632  1.0014935 -1.618236096  1.1343360
#> Vig34  0.5141002  0.9536331 -0.328293865 -0.1050000
#> Vig35  0.2599275  0.3931719 -0.198269646  0.3228132
#> Vig36  1.8324941  0.7387194 -1.967453324  0.9392401

# Predict as PLINK 1.9
predict(pca, new_data = new_lobsters, project_method = "plink")
#>             .PC1       .PC2        .PC3        .PC4         .PC5       .PC6
#> Vig11 -0.5815697  1.3949174  1.15434591  0.09829627 -1.608492731 -1.1701393
#> Vig12  0.2062723  1.4826668  1.23325459  1.03444540  0.432118679  1.5003394
#> Vig13 -0.5305156 -0.4753477  0.48568318  0.35233655  1.319759471  0.3879992
#> Vig14  1.8997121  1.9947816  1.58033651  2.72899075  0.269953954  0.7155079
#> Vig15 -2.0538504  1.0129185 -0.03689651  1.10890106  0.031511390  0.6505417
#> Vig16  1.6452366 -0.3333224 -0.56698318  0.23181393 -0.583678825  0.4842596
#> Vig17  1.1297140  3.0436056 -0.20727994 -1.78575613  0.074787104 -2.1496489
#> Vig18 -0.3718556  5.7945145 -0.28626305 -0.20721398 -0.735031190  0.6252985
#> Vig19  1.2502753  2.2675431  0.90715065  1.21633638 -0.533579113  0.4291905
#> Vig20  1.3487250  2.2262393  0.49576600  1.92065838  1.526009044 -1.0803306
#> Vig21 -1.0229436  3.6102880  0.03214610 -0.97971374 -0.776512667  0.6699086
#> Vig22 -2.3916980  5.0274514  1.00177148  1.48872936 -0.882828767 -0.6546095
#> Vig23  1.7154883  1.9063942 -0.36408205  0.62872397  1.301600039 -0.6387360
#> Vig24 -0.9718269  0.2874249 -0.04585193  0.58741707  0.072900948 -1.3399253
#> Vig25  2.2672838 -0.8276803  0.48583388  1.11712219  1.062234688  0.2043256
#> Vig26  1.0209807  3.6529499  2.04967018 -0.79869993  0.860266672  0.1329401
#> Vig27 -1.5318968  0.2961337  1.16432219  0.11698350 -0.778370075  0.2598784
#> Vig28  0.4093874  1.0789171  1.28448793  1.17685819  0.304413688 -1.3419167
#> Vig29  1.6554124  0.6875990  2.20225158  1.75100678  0.336688032 -0.4681175
#> Vig30 -0.2489068  0.9366058  0.20187880  0.78861191  0.052459642  0.4730849
#> Vig31  0.2447041  5.9496796  0.65146285  0.74192513 -1.715910994 -1.2503780
#> Vig32  1.0941561  1.9901910  0.77156238  0.75655487 -0.068769900  1.5885239
#> Vig33  0.6132366  3.2210044  0.73338054 -0.22853960 -0.902977288  0.5900019
#> Vig34  0.7819318  6.3107189 -0.65991391 -0.26780968  0.756582022 -1.4141427
#> Vig35  2.1670988 -1.1047027 -0.70076505 -0.91229019  0.032462923  1.4364932
#> Vig36 -0.9453429  4.3779273  1.40996794  2.64642630 -0.009306186 -0.2158907
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  2.6823419  0.2414741 -0.768042180 -0.5720102
#> Vig12 -0.6271332  0.5898863 -2.357814110  0.8703480
#> Vig13 -1.7353030  1.0115546  0.264819673  1.0588106
#> Vig14 -0.9591968  0.1760600 -2.785948526 -0.7617249
#> Vig15  2.4476738  0.4528864 -0.667924257  0.8764400
#> Vig16  0.8239390  1.2857308  1.659962336  0.6551640
#> Vig17  1.9181435  1.7708861 -0.124748805 -0.7673782
#> Vig18  1.1487570 -0.9593063 -2.016477345 -0.1599785
#> Vig19 -0.6657490 -0.1694778 -1.381856926  1.3342077
#> Vig20  1.3954412  0.4953296 -1.371469789  1.9643174
#> Vig21  1.9412220  0.5552001 -1.222882291  2.1125749
#> Vig22  1.0087272 -1.3954270 -1.310098936  0.4271151
#> Vig23  1.4507165  2.6342838 -1.516560880 -0.6192474
#> Vig24 -0.4611752  2.2850267 -0.043471602  0.3862886
#> Vig25 -0.2720801  0.8359455  0.831893506  0.3335543
#> Vig26 -0.8997224  0.2158477 -0.006011899 -0.6230232
#> Vig27  2.1516079  1.4931664 -1.340320738  0.1153588
#> Vig28  1.3585142  0.3627017 -1.506341914 -0.6061003
#> Vig29  0.5833630 -1.1377565  0.335103480  0.4492313
#> Vig30  0.1487553 -0.7667656 -0.118522159  0.4478287
#> Vig31  0.6909042  0.2634826 -0.315337521  0.8582584
#> Vig32 -0.6207504  0.3861521 -0.831541045 -0.3676399
#> Vig33 -0.4844632  1.0014935 -1.618236096  1.1343360
#> Vig34  0.5206912  0.9658591 -0.332502761 -0.1063461
#> Vig35  0.2632599  0.3982126 -0.200811564  0.3269519
#> Vig36  1.8324941  0.7387194 -1.967453324  0.9392401

# Predict with OADP
predict(pca, new_data = new_lobsters, project_method = "OADP")
#>             .PC1       .PC2        .PC3       .PC4        .PC5       .PC6
#> Vig11 -0.6125780  1.5415360  1.39063972  0.1211485 -2.02806734 -1.4838080
#> Vig12  0.1791564  1.3339998  1.18047102  1.0062038  0.42706168  1.4886774
#> Vig13 -0.5627050 -0.5324798  0.60044232  0.4471542  1.71943109  0.5088395
#> Vig14  1.9643093  2.1262549  1.77684580  3.1110320  0.31198218  0.8297255
#> Vig15 -2.1666666  1.1226270 -0.04468146  1.3746789  0.03998741  0.8303754
#> Vig16  1.7312493 -0.3675567 -0.67964984  0.2840462 -0.73100820  0.6098245
#> Vig17  1.1811175  3.3566276 -0.25191914 -2.2272715  0.09572889 -2.7695789
#> Vig18 -0.3923091  6.4257708 -0.34738550 -0.2575368 -0.93560212  0.8007050
#> Vig19  1.3043102  2.4585638  1.05279461  1.4368448 -0.64148393  0.5182538
#> Vig20  1.4037484  2.4032884  0.57094366  2.2495073  1.81742953 -1.2920246
#> Vig21 -1.0721121  3.9511131  0.03801111 -1.1822694 -0.95623105  0.8291469
#> Vig22 -2.4764704  5.3734763  1.13205600  1.7067819 -1.02667905 -0.7639851
#> Vig23  1.7935188  2.0761581 -0.42639637  0.7504911  1.58338834 -0.7807064
#> Vig24 -1.0276466  0.3200281 -0.05601670  0.7354857  0.09354466 -1.7299747
#> Vig25  2.3599304 -0.8933778  0.55886250  1.3064262  1.26270775  0.2438798
#> Vig26  1.0737426  4.0242379  2.45308548 -0.9769592  1.07535943  0.1670848
#> Vig27 -1.5876846  0.3170270  1.31920114  0.1345036 -0.90802641  0.3042662
#> Vig28  0.4240745  1.1679046  1.50366765  1.4062571  0.37126118 -1.6449823
#> Vig29  1.7398035  0.7564358  2.62831595  2.1349743  0.41936080 -0.5861809
#> Vig30 -0.2567720  1.0054791  0.23243992  0.9246765  0.06263160  0.5673684
#> Vig31  0.2513033  6.2588419  0.71451978  0.8224947 -1.92242177 -1.4045406
#> Vig32  1.1337779  2.1296438  0.87322189  0.8687137 -0.08010228  1.8568957
#> Vig33  0.6400849  3.4962280  0.85305884 -0.2706726 -1.08876574  0.7145835
#> Vig34  0.8183326  6.9742791 -0.80515869 -0.3354776  0.97308558 -1.8309058
#> Vig35  2.2519762 -1.2031214 -0.82962822 -1.1039808  0.04015073  1.7864120
#> Vig36 -0.9878746  4.7644551  1.64998843  3.1565085 -0.01131231 -0.2636770
#>             .PC7       .PC8         .PC9      .PC10
#> Vig11  3.4253524  0.3094569 -0.999709121 -0.7585276
#> Vig12 -0.6253014  0.5896092 -2.382185240  0.8906542
#> Vig13 -2.2943060  1.3429028  0.357958335  1.4624416
#> Vig14 -1.1169818  0.2054537 -3.281186914 -0.9070052
#> Vig15  3.1469236  0.5843890 -0.875754700  1.1713256
#> Vig16  1.0445999  1.6356148  2.143432455  0.8611899
#> Vig17  2.4912465  2.3093368 -0.165608150 -1.0407405
#> Vig18  1.4818924 -1.2421143 -2.653991304 -0.2147158
#> Vig19 -0.8082508 -0.2063138 -1.702352702  1.6671055
#> Vig20  1.6774743  0.5969826 -1.671763480  2.4269199
#> Vig21  2.4176932  0.6936515 -1.549068956  2.7205070
#> Vig22  1.1824260 -1.6393144 -1.553955957  0.5124383
#> Vig23  1.7835257  3.2481364 -1.894189443 -0.7854024
#> Vig24 -0.5999557  2.9840506 -0.057733055  0.5234441
#> Vig25 -0.3263820  1.0053168  1.011557390  0.4109526
#> Vig26 -1.1384013  0.2740306 -0.007746289 -0.8170765
#> Vig27  2.5303286  1.7599219 -1.595312422  0.1389108
#> Vig28  1.6758401  0.4488436 -1.890216824 -0.7732852
#> Vig29  0.7353051 -1.4388496  0.429986076  0.5865100
#> Vig30  0.1793933 -0.9272752 -0.145096959  0.5562788
#> Vig31  0.7785901  0.2974034 -0.358460344  0.9838291
#> Vig32 -0.7288054  0.4543697 -0.987914920 -0.4417993
#> Vig33 -0.5899956  1.2230352 -2.000345156  1.4225927
#> Vig34  0.6796749  1.2659757 -0.443797661 -0.1450619
#> Vig35  0.3295970  0.5002481 -0.256047520  0.4243536
#> Vig36  2.2512040  0.9101824 -2.455578873  1.1904260

# Predict with least squares (the default), on the first three components
predict(pca, new_data = new_lobsters, lsq_pcs = c(1, 2, 3))
#>             .PC1       .PC2       .PC3
#> Vig11 -0.8068603  1.5187426  1.5172518
#> Vig12  0.2399696  1.6465067  1.2870771
#> Vig13 -0.8546896 -0.6057552  0.6851860
#> Vig14  2.5219350  2.5106663  1.6104659
#> Vig15 -2.6227127  0.8981281  0.3131182
#> Vig16  2.2635747 -0.1767071 -0.9798146
#> Vig17  2.1314703  3.6072841 -0.5126952
#> Vig18  0.2699636  6.5496944 -0.2713240
#> Vig19  1.8012944  2.7388763  0.8996131
#> Vig20  1.9994679  2.7030320  0.3788962
#> Vig21 -0.9295653  3.9831358  0.2256620
#> Vig22 -2.7575174  5.4290390  1.6531965
#> Vig23  2.6006305  2.3822558 -0.7379448
#> Vig24 -1.2598914  0.2064806  0.1129177
#> Vig25  2.8542255 -0.6596238  0.1999137
#> Vig26  1.4678063  4.2904826  2.3413523
#> Vig27 -2.2196243  0.1499503  1.6912720
#> Vig28  0.4540132  1.2655003  1.4863563
#> Vig29  1.9243118  0.9938037  2.4107305
#> Vig30 -0.2478255  1.0244851  0.2863842
#> Vig31  0.9537991  6.8052328  0.7701210
#> Vig32  1.5809541  2.4034149  0.7599808
#> Vig33  1.0952681  3.7448100  0.7996541
#> Vig34  1.9152712  7.2415818 -0.9032939
#> Vig35  2.8559873 -0.9914380 -1.2233154
#> Vig36 -0.9688406  4.8701498  1.9007089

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
#> Vig11 -0.9980022  1.48330097  1.36503069  0.2071114 -1.71707410 -1.19659498
#> Vig12  0.1221419  1.28343766  1.50859023  0.8247121  0.44136170  1.71923578
#> Vig13 -0.8497402 -0.68218153  0.69378406  0.2162333  1.32351487  0.38884527
#> Vig14  2.2606804  2.10378578  1.29944359  2.9115488  0.41237928  0.76045232
#> Vig15 -2.8468346  0.76365703  0.25985706  1.3939282  0.07478364  0.88506593
#> Vig16  2.2334252 -0.18631330 -1.11971247  0.4303131 -0.66270304  0.38388932
#> Vig17  2.0749801  3.85416806 -0.43000658 -2.0575549  0.46133207 -2.41629845
#> Vig18  0.2006762  6.55719763 -0.06450411 -0.6039072 -0.23351913  0.55909568
#> Vig19  1.6487163  2.52894005  0.86941914  1.0012930 -0.49180825  0.30267653
#> Vig20  1.9553480  2.73348113  0.41032191  1.8152686  2.10701596 -1.15221877
#> Vig21 -1.1423864  3.94382338  0.51105350 -1.4502460 -0.54716936  0.66692877
#> Vig22 -2.8164041  5.39841319  1.63016820  1.3189509 -0.72799198 -0.77891475
#> Vig23  2.3916640  2.27105539 -0.95646608  0.8603783  1.65494126 -0.69719793
#> Vig24 -1.4793129 -0.01089318 -0.26750311  0.8932632 -0.46372678 -1.60277753
#> Vig25  2.9394542 -0.62623024  0.11621180  1.1863928  1.36551120  0.20855381
#> Vig26  1.7061345  4.54008403  2.61426043 -1.6220341  1.73028789  0.05161561
#> Vig27 -2.6030141 -0.11124502  1.54181597  0.3043634 -0.99922634  0.45787394
#> Vig28  0.3401078  1.21643021  1.33098461  1.2878335  0.51152379 -1.36455057
#> Vig29  2.1111875  1.16094890  2.45998260  1.5274436  0.90724728 -0.43479291
#> Vig30 -0.2284569  1.01450069  0.35686871  0.7572995  0.23500512  0.52073326
#> Vig31  0.8765982  6.78867444  0.62850422  0.4473198 -1.67858166 -1.75201004
#> Vig32  1.4754853  2.21967688  0.71141653  0.6574786  0.17139600  1.65263205
#> Vig33  0.8353693  3.50031701  0.81401008 -0.6063373 -0.94404189  0.41818238
#> Vig34  2.0559769  7.47256684 -0.82533379 -0.7539744  1.47302167 -1.76583130
#> Vig35  2.8012026 -0.98712480 -1.04472895 -1.0156017  0.22326296  1.58650383
#> Vig36 -1.2624326  4.62248033  1.67130871  2.7616573  0.22351142 -0.23205027
#>             .PC7         .PC8        .PC9      .PC10
#> Vig11  3.1372862  0.295599529 -0.74251920 -0.8356111
#> Vig12 -0.7340718  0.320128936 -2.42814714  1.1261645
#> Vig13 -2.0668774  1.087745340  0.16483719  1.3451495
#> Vig14 -0.8441857  0.006203241 -2.70153597 -0.9591248
#> Vig15  2.9900265  0.640714011 -0.82287924  0.5829106
#> Vig16  0.8575474  1.413827886  1.84079395  0.5072094
#> Vig17  2.2350533  1.558653203  0.32518831 -0.9196576
#> Vig18  1.5922682 -1.469313606 -1.67901105 -0.3047343
#> Vig19 -0.8666994 -0.413848750 -1.23752001  1.4904635
#> Vig20  1.6876446  0.183114874 -1.03970014  1.8395539
#> Vig21  2.1486133  0.339884710 -1.12150182  2.2268642
#> Vig22  1.3573102 -1.669598575 -1.16493423  0.3623614
#> Vig23  1.9118937  2.705583089 -1.24980832 -1.0469831
#> Vig24 -0.7214318  2.820494539 -0.15883609  0.4228707
#> Vig25 -0.2331799  0.715104583  1.04378767  0.2448545
#> Vig26 -0.7305249 -0.529463539  0.45988817 -0.4316432
#> Vig27  2.5175078  1.800716178 -1.61155912 -0.0566248
#> Vig28  1.6743754  0.274158197 -1.41225063 -0.8417858
#> Vig29  0.8530693 -1.675715169  0.64656443  0.4014110
#> Vig30  0.2584409 -0.935125541 -0.08336012  0.4168412
#> Vig31  0.7388638 -0.012257485  0.17012225  0.8720492
#> Vig32 -0.5071077  0.164431350 -0.69916281 -0.4328291
#> Vig33 -0.7062428  0.854477582 -1.50394435  1.3623452
#> Vig34  0.7738524  0.519771746  0.34578508 -0.1651288
#> Vig35  0.2240942  0.294114453 -0.15657949  0.3315143
#> Vig36  2.3680399  0.651889618 -1.82248559  0.6576909
```
