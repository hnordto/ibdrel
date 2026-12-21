
<!-- README.md is generated from README.Rmd. Please edit that file -->

# IBDrel

<!-- badges: start -->

<!-- badges: end -->

**ibdrel** is an R package and a Shiny application for estimating and
ranking pairwise genetic relationships from genomic segments shared
*identical by descent* (IBD).

The IBDrel Shiny application is available online:
<https://hnordto.shinyapps.io/IBDrel/>

## Installation

You can install the development version of ibdrel from
[GitHub](https://github.com/hnordto/ibdrel) with:

``` r
# install.packages("pak")
pak::pak("hnordto/ibdrel")
```

## Shiny application

The **ibdrel** Shiny application can be run locally as follows:

``` r
ibdrel::launchApp()
```

## Example 1: Maternal first cousin sharing

``` r
# IBD segments for a pair of maternal first cousins
segments <- c(2.78, 29.26, 17.81, 34.04, 21.2, 12.77, 48.65, 3.25, 7.35, 26.21, 9.25, 11.35, 21.61, 4.15, 54.81, 9.21, 7.89, 32.78, 19.91, 20.06, 3.09, 15.62, 17.24, 4.81, 18.92, 5.53, 27.65, 7.4, 19.87, 12.79, 48.18, 47.54, 91.65, 29.58, 22.31, 4.67, 7.34, 23.53, 11.88, 35.28, 12.96, 13.99, 40.5, 10.79, 10.02, 58.74)
```

``` r
library(ibdrel)

# Fit an IBDrel model
model = fitModel(cutoff = 7)

pred = predict(model, segments)
```

``` r
pred
#> $sex.eqclass
#>           1C-f        1C-m       1C1R-f       1C1R-m         2C-f         2C-m
#> [1,] 0.7842654 0.007968297 1.846426e-05 0.0001096277 1.161407e-06 0.0002761553
#>            2C1R-f       2C1R-m         3C-f         3C-m         A-f
#> [1,] 2.787037e-21 0.0001517034 4.849689e-10 3.551012e-05 0.003874688
#>              A-m     distant        G2A-f        G2A-m       G2GP-f
#> [1,] 0.001498989 0.001772231 0.0001033624 4.661579e-05 5.431782e-05
#>            G2GP-m       G3A-f        G3A-m       G3GP-f      G3GP-m
#> [1,] 2.691927e-08 1.18549e-06 0.0004950494 0.0001138946 9.39816e-07
#>             G4A-f        G4A-m       G4GP-f       G4GP-m        G5A-f
#> [1,] 5.658358e-07 0.0001834563 2.871481e-07 1.104196e-05 1.134641e-08
#>             G5A-m       G5GP-f       G5GP-m       GA-f        GA-m        GGP-f
#> [1,] 7.328167e-05 2.165474e-08 0.0002537341 0.09411128 0.001859244 1.845598e-07
#>            GGP-m         GP-f         GP-m        h1C-f        h1C-m
#> [1,] 7.99772e-13 1.715032e-12 3.853676e-20 3.485155e-05 8.114382e-07
#>           h1C1R-f      h1C1R-m        h2C-f        h2C-m      h2C1R-f
#> [1,] 1.404177e-05 2.070211e-05 5.419217e-16 6.070218e-05 4.008129e-09
#>           h2C1R-m      hA-f         hA-m       hS-f         hS-m P
#> [1,] 8.692531e-05 0.1019211 9.062357e-09 0.00058006 2.387634e-09 0
#> 
#> $rel.eqclass
#>             1C        1C1R           2C         2C1R          3C           A
#> [1,] 0.7922337 0.000128092 0.0002773167 0.0001517034 3.55106e-05 0.005373677
#>          distant          G2A         G2GP          G3A         G3GP
#> [1,] 0.001772231 0.0001499782 5.434474e-05 0.0004962349 0.0001148344
#>               G4A         G4GP          G5A         G5GP         GA
#> [1,] 0.0001840222 1.132911e-05 7.329302e-05 0.0002537558 0.09597053
#>               GGP           GP          h1C        h1C1R          h2C
#> [1,] 1.845606e-07 1.715032e-12 3.566298e-05 3.474387e-05 6.070218e-05
#>             h2C1R        hA           hS P
#> [1,] 8.692932e-05 0.1019211 0.0005800624 0
#> 
#> $kap
#>      0-1-0  0.5-0.5-0 0.75-0.25-0 0.875-0.125-0 0.9375-0.0625-0
#> [1,]     0 0.00595374   0.9901256  0.0003680779    0.0009231299
#>      0.96875-0.03125-0 0.984375-0.015625-0     distant
#> [1,]      0.0004077568        0.0004494887 0.001772231
#> 
#> $kin
#>        0.00390625    0.0078125     0.015625      0.03125    0.0625      0.125
#> [1,] 0.0004494887 0.0004077568 0.0009231299 0.0003680779 0.9901256 0.00595374
#>      0.25     distant
#> [1,]    0 0.001772231
#> 
#> $deg
#>      1          2         3            4            5            6            7
#> [1,] 0 0.00595374 0.9901256 0.0003680779 0.0009231299 0.0004077568 0.0004494887
#>          distant
#> [1,] 0.001772231
```

``` r
plotPred(pred, "rel.eqclass")
```

<img src="man/figures/README-unnamed-chunk-6-1.png" alt="" width="100%" />
