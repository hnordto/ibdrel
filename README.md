
<!-- README.md is generated from README.Rmd. Please edit that file -->

# IBDrel <img src="man/figures/logo.png" align="right" height=140/>

<!-- badges: start -->

<!-- badges: end -->

**IBDrel** is an R package and a Shiny application for predicting
pairwise genetic relationships from genomic segments shared *identical
by descent* (IBD).

The input to IBDrel are IBD segment lengths in centiMorgans (cM).

Online app (does not require installation):
<https://hnordto.shinyapps.io/IBDrel/>

## Installation

You can install the development version of ibdrel from
[GitHub](https://github.com/hnordto/ibdrel) with:

``` r
# install.packages("pak")
pak::pak("hnordto/ibdrel")
```

## Shiny application

The IBDrel Shiny application is available online:
<https://hnordto.shinyapps.io/IBDrel/>

If you are working with sensitive data, IBDrel can be run locally as
follows after installation:

``` r
ibdrel::launchApp()
```

## Example 1: Segment input

#### Using the web application

In this example, we demonstrate the prediction of IBD segments simulated
from a pair of maternal second cousins. We have the following 15
segments with total length 158.97 cM.

<details>

<summary>

Copy and paste the following segment lengths into the `IBD data` box.
</summary>

``` text
24.48
13.86
8.99
14.21 
8.13
1.77
0.09
1.84
8.07
14.7
22.46
2.9
18.73
7.09
11.65
```

</details>

<img src="man/figures/screenshot.png" alt="" width="100%" />

Predictions are reported in the `Relatedness` box.

#### Using R

We now consider the same example in R. Since the package is useful for
analyses involving multiple IBD sharing profiles, we also include
segments simulated from a pair of paternal second cousins. The data is
stored in a list, where each element is a vector of segment lengths
(each profile is one vector).

``` r
# IBD segments for a pair of maternal second cousins
segments1 <- c(24.48, 13.86, 8.99, 14.21, 8.13, 1.77, 0.09, 1.84, 8.07, 14.7, 22.46, 2.9, 18.73, 7.09, 11.65)
segments2 <- c(12.97,80.04,20.25,1.95,57.38,20.82,15.38,26.61,40.6,9.69,12.34)
segments <- list(segments1, segments2)
```

The default IBDrel model is loaded using the `fitModel()`, leaving the
`data` argument empty. A cutoff of 7 cM is applied (segments below the
threshold are treated as non-IBD) through the `cutoff` argument. By
default, the model uses the number of segments and individual segment
lengths as predictors. Prediction is carried out using the `predict()`
function.

``` r
library(ibdrel)

# Fit the default IBDrel model
model = fitModel(cutoff = 7)

# Predict
pred = predict(model, segments)
```

IBDrel returns matrices where rows correspond to samples, columns
correspond to relationships, and entries represent the estimated
relationship probabilities. Predictions are carried out at five
resolutions: `sex.eqclass` (sex-specific pedigrees), `rel.eqclass`
(sex-ignored pedigrees), `kap` (kappa IBD coefficients), `kin` (kinship
coefficients), and `deg` (relationship degrees).

``` r
pred
#> $sex.eqclass
#>              1C-f         1C-m      1C1R-f      1C1R-m        2C-f       2C-m
#> [1,] 3.591658e-19 3.957577e-06 0.013531394 0.005335223 0.343355504 0.01131864
#> [2,] 3.227894e-18 5.429337e-05 0.003448566 0.096973442 0.006658663 0.14501561
#>            2C1R-f      2C1R-m         3C-f         3C-m          A-f
#> [1,] 8.993444e-02 0.001186066 3.924504e-04 8.780928e-06 0.000000e+00
#> [2,] 1.576890e-08 0.010967213 2.585012e-09 7.400343e-06 5.164441e-18
#>               A-m      distant        G-A-f        G-A-m       G-GP-f
#> [1,] 0.000000e+00 0.0239824274 8.427330e-17 6.146503e-06 1.018851e-08
#> [2,] 1.617909e-18 0.0002487853 3.583239e-18 5.711843e-04 3.085984e-07
#>            G-GP-m      G2-A-f      G2-A-m     G2-GP-f      G2-GP-m     G3-A-f
#> [1,] 2.603089e-07 0.010976142 0.002631966 0.001317832 2.626391e-05 0.20005311
#> [2,] 1.172059e-03 0.009725688 0.097783262 0.054462119 5.646725e-02 0.01113249
#>           G3-A-m    G3-GP-f      G3-GP-m       G4-A-f       G4-A-m     G4-GP-f
#> [1,] 0.008462468 0.02076032 4.528467e-05 5.018918e-02 0.0009630411 0.004064921
#> [2,] 0.126289553 0.07954011 3.964838e-02 9.940735e-05 0.0107066763 0.001639474
#>           G4-GP-m       G5-A-f       G5-A-m      G5-GP-f      G5-GP-m
#> [1,] 4.046060e-07 4.731512e-04 6.893010e-06 8.892101e-05 3.085214e-06
#> [2,] 3.618923e-03 2.597172e-08 1.164181e-03 7.385756e-08 1.427755e-04
#>              GP-f         GP-m      H-1C-f       H-1C-m   H-1C1R-f     H-1C1R-m
#> [1,] 1.349359e-24 2.752047e-17 0.008207166 0.0003929903 0.16467494 0.0006006266
#> [2,] 3.500445e-19 2.481513e-17 0.006681665 0.1219110353 0.01207405 0.0975987756
#>           H-2C-f       H-2C-m     H-2C1R-f     H-2C1R-m        H-A-f
#> [1,] 0.036445014 3.814082e-06 5.549871e-04 1.177586e-06 7.608680e-12
#> [2,] 0.001271974 2.322814e-03 9.516774e-09 1.566928e-05 6.134737e-13
#>             H-A-m        H-S-f        H-S-m            P
#> [1,] 1.007682e-06 0.000000e+00 5.257276e-23 0.000000e+00
#> [2,] 5.860819e-04 5.660082e-18 1.077904e-18 1.420139e-95
#> 
#> $rel.eqclass
#>                1C       1C1R        2C       2C1R           3C           A
#> [1,] 3.957577e-06 0.01886662 0.3546741 0.09112050 4.012313e-04 0.00000e+00
#> [2,] 5.429337e-05 0.10042201 0.1516743 0.01096723 7.402928e-06 6.78235e-18
#>           distant          G-A         G-GP       G2-A       G2-GP      G3-A
#> [1,] 0.0239824274 6.146503e-06 2.704974e-07 0.01360811 0.001344096 0.2085156
#> [2,] 0.0002487853 5.711843e-04 1.172367e-03 0.10750895 0.110929365 0.1374220
#>          G3-GP       G4-A       G4-GP         G5-A        G5-GP           GP
#> [1,] 0.0208056 0.05115222 0.004065325 0.0004800442 9.200623e-05 2.752047e-17
#> [2,] 0.1191885 0.01080608 0.005258397 0.0011642065 1.428494e-04 2.516517e-17
#>             H-1C    H-1C1R        H-2C       H-2C1R          H-A          H-S
#> [1,] 0.008600156 0.1652756 0.036448828 5.561647e-04 1.007689e-06 5.257276e-23
#> [2,] 0.128592701 0.1096728 0.003594788 1.567879e-05 5.860819e-04 6.737985e-18
#>                 P
#> [1,] 0.000000e+00
#> [2,] 1.420139e-95
#> 
#> $kap
#>             0-1-0    0.5-0.5-0  0.75-0.25-0 0.875-0.125-0 0.9375-0.0625-0
#> [1,] 0.000000e+00 2.752052e-17 1.138227e-05    0.04241898       0.7492709
#> [2,] 1.420139e-95 3.868550e-17 2.383927e-03    0.44745302       0.5179576
#>      0.96875-0.03125-0 0.984375-0.015625-0      distant
#> [1,]         0.1827869         0.001529446 0.0239824274
#> [2,]         0.0306265         0.001330138 0.0002487853
#> 
#> $kin
#>       0.00390625 0.0078125  0.015625    0.03125       0.0625        0.125
#> [1,] 0.001529446 0.1827869 0.7492709 0.04241898 1.138227e-05 2.752052e-17
#> [2,] 0.001330138 0.0306265 0.5179576 0.44745302 2.383927e-03 3.868550e-17
#>              0.25      distant
#> [1,] 0.000000e+00 0.0239824274
#> [2,] 1.420139e-95 0.0002487853
#> 
#> $deg
#>                 1            2            3          4         5         6
#> [1,] 0.000000e+00 2.752052e-17 1.138227e-05 0.04241898 0.7492709 0.1827869
#> [2,] 1.420139e-95 3.868550e-17 2.383927e-03 0.44745302 0.5179576 0.0306265
#>                7      distant
#> [1,] 0.001529446 0.0239824274
#> [2,] 0.001330138 0.0002487853
```

Results can be visualized with the `plotPred()` function.

``` r
plotPred(pred, "sex.eqclass", c(1,2))
```

<img src="man/figures/README-predexample-1.png" alt="" width="100%" />

## Example 2: IBD summary input

There may be cases where individual segment lengths are unavailable to
the user. It is possible to carry out prediction using summaries like
the number of segments (`count`) and total IBD length (`total`). Note
that this can yield other results than when using count and individual
segment lengths. As an example, we again consider the maternal second
cousin example. First, we specify that IBDrel should use count and total
with the `features` argument in `fitModel()`. The input is a nested list
with each inner element having names corresponding to the features in
the model. Lastly, we need to specify `inputType = "summaries"` in
`predict()`.

``` r
model = fitModel(cutoff = 7, features = c("count", "total"))

summary = list(list(total = 158.97, count = 15))

pred = predict(model, summary, inputType = "summaries")

pred$sex.eqclass
#>              1C-f         1C-m      1C1R-f     1C1R-m      2C-f       2C-m
#> [1,] 6.043347e-28 2.411429e-06 0.008120728 0.03837631 0.2036039 0.04664859
#>            2C1R-f       2C1R-m         3C-f         3C-m          A-f
#> [1,] 2.821943e-05 3.424379e-05 4.850063e-06 5.893885e-06 2.938442e-34
#>               A-m      distant        G-A-f        G-A-m       G-GP-f
#> [1,] 1.443571e-34 2.726341e-05 8.021677e-22 1.045533e-08 1.520259e-13
#>            G-GP-m     G2-A-f     G2-A-m    G2-GP-f    G2-GP-m    G3-A-f
#> [1,] 0.0002126555 0.01830176 0.04788462 0.02389164 0.01278433 0.1948878
#>          G3-A-m   G3-GP-f    G3-GP-m       G4-A-f       G4-A-m      G4-GP-f
#> [1,] 0.06552216 0.0926928 0.00348644 0.0002914805 4.488609e-05 3.534666e-05
#>          G4-GP-m       G5-A-f       G5-A-m      G5-GP-f      G5-GP-m GP-f
#> [1,] 5.05891e-05 3.077259e-06 1.001419e-05 4.099341e-06 9.439404e-05    0
#>              GP-m      H-1C-f     H-1C-m  H-1C1R-f    H-1C1R-m       H-2C-f
#> [1,] 1.130513e-18 0.004691966 0.03192361 0.2018983 0.004350692 2.789539e-05
#>            H-2C-m    H-2C1R-f     H-2C1R-m        H-A-f        H-A-m
#> [1,] 3.706734e-05 8.12472e-06 9.398975e-06 4.377486e-20 3.816333e-08
#>             H-S-f        H-S-m            P
#> [1,] 3.417038e-33 9.743303e-35 2.397828e-06
```

It is also possible to input summaries in the Shiny application.
