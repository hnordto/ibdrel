
<!-- README.md is generated from README.Rmd. Please edit that file -->

# IBDrel

<!-- badges: start -->

<!-- badges: end -->

**IBDrel** is an R package and a Shiny application for predicting
pairwise genetic relationships from genomic segments shared *identical
by descent* (IBD).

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

## Example 1: Maternal second cousin sharing

``` r
# IBD segments for a pair of maternal second cousins
segments <- c(24.48, 13.86, 8.99, 14.21, 8.13, 1.77, 0.09, 1.84, 8.07, 14.7, 22.46, 2.9, 18.73, 7.09, 11.65)
```

``` r
library(ibdrel)

# Fit the default IBDrel model
model = fitModel(cutoff = 7)

# Predict
pred = predict(model, segments)
```

``` r
pred
#> $sex.eqclass
#>              1C-f         1C-m     1C1R-f      1C1R-m      2C-f       2C-m
#> [1,] 3.591658e-19 3.957577e-06 0.01353139 0.005335223 0.3433555 0.01131864
#>          2C1R-f      2C1R-m         3C-f         3C-m A-f A-m    distant
#> [1,] 0.08993444 0.001186066 0.0003924504 8.780928e-06   0   0 0.02398243
#>            G-A-f        G-A-m       G-GP-f       G-GP-m     G2-A-f      G2-A-m
#> [1,] 8.42733e-17 6.146503e-06 1.018851e-08 2.603089e-07 0.01097614 0.002631966
#>          G2-GP-f      G2-GP-m    G3-A-f      G3-A-m    G3-GP-f      G3-GP-m
#> [1,] 0.001317832 2.626391e-05 0.2000531 0.008462468 0.02076032 4.528467e-05
#>          G4-A-f       G4-A-m     G4-GP-f     G4-GP-m       G5-A-f      G5-A-m
#> [1,] 0.05018918 0.0009630411 0.004064921 4.04606e-07 0.0004731512 6.89301e-06
#>           G5-GP-f      G5-GP-m         GP-f         GP-m      H-1C-f
#> [1,] 8.892101e-05 3.085214e-06 1.349359e-24 2.752047e-17 0.008207166
#>            H-1C-m  H-1C1R-f     H-1C1R-m     H-2C-f       H-2C-m     H-2C1R-f
#> [1,] 0.0003929903 0.1646749 0.0006006266 0.03644501 3.814082e-06 0.0005549871
#>          H-2C1R-m       H-A-f        H-A-m H-S-f        H-S-m P
#> [1,] 1.177586e-06 7.60868e-12 1.007682e-06     0 5.257276e-23 0
#> 
#> $rel.eqclass
#>                1C       1C1R        2C      2C1R           3C A    distant
#> [1,] 3.957577e-06 0.01886662 0.3546741 0.0911205 0.0004012313 0 0.02398243
#>               G-A         G-GP       G2-A       G2-GP      G3-A     G3-GP
#> [1,] 6.146503e-06 2.704974e-07 0.01360811 0.001344096 0.2085156 0.0208056
#>            G4-A       G4-GP         G5-A        G5-GP           GP        H-1C
#> [1,] 0.05115222 0.004065325 0.0004800442 9.200623e-05 2.752047e-17 0.008600156
#>         H-1C1R       H-2C       H-2C1R          H-A          H-S P
#> [1,] 0.1652756 0.03644883 0.0005561647 1.007689e-06 5.257276e-23 0
#> 
#> $kap
#>      0-1-0    0.5-0.5-0  0.75-0.25-0 0.875-0.125-0 0.9375-0.0625-0
#> [1,]     0 2.752052e-17 1.138227e-05    0.04241898       0.7492709
#>      0.96875-0.03125-0 0.984375-0.015625-0    distant
#> [1,]         0.1827869         0.001529446 0.02398243
#> 
#> $kin
#>       0.00390625 0.0078125  0.015625    0.03125       0.0625        0.125 0.25
#> [1,] 0.001529446 0.1827869 0.7492709 0.04241898 1.138227e-05 2.752052e-17    0
#>         distant
#> [1,] 0.02398243
#> 
#> $deg
#>      1            2            3          4         5         6           7
#> [1,] 0 2.752052e-17 1.138227e-05 0.04241898 0.7492709 0.1827869 0.001529446
#>         distant
#> [1,] 0.02398243
```

``` r
plotPred(pred, "rel.eqclass")
```

<img src="man/figures/README-unnamed-chunk-6-1.png" alt="" width="75%" />
