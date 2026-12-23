R Notebook
================

``` r
library(dada2); packageVersion("dada2")
```

    ## Loading required package: Rcpp

    ## [1] '1.40.0'

``` r
path <- "data/fastq"
```

``` r
#les fichiers Forward 
fnFs <- sort(list.files(path, pattern = "_1\\.fastq\\.gz$", full.names = TRUE))

#les fichiers Reverse
fnRs <- sort(list.files(path, pattern = "_2\\.fastq\\.gz$",  full.names = TRUE))

# Extraire les noms des échantillons
sample.names <- sub("_1\\.fastq\\.gz$", "", basename(fnFs))
```

Analyse des Qscores :

``` r
plotQualityProfile(fnFs[1:2])
```

![](main_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:2])
```

![](main_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

tronquage à 249 pour les séquences Reverse et Forward comme indiqué dans
l’article. D’un point critique, ces données paraissent correct étant
donnée que les graphiques des profils de qualités reste assez élevé. il
parrait donc logique de garder pratiquement l’entiereté des séquences.
(+ dire que les séquences sont bien complémentaires )

``` r
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(249,249), 
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread=FALSE) 
head(out)
```

    ##                       reads.in reads.out
    ## ERR8056032_1.fastq.gz    71083     59488
    ## ERR8056033_1.fastq.gz    67848     55671
    ## ERR8056034_1.fastq.gz    64777     55809
    ## ERR8056035_1.fastq.gz    67435     57904
    ## ERR8056036_1.fastq.gz    59457     51474
    ## ERR8056037_1.fastq.gz    55602     46208

Les marges d’erreurs

``` r
errF <- learnErrors(filtFs, multithread=TRUE)
```

    ## 104111631 total bases in 418119 reads from 8 samples will be used for learning the error rates.

``` r
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 104111631 total bases in 418119 reads from 8 samples will be used for learning the error rates.

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](main_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->
