R Notebook
================

``` r
library(dada2); packageVersion("dada2")
```

    ## Le chargement a nécessité le package : Rcpp

    ## [1] '1.42.0'

``` r
# Dossier contenant les FASTQ
path <- "data/fastq"

# Séquences Forward (R1)
fnFs <- sort(list.files(path, pattern = "_1\\.fastq\\.gz$", full.names = TRUE))

# Séquences Reverse (R2)
fnRs <- sort(list.files(  path,  pattern = "_2\\.fastq\\.gz$", full.names = TRUE))

sample.names <- sub("_1\\.fastq\\.gz$", "", basename(fnFs))

head(sample.names)
```

    ## [1] "ERR8056032" "ERR8056033" "ERR8056034" "ERR8056035" "ERR8056036"
    ## [6] "ERR8056037"

2.  PLOT QUALITY PROFILE

<!-- -->

1.  Les Forwards :

``` r
plotQualityProfile(fnFs[1:2])
```

![](numero_uno_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

2.  Les Reverses:

``` r
plotQualityProfile(fnRs[1:2])
```

![](numero_uno_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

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

![](numero_uno_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

``` r
metadata <- read.csv("data/SraRunTable.csv",
                     check.names = FALSE)

dim(metadata)
```

    ## [1] 80 55

This is an [R Markdown](http://rmarkdown.rstudio.com) Notebook. When you
execute code within the notebook, the results appear beneath the code.

Try executing this chunk by clicking the *Run* button within the chunk
or by placing your cursor inside it and pressing *Ctrl+Shift+Enter*.

``` r
plot(cars)
```

![](numero_uno_files/figure-gfm/unnamed-chunk-11-1.png)<!-- -->

Add a new chunk by clicking the *Insert Chunk* button on the toolbar or
by pressing *Ctrl+Alt+I*.

When you save the notebook, an HTML file containing the code and output
will be saved alongside it (click the *Preview* button or press
*Ctrl+Shift+K* to preview the HTML file).

The preview shows you a rendered HTML copy of the contents of the
editor. Consequently, unlike *Knit*, *Preview* does not run any R code
chunks. Instead, the output of the chunk when it was last run in the
editor is displayed.
