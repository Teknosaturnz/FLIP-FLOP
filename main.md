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

![](main_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

``` r
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 59488 reads in 30565 unique sequences.
    ## Sample 2 - 55671 reads in 27770 unique sequences.
    ## Sample 3 - 55809 reads in 16268 unique sequences.
    ## Sample 4 - 57904 reads in 30582 unique sequences.
    ## Sample 5 - 51474 reads in 25754 unique sequences.
    ## Sample 6 - 46208 reads in 15900 unique sequences.
    ## Sample 7 - 47809 reads in 21847 unique sequences.
    ## Sample 8 - 43756 reads in 21129 unique sequences.
    ## Sample 9 - 52328 reads in 20922 unique sequences.
    ## Sample 10 - 61148 reads in 33073 unique sequences.
    ## Sample 11 - 37318 reads in 18713 unique sequences.
    ## Sample 12 - 48375 reads in 17071 unique sequences.
    ## Sample 13 - 56306 reads in 29163 unique sequences.
    ## Sample 14 - 46415 reads in 23563 unique sequences.
    ## Sample 15 - 49727 reads in 17155 unique sequences.
    ## Sample 16 - 60553 reads in 35004 unique sequences.
    ## Sample 17 - 47777 reads in 27730 unique sequences.
    ## Sample 18 - 46754 reads in 19726 unique sequences.
    ## Sample 19 - 53363 reads in 30673 unique sequences.
    ## Sample 20 - 50535 reads in 34610 unique sequences.
    ## Sample 21 - 35473 reads in 12689 unique sequences.
    ## Sample 22 - 53151 reads in 28727 unique sequences.
    ## Sample 23 - 39760 reads in 22256 unique sequences.
    ## Sample 24 - 45778 reads in 16299 unique sequences.
    ## Sample 25 - 64849 reads in 31183 unique sequences.
    ## Sample 26 - 43317 reads in 24088 unique sequences.
    ## Sample 27 - 52441 reads in 20470 unique sequences.
    ## Sample 28 - 51572 reads in 30384 unique sequences.
    ## Sample 29 - 53088 reads in 27224 unique sequences.
    ## Sample 30 - 45989 reads in 16395 unique sequences.
    ## Sample 31 - 67616 reads in 40526 unique sequences.
    ## Sample 32 - 39556 reads in 21222 unique sequences.
    ## Sample 33 - 67844 reads in 27050 unique sequences.
    ## Sample 34 - 49648 reads in 24948 unique sequences.
    ## Sample 35 - 50940 reads in 26542 unique sequences.
    ## Sample 36 - 46381 reads in 14668 unique sequences.
    ## Sample 37 - 41224 reads in 20032 unique sequences.
    ## Sample 38 - 46724 reads in 21791 unique sequences.
    ## Sample 39 - 48516 reads in 19087 unique sequences.
    ## Sample 40 - 53791 reads in 29233 unique sequences.
    ## Sample 41 - 41310 reads in 21445 unique sequences.
    ## Sample 42 - 45042 reads in 19286 unique sequences.
    ## Sample 43 - 53109 reads in 30929 unique sequences.
    ## Sample 44 - 51035 reads in 27235 unique sequences.
    ## Sample 45 - 44228 reads in 14201 unique sequences.
    ## Sample 46 - 42528 reads in 21228 unique sequences.
    ## Sample 47 - 51526 reads in 28379 unique sequences.
    ## Sample 48 - 51540 reads in 19703 unique sequences.
    ## Sample 49 - 50258 reads in 26781 unique sequences.
    ## Sample 50 - 38602 reads in 22103 unique sequences.
    ## Sample 51 - 41827 reads in 16851 unique sequences.
    ## Sample 52 - 46623 reads in 20208 unique sequences.
    ## Sample 53 - 51037 reads in 20656 unique sequences.
    ## Sample 54 - 46614 reads in 15005 unique sequences.
    ## Sample 55 - 44180 reads in 21502 unique sequences.
    ## Sample 56 - 35142 reads in 18036 unique sequences.
    ## Sample 57 - 59317 reads in 19675 unique sequences.
    ## Sample 58 - 73339 reads in 43985 unique sequences.
    ## Sample 59 - 44672 reads in 18972 unique sequences.
    ## Sample 60 - 32458 reads in 10222 unique sequences.
    ## Sample 61 - 55168 reads in 32977 unique sequences.
    ## Sample 62 - 51005 reads in 24462 unique sequences.
    ## Sample 63 - 37121 reads in 12857 unique sequences.
    ## Sample 64 - 91 reads in 77 unique sequences.
    ## Sample 65 - 524 reads in 455 unique sequences.
    ## Sample 66 - 166 reads in 137 unique sequences.
    ## Sample 67 - 154 reads in 131 unique sequences.
    ## Sample 68 - 169 reads in 135 unique sequences.
    ## Sample 69 - 141 reads in 133 unique sequences.
    ## Sample 70 - 125 reads in 108 unique sequences.
    ## Sample 71 - 95 reads in 92 unique sequences.
    ## Sample 72 - 76 reads in 69 unique sequences.
    ## Sample 73 - 236 reads in 205 unique sequences.
    ## Sample 74 - 50 reads in 47 unique sequences.
    ## Sample 75 - 200 reads in 177 unique sequences.
    ## Sample 76 - 320 reads in 280 unique sequences.
    ## Sample 77 - 117 reads in 103 unique sequences.
    ## Sample 78 - 135 reads in 116 unique sequences.
    ## Sample 79 - 199 reads in 168 unique sequences.
    ## Sample 80 - 94 reads in 72 unique sequences.

``` r
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 59488 reads in 40469 unique sequences.
    ## Sample 2 - 55671 reads in 37730 unique sequences.
    ## Sample 3 - 55809 reads in 24280 unique sequences.
    ## Sample 4 - 57904 reads in 40362 unique sequences.
    ## Sample 5 - 51474 reads in 34449 unique sequences.
    ## Sample 6 - 46208 reads in 23808 unique sequences.
    ## Sample 7 - 47809 reads in 30583 unique sequences.
    ## Sample 8 - 43756 reads in 28621 unique sequences.
    ## Sample 9 - 52328 reads in 29386 unique sequences.
    ## Sample 10 - 61148 reads in 43736 unique sequences.
    ## Sample 11 - 37318 reads in 24693 unique sequences.
    ## Sample 12 - 48375 reads in 25148 unique sequences.
    ## Sample 13 - 56306 reads in 38273 unique sequences.
    ## Sample 14 - 46415 reads in 30751 unique sequences.
    ## Sample 15 - 49727 reads in 27029 unique sequences.
    ## Sample 16 - 60553 reads in 44981 unique sequences.
    ## Sample 17 - 47777 reads in 35222 unique sequences.
    ## Sample 18 - 46754 reads in 27887 unique sequences.
    ## Sample 19 - 53363 reads in 40288 unique sequences.
    ## Sample 20 - 50535 reads in 42674 unique sequences.
    ## Sample 21 - 35473 reads in 17958 unique sequences.
    ## Sample 22 - 53151 reads in 38810 unique sequences.
    ## Sample 23 - 39760 reads in 30368 unique sequences.
    ## Sample 24 - 45778 reads in 22528 unique sequences.
    ## Sample 25 - 64849 reads in 41018 unique sequences.
    ## Sample 26 - 43317 reads in 32103 unique sequences.
    ## Sample 27 - 52441 reads in 28887 unique sequences.
    ## Sample 28 - 51572 reads in 40900 unique sequences.
    ## Sample 29 - 53088 reads in 36996 unique sequences.
    ## Sample 30 - 45989 reads in 23847 unique sequences.
    ## Sample 31 - 67616 reads in 53594 unique sequences.
    ## Sample 32 - 39556 reads in 29221 unique sequences.
    ## Sample 33 - 67844 reads in 38056 unique sequences.
    ## Sample 34 - 49648 reads in 34721 unique sequences.
    ## Sample 35 - 50940 reads in 35720 unique sequences.
    ## Sample 36 - 46381 reads in 21342 unique sequences.
    ## Sample 37 - 41224 reads in 27355 unique sequences.
    ## Sample 38 - 46724 reads in 31952 unique sequences.
    ## Sample 39 - 48516 reads in 27474 unique sequences.
    ## Sample 40 - 53791 reads in 39060 unique sequences.
    ## Sample 41 - 41310 reads in 29662 unique sequences.
    ## Sample 42 - 45042 reads in 28213 unique sequences.
    ## Sample 43 - 53109 reads in 39664 unique sequences.
    ## Sample 44 - 51035 reads in 37202 unique sequences.
    ## Sample 45 - 44228 reads in 22527 unique sequences.
    ## Sample 46 - 42528 reads in 28968 unique sequences.
    ## Sample 47 - 51526 reads in 37611 unique sequences.
    ## Sample 48 - 51540 reads in 28683 unique sequences.
    ## Sample 49 - 50258 reads in 35275 unique sequences.
    ## Sample 50 - 38602 reads in 29694 unique sequences.
    ## Sample 51 - 41827 reads in 25754 unique sequences.
    ## Sample 52 - 46623 reads in 28523 unique sequences.
    ## Sample 53 - 51037 reads in 30200 unique sequences.
    ## Sample 54 - 46614 reads in 22814 unique sequences.
    ## Sample 55 - 44180 reads in 29612 unique sequences.
    ## Sample 56 - 35142 reads in 25446 unique sequences.
    ## Sample 57 - 59317 reads in 28173 unique sequences.
    ## Sample 58 - 73339 reads in 57767 unique sequences.
    ## Sample 59 - 44672 reads in 26186 unique sequences.
    ## Sample 60 - 32458 reads in 16582 unique sequences.
    ## Sample 61 - 55168 reads in 42979 unique sequences.
    ## Sample 62 - 51005 reads in 35006 unique sequences.
    ## Sample 63 - 37121 reads in 18689 unique sequences.
    ## Sample 64 - 91 reads in 83 unique sequences.
    ## Sample 65 - 524 reads in 486 unique sequences.
    ## Sample 66 - 166 reads in 156 unique sequences.
    ## Sample 67 - 154 reads in 149 unique sequences.
    ## Sample 68 - 169 reads in 153 unique sequences.
    ## Sample 69 - 141 reads in 138 unique sequences.
    ## Sample 70 - 125 reads in 119 unique sequences.
    ## Sample 71 - 95 reads in 92 unique sequences.
    ## Sample 72 - 76 reads in 73 unique sequences.
    ## Sample 73 - 236 reads in 224 unique sequences.
    ## Sample 74 - 50 reads in 49 unique sequences.
    ## Sample 75 - 200 reads in 189 unique sequences.
    ## Sample 76 - 320 reads in 297 unique sequences.
    ## Sample 77 - 117 reads in 111 unique sequences.
    ## Sample 78 - 135 reads in 130 unique sequences.
    ## Sample 79 - 199 reads in 190 unique sequences.
    ## Sample 80 - 94 reads in 83 unique sequences.

``` r
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 1048 sequence variants were inferred from 30565 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

``` r
dadaRs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 715 sequence variants were inferred from 40469 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

``` r
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
```

    ## 39652 paired-reads (in 1328 unique pairings) successfully merged out of 51293 (in 2863 pairings) input.

    ## 36863 paired-reads (in 1188 unique pairings) successfully merged out of 47216 (in 2432 pairings) input.

    ## 49475 paired-reads (in 1432 unique pairings) successfully merged out of 53083 (in 2374 pairings) input.

    ## 37211 paired-reads (in 1462 unique pairings) successfully merged out of 49181 (in 2696 pairings) input.

    ## 34875 paired-reads (in 1315 unique pairings) successfully merged out of 44723 (in 2334 pairings) input.

    ## 39019 paired-reads (in 1159 unique pairings) successfully merged out of 43263 (in 2099 pairings) input.

    ## 34302 paired-reads (in 1089 unique pairings) successfully merged out of 41386 (in 1971 pairings) input.

    ## 31028 paired-reads (in 1147 unique pairings) successfully merged out of 38300 (in 2093 pairings) input.

    ## 42076 paired-reads (in 1773 unique pairings) successfully merged out of 47523 (in 2833 pairings) input.

    ## 36247 paired-reads (in 1288 unique pairings) successfully merged out of 50483 (in 2934 pairings) input.

    ## 25505 paired-reads (in 996 unique pairings) successfully merged out of 31433 (in 1831 pairings) input.

    ## 41355 paired-reads (in 1581 unique pairings) successfully merged out of 45487 (in 2442 pairings) input.

    ## 34075 paired-reads (in 1073 unique pairings) successfully merged out of 46419 (in 2555 pairings) input.

    ## 30515 paired-reads (in 1132 unique pairings) successfully merged out of 39518 (in 2278 pairings) input.

    ## 41449 paired-reads (in 1423 unique pairings) successfully merged out of 47117 (in 2435 pairings) input.

    ## 34594 paired-reads (in 1271 unique pairings) successfully merged out of 48584 (in 2818 pairings) input.

    ## 28738 paired-reads (in 990 unique pairings) successfully merged out of 39441 (in 1958 pairings) input.

    ## 37124 paired-reads (in 1173 unique pairings) successfully merged out of 41733 (in 1949 pairings) input.

    ## 29674 paired-reads (in 985 unique pairings) successfully merged out of 43590 (in 2459 pairings) input.

    ## 23590 paired-reads (in 768 unique pairings) successfully merged out of 38516 (in 2037 pairings) input.

    ## 30439 paired-reads (in 1455 unique pairings) successfully merged out of 33471 (in 2059 pairings) input.

    ## 32112 paired-reads (in 1109 unique pairings) successfully merged out of 44347 (in 2491 pairings) input.

    ## 21503 paired-reads (in 692 unique pairings) successfully merged out of 33582 (in 1974 pairings) input.

    ## 39531 paired-reads (in 1864 unique pairings) successfully merged out of 42808 (in 2617 pairings) input.

    ## 43426 paired-reads (in 1341 unique pairings) successfully merged out of 55542 (in 2721 pairings) input.

    ## 24511 paired-reads (in 805 unique pairings) successfully merged out of 36574 (in 2042 pairings) input.

    ## 42244 paired-reads (in 1723 unique pairings) successfully merged out of 48121 (in 2930 pairings) input.

    ## 29319 paired-reads (in 912 unique pairings) successfully merged out of 42042 (in 2136 pairings) input.

    ## 35600 paired-reads (in 1149 unique pairings) successfully merged out of 46474 (in 2580 pairings) input.

    ## 39789 paired-reads (in 1590 unique pairings) successfully merged out of 43377 (in 2289 pairings) input.

    ## 34317 paired-reads (in 1005 unique pairings) successfully merged out of 55671 (in 2912 pairings) input.

    ## 23421 paired-reads (in 666 unique pairings) successfully merged out of 34659 (in 1733 pairings) input.

    ## 54405 paired-reads (in 2150 unique pairings) successfully merged out of 62513 (in 3782 pairings) input.

    ## 32169 paired-reads (in 1106 unique pairings) successfully merged out of 41673 (in 2313 pairings) input.

    ## 30400 paired-reads (in 1129 unique pairings) successfully merged out of 44632 (in 2498 pairings) input.

    ## 42267 paired-reads (in 1701 unique pairings) successfully merged out of 44452 (in 2471 pairings) input.

    ## 27343 paired-reads (in 937 unique pairings) successfully merged out of 34873 (in 1967 pairings) input.

    ## 31856 paired-reads (in 881 unique pairings) successfully merged out of 40298 (in 1769 pairings) input.

    ## 38140 paired-reads (in 1484 unique pairings) successfully merged out of 44418 (in 2631 pairings) input.

    ## 33096 paired-reads (in 1186 unique pairings) successfully merged out of 44319 (in 2591 pairings) input.

    ## 26442 paired-reads (in 739 unique pairings) successfully merged out of 35598 (in 1666 pairings) input.

    ## 34144 paired-reads (in 1134 unique pairings) successfully merged out of 39705 (in 1993 pairings) input.

    ## 30609 paired-reads (in 967 unique pairings) successfully merged out of 43345 (in 2400 pairings) input.

    ## 32234 paired-reads (in 956 unique pairings) successfully merged out of 45084 (in 2307 pairings) input.

    ## 39068 paired-reads (in 1429 unique pairings) successfully merged out of 42161 (in 2328 pairings) input.

    ## 28914 paired-reads (in 1022 unique pairings) successfully merged out of 36575 (in 1863 pairings) input.

    ## 29857 paired-reads (in 991 unique pairings) successfully merged out of 44590 (in 2309 pairings) input.

    ## 41448 paired-reads (in 1450 unique pairings) successfully merged out of 47084 (in 2519 pairings) input.

    ## 30522 paired-reads (in 1138 unique pairings) successfully merged out of 41761 (in 2563 pairings) input.

    ## 22111 paired-reads (in 654 unique pairings) successfully merged out of 33149 (in 1668 pairings) input.

    ## 32103 paired-reads (in 1211 unique pairings) successfully merged out of 38096 (in 2160 pairings) input.

    ## 35198 paired-reads (in 1057 unique pairings) successfully merged out of 41336 (in 1861 pairings) input.

    ## 38903 paired-reads (in 1095 unique pairings) successfully merged out of 47240 (in 1882 pairings) input.

    ## 41848 paired-reads (in 1264 unique pairings) successfully merged out of 44395 (in 1768 pairings) input.

    ## 29150 paired-reads (in 1057 unique pairings) successfully merged out of 37640 (in 2056 pairings) input.

    ## 20627 paired-reads (in 701 unique pairings) successfully merged out of 30609 (in 1582 pairings) input.

    ## 53120 paired-reads (in 2180 unique pairings) successfully merged out of 56264 (in 2860 pairings) input.

    ## 40354 paired-reads (in 1080 unique pairings) successfully merged out of 59834 (in 2940 pairings) input.

    ## 34172 paired-reads (in 1237 unique pairings) successfully merged out of 40441 (in 2242 pairings) input.

    ## 29611 paired-reads (in 909 unique pairings) successfully merged out of 31209 (in 1180 pairings) input.

    ## 31191 paired-reads (in 973 unique pairings) successfully merged out of 45636 (in 2363 pairings) input.

    ## 33123 paired-reads (in 1057 unique pairings) successfully merged out of 45635 (in 2334 pairings) input.

    ## 31774 paired-reads (in 1377 unique pairings) successfully merged out of 34509 (in 1966 pairings) input.

    ## 33 paired-reads (in 2 unique pairings) successfully merged out of 33 (in 2 pairings) input.

    ## 273 paired-reads (in 13 unique pairings) successfully merged out of 275 (in 14 pairings) input.

    ## 49 paired-reads (in 2 unique pairings) successfully merged out of 68 (in 3 pairings) input.

    ## 58 paired-reads (in 3 unique pairings) successfully merged out of 58 (in 3 pairings) input.

    ## 63 paired-reads (in 6 unique pairings) successfully merged out of 75 (in 8 pairings) input.

    ## 23 paired-reads (in 3 unique pairings) successfully merged out of 23 (in 3 pairings) input.

    ## 40 paired-reads (in 2 unique pairings) successfully merged out of 42 (in 3 pairings) input.

    ## 17 paired-reads (in 1 unique pairings) successfully merged out of 17 (in 1 pairings) input.

    ## 13 paired-reads (in 2 unique pairings) successfully merged out of 13 (in 2 pairings) input.

    ## 43 paired-reads (in 3 unique pairings) successfully merged out of 60 (in 5 pairings) input.

    ## 10 paired-reads (in 1 unique pairings) successfully merged out of 10 (in 1 pairings) input.

    ## 83 paired-reads (in 4 unique pairings) successfully merged out of 83 (in 4 pairings) input.

    ## 129 paired-reads (in 14 unique pairings) successfully merged out of 129 (in 14 pairings) input.

    ## 52 paired-reads (in 3 unique pairings) successfully merged out of 52 (in 3 pairings) input.

    ## 28 paired-reads (in 1 unique pairings) successfully merged out of 32 (in 2 pairings) input.

    ## 57 paired-reads (in 2 unique pairings) successfully merged out of 57 (in 2 pairings) input.

    ## 55 paired-reads (in 4 unique pairings) successfully merged out of 55 (in 4 pairings) input.

``` r
# Inspect the merger data.frame from the first sample
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                                                               sequence
    ## 1 GTGCCAGCCGCCGCGGTAATACGTAGGCAGCGAGCGTTGTTCGGAGTTACTGGGCGTAAAGGGTGTGTAGGCGGTTGTTTAAGTTTGGTGTGAAATCTCCCGGCTCAACTGGGAGGGTGCGCCGAATACTGAGCGACTAGAGTGCGGGAGAGGAAAGTGGAATTCCTGGTGTAGCGGTGAAATGCGTAGATATCAGGAGGAACACCGGTGGTGTAGACGGCTTTCTGGACCGTAACTGACGCTGAGACACGAAAGCGTGGGTAGCAAACAGGATTAGAAACCCCCGTAGTCC
    ## 2 GTGTCAGCCGCCGCGGTAATACGAAGGGGGCTAGCGTTGCTCGGAATTACTGGGCGTAAAGCGCACGTAGGCGGCTTTCTAAGTCGGGGGTGAAATCCTGGAGCTCAACTCCAGAACTGCCTTCGATACTGGAGAGCTTGAGTCCGGGAGAGGTGAGTGGAACTGCGAGTGTAGAGGTGAAATTCGTAGATATTCGCAAGAACACCAGTGGCGAAGGCGGCTCACTGGCCCGGTACTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGGATTAGATACCCCCGTAGTCC
    ## 3 GTGCCAGCCGCCGCGGTAATACGGAGGGAGCTAGCGTTGTTCGGAATTACTGGGCGTAAAGCGCGCGTAGGCGGTTACTCAAGTCAGAGGTGAAAGCCCGGGGCTCAACCCCGGAACTGCCTTTGAAACTAGGTAACTAGAATCTTGGAGAGGTCAGTGGAATTCCGAGTGTAGAGGTGAAATTCGTAGATATTCGGAAGAACACCAGTGGCGAAGGCGACTGACTGGACAAGTATTGACGCTGAGGTGCGAAAGCGTGGGGAGCAAACAGGATTAGAAACCCCCGTAGTCC
    ## 5 GTGTCAGCAGCCGCGGTAATACGGAGGATCCAAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTATTAAGTCAGGGGTGAAAGACGGTAGCTTAACTATCGCAGTGCCTTTGATACTGATAGGCTTGAATGTACTTGAGGTAGGCGGAATGTGACAAGTAGCGGTGAAATGCATAGATATGTCACAGAACACCAATTGCGAAGGCAGCTTACTAAAGTATGATTGACGCTGAGGCACGAAAGCGTGGGGATCAAACAGGATTAGAAACCCCGGTAGTCC
    ## 6 GTGCCAGCAGCCGCGGTAATACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGATTAATAAGTCAGTGGTGAAAACCTTCAGCTTAACTGGAGACTTGCCATTGATACTGTTAGTCTTGAGTACGGTCAAGGTAGGCGGAATGTGTAATGTAGCGGTGAAATGCTTAGATATTACACAGAACACCGATTGCGAAGGCAGCTTACTGGGCCATTACTGACGCTGATGCACGAAAGCGTGGGGAGCGAACAGGATTAGATACCCCCGTAGTCC
    ## 7 GTGTCAGCAGCCGCGGTAATACGAAGGGGGCTAGCGTTGTTCGGAATTACTGGGCGTAAAGCGCGCGCAGGCGGTCTTCCAAGTCAGTGGTGAAAGCCCGGAGCTCAACTCCGGAACTGCCATTGAAACTGTGAGACTTGAGTATGAGAGAGGTGAGTGGAATTCCCAGTGTAGAGGTGAAATTCGTAGATATTGGGAAGAACACCGGTGGCGAAGGCGGCTCACTGGCTCATTACTGACGCTCAGGCGCGACAGCGTGGGGATCAAACAGGATTAGAAACCCGCGTAGTCC
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1       190     122      46    206         0      0      1   TRUE
    ## 2       163      75      43    206         0      0      1   TRUE
    ## 3       142     285      62    206         0      0      1   TRUE
    ## 5       131     101     317    206         0      0      1   TRUE
    ## 6       117      62      35    206         0      0      1   TRUE
    ## 7       114     342     532    206         0      0      1   TRUE

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]    80 41246

``` r
# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
```

    ## 
    ##   249   251   252   253   254   255   256   257   258   259   260   261   262 
    ##     1     2     1     1     1     6     2     3     2     7   281   119    62 
    ##   263   264   265   266   267   268   269   270   273   274   275   276   277 
    ##     6     2     6    14     5     3     4     9     1     1     2     4     1 
    ##   279   280   281   282   284   285   286   287   288   289   290   291   292 
    ##     4     2     1     2     1     1     7     9    12   100   105   483 36870 
    ##   293   294   295   296   297   298   299   300   301   302   303   304   307 
    ##  2030   160    22    35     6     9    11    16    11     8     2     2     1 
    ##   311   313   314   315   316   317   318   319   320   322   323   324   325 
    ##     2     2     2     1     2     2     3     4     1     1     1     5     4 
    ##   326   328   329   330   334   335   337   338   339   341   343   346   349 
    ##     1     2     1     1     1     2     2     1     1     2     1     1     1 
    ##   353   355   356   359   362   363   364   365   366   367   368   370   373 
    ##     1     5     3     2     1     3     1    37     4     1     1     5     1 
    ##   375   378   380   382   383   385   386   387   388   391   392   393   394 
    ##     1     1     1     1     1     3     1     4     2     1     1     1     5 
    ##   399   400   401   403   404   405   410   412   413   416   417   421   430 
    ##     2     1     2     1     6     1     2    20     3     1     3     1     1 
    ##   432   433   434   436   437   443   445   446   448   449   450   451   452 
    ##     3    13     2     1     1     2     1     3     1     1     3     2     1 
    ##   453   454   455   456   457   458   459   460   461   462   463   465   466 
    ##     1    12    11    37    19    70   254   118     6     3     1     3     8 
    ##   467   468   469   470   471   472   474   477   479   480   481   484 
    ##     3     3     1     4     5     1     1    11     1     1     2     1

- enlever les chimères :

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 15839 bimeras out of 41246 input sequences.

``` r
dim(seqtab.nochim)
```

    ## [1]    80 25407

``` r
sum(seqtab.nochim)/sum(seqtab)
```

    ## [1] 0.6855106

récapitulatif des données :

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

    ##            input filtered denoisedF denoisedR merged nonchim
    ## ERR8056032 71083    59488     54449     53102  39652   28844
    ## ERR8056033 67848    55671     50666     48597  36863   26001
    ## ERR8056034 64777    55809     54353     53569  49475   26375
    ## ERR8056035 67435    57904     52577     51117  37211   26760
    ## ERR8056036 59457    51474     47593     46272  34875   24385
    ## ERR8056037 55602    46208     44420     43879  39019   25589

assignation de la taxonomie :

``` r
# Attribution taxonomique des ASV
taxa <- assignTaxonomy( seqtab.nochim,
  "data/taxonomy/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = TRUE)

# Examiner les résultats
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)
```

    ##      Kingdom    Phylum           Class                 Order            
    ## [1,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Pseudomonadales"
    ## [2,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Pseudomonadales"
    ## [3,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Pseudomonadales"
    ## [4,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Pseudomonadales"
    ## [5,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Burkholderiales"
    ## [6,] "Bacteria" "Pseudomonadota" "Gammaproteobacteria" "Pseudomonadales"
    ##      Family             Genus        
    ## [1,] "Pseudomonadaceae" "Pseudomonas"
    ## [2,] "Pseudomonadaceae" "Pseudomonas"
    ## [3,] "Pseudomonadaceae" "Pseudomonas"
    ## [4,] "Pseudomonadaceae" "Pseudomonas"
    ## [5,] "Oxalobacteraceae" "Duganella"  
    ## [6,] "Pseudomonadaceae" "Pseudomonas"

–\> vérification entre l’assignation taxonomique attribué par silva et
celle présente dans l’article :

``` r
# Abondance totale de chaque ASV
abondances <- colSums(seqtab.nochim)

# Associer les abondances aux phylums
abondances_phylum <- tapply(abondances, taxa[, "Phylum"],sum)

pourcentages_phylum <- 100 * abondances_phylum /sum(abondances_phylum)

# Afficher les 10 phylums dominants
round(head(sort(pourcentages_phylum, decreasing = TRUE), 10), 2)
```

    ##          Pseudomonadota            Bacteroidota          Actinomycetota 
    ##                   57.82                   10.17                    9.30 
    ##               Bacillota         Acidobacteriota           Chloroflexota 
    ##                    4.26                    3.53                    2.66 
    ## Thermodesulfobacteriota       Verrucomicrobiota         Cyanobacteriota 
    ##                    1.81                    1.35                    1.14 
    ##        Campylobacterota 
    ##                    0.95

Dans l’article de Vinedall 2023, le phylum le plus présent est le phylum
proteobacteria. Après recherche complémentaire, les Pseudomonata
présentent à 57.81% correspondent au phylum des Proteobacteria (nouveau
nom des Protéobacteria depuis 2021)

au cas où :

``` r
# Créer le dossier des résultats
dir.create("results", showWarnings = FALSE)

# Sauvegarder la table d'ASV sans chimères
saveRDS(seqtab.nochim, "results/seqtab_nochim.rds")

# Sauvegarder les assignations taxonomiques
saveRDS(taxa, "results/taxa.rds")
```

PHYLOSEQ :

``` r
library(phyloseq); packageVersion("phyloseq")
```

    ## [1] '1.56.0'

``` r
library(Biostrings); packageVersion("Biostrings")
```

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

    ## [1] '2.80.2'

``` r
library(ggplot2); packageVersion("ggplot2")
```

    ## [1] '4.0.5'

``` r
theme_set(theme_bw())
```

Importation des métadonnées : Les données proviennent du site NCBI mais
également d’une des annexes disponible dans l’article afin d’obtenir les
données concernant les facteurs environnementaux. les facteurs
environnementaux : - Localisation (en dehors ou dans la zone
d’exclusion) - Radioactivité - pH - Température - Matière totale
dissoute - Conductivité

``` r
#Données issues de NCBI : 
metadata <- read.csv("data/Metadata.csv", check.names = FALSE, stringsAsFactors = FALSE)

#Données issues d'une des annexes de l'article : 
library(readxl)
env_data <- read_excel("data/ANNEXE_RADIO.xlsx", sheet = "Table_S1", skip = 2)
```

assignation des séquences aux bonnes métadonnées.

``` r
samples.out <- rownames(seqtab.nochim)

stopifnot(!anyDuplicated(metadata$Run))

stopifnot(all(samples.out %in% metadata$Run))

samdf <- metadata[
  match(samples.out, metadata$Run),
  ,
  drop = FALSE
]

# Définir les identifiants comme noms de lignes
rownames(samdf) <- samples.out

# Vérifier les associations
head(samdf[, c("Run", "experimental_factor", "sample_name")])
```

    ##                   Run experimental_factor sample_name
    ## ERR8056032 ERR8056032            Sediment        M1_B
    ## ERR8056033 ERR8056033                Soil        M1_S
    ## ERR8056034 ERR8056034               Water        M1_W
    ## ERR8056035 ERR8056035            Sediment        M2_B
    ## ERR8056036 ERR8056036                Soil        M2_S
    ## ERR8056037 ERR8056037               Water        M2_W

``` r
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE),  sample_data(samdf), tax_table(taxa))
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 25407 taxa and 80 samples ]
    ## sample_data() Sample Data:       [ 80 samples by 55 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 25407 taxa by 6 taxonomic ranks ]

``` r
dna <- Biostrings::DNAStringSet(taxa_names(ps))

names(dna) <- taxa_names(ps)

ps2 <- merge_phyloseq(ps, dna)

taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))

ps2
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 25407 taxa and 80 samples ]
    ## sample_data() Sample Data:       [ 80 samples by 55 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 25407 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 25407 reference sequences ]

``` r
# Conserver uniquement les échantillons environnementaux
# sans modifier l'objet original contenant les blancs
ps.env <- subset_samples(
  ps,
  experimental_factor %in% c("Water", "Soil", "Sediment")
)

# Vérifier le nombre d'échantillons
nsamples(ps.env)
```

    ## [1] 63

``` r
# Visualiser la diversité alpha selon le milieu
plot_richness(
  ps.env,
  x = "experimental_factor",
  measures = c("Shannon", "Simpson"),
  color = "experimental_factor"
)
```

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](main_files/figure-gfm/unnamed-chunk-27-1.png)<!-- -->
