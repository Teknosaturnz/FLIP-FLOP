R Notebook
================

``` r
# 1. Localiser le fichier ENA
fichier_ena <- list.files(
  "data",
  pattern = "\\.sh$",
  full.names = TRUE
)

# 2. Lire le fichier
lignes <- readLines(fichier_ena)

# 3. Extraire les liens de téléchargement
urls <- grep("ftp://", lignes, value = TRUE)

urls <- sub(".*(ftp://[^[:space:]]+).*", "\\1", urls)

# 4. Nettoyer les liens
urls <- gsub("\\\\_", "_", urls)

# 5. Remplacer FTP par HTTPS
urls <- sub("^ftp://", "https://", urls)

# 6. Vérifier les résultats
length(urls)
```

    ## [1] 160

``` r
head(urls)
```

    ## [1] "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR805/006/ERR8056066/ERR8056066_1.fastq.gz"
    ## [2] "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR805/000/ERR8056090/ERR8056090_2.fastq.gz"
    ## [3] "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR805/007/ERR8056037/ERR8056037_2.fastq.gz"
    ## [4] "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR805/007/ERR8056107/ERR8056107_2.fastq.gz"
    ## [5] "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR805/001/ERR8056071/ERR8056071_2.fastq.gz"
    ## [6] "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR805/005/ERR8056085/ERR8056085_1.fastq.gz"

``` r
# Créer un dossier pour les séquences FASTQ
dir.create("data/fastq", showWarnings = FALSE)
```

``` r
# Augmenter le délai autorisé pour les téléchargements
options(timeout = 3600)

# Télécharger les 160 fichiers FASTQ
for (i in seq_along(urls)) {

  url <- urls[i]

  nom <- basename(url)

  destination <- file.path("data/fastq", nom)

  # Ne pas retélécharger un fichier déjà présent
  if (file.exists(destination) &&
      file.size(destination) > 0) {
    message("Déjà présent : ", nom)
    next
  }

  # Utiliser un fichier temporaire
  temporaire <- paste0(destination, ".part")

  message("Téléchargement ", i, "/", length(urls),
          " : ", nom)

  resultat <- tryCatch(
    download.file(
      url,
      destfile = temporaire,
      method = "libcurl",
      mode = "wb",
      quiet = FALSE
    ),
    error = function(e) {
      message("Erreur : ", conditionMessage(e))
      return(1)
    }
  )

  # Enregistrer uniquement les téléchargements réussis
  if (identical(resultat, 0L) &&
      file.exists(temporaire) &&
      file.size(temporaire) > 0) {

    file.rename(temporaire, destination)

  } else {
    message("Échec du téléchargement : ", nom)
    if (file.exists(temporaire)) {
      file.remove(temporaire)
    }
  }
}
```

    ## Déjà présent : ERR8056066_1.fastq.gz

    ## Déjà présent : ERR8056090_2.fastq.gz

    ## Déjà présent : ERR8056037_2.fastq.gz

    ## Déjà présent : ERR8056107_2.fastq.gz

    ## Déjà présent : ERR8056071_2.fastq.gz

    ## Déjà présent : ERR8056085_1.fastq.gz

    ## Déjà présent : ERR8056100_1.fastq.gz

    ## Déjà présent : ERR8056056_2.fastq.gz

    ## Déjà présent : ERR8056053_1.fastq.gz

    ## Déjà présent : ERR8056094_2.fastq.gz

    ## Déjà présent : ERR8056089_1.fastq.gz

    ## Déjà présent : ERR8056104_1.fastq.gz

    ## Déjà présent : ERR8056075_2.fastq.gz

    ## Déjà présent : ERR8056034_1.fastq.gz

    ## Déjà présent : ERR8056072_1.fastq.gz

    ## Déjà présent : ERR8056043_2.fastq.gz

    ## Déjà présent : ERR8056079_2.fastq.gz

    ## Déjà présent : ERR8056108_1.fastq.gz

    ## Déjà présent : ERR8056038_1.fastq.gz

    ## Déjà présent : ERR8056098_2.fastq.gz

    ## Déjà présent : ERR8056040_1.fastq.gz

    ## Déjà présent : ERR8056046_2.fastq.gz

    ## Déjà présent : ERR8056110_1.fastq.gz

    ## Déjà présent : ERR8056075_1.fastq.gz

    ## Déjà présent : ERR8056056_1.fastq.gz

    ## Déjà présent : ERR8056100_2.fastq.gz

    ## Déjà présent : ERR8056065_2.fastq.gz

    ## Déjà présent : ERR8056061_2.fastq.gz

    ## Déjà présent : ERR8056090_1.fastq.gz

    ## Déjà présent : ERR8056094_1.fastq.gz

    ## Déjà présent : ERR8056080_2.fastq.gz

    ## Déjà présent : ERR8056079_1.fastq.gz

    ## Déjà présent : ERR8056044_1.fastq.gz

    ## Déjà présent : ERR8056084_2.fastq.gz

    ## Déjà présent : ERR8056063_1.fastq.gz

    ## Déjà présent : ERR8056069_2.fastq.gz

    ## Déjà présent : ERR8056098_1.fastq.gz

    ## Déjà présent : ERR8056088_2.fastq.gz

    ## Déjà présent : ERR8056104_2.fastq.gz

    ## Déjà présent : ERR8056034_2.fastq.gz

    ## Déjà présent : ERR8056048_1.fastq.gz

    ## Déjà présent : ERR8056055_2.fastq.gz

    ## Déjà présent : ERR8056106_2.fastq.gz

    ## Déjà présent : ERR8056036_2.fastq.gz

    ## Déjà présent : ERR8056033_1.fastq.gz

    ## Déjà présent : ERR8056103_1.fastq.gz

    ## Déjà présent : ERR8056070_2.fastq.gz

    ## Déjà présent : ERR8056074_2.fastq.gz

    ## Déjà présent : ERR8056082_1.fastq.gz

    ## Déjà présent : ERR8056086_1.fastq.gz

    ## Déjà présent : ERR8056067_1.fastq.gz

    ## Déjà présent : ERR8056071_1.fastq.gz

    ## Déjà présent : ERR8056059_2.fastq.gz

    ## Déjà présent : ERR8056093_2.fastq.gz

    ## Déjà présent : ERR8056040_2.fastq.gz

    ## Déjà présent : ERR8056044_2.fastq.gz

    ## Déjà présent : ERR8056078_2.fastq.gz

    ## Déjà présent : ERR8056097_2.fastq.gz

    ## Déjà présent : ERR8056052_1.fastq.gz

    ## Déjà présent : ERR8056037_1.fastq.gz

    ## Déjà présent : ERR8056110_2.fastq.gz

    ## Déjà présent : ERR8056107_1.fastq.gz

    ## Déjà présent : ERR8056057_1.fastq.gz

    ## Déjà présent : ERR8056045_2.fastq.gz

    ## Déjà présent : ERR8056083_2.fastq.gz

    ## Déjà présent : ERR8056091_1.fastq.gz

    ## Déjà présent : ERR8056076_1.fastq.gz

    ## Déjà présent : ERR8056049_2.fastq.gz

    ## Déjà présent : ERR8056064_2.fastq.gz

    ## Déjà présent : ERR8056062_1.fastq.gz

    ## Déjà présent : ERR8056050_2.fastq.gz

    ## Déjà présent : ERR8056081_1.fastq.gz

    ## Déjà présent : ERR8056095_1.fastq.gz

    ## Déjà présent : ERR8056068_2.fastq.gz

    ## Déjà présent : ERR8056087_2.fastq.gz

    ## Déjà présent : ERR8056043_1.fastq.gz

    ## Déjà présent : ERR8056101_2.fastq.gz

    ## Déjà présent : ERR8056035_2.fastq.gz

    ## Déjà présent : ERR8056105_2.fastq.gz

    ## Déjà présent : ERR8056047_1.fastq.gz

    ## Déjà présent : ERR8056099_1.fastq.gz

    ## Déjà présent : ERR8056032_1.fastq.gz

    ## Déjà présent : ERR8056054_2.fastq.gz

    ## Déjà présent : ERR8056102_1.fastq.gz

    ## Déjà présent : ERR8056049_1.fastq.gz

    ## Déjà présent : ERR8056068_1.fastq.gz

    ## Déjà présent : ERR8056039_2.fastq.gz

    ## Déjà présent : ERR8056109_2.fastq.gz

    ## Déjà présent : ERR8056083_1.fastq.gz

    ## Déjà présent : ERR8056073_2.fastq.gz

    ## Déjà présent : ERR8056058_2.fastq.gz

    ## Déjà présent : ERR8056036_1.fastq.gz

    ## Déjà présent : ERR8056070_1.fastq.gz

    ## Déjà présent : ERR8056077_2.fastq.gz

    ## Déjà présent : ERR8056087_1.fastq.gz

    ## Déjà présent : ERR8056060_2.fastq.gz

    ## Déjà présent : ERR8056055_1.fastq.gz

    ## Déjà présent : ERR8056096_2.fastq.gz

    ## Déjà présent : ERR8056092_2.fastq.gz

    ## Déjà présent : ERR8056051_1.fastq.gz

    ## Déjà présent : ERR8056106_1.fastq.gz

    ## Déjà présent : ERR8056111_2.fastq.gz

    ## Déjà présent : ERR8056041_2.fastq.gz

    ## Déjà présent : ERR8056063_2.fastq.gz

    ## Déjà présent : ERR8056039_1.fastq.gz

    ## Déjà présent : ERR8056109_1.fastq.gz

    ## Déjà présent : ERR8056058_1.fastq.gz

    ## Déjà présent : ERR8056082_2.fastq.gz

    ## Déjà présent : ERR8056048_2.fastq.gz

    ## Déjà présent : ERR8056077_1.fastq.gz

    ## Déjà présent : ERR8056073_1.fastq.gz

    ## Déjà présent : ERR8056092_1.fastq.gz

    ## Déjà présent : ERR8056067_2.fastq.gz

    ## Déjà présent : ERR8056051_2.fastq.gz

    ## Déjà présent : ERR8056096_1.fastq.gz

    ## Déjà présent : ERR8056080_1.fastq.gz

    ## Déjà présent : ERR8056046_1.fastq.gz

    ## Déjà présent : ERR8056042_1.fastq.gz

    ## Déjà présent : ERR8056061_1.fastq.gz

    ## Déjà présent : ERR8056086_2.fastq.gz

    ## Déjà présent : ERR8056032_2.fastq.gz

    ## Déjà présent : ERR8056102_2.fastq.gz

    ## Déjà présent : ERR8056089_2.fastq.gz

    ## Déjà présent : ERR8056101_1.fastq.gz

    ## Déjà présent : ERR8056065_1.fastq.gz

    ## Déjà présent : ERR8056091_2.fastq.gz

    ## Déjà présent : ERR8056038_2.fastq.gz

    ## Déjà présent : ERR8056108_2.fastq.gz

    ## Déjà présent : ERR8056050_1.fastq.gz

    ## Déjà présent : ERR8056053_2.fastq.gz

    ## Déjà présent : ERR8056069_1.fastq.gz

    ## Déjà présent : ERR8056057_2.fastq.gz

    ## Déjà présent : ERR8056084_1.fastq.gz

    ## Déjà présent : ERR8056072_2.fastq.gz

    ## Déjà présent : ERR8056042_2.fastq.gz

    ## Déjà présent : ERR8056035_1.fastq.gz

    ## Déjà présent : ERR8056105_1.fastq.gz

    ## Déjà présent : ERR8056076_2.fastq.gz

    ## Déjà présent : ERR8056088_1.fastq.gz

    ## Déjà présent : ERR8056095_2.fastq.gz

    ## Déjà présent : ERR8056054_1.fastq.gz

    ## Déjà présent : ERR8056081_2.fastq.gz

    ## Déjà présent : ERR8056093_1.fastq.gz

    ## Déjà présent : ERR8056074_1.fastq.gz

    ## Déjà présent : ERR8056099_2.fastq.gz

    ## Déjà présent : ERR8056041_1.fastq.gz

    ## Déjà présent : ERR8056111_1.fastq.gz

    ## Déjà présent : ERR8056059_1.fastq.gz

    ## Déjà présent : ERR8056066_2.fastq.gz

    ## Déjà présent : ERR8056047_2.fastq.gz

    ## Déjà présent : ERR8056062_2.fastq.gz

    ## Déjà présent : ERR8056085_2.fastq.gz

    ## Déjà présent : ERR8056097_1.fastq.gz

    ## Déjà présent : ERR8056078_1.fastq.gz

    ## Déjà présent : ERR8056052_2.fastq.gz

    ## Déjà présent : ERR8056060_1.fastq.gz

    ## Déjà présent : ERR8056064_1.fastq.gz

    ## Déjà présent : ERR8056033_2.fastq.gz

    ## Déjà présent : ERR8056045_1.fastq.gz

    ## Déjà présent : ERR8056103_2.fastq.gz

vérification si tout est bien téléchargé

``` r
# Lister les FASTQ téléchargés
fastq <- list.files(
  "data/fastq",
  pattern = "\\.fastq.gz$",
  full.names = TRUE
)

# Nombre de fichiers
length(fastq)
```

    ## [1] 160

``` r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("dada2", version = "3.24")
```

    ## Bioconductor version 3.24 (BiocManager 1.30.28), R 4.6.2 (2026-10-29 ucrt)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'dada2'

    ## Warning in .available.both(repos, method, ...): Some listed binary packages
    ## have no source

    ## Installation paths not writeable, unable to update packages
    ##   path: C:/Program Files/R/R-4.6.2/library
    ##   packages:
    ##     boot, class, cluster, KernSmooth, lattice, MASS, Matrix, mgcv, nlme, nnet,
    ##     rpart, survival

    ## Old packages: 'cli', 'digest', 'fastmap', 'htmltools', 'rlang', 'xfun', 'yaml'
