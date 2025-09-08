RNA-Seq differential expression using DESeq2
================

## Introduction

This is my first attempt at using the DESeq2 package in R. I chose a
paper (<https://europepmc.org/article/MED/34028587#figures-and-tables>)
and reproduced their results from the raw counts data. This projects
allowed me to develop my data wrangling, analytical and visualisation
skills.

``` r
# Setup
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")
```

    ## Bioconductor version 3.18 (BiocManager 1.30.26), R 4.3.1 (2023-06-16)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'DESeq2'

    ## Old packages: 'boot', 'broom', 'cards', 'cardx', 'collections', 'curl',
    ##   'effects', 'evaluate', 'gargle', 'googlesheets4', 'gtsummary', 'insight',
    ##   'mgcv', 'purrr', 'ragg', 'RcppArmadillo', 'roxygen2', 'rprojroot', 'rvest',
    ##   'stringr', 'survey', 'textshaping', 'V8', 'waldo', 'xfun', 'xml2'

``` r
library(DESeq2)
```

    ## Warning: package 'DESeq2' was built under R version 4.3.3

    ## Loading required package: S4Vectors

    ## Warning: package 'S4Vectors' was built under R version 4.3.2

    ## Loading required package: stats4

    ## Loading required package: BiocGenerics

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, intersect, is.unsorted, lapply, Map, mapply,
    ##     match, mget, order, paste, pmax, pmax.int, pmin, pmin.int,
    ##     Position, rank, rbind, Reduce, rownames, sapply, setdiff, sort,
    ##     table, tapply, union, unique, unsplit, which.max, which.min

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## Loading required package: GenomicRanges

    ## Loading required package: GenomeInfoDb

    ## Warning: package 'GenomeInfoDb' was built under R version 4.3.3

    ## Loading required package: SummarizedExperiment

    ## Warning: package 'SummarizedExperiment' was built under R version 4.3.2

    ## Loading required package: MatrixGenerics

    ## Loading required package: matrixStats

    ## Warning: package 'matrixStats' was built under R version 4.3.3

    ## 
    ## Attaching package: 'MatrixGenerics'

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
    ##     colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
    ##     colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
    ##     colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
    ##     colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
    ##     colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
    ##     colWeightedMeans, colWeightedMedians, colWeightedSds,
    ##     colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
    ##     rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
    ##     rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
    ##     rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
    ##     rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
    ##     rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
    ##     rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
    ##     rowWeightedSds, rowWeightedVars

    ## Loading required package: Biobase

    ## Welcome to Bioconductor
    ## 
    ##     Vignettes contain introductory material; view with
    ##     'browseVignettes()'. To cite Bioconductor, see
    ##     'citation("Biobase")', and for packages 'citation("pkgname")'.

    ## 
    ## Attaching package: 'Biobase'

    ## The following object is masked from 'package:MatrixGenerics':
    ## 
    ##     rowMedians

    ## The following objects are masked from 'package:matrixStats':
    ## 
    ##     anyMissing, rowMedians

## Import Data

``` r
# Download raw counts
counts = read.delim("https://www.ebi.ac.uk/gxa/experiments-content/E-MTAB-10478/resources/DifferentialSecondaryDataFiles.RnaSeq/raw-counts")
head(counts)
```

    ##              Gene.ID Gene.Name ERR5924829 ERR5924830 ERR5924831 ERR5924832
    ## 1 ENSRNOG00000000001      Arsj         22         14          6         13
    ## 2 ENSRNOG00000000007      Gad1          0          0          0          0
    ## 3 ENSRNOG00000000008      Alx4          0          0          0          0
    ## 4 ENSRNOG00000000009    Tmco5b          0          0          0          0
    ## 5 ENSRNOG00000000010     Cbln1          0          0          0          0
    ## 6 ENSRNOG00000000012     Tcf15          3          0          5          4
    ##   ERR5924833 ERR5924834 ERR5924835 ERR5924836 ERR5924837 ERR5924838 ERR5924839
    ## 1          8          7          7         14          3         10          4
    ## 2          0          0          0          0          0          0          0
    ## 3          0          0          0          0          0          0          0
    ## 4          0          0          0          0          0          0          0
    ## 5          0          0          0          0          0          0          0
    ## 6          4          0          2          7          3          4          3
    ##   ERR5924840 ERR5924841 ERR5924842 ERR5924843 ERR5924844 ERR5924845 ERR5924846
    ## 1          4          0          5          6          4          4          4
    ## 2          0          0          0          0          0          0          2
    ## 3          0          0          0          0          0          0          0
    ## 4          0          0          0          0          0          0          0
    ## 5          2          0          0          2          0          0          0
    ## 6          7         12          1          0          4          3          4
    ##   ERR5924847 ERR5924848 ERR5924849 ERR5924850 ERR5924851 ERR5924852 ERR5924853
    ## 1          5          5          5          9          5          4         12
    ## 2          0          0          2          0          0          0          0
    ## 3          0          0          1          0          0          0          0
    ## 4          0          0          0          0          0          0          0
    ## 5          0          0          0          0          0          0          0
    ## 6          5          0          2          1          8          3          1
    ##   ERR5924854 ERR5924855 ERR5924856 ERR5924857 ERR5924858 ERR5924859 ERR5924860
    ## 1         17         13         13         10          4         14         14
    ## 2          0          0          0          0          0          0          0
    ## 3          0          0          0          0          0          0          0
    ## 4          0          0          0          0          0          0          0
    ## 5          0          0          0          0          0          0          0
    ## 6          2          0          4          4          4          3          4
    ##   ERR5924861 ERR5924862 ERR5924863 ERR5924864 ERR5924865 ERR5924866 ERR5924867
    ## 1          2          4          4          2          9          5          2
    ## 2          0          0          0          0          0          0          0
    ## 3          0          0          0          0          2          0          0
    ## 4          0          0          0          0          0          0          0
    ## 5          0          0          0          0          0          0          0
    ## 6          1          4          0          3          1          0          1
    ##   ERR5924868 ERR5924869 ERR5924870 ERR5924871 ERR5924872 ERR5924873 ERR5924874
    ## 1          7         11          7         15         14          7          7
    ## 2          0          0          0          2          1          3          0
    ## 3          0          0          1          0          0          0          0
    ## 4          0          0          0          0          0          0          0
    ## 5          0          0          0          0          0          0          0
    ## 6          1          2          4          2          2          0          2
    ##   ERR5924875 ERR5924876
    ## 1         15          8
    ## 2          0          2
    ## 3          0          0
    ## 4          0          0
    ## 5          0          0
    ## 6          2          2

``` r
# Download metadata
metadata = read.delim("https://www.ebi.ac.uk/gxa/experiments-content/E-MTAB-10478/resources/ExperimentDesignFile.RnaSeq/experiment-design")
head(metadata)
```

    ##          Run Sample.Characteristic.age.
    ## 1 ERR5924829                    24 week
    ## 2 ERR5924830                    24 week
    ## 3 ERR5924831                    24 week
    ## 4 ERR5924832                    24 week
    ## 5 ERR5924833                    24 week
    ## 6 ERR5924834                    24 week
    ##   Sample.Characteristic.Ontology.Term.age.
    ## 1                                       NA
    ## 2                                       NA
    ## 3                                       NA
    ## 4                                       NA
    ## 5                                       NA
    ## 6                                       NA
    ##   Sample.Characteristic.developmental.stage.
    ## 1                                      adult
    ## 2                                      adult
    ## 3                                      adult
    ## 4                                      adult
    ## 5                                      adult
    ## 6                                      adult
    ##   Sample.Characteristic.Ontology.Term.developmental.stage.
    ## 1                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 2                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 3                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 4                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 5                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 6                     http://www.ebi.ac.uk/efo/EFO_0001272
    ##   Sample.Characteristic.disease. Sample.Characteristic.Ontology.Term.disease.
    ## 1                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 2                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 3                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 4                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 5                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 6                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ##   Sample.Characteristic.genotype. Sample.Characteristic.Ontology.Term.genotype.
    ## 1              wild type genotype                                            NA
    ## 2              wild type genotype                                            NA
    ## 3              wild type genotype                                            NA
    ## 4              wild type genotype                                            NA
    ## 5              wild type genotype                                            NA
    ## 6              wild type genotype                                            NA
    ##   Sample.Characteristic.individual.
    ## 1                               228
    ## 2                               228
    ## 3                               228
    ## 4                               228
    ## 5                               229
    ## 6                               229
    ##   Sample.Characteristic.Ontology.Term.individual.
    ## 1                                              NA
    ## 2                                              NA
    ## 3                                              NA
    ## 4                                              NA
    ## 5                                              NA
    ## 6                                              NA
    ##   Sample.Characteristic.organism.
    ## 1               Rattus norvegicus
    ## 2               Rattus norvegicus
    ## 3               Rattus norvegicus
    ## 4               Rattus norvegicus
    ## 5               Rattus norvegicus
    ## 6               Rattus norvegicus
    ##    Sample.Characteristic.Ontology.Term.organism.
    ## 1 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 2 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 3 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 4 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 5 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 6 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ##   Sample.Characteristic.organism.part.
    ## 1                               kidney
    ## 2                               kidney
    ## 3                               kidney
    ## 4                               kidney
    ## 5                               kidney
    ## 6                               kidney
    ##   Sample.Characteristic.Ontology.Term.organism.part. Sample.Characteristic.sex.
    ## 1      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 2      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 3      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 4      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 5      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 6      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ##      Sample.Characteristic.Ontology.Term.sex. Sample.Characteristic.strain.
    ## 1 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 2 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 3 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 4 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 5 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 6 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ##   Sample.Characteristic.Ontology.Term.strain. Factor.Value.genotype.
    ## 1                                          NA     wild type genotype
    ## 2                                          NA     wild type genotype
    ## 3                                          NA     wild type genotype
    ## 4                                          NA     wild type genotype
    ## 5                                          NA     wild type genotype
    ## 6                                          NA     wild type genotype
    ##   Factor.Value.Ontology.Term.genotype. Analysed
    ## 1                                   NA      Yes
    ## 2                                   NA      Yes
    ## 3                                   NA      Yes
    ## 4                                   NA      Yes
    ## 5                                   NA      Yes
    ## 6                                   NA      Yes

``` r
colnames(counts)
```

    ##  [1] "Gene.ID"    "Gene.Name"  "ERR5924829" "ERR5924830" "ERR5924831"
    ##  [6] "ERR5924832" "ERR5924833" "ERR5924834" "ERR5924835" "ERR5924836"
    ## [11] "ERR5924837" "ERR5924838" "ERR5924839" "ERR5924840" "ERR5924841"
    ## [16] "ERR5924842" "ERR5924843" "ERR5924844" "ERR5924845" "ERR5924846"
    ## [21] "ERR5924847" "ERR5924848" "ERR5924849" "ERR5924850" "ERR5924851"
    ## [26] "ERR5924852" "ERR5924853" "ERR5924854" "ERR5924855" "ERR5924856"
    ## [31] "ERR5924857" "ERR5924858" "ERR5924859" "ERR5924860" "ERR5924861"
    ## [36] "ERR5924862" "ERR5924863" "ERR5924864" "ERR5924865" "ERR5924866"
    ## [41] "ERR5924867" "ERR5924868" "ERR5924869" "ERR5924870" "ERR5924871"
    ## [46] "ERR5924872" "ERR5924873" "ERR5924874" "ERR5924875" "ERR5924876"

## Data Wrangling

``` r
# DESeq expects the counts to have gene IDs as row names
genes = counts[, c("Gene.ID","Gene.Name")]
rownames(genes) = genes$Gene.ID

rownames(counts) = counts$Gene.ID
head(counts)
```

    ##                               Gene.ID Gene.Name ERR5924829 ERR5924830
    ## ENSRNOG00000000001 ENSRNOG00000000001      Arsj         22         14
    ## ENSRNOG00000000007 ENSRNOG00000000007      Gad1          0          0
    ## ENSRNOG00000000008 ENSRNOG00000000008      Alx4          0          0
    ## ENSRNOG00000000009 ENSRNOG00000000009    Tmco5b          0          0
    ## ENSRNOG00000000010 ENSRNOG00000000010     Cbln1          0          0
    ## ENSRNOG00000000012 ENSRNOG00000000012     Tcf15          3          0
    ##                    ERR5924831 ERR5924832 ERR5924833 ERR5924834 ERR5924835
    ## ENSRNOG00000000001          6         13          8          7          7
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          5          4          4          0          2
    ##                    ERR5924836 ERR5924837 ERR5924838 ERR5924839 ERR5924840
    ## ENSRNOG00000000001         14          3         10          4          4
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          2
    ## ENSRNOG00000000012          7          3          4          3          7
    ##                    ERR5924841 ERR5924842 ERR5924843 ERR5924844 ERR5924845
    ## ENSRNOG00000000001          0          5          6          4          4
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          2          0          0
    ## ENSRNOG00000000012         12          1          0          4          3
    ##                    ERR5924846 ERR5924847 ERR5924848 ERR5924849 ERR5924850
    ## ENSRNOG00000000001          4          5          5          5          9
    ## ENSRNOG00000000007          2          0          0          2          0
    ## ENSRNOG00000000008          0          0          0          1          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          4          5          0          2          1
    ##                    ERR5924851 ERR5924852 ERR5924853 ERR5924854 ERR5924855
    ## ENSRNOG00000000001          5          4         12         17         13
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          8          3          1          2          0
    ##                    ERR5924856 ERR5924857 ERR5924858 ERR5924859 ERR5924860
    ## ENSRNOG00000000001         13         10          4         14         14
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          4          4          4          3          4
    ##                    ERR5924861 ERR5924862 ERR5924863 ERR5924864 ERR5924865
    ## ENSRNOG00000000001          2          4          4          2          9
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          2
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          1          4          0          3          1
    ##                    ERR5924866 ERR5924867 ERR5924868 ERR5924869 ERR5924870
    ## ENSRNOG00000000001          5          2          7         11          7
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          1
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          0          1          1          2          4
    ##                    ERR5924871 ERR5924872 ERR5924873 ERR5924874 ERR5924875
    ## ENSRNOG00000000001         15         14          7          7         15
    ## ENSRNOG00000000007          2          1          3          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          2          2          0          2          2
    ##                    ERR5924876
    ## ENSRNOG00000000001          8
    ## ENSRNOG00000000007          2
    ## ENSRNOG00000000008          0
    ## ENSRNOG00000000009          0
    ## ENSRNOG00000000010          0
    ## ENSRNOG00000000012          2

``` r
# Remove unused columns (gene ID and gene name)
counts = counts[, -c(1, 2)]
head(counts)
```

    ##                    ERR5924829 ERR5924830 ERR5924831 ERR5924832 ERR5924833
    ## ENSRNOG00000000001         22         14          6         13          8
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          3          0          5          4          4
    ##                    ERR5924834 ERR5924835 ERR5924836 ERR5924837 ERR5924838
    ## ENSRNOG00000000001          7          7         14          3         10
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          0          2          7          3          4
    ##                    ERR5924839 ERR5924840 ERR5924841 ERR5924842 ERR5924843
    ## ENSRNOG00000000001          4          4          0          5          6
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          2          0          0          2
    ## ENSRNOG00000000012          3          7         12          1          0
    ##                    ERR5924844 ERR5924845 ERR5924846 ERR5924847 ERR5924848
    ## ENSRNOG00000000001          4          4          4          5          5
    ## ENSRNOG00000000007          0          0          2          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          4          3          4          5          0
    ##                    ERR5924849 ERR5924850 ERR5924851 ERR5924852 ERR5924853
    ## ENSRNOG00000000001          5          9          5          4         12
    ## ENSRNOG00000000007          2          0          0          0          0
    ## ENSRNOG00000000008          1          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          2          1          8          3          1
    ##                    ERR5924854 ERR5924855 ERR5924856 ERR5924857 ERR5924858
    ## ENSRNOG00000000001         17         13         13         10          4
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          2          0          4          4          4
    ##                    ERR5924859 ERR5924860 ERR5924861 ERR5924862 ERR5924863
    ## ENSRNOG00000000001         14         14          2          4          4
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          0          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          3          4          1          4          0
    ##                    ERR5924864 ERR5924865 ERR5924866 ERR5924867 ERR5924868
    ## ENSRNOG00000000001          2          9          5          2          7
    ## ENSRNOG00000000007          0          0          0          0          0
    ## ENSRNOG00000000008          0          2          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          3          1          0          1          1
    ##                    ERR5924869 ERR5924870 ERR5924871 ERR5924872 ERR5924873
    ## ENSRNOG00000000001         11          7         15         14          7
    ## ENSRNOG00000000007          0          0          2          1          3
    ## ENSRNOG00000000008          0          1          0          0          0
    ## ENSRNOG00000000009          0          0          0          0          0
    ## ENSRNOG00000000010          0          0          0          0          0
    ## ENSRNOG00000000012          2          4          2          2          0
    ##                    ERR5924874 ERR5924875 ERR5924876
    ## ENSRNOG00000000001          7         15          8
    ## ENSRNOG00000000007          0          0          2
    ## ENSRNOG00000000008          0          0          0
    ## ENSRNOG00000000009          0          0          0
    ## ENSRNOG00000000010          0          0          0
    ## ENSRNOG00000000012          2          2          2

``` r
# DESeq expects the metadata matrix to have sample IDs in the rownames
head(metadata)
```

    ##          Run Sample.Characteristic.age.
    ## 1 ERR5924829                    24 week
    ## 2 ERR5924830                    24 week
    ## 3 ERR5924831                    24 week
    ## 4 ERR5924832                    24 week
    ## 5 ERR5924833                    24 week
    ## 6 ERR5924834                    24 week
    ##   Sample.Characteristic.Ontology.Term.age.
    ## 1                                       NA
    ## 2                                       NA
    ## 3                                       NA
    ## 4                                       NA
    ## 5                                       NA
    ## 6                                       NA
    ##   Sample.Characteristic.developmental.stage.
    ## 1                                      adult
    ## 2                                      adult
    ## 3                                      adult
    ## 4                                      adult
    ## 5                                      adult
    ## 6                                      adult
    ##   Sample.Characteristic.Ontology.Term.developmental.stage.
    ## 1                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 2                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 3                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 4                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 5                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## 6                     http://www.ebi.ac.uk/efo/EFO_0001272
    ##   Sample.Characteristic.disease. Sample.Characteristic.Ontology.Term.disease.
    ## 1                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 2                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 3                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 4                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 5                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ## 6                         normal  http://purl.obolibrary.org/obo/PATO_0000461
    ##   Sample.Characteristic.genotype. Sample.Characteristic.Ontology.Term.genotype.
    ## 1              wild type genotype                                            NA
    ## 2              wild type genotype                                            NA
    ## 3              wild type genotype                                            NA
    ## 4              wild type genotype                                            NA
    ## 5              wild type genotype                                            NA
    ## 6              wild type genotype                                            NA
    ##   Sample.Characteristic.individual.
    ## 1                               228
    ## 2                               228
    ## 3                               228
    ## 4                               228
    ## 5                               229
    ## 6                               229
    ##   Sample.Characteristic.Ontology.Term.individual.
    ## 1                                              NA
    ## 2                                              NA
    ## 3                                              NA
    ## 4                                              NA
    ## 5                                              NA
    ## 6                                              NA
    ##   Sample.Characteristic.organism.
    ## 1               Rattus norvegicus
    ## 2               Rattus norvegicus
    ## 3               Rattus norvegicus
    ## 4               Rattus norvegicus
    ## 5               Rattus norvegicus
    ## 6               Rattus norvegicus
    ##    Sample.Characteristic.Ontology.Term.organism.
    ## 1 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 2 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 3 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 4 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 5 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## 6 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ##   Sample.Characteristic.organism.part.
    ## 1                               kidney
    ## 2                               kidney
    ## 3                               kidney
    ## 4                               kidney
    ## 5                               kidney
    ## 6                               kidney
    ##   Sample.Characteristic.Ontology.Term.organism.part. Sample.Characteristic.sex.
    ## 1      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 2      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 3      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 4      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 5      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ## 6      http://purl.obolibrary.org/obo/UBERON_0002113                       male
    ##      Sample.Characteristic.Ontology.Term.sex. Sample.Characteristic.strain.
    ## 1 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 2 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 3 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 4 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 5 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ## 6 http://purl.obolibrary.org/obo/PATO_0000384                   F344/1coCrl
    ##   Sample.Characteristic.Ontology.Term.strain. Factor.Value.genotype.
    ## 1                                          NA     wild type genotype
    ## 2                                          NA     wild type genotype
    ## 3                                          NA     wild type genotype
    ## 4                                          NA     wild type genotype
    ## 5                                          NA     wild type genotype
    ## 6                                          NA     wild type genotype
    ##   Factor.Value.Ontology.Term.genotype. Analysed
    ## 1                                   NA      Yes
    ## 2                                   NA      Yes
    ## 3                                   NA      Yes
    ## 4                                   NA      Yes
    ## 5                                   NA      Yes
    ## 6                                   NA      Yes

``` r
rownames(metadata) = metadata$Run
head(metadata)
```

    ##                   Run Sample.Characteristic.age.
    ## ERR5924829 ERR5924829                    24 week
    ## ERR5924830 ERR5924830                    24 week
    ## ERR5924831 ERR5924831                    24 week
    ## ERR5924832 ERR5924832                    24 week
    ## ERR5924833 ERR5924833                    24 week
    ## ERR5924834 ERR5924834                    24 week
    ##            Sample.Characteristic.Ontology.Term.age.
    ## ERR5924829                                       NA
    ## ERR5924830                                       NA
    ## ERR5924831                                       NA
    ## ERR5924832                                       NA
    ## ERR5924833                                       NA
    ## ERR5924834                                       NA
    ##            Sample.Characteristic.developmental.stage.
    ## ERR5924829                                      adult
    ## ERR5924830                                      adult
    ## ERR5924831                                      adult
    ## ERR5924832                                      adult
    ## ERR5924833                                      adult
    ## ERR5924834                                      adult
    ##            Sample.Characteristic.Ontology.Term.developmental.stage.
    ## ERR5924829                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## ERR5924830                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## ERR5924831                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## ERR5924832                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## ERR5924833                     http://www.ebi.ac.uk/efo/EFO_0001272
    ## ERR5924834                     http://www.ebi.ac.uk/efo/EFO_0001272
    ##            Sample.Characteristic.disease.
    ## ERR5924829                         normal
    ## ERR5924830                         normal
    ## ERR5924831                         normal
    ## ERR5924832                         normal
    ## ERR5924833                         normal
    ## ERR5924834                         normal
    ##            Sample.Characteristic.Ontology.Term.disease.
    ## ERR5924829  http://purl.obolibrary.org/obo/PATO_0000461
    ## ERR5924830  http://purl.obolibrary.org/obo/PATO_0000461
    ## ERR5924831  http://purl.obolibrary.org/obo/PATO_0000461
    ## ERR5924832  http://purl.obolibrary.org/obo/PATO_0000461
    ## ERR5924833  http://purl.obolibrary.org/obo/PATO_0000461
    ## ERR5924834  http://purl.obolibrary.org/obo/PATO_0000461
    ##            Sample.Characteristic.genotype.
    ## ERR5924829              wild type genotype
    ## ERR5924830              wild type genotype
    ## ERR5924831              wild type genotype
    ## ERR5924832              wild type genotype
    ## ERR5924833              wild type genotype
    ## ERR5924834              wild type genotype
    ##            Sample.Characteristic.Ontology.Term.genotype.
    ## ERR5924829                                            NA
    ## ERR5924830                                            NA
    ## ERR5924831                                            NA
    ## ERR5924832                                            NA
    ## ERR5924833                                            NA
    ## ERR5924834                                            NA
    ##            Sample.Characteristic.individual.
    ## ERR5924829                               228
    ## ERR5924830                               228
    ## ERR5924831                               228
    ## ERR5924832                               228
    ## ERR5924833                               229
    ## ERR5924834                               229
    ##            Sample.Characteristic.Ontology.Term.individual.
    ## ERR5924829                                              NA
    ## ERR5924830                                              NA
    ## ERR5924831                                              NA
    ## ERR5924832                                              NA
    ## ERR5924833                                              NA
    ## ERR5924834                                              NA
    ##            Sample.Characteristic.organism.
    ## ERR5924829               Rattus norvegicus
    ## ERR5924830               Rattus norvegicus
    ## ERR5924831               Rattus norvegicus
    ## ERR5924832               Rattus norvegicus
    ## ERR5924833               Rattus norvegicus
    ## ERR5924834               Rattus norvegicus
    ##             Sample.Characteristic.Ontology.Term.organism.
    ## ERR5924829 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## ERR5924830 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## ERR5924831 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## ERR5924832 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## ERR5924833 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ## ERR5924834 http://purl.obolibrary.org/obo/NCBITaxon_10116
    ##            Sample.Characteristic.organism.part.
    ## ERR5924829                               kidney
    ## ERR5924830                               kidney
    ## ERR5924831                               kidney
    ## ERR5924832                               kidney
    ## ERR5924833                               kidney
    ## ERR5924834                               kidney
    ##            Sample.Characteristic.Ontology.Term.organism.part.
    ## ERR5924829      http://purl.obolibrary.org/obo/UBERON_0002113
    ## ERR5924830      http://purl.obolibrary.org/obo/UBERON_0002113
    ## ERR5924831      http://purl.obolibrary.org/obo/UBERON_0002113
    ## ERR5924832      http://purl.obolibrary.org/obo/UBERON_0002113
    ## ERR5924833      http://purl.obolibrary.org/obo/UBERON_0002113
    ## ERR5924834      http://purl.obolibrary.org/obo/UBERON_0002113
    ##            Sample.Characteristic.sex.
    ## ERR5924829                       male
    ## ERR5924830                       male
    ## ERR5924831                       male
    ## ERR5924832                       male
    ## ERR5924833                       male
    ## ERR5924834                       male
    ##               Sample.Characteristic.Ontology.Term.sex.
    ## ERR5924829 http://purl.obolibrary.org/obo/PATO_0000384
    ## ERR5924830 http://purl.obolibrary.org/obo/PATO_0000384
    ## ERR5924831 http://purl.obolibrary.org/obo/PATO_0000384
    ## ERR5924832 http://purl.obolibrary.org/obo/PATO_0000384
    ## ERR5924833 http://purl.obolibrary.org/obo/PATO_0000384
    ## ERR5924834 http://purl.obolibrary.org/obo/PATO_0000384
    ##            Sample.Characteristic.strain.
    ## ERR5924829                   F344/1coCrl
    ## ERR5924830                   F344/1coCrl
    ## ERR5924831                   F344/1coCrl
    ## ERR5924832                   F344/1coCrl
    ## ERR5924833                   F344/1coCrl
    ## ERR5924834                   F344/1coCrl
    ##            Sample.Characteristic.Ontology.Term.strain. Factor.Value.genotype.
    ## ERR5924829                                          NA     wild type genotype
    ## ERR5924830                                          NA     wild type genotype
    ## ERR5924831                                          NA     wild type genotype
    ## ERR5924832                                          NA     wild type genotype
    ## ERR5924833                                          NA     wild type genotype
    ## ERR5924834                                          NA     wild type genotype
    ##            Factor.Value.Ontology.Term.genotype. Analysed
    ## ERR5924829                                   NA      Yes
    ## ERR5924830                                   NA      Yes
    ## ERR5924831                                   NA      Yes
    ## ERR5924832                                   NA      Yes
    ## ERR5924833                                   NA      Yes
    ## ERR5924834                                   NA      Yes

``` r
# Only keep columns of interest
metadata = metadata[, c("Sample.Characteristic.genotype."), drop=FALSE]

# Look at metadata to see how the variables change with respect to each other
metadata
```

    ##            Sample.Characteristic.genotype.
    ## ERR5924829              wild type genotype
    ## ERR5924830              wild type genotype
    ## ERR5924831              wild type genotype
    ## ERR5924832              wild type genotype
    ## ERR5924833              wild type genotype
    ## ERR5924834              wild type genotype
    ## ERR5924835              wild type genotype
    ## ERR5924836              wild type genotype
    ## ERR5924837              wild type genotype
    ## ERR5924838              wild type genotype
    ## ERR5924839              wild type genotype
    ## ERR5924840              wild type genotype
    ## ERR5924841              wild type genotype
    ## ERR5924842              wild type genotype
    ## ERR5924843              wild type genotype
    ## ERR5924844              wild type genotype
    ## ERR5924845              wild type genotype
    ## ERR5924846              wild type genotype
    ## ERR5924847              wild type genotype
    ## ERR5924848              wild type genotype
    ## ERR5924849              wild type genotype
    ## ERR5924850              wild type genotype
    ## ERR5924851              wild type genotype
    ## ERR5924852              wild type genotype
    ## ERR5924853                Hsd11b2 knockout
    ## ERR5924854                Hsd11b2 knockout
    ## ERR5924855                Hsd11b2 knockout
    ## ERR5924856                Hsd11b2 knockout
    ## ERR5924857                Hsd11b2 knockout
    ## ERR5924858                Hsd11b2 knockout
    ## ERR5924859                Hsd11b2 knockout
    ## ERR5924860                Hsd11b2 knockout
    ## ERR5924861                Hsd11b2 knockout
    ## ERR5924862                Hsd11b2 knockout
    ## ERR5924863                Hsd11b2 knockout
    ## ERR5924864                Hsd11b2 knockout
    ## ERR5924865                Hsd11b2 knockout
    ## ERR5924866                Hsd11b2 knockout
    ## ERR5924867                Hsd11b2 knockout
    ## ERR5924868                Hsd11b2 knockout
    ## ERR5924869                Hsd11b2 knockout
    ## ERR5924870                Hsd11b2 knockout
    ## ERR5924871                Hsd11b2 knockout
    ## ERR5924872                Hsd11b2 knockout
    ## ERR5924873                Hsd11b2 knockout
    ## ERR5924874                Hsd11b2 knockout
    ## ERR5924875                Hsd11b2 knockout
    ## ERR5924876                Hsd11b2 knockout

``` r
# Rename column
colnames(metadata) = c("genotype")
metadata
```

    ##                      genotype
    ## ERR5924829 wild type genotype
    ## ERR5924830 wild type genotype
    ## ERR5924831 wild type genotype
    ## ERR5924832 wild type genotype
    ## ERR5924833 wild type genotype
    ## ERR5924834 wild type genotype
    ## ERR5924835 wild type genotype
    ## ERR5924836 wild type genotype
    ## ERR5924837 wild type genotype
    ## ERR5924838 wild type genotype
    ## ERR5924839 wild type genotype
    ## ERR5924840 wild type genotype
    ## ERR5924841 wild type genotype
    ## ERR5924842 wild type genotype
    ## ERR5924843 wild type genotype
    ## ERR5924844 wild type genotype
    ## ERR5924845 wild type genotype
    ## ERR5924846 wild type genotype
    ## ERR5924847 wild type genotype
    ## ERR5924848 wild type genotype
    ## ERR5924849 wild type genotype
    ## ERR5924850 wild type genotype
    ## ERR5924851 wild type genotype
    ## ERR5924852 wild type genotype
    ## ERR5924853   Hsd11b2 knockout
    ## ERR5924854   Hsd11b2 knockout
    ## ERR5924855   Hsd11b2 knockout
    ## ERR5924856   Hsd11b2 knockout
    ## ERR5924857   Hsd11b2 knockout
    ## ERR5924858   Hsd11b2 knockout
    ## ERR5924859   Hsd11b2 knockout
    ## ERR5924860   Hsd11b2 knockout
    ## ERR5924861   Hsd11b2 knockout
    ## ERR5924862   Hsd11b2 knockout
    ## ERR5924863   Hsd11b2 knockout
    ## ERR5924864   Hsd11b2 knockout
    ## ERR5924865   Hsd11b2 knockout
    ## ERR5924866   Hsd11b2 knockout
    ## ERR5924867   Hsd11b2 knockout
    ## ERR5924868   Hsd11b2 knockout
    ## ERR5924869   Hsd11b2 knockout
    ## ERR5924870   Hsd11b2 knockout
    ## ERR5924871   Hsd11b2 knockout
    ## ERR5924872   Hsd11b2 knockout
    ## ERR5924873   Hsd11b2 knockout
    ## ERR5924874   Hsd11b2 knockout
    ## ERR5924875   Hsd11b2 knockout
    ## ERR5924876   Hsd11b2 knockout

``` r
# Remove spaces in names to avoid DESeq warnings
metadata$genotype[metadata$genotype == 'wild type genotype'] = 'wildtype'
metadata$genotype[metadata$genotype == 'Hsd11b2 knockout'] = 'knockout'
metadata
```

    ##            genotype
    ## ERR5924829 wildtype
    ## ERR5924830 wildtype
    ## ERR5924831 wildtype
    ## ERR5924832 wildtype
    ## ERR5924833 wildtype
    ## ERR5924834 wildtype
    ## ERR5924835 wildtype
    ## ERR5924836 wildtype
    ## ERR5924837 wildtype
    ## ERR5924838 wildtype
    ## ERR5924839 wildtype
    ## ERR5924840 wildtype
    ## ERR5924841 wildtype
    ## ERR5924842 wildtype
    ## ERR5924843 wildtype
    ## ERR5924844 wildtype
    ## ERR5924845 wildtype
    ## ERR5924846 wildtype
    ## ERR5924847 wildtype
    ## ERR5924848 wildtype
    ## ERR5924849 wildtype
    ## ERR5924850 wildtype
    ## ERR5924851 wildtype
    ## ERR5924852 wildtype
    ## ERR5924853 knockout
    ## ERR5924854 knockout
    ## ERR5924855 knockout
    ## ERR5924856 knockout
    ## ERR5924857 knockout
    ## ERR5924858 knockout
    ## ERR5924859 knockout
    ## ERR5924860 knockout
    ## ERR5924861 knockout
    ## ERR5924862 knockout
    ## ERR5924863 knockout
    ## ERR5924864 knockout
    ## ERR5924865 knockout
    ## ERR5924866 knockout
    ## ERR5924867 knockout
    ## ERR5924868 knockout
    ## ERR5924869 knockout
    ## ERR5924870 knockout
    ## ERR5924871 knockout
    ## ERR5924872 knockout
    ## ERR5924873 knockout
    ## ERR5924874 knockout
    ## ERR5924875 knockout
    ## ERR5924876 knockout

``` r
# Turn genotype into a factor
metadata$genotype = factor(metadata$genotype, levels=c("wildtype", "knockout"))
metadata$genotype
```

    ##  [1] wildtype wildtype wildtype wildtype wildtype wildtype wildtype wildtype
    ##  [9] wildtype wildtype wildtype wildtype wildtype wildtype wildtype wildtype
    ## [17] wildtype wildtype wildtype wildtype wildtype wildtype wildtype wildtype
    ## [25] knockout knockout knockout knockout knockout knockout knockout knockout
    ## [33] knockout knockout knockout knockout knockout knockout knockout knockout
    ## [41] knockout knockout knockout knockout knockout knockout knockout knockout
    ## Levels: wildtype knockout

end of data wrangling

spot check for knowck in raw doggg

``` r
gene_id = genes$Gene.ID[ genes$Gene.Name == 'Hsd11b2' ]
gene_counts = counts[gene_id, ]
gene_counts
```

    ##                    ERR5924829 ERR5924830 ERR5924831 ERR5924832 ERR5924833
    ## ENSRNOG00000017084       4431       4370       4278       4537       3049
    ##                    ERR5924834 ERR5924835 ERR5924836 ERR5924837 ERR5924838
    ## ENSRNOG00000017084       2958       3160       3035       2622       2506
    ##                    ERR5924839 ERR5924840 ERR5924841 ERR5924842 ERR5924843
    ## ENSRNOG00000017084       2581       2558       2585       2588       2654
    ##                    ERR5924844 ERR5924845 ERR5924846 ERR5924847 ERR5924848
    ## ENSRNOG00000017084       2622       2325       2476       2433       2228
    ##                    ERR5924849 ERR5924850 ERR5924851 ERR5924852 ERR5924853
    ## ENSRNOG00000017084       2446       2366       2443       2375       2264
    ##                    ERR5924854 ERR5924855 ERR5924856 ERR5924857 ERR5924858
    ## ENSRNOG00000017084       2149       2356       2296       1936       1953
    ##                    ERR5924859 ERR5924860 ERR5924861 ERR5924862 ERR5924863
    ## ENSRNOG00000017084       2191       1986       1861       1829       1800
    ##                    ERR5924864 ERR5924865 ERR5924866 ERR5924867 ERR5924868
    ## ENSRNOG00000017084       1767       1304       1164       1335       1304
    ##                    ERR5924869 ERR5924870 ERR5924871 ERR5924872 ERR5924873
    ## ENSRNOG00000017084       1703       1662       1797       1743       1925
    ##                    ERR5924874 ERR5924875 ERR5924876
    ## ENSRNOG00000017084       1915       2005       1912

``` r
gene_data = cbind(metadata, counts=as.numeric(gene_counts))
gene_data
```

    ##            genotype counts
    ## ERR5924829 wildtype   4431
    ## ERR5924830 wildtype   4370
    ## ERR5924831 wildtype   4278
    ## ERR5924832 wildtype   4537
    ## ERR5924833 wildtype   3049
    ## ERR5924834 wildtype   2958
    ## ERR5924835 wildtype   3160
    ## ERR5924836 wildtype   3035
    ## ERR5924837 wildtype   2622
    ## ERR5924838 wildtype   2506
    ## ERR5924839 wildtype   2581
    ## ERR5924840 wildtype   2558
    ## ERR5924841 wildtype   2585
    ## ERR5924842 wildtype   2588
    ## ERR5924843 wildtype   2654
    ## ERR5924844 wildtype   2622
    ## ERR5924845 wildtype   2325
    ## ERR5924846 wildtype   2476
    ## ERR5924847 wildtype   2433
    ## ERR5924848 wildtype   2228
    ## ERR5924849 wildtype   2446
    ## ERR5924850 wildtype   2366
    ## ERR5924851 wildtype   2443
    ## ERR5924852 wildtype   2375
    ## ERR5924853 knockout   2264
    ## ERR5924854 knockout   2149
    ## ERR5924855 knockout   2356
    ## ERR5924856 knockout   2296
    ## ERR5924857 knockout   1936
    ## ERR5924858 knockout   1953
    ## ERR5924859 knockout   2191
    ## ERR5924860 knockout   1986
    ## ERR5924861 knockout   1861
    ## ERR5924862 knockout   1829
    ## ERR5924863 knockout   1800
    ## ERR5924864 knockout   1767
    ## ERR5924865 knockout   1304
    ## ERR5924866 knockout   1164
    ## ERR5924867 knockout   1335
    ## ERR5924868 knockout   1304
    ## ERR5924869 knockout   1703
    ## ERR5924870 knockout   1662
    ## ERR5924871 knockout   1797
    ## ERR5924872 knockout   1743
    ## ERR5924873 knockout   1925
    ## ERR5924874 knockout   1915
    ## ERR5924875 knockout   2005
    ## ERR5924876 knockout   1912

``` r
library(ggplot2)
```

    ## Warning: package 'ggplot2' was built under R version 4.3.3

``` r
ggplot(gene_data, aes(x = genotype, y = counts, fill = genotype)) + geom_boxplot()
```

![](main_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->

## Data Analysis

``` r
dds <- DESeqDataSetFromMatrix(countData=counts, colData=metadata, design=~genotype)

# Ignore genes with low counts
dds <- dds[rowSums(counts(dds)) > 10, ]

# Run DESeq
dds <- DESeq(dds)
```

    ## estimating size factors

    ## estimating dispersions

    ## gene-wise dispersion estimates

    ## mean-dispersion relationship

    ## final dispersion estimates

    ## fitting model and testing

``` r
# Compare expression
res = results(dds, contrast=c("genotype", "knockout", "wildtype"), alpha=1e-5)
res
```

    ## log2 fold change (MLE): genotype knockout vs wildtype 
    ## Wald test p-value: genotype knockout vs wildtype 
    ## DataFrame with 20853 rows and 6 columns
    ##                      baseMean log2FoldChange     lfcSE      stat      pvalue
    ##                     <numeric>      <numeric> <numeric> <numeric>   <numeric>
    ## ENSRNOG00000000001   7.667695      0.7387964 0.2050260  3.603428 3.14048e-04
    ## ENSRNOG00000000007   0.256381      0.8287069 1.4083698  0.588416 5.56253e-01
    ## ENSRNOG00000000012   2.727762     -0.4941461 0.3601318 -1.372126 1.70024e-01
    ## ENSRNOG00000000017  87.881204      0.5948648 0.0732437  8.121718 4.59630e-16
    ## ENSRNOG00000000021   0.666333      0.0677424 0.6405447  0.105757 9.15775e-01
    ## ...                       ...            ...       ...       ...         ...
    ## ENSRNOG00000071206   0.632651     -0.8295145 0.8228004  -1.00816 3.13378e-01
    ## ENSRNOG00000071212 284.031005     -0.5687827 0.0982995  -5.78622 7.19867e-09
    ## ENSRNOG00000071215  14.192587      0.2240596 0.1445755   1.54977 1.21196e-01
    ## ENSRNOG00000071216  68.083778     -0.0825846 0.0810014  -1.01954 3.07944e-01
    ## ENSRNOG00000071217  39.615683      0.3583049 0.1221917   2.93232 3.36441e-03
    ##                           padj
    ##                      <numeric>
    ## ENSRNOG00000000001 1.10711e-03
    ## ENSRNOG00000000007          NA
    ## ENSRNOG00000000012 2.82557e-01
    ## ENSRNOG00000000017 6.18323e-15
    ## ENSRNOG00000000021 9.51198e-01
    ## ...                        ...
    ## ENSRNOG00000071206 4.53597e-01
    ## ENSRNOG00000071212 4.86445e-08
    ## ENSRNOG00000071215 2.15178e-01
    ## ENSRNOG00000071216 4.48015e-01
    ## ENSRNOG00000071217 9.66365e-03

compare results

``` r
# Merge gene name into data frame so can compare to GXA UI using gene names
res_df = as.data.frame(res)
head(res_df)
```

    ##                      baseMean log2FoldChange      lfcSE       stat       pvalue
    ## ENSRNOG00000000001  7.6676953      0.7387964 0.20502598  3.6034280 3.140478e-04
    ## ENSRNOG00000000007  0.2563809      0.8287069 1.40836983  0.5884157 5.562533e-01
    ## ENSRNOG00000000012  2.7277623     -0.4941461 0.36013184 -1.3721255 1.700244e-01
    ## ENSRNOG00000000017 87.8812040      0.5948648 0.07324371  8.1217181 4.596301e-16
    ## ENSRNOG00000000021  0.6663329      0.0677424 0.64054475  0.1057575 9.157748e-01
    ## ENSRNOG00000000024 49.2832040      0.4660619 0.10925587  4.2657841 1.992013e-05
    ##                            padj
    ## ENSRNOG00000000001 1.107110e-03
    ## ENSRNOG00000000007           NA
    ## ENSRNOG00000000012 2.825573e-01
    ## ENSRNOG00000000017 6.183235e-15
    ## ENSRNOG00000000021 9.511983e-01
    ## ENSRNOG00000000024 8.613382e-05

``` r
head(genes)
```

    ##                               Gene.ID Gene.Name
    ## ENSRNOG00000000001 ENSRNOG00000000001      Arsj
    ## ENSRNOG00000000007 ENSRNOG00000000007      Gad1
    ## ENSRNOG00000000008 ENSRNOG00000000008      Alx4
    ## ENSRNOG00000000009 ENSRNOG00000000009    Tmco5b
    ## ENSRNOG00000000010 ENSRNOG00000000010     Cbln1
    ## ENSRNOG00000000012 ENSRNOG00000000012     Tcf15

``` r
res_df = merge(res_df, genes, by='row.names')
head(res_df)
```

    ##            Row.names   baseMean log2FoldChange      lfcSE       stat
    ## 1 ENSRNOG00000000001  7.6676953      0.7387964 0.20502598  3.6034280
    ## 2 ENSRNOG00000000007  0.2563809      0.8287069 1.40836983  0.5884157
    ## 3 ENSRNOG00000000012  2.7277623     -0.4941461 0.36013184 -1.3721255
    ## 4 ENSRNOG00000000017 87.8812040      0.5948648 0.07324371  8.1217181
    ## 5 ENSRNOG00000000021  0.6663329      0.0677424 0.64054475  0.1057575
    ## 6 ENSRNOG00000000024 49.2832040      0.4660619 0.10925587  4.2657841
    ##         pvalue         padj            Gene.ID Gene.Name
    ## 1 3.140478e-04 1.107110e-03 ENSRNOG00000000001      Arsj
    ## 2 5.562533e-01           NA ENSRNOG00000000007      Gad1
    ## 3 1.700244e-01 2.825573e-01 ENSRNOG00000000012     Tcf15
    ## 4 4.596301e-16 6.183235e-15 ENSRNOG00000000017    Steap1
    ## 5 9.157748e-01 9.511983e-01 ENSRNOG00000000021          
    ## 6 1.992013e-05 8.613382e-05 ENSRNOG00000000024     Hebp1

``` r
genes_to_check = c("Ren", "Reg3b", "Mmp7", "Hsd11b2")
res_df[res_df$Gene.Name %in% genes_to_check, ]
```

    ##               Row.names    baseMean log2FoldChange      lfcSE       stat
    ## 1328 ENSRNOG00000002937  133.060880     -5.6873261 0.21951563 -25.908525
    ## 2785 ENSRNOG00000006151    5.239527      4.9082181 0.47573229  10.317185
    ## 4779 ENSRNOG00000010507    3.495919      4.9243366 0.51775815   9.510882
    ## 7908 ENSRNOG00000017084 2278.865532     -0.2871342 0.04720002  -6.083350
    ##             pvalue          padj            Gene.ID Gene.Name
    ## 1328 5.338382e-148 1.091592e-144 ENSRNOG00000002937       Ren
    ## 2785  5.892534e-25  1.552713e-23 ENSRNOG00000006151     Reg3b
    ## 4779  1.890527e-21  3.846517e-20 ENSRNOG00000010507      Mmp7
    ## 7908  1.176970e-09  8.616786e-09 ENSRNOG00000017084   Hsd11b2

## Data Visualisation

``` r
BiocManager::install('EnhancedVolcano')
```

    ## Bioconductor version 3.18 (BiocManager 1.30.26), R 4.3.1 (2023-06-16)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'EnhancedVolcano'

    ## Old packages: 'boot', 'broom', 'cards', 'cardx', 'collections', 'curl',
    ##   'effects', 'evaluate', 'gargle', 'googlesheets4', 'gtsummary', 'insight',
    ##   'mgcv', 'purrr', 'ragg', 'RcppArmadillo', 'roxygen2', 'rprojroot', 'rvest',
    ##   'stringr', 'survey', 'textshaping', 'V8', 'waldo', 'xfun', 'xml2'

``` r
library(EnhancedVolcano)
```

    ## Loading required package: ggrepel

    ## Warning: package 'ggrepel' was built under R version 4.3.3

``` r
EnhancedVolcano(res,
    lab = rownames(res),
    x = 'log2FoldChange',
    y = 'pvalue',
    # Label settings
    selectLab = c("GeneA","GeneB","GeneC"), # choose only top genes to label
    labSize = 4.0,                          # increase font size
    pointSize = 2.5,                        # increase point size
    colAlpha = 0.8,                         # make points slightly transparent
    # Thresholds
    pCutoff = 0.05,                         # adjust significance cutoff
    FCcutoff = 1.5,                         # log2FC cutoff
    cutoffLineType = 'longdash',            
    cutoffLineCol = 'black',
    # Titles
    title = 'Volcano plot',
    subtitle = 'Differential expression',
    caption = 'log2FC vs p-value',
    legendLabels=c('NS','|log2FC|','p-value','p & |log2FC|'),
    legendPosition = 'right'
)
```

    ## Warning: One or more p-values is 0. Converting to 10^-1 * current lowest
    ## non-zero p-value...

![](main_files/figure-gfm/unnamed-chunk-15-1.png)<!-- -->
