
# 1 - deltaRpkm
This is an R package whose main purpose is to quickly identify genes potentially involved
in a given phenotype by performing a differential analysis of genes coverage between two sets of
closely related genomes (reference genome group 1 and comparison group 2). <br/>
The package provides functions to compute:
1. **RPKM**, 
2. **δRPKM**,
3. selection of genes that are differentially present in the reference genome group 1
4. heatmap plot to highlight the clustering of samples groups being compared, based on the RPKM values of the filtered genes

It also includes methods to perform some batch effects controls and diagnostics plots. <br>

The pipeline overview is shown below:

![deltaRpkm analysis](https://github.com/frihaka/deltaRpkm/blob/master/img/deltaRpkm_pipeline.png)

# 2 - Pre-requisites
1. R/Rstudio, minimum familiarity with R ecosystem (objects, working environment, installing packages from CRAN and Bioconductor)
2. R dependencies: from CRAN (ggplot2, ggfortify, dplyr) and Bioconductor (sva, Biostrings)
3. Two input files: **reads counts table** and **metadata table** (see working examples below to check out for the formats)

## Install deltaRpkm
Download the binary from GitHub. <br>
Install either from terminal via:
```
R CMD INSTALL deltaRpkm_0.1.0_R_x86_64-pc-linux-gnu.tar.gz  # assuming no missing R dependencies, e.g ggplot2 etc
```
or from within R via:
```
> install.packages("deltaRpkm_0.1.0_R_x86_64-pc-linux-gnu.tar.gz",  
                   repos = NULL,
                   dependencies = TRUE)  # this makes sure that CRAN packages are installed if missing from your system
```
In any ways, Bioconductor packages **sva** and **Biostrings** will need to be installed if not already in the system.


# 3 - Load datasets

The package provides some examples datasets to get the hands on.

## Load a coverage table

```
library("deltaRpkm")
library("ggfortify")
```

```
> data("coverage_table_N51")
```

## Load a metadata table

```
> data("metadata_table_N51")
``` 

Format the metadata table with **loadMetadata()**: 

```
> design_table <- loadMetadata(user_metadata = metadata_table_N51,   
                             delta_phenotype_colname = "lineage_type", 
                             heatmapbar_phenotype_colname = "infection", 
                             samples_colname = "sample", 
                             genome_length_colname = "genome_length",
                             mapped_reads_colname = "mapped_reads")
```

# 4 - Convert reads counts to RPKM

Format the metadata table with **rpkm()**: 
``` 
> rpkmtable <- rpkm(user_metadata = design_table,
                  coverage_table = coverage_table_N51,               
                  delta_phenotype_colname = "lineage_type",      
                  heatmapbar_phenotype_colname = "infection")
```

# 5 - Compute deltaRPKM values

The difference in RPKM values for a given gene, between samples of group 1 and group 2 are calculated with **deltarpkm()**:
```
> deltarpkm_table <- deltarpkm(rpkm_table = rpkmtable,                          
                             genes_names = unique(rpkmtable$geneID),              
                             samples_colname = "sample",
                             delta_phenotype_colname = "lineage_type",          
                             reference_sample = "JF5203",             
                             nonref_delta_phenotype = "Lineage_II")

```

# 6 - Identify genes differentially present

## Strategy

The strategy is to compute the:
1. **_m_** : median deltaRPKM value per gene
2. **_s_** : standard deviation of all the median deltaRPKM values
3. differential gene presence significance threshold, arbitrarily chosen by default as **_2*s_**
4. selection of the genes that present a median deltaRPKM value **_m>=2*s_**

This can be done with the function **deltaRPKMStats()**:
```
> stats_table <- deltaRPKMStats(deltarpkm_table = deltarpkm_table)
```

## Visual check of the median deltaRPKM (_m_) values distribution

```
> median_plot(data_table = stats_table, 
	    coverage_table = coverage_table_N51[, c("start", "end", "geneID")])
```
This creates a **deltaRpkm_medians_plot.pdf** file in the working directory:

![Median deltaRPKM values distribution across genes](https://github.com/frihaka/deltaRpkm/blob/master/img/deltaRpkm_medians_plot.png)


## Select the genes that are differentially present in the reference genome group 1

```
> differential_present_genes <- unique(stats_table[stats_table$selected_gene %in% "+", ]$geneID)
```

# 7 - Heatmap of RPKM values clustering from the selected genes

## Select relevant RPKM values

The RPKM table can be subsetted with **subsetRPKMTable()**:
```
> heatmap_table <- subsetRPKMTable(rpkm_table = rpkmtable,
                                 user_metadata = design_table,
                                 delta_phenotype_colname = "lineage_type",
                                 heatmapbar_phenotype_colname = "infection",
                                 sd_filtered_genes = differential_present_genes)
```

## Convert the subsetted RPKM tables to a matrix

Use **convertHeatmapToMatrix()**:
```
> heatmap_matrix <- convertHeatmapToMatrix(wide_rpkm_table = heatmap_table,
                                         delta_phenotype_colname = "lineage_type",
                                         heatmapbar_phenotype_colname = "infection")                                         
```

## Plot the heatmap

With the function **rpkmHeatmap()**:
```
> rpkmHeatmap(filtered_rpkm_matrix = heatmap_matrix,                  
            user_metadata = design_table,
            heatmapbar_phenotype_colname = "infection")
```

This creates an output figure **deltaRpkm_heatmap.tiff** in the working directory:

![Heatmap](https://github.com/frihaka/deltaRpkm/blob/master/img/deltaRpkm_heatmap.png)

# 8 - Miscellaneous

## Batch effect correction
deltaRpkm provides methods to check for potential batch effect in the dataset that could bias the RPKM values. <br>
Use the function **batchCorrectRpkm()**:
```
> corr_rpkmtable <- batchCorrectRpkm(batch_colname = "platform",
			           batch_info_table = metadata_table_N51,
			           rpkm_table = rpkmtable,
			           sample_colname = "sample",
			           delta_phenotype_colname = "lineage_type",
			           heatmapbar_phenotype_colname = "infection")
```

This creates two figures, deltaRpkm_pca_plot_**before**BatchCorrection_platform.pdf and deltaRpkm_pca_plot_**after**BatchCorrection_platform.pdf: <br>

![Heatmap](https://github.com/frihaka/deltaRpkm/blob/master/img/deltaRpkm_PCA.png)

Then re-run the analysis with this new RPKM values table.


## Fine tune heatmap color breaks

One can also play with the color breaks of the heatmap by adjusting the parameters in the **rpkmHeatmap()** function. The idea here is to adjust the colors to the samples/genes clustering in the heatmap, based on the RPKM values bimodal distribution by selecting the boundary RPKM values around the main peak:
```
> hist(rpkmtable$rpkm)
```

![RPKM histogram](https://github.com/frihaka/deltaRpkm/blob/master/img/deltaRpkm_RPKM_histogram.png)

The default settings and the peak boundaries used in **rpkmHeatmap()** function can be checked by interrogating the package documentation:

```
> ?rpkmHeatmap
```

![Heatmap default settings](https://github.com/frihaka/deltaRpkm/blob/master/img/deltaRpkm_rpkmHeatmap_defaults.png)

Note how the default peak boundaries are given as lower_limit = 300 and upper_limit = 550. <br>

One can adjust these values empirically (trial/errors) based on the RPKM histogram distribution above. Or use one of the methods provided by deltaRpkm as **boundaries()**:

```
> res <- boundaries(x = rpkmtable$rpkm, strategy = "mclust")
> res$boundaries_df
   boundaries rpkm_values
1 lower_limit         300
2 upper_limit         624
> res <- boundaries(x = rpkmtable$rpkm, strategy = "ratios") 
>    boundaries rpkm_values
1 lower_limit         295
2 upper_limit         585

> res <- boundaries(x = rpkmtable$rpkm, strategy = "quartiles") 
>    boundaries rpkm_values
   boundaries rpkm_values
1 lower_limit         383
2 upper_limit         487
```

# 9 - Session info

```
R version 3.4.4 (2018-03-15)
Platform: x86_64-pc-linux-gnu (64-bit)
Running under: Ubuntu 14.04.5 LTS

Matrix products: default
BLAS: /usr/lib/libblas/libblas.so.3.0
LAPACK: /usr/lib/lapack/liblapack.so.3.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C               LC_TIME=en_GB.UTF-8        LC_COLLATE=en_US.UTF-8    
 [5] LC_MONETARY=en_GB.UTF-8    LC_MESSAGES=en_US.UTF-8    LC_PAPER=en_GB.UTF-8       LC_NAME=C                 
 [9] LC_ADDRESS=C               LC_TELEPHONE=C             LC_MEASUREMENT=en_GB.UTF-8 LC_IDENTIFICATION=C       

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] deltaRpkm_0.1.0 ggplot2_3.0.0   bindrcpp_0.2.2  testthat_2.0.0 

loaded via a namespace (and not attached):
 [1] colorspace_1.3-2     pryr_0.1.4           colorRamps_2.3       mclust_5.4.1         rprojroot_1.3-2     
 [6] XVector_0.16.0       rstudioapi_0.7       roxygen2_6.1.0       bit64_0.9-7          AnnotationDbi_1.38.2
[11] xml2_1.2.0           codetools_0.2-15     splines_3.4.4        annotate_1.54.0      compiler_3.4.4      
[16] tictoc_1.0           backports_1.1.2      assertthat_0.2.0     Matrix_1.2-14        lazyeval_0.2.1      
[21] limma_3.32.10        cli_1.0.1            tools_3.4.4          gtable_0.2.0         glue_1.3.0          
[26] reshape2_1.4.3       dplyr_0.7.6          Rcpp_1.0.0           Biobase_2.36.2       Biostrings_2.44.2   
[31] gdata_2.18.0         nlme_3.1-137         stringr_1.4.0        gtools_3.8.1         devtools_1.13.6     
[36] XML_3.98-1.16        zlibbioc_1.22.0      scales_1.0.0         parallel_3.4.4       RColorBrewer_1.1-2  
[41] memoise_1.1.0        gridExtra_2.3        stringi_1.2.4        RSQLite_2.1.1        genefilter_1.58.1   
[46] S4Vectors_0.14.7     desc_1.2.0           caTools_1.17.1.1     BiocGenerics_0.22.1  BiocParallel_1.10.1 
[51] rlang_0.3.1          pkgconfig_2.0.2      commonmark_1.6       matrixStats_0.54.0   bitops_1.0-6        
[56] lattice_0.20-38      purrr_0.2.5          bindr_0.1.1          labeling_0.3         bit_1.1-14          
[61] tidyselect_0.2.4     plyr_1.8.4           magrittr_1.5         R6_2.3.0             IRanges_2.10.5      
[66] gplots_3.0.1         DBI_1.0.0            pillar_1.3.0         whisker_0.3-2        withr_2.1.2         
[71] mgcv_1.8-27          survival_2.42-6      RCurl_1.95-4.11      ggfortify_0.4.5      tibble_1.4.2        
[76] crayon_1.3.4         KernSmooth_2.23-15   grid_3.4.4           sva_3.24.4           data.table_1.11.8   
[81] blob_1.1.1           digest_0.6.18        xtable_1.8-3         tidyr_0.8.1          stats4_3.4.4        
[86] munsell_0.5.0   
```


