A quick start guide to deltaRpkm

# deltaRpkm
This is an R package whose main purpose is to quickly identify genes potentially involved
in a given phenotype by performing a differential analysis of genes coverage between two sets of
closely related genomes (reference genome group 1 and comparison group 2). <br/>
The package provides functions to compute:
1. **RPKM**, 
2. **δRPKM**,
3. selection of genes that are differentially present in the reference genome group 1
4. heatmap plot to highlight the clustering of samples groups being compared, based on the RPKM values of the filtered genes

It also includes methods to perform some batch effects controls and diagnostics plots.


# Load datasets

The package provides some examples datasets to get the hands on.

## Load a coverage table

```
data("coverage_table_N51")
```

## Load a metadata table

```
data("metadata_table_N51")
``` 

Format the metadata table with **loadMetadata()**: 

```
design_table <- loadMetadata(user_metadata = metadata_table_N51,   
                             delta_phenotype_colname = "lineage_type", 
                             heatmapbar_phenotype_colname = "infection", 
                             samples_colname = "sample", 
                             genome_length_colname = "genome_length",
                             mapped_reads_colname = "mapped_reads")
```

# Convert reads counts to RPKM

Format the metadata table with **rpkm()**: 
``` 
rpkmtable <- rpkm(user_metadata = design_table,
                  coverage_table = coverage_table_N51,               
                  delta_phenotype_colname = "lineage_type",      
                  heatmapbar_phenotype_colname = "infection")
```

# Compute deltaRPKM values

The difference in RPKM values for a given gene, between samples of group 1 and group 2 are calculated with **deltarpkm()**:
```
deltarpkm_table <- deltarpkm(rpkm_table = rpkmtable,                          
                             genes_names = unique(rpkmtable$geneID),              
                             samples_colname = "sample",
                             delta_phenotype_colname = "lineage_type",          
                             reference_sample = "JF5203",             
                             nonref_delta_phenotype = "Lineage_II")

```

# Identify genes differentially present

## Strategy

The strategy is to compute the:
1. **_m_** : median deltaRPKM value per gene
2. **_s_** : standard deviation of all the median deltaRPKM values
3. differential gene presence significance threshold, arbitrarily chosen by default as **_2*s_**
4. selection of the genes that present a median deltaRPKM value **_m>=2*s_**

This can be done with the function **deltaRPKMStats()**:
```
stats_table <- deltaRPKMStats(deltarpkm_table = deltarpkm_table)
```

## Visual check of the median deltaRPKM (_m_) values distribution

```
median_plot(data_table = stats_table, 
	    coverage_table = coverage_table_N51[, c("start", "end", "geneID")])
```
This creates a **deltaRpkm_medians_plot.pdf** file in the working directory:

![Median deltaRPKM values distribution across genes](https://github.com/frihaka/deltaRpkm/blob/master/deltaRpkm_medians_plot.png)


## Select the genes that are differentially present in the reference genome group 1

```
differential_present_genes <- unique(stats_table[stats_table$selected_gene %in% "+", ]$geneID)
```

# Heatmap of RPKM values clustering from the selected genes

## Select relevant RPKM values

The RPKM table can be subsetted with **subsetRPKMTable()**:
```
heatmap_table <- subsetRPKMTable(rpkm_table = rpkmtable,
                                 user_metadata = design_table,
                                 delta_phenotype_colname = "lineage_type",
                                 heatmapbar_phenotype_colname = "infection",
                                 sd_filtered_genes = differential_present_genes)
```

## Convert the subsetted RPKM tables to a matrix

Use **convertHeatmapToMatrix()**:
```
heatmap_matrix <- convertHeatmapToMatrix(wide_rpkm_table = heatmap_table,
                                         delta_phenotype_colname = "lineage_type",
                                         heatmapbar_phenotype_colname = "infection")                                         
```

## Plot the heatmap

With the function **rpkmHeatmap()**:
```
rpkmHeatmap(filtered_rpkm_matrix = heatmap_matrix,                  
            user_metadata = design_table,
            heatmapbar_phenotype_colname = "infection")
```

This creates an output figure **deltaRpkm_heatmap.tiff** in the working directory:

![Heatmap](https://github.com/frihaka/deltaRpkm/blob/master/deltaRpkm_heatmap.png)

