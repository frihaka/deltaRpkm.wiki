Welcome to the deltaRpkm wiki!


# deltaRpkm
This is an R package whose main purpose is to quickly identify genes potentially involved
in a given phenotype by performing a differential analysis of genes coverage between two sets of
closely related genomes. <br/>
The package provides functions to compute:
1. **RPKM**, 
2. **δRPKM**,
3. selection of genes that are differentially present in the reference genome group 
4. heatmap plot to highlight the clustering of samples groups being compared, based on the RPKM values of the filtered genes

It also includes methods to perform some batch effects controls and diagnostics plots.

# Quick start
The package provides some examples datasets to get the hands on. <br/>

## Load a coverage table
```
data("coverage_table_N51")
```

## Load a metadata table
```
data("metadata_table_N51")
``` 

Format the metadata table with **loadMetadata()**: <br/> 

```
design_table <- loadMetadata(user_metadata = metadata_table_N51,   
                             delta_phenotype_colname = "lineage_type", 
                             heatmapbar_phenotype_colname = "infection", 
                             samples_colname = "sample", 
                             genome_length_colname = "genome_length",
                             mapped_reads_colname = "mapped_reads")
```

## Convert reads counts to RPKM
Format the metadata table with **rpkm()**: 
``` 
rpkmtable <- rpkm(user_metadata = design_table,
                  coverage_table = coverage_table_N51,               
                  delta_phenotype_colname = "lineage_type",      
                  heatmapbar_phenotype_colname = "infection")
```

## Compute deltaRPKM
Format the metadata table with **deltarpkm()**:
```
deltarpkm_table <- deltarpkm(rpkm_table = rpkmtable,                          
                             genes_names = unique(rpkmtable$geneID),              
                             samples_colname = "sample",
                             delta_phenotype_colname = "lineage_type",          
                             reference_sample = "JF5203",             
                             nonref_delta_phenotype = "Lineage_II")

```
## Run basic statistics to identify genes differentially present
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
![Median deltaRPKM values distribution across genes](https://github.com/frihaka/deltaRpkm/blob/master/images/deltaRpkm_medians_plot.pdf)









