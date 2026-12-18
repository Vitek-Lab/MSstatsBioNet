# MSstatsBioNet Introduction

## Installation

Run this code below to install MSstatsBioNet from bioconductor

``` r

if (!require("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("MSstatsBioNet")
```

## Purpose of MSstatsBioNet

The `MSstatsBioNet` package is a member of the `MSstats` family of
packages. It interprets the results of a differential abundance analysis
of mass spectrometry data in the context of prior knowledge networks: it
asks a network database, currently [INDRA](https://www.indra.bio/), how
the analytes that changed are connected, and draws the answer.

This vignette is a quick start. It runs the four steps of every analysis
on a small example:

1.  describe the analytes and convert their identifiers
    (`prepare_entities`, `convert_ids`),
2.  select the analytes to query (`select_entities`),
3.  ask the network database how they are connected (`get_network`), and
4.  draw the network (`cytoscapeNetwork`).

The other vignettes, listed at the end, show each step in more depth.

## Dataset

MSstatsBioNet starts from differential abundance results, with one row
per analyte and comparison: the `ComparisonResult` table of
`groupComparison` in MSstats, `groupComparisonTMT` in MSstatsTMT, or
`groupComparisonPTM` in MSstatsPTM. Any table in the same format works.

The example contains 10 proteins from the comparison of normal adjacent
tissue (`NAT`) with tumor (`T`), a subset of the dataset of this
[paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7331093/). The proteins
were identified with FragPipe and analyzed with MSstats;
`inst/script/groupComparisonModel.R` records the steps:

``` r

library(MSstatsConvert)
library(MSstats)
msstats_input <- FragPipetoMSstatsFormat(fragpipe_output)
processed <- dataProcess(msstats_input)
model <- groupComparison(contrast.matrix = "pairwise", data = processed)
input <- model$ComparisonResult
```

The results are shipped with the package:

``` r

input = data.table::fread(system.file(
    "extdata/groupComparisonModel.csv",
    package = "MSstatsBioNet"
))
knitr::kable(head(input[, c("Protein", "Label", "log2FC", "adj.pvalue")], 3))
```

| Protein | Label    |    log2FC | adj.pvalue |
|:--------|:---------|----------:|-----------:|
| O00217  | NAT vs T | 2.0285031 |  0.0138219 |
| O00330  | NAT vs T | 1.3000941 |  0.0044570 |
| O60313  | NAT vs T | 0.9299641 |  0.0195842 |

## ID Conversion

`prepare_entities` builds the entity table, with one row per analyte. It
records what each analyte is (`entity_type`) and which identifier it is
given by (`id_type`); here UniProt accessions of proteins. For PTM sites
use `entity_type = "ptm_site"`, and for metabolites
`entity_type = "metabolite"` with `id_type = "chemical_name"`.

``` r

library(MSstatsBioNet)
entities <- prepare_entities(input, entity_type = "protein",
                             id_type = "uniprot")
```

`convert_ids` maps each identifier to the namespace the database uses,
here HGNC genes for INDRA.

So that this vignette builds without network access, the chunks that
call INDRA (`convert_ids` and `get_network`) are not run when the
vignette is built. Their results were saved with
`inst/script/quickstart-network.R` and are loaded from
`extdata/quickstart-network.rds` instead. The output below comes from
those saved results.

``` r

indra <- indra_backend()
entities <- convert_ids(indra, entities)
```

``` r

knitr::kable(head(entities[, c("id", "namespace", "entity_id",
                               "entity_name", "logFC", "adj.pvalue")], 3))
```

| id     | namespace | entity_id | entity_name |     logFC | adj.pvalue |
|:-------|:----------|:----------|:------------|----------:|-----------:|
| O00217 | HGNC      | 7715      | NDUFS8      | 2.0285031 |  0.0138219 |
| O00330 | HGNC      | 21350     | PDHX        | 1.3000941 |  0.0044570 |
| O60313 | HGNC      | 8140      | OPA1        | 0.9299641 |  0.0195842 |

## Subnetwork search

`select_entities` flags the analytes to send to the database. Here we
keep those with an adjusted p-value below 0.05, which is all 10. It can
also filter by fold change (`logfc_cutoff`) and direction (`direction`).

``` r

selected <- select_entities(entities, pvalue_cutoff = 0.05)
sum(selected$included_in_query)
#> [1] 10
```

`get_network` with
[`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
asks INDRA how the selected proteins are connected to each other. Other
queries add neighbors that were not measured
([`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md))
or the other statements of the papers behind the edges
([`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)),
and arguments such as `interaction_types` and `min_evidence` narrow the
search.

``` r

network <- get_network(indra, selected, subnetwork_query())
#> INDRA subnetwork: how are 10 selected proteins connected to each other, with no other nodes added?
```

The result has a table of nodes and a table of edges. Each edge is one
INDRA statement, with the number of pieces of evidence supporting it.

``` r

knitr::kable(head(network$nodes[, c("id", "entity_name", "logFC",
                                    "adj.pvalue")], 3))
```

| id     | entity_name |     logFC | adj.pvalue |
|:-------|:------------|----------:|-----------:|
| O00217 | NDUFS8      | 2.0285031 |  0.0138219 |
| O60313 | OPA1        | 0.9299641 |  0.0195842 |
| O75306 | NDUFS2      | 2.4745040 |  0.0044570 |

``` r

knitr::kable(head(network$edges[order(-network$edges$evidence_count),
                                c("source", "target", "interaction",
                                  "evidence_count")], 5),
             row.names = FALSE)
```

| source | target | interaction    | evidence_count |
|:-------|:-------|:---------------|---------------:|
| P05067 | O60313 | Complex        |             23 |
| O60313 | P05067 | Complex        |             23 |
| P05067 | P05362 | Complex        |             13 |
| P05362 | P05067 | Complex        |             13 |
| P05067 | P05362 | IncreaseAmount |              3 |

This package is distributed under the
[Artistic-2.0](https://opensource.org/licenses/Artistic-2.0) license.
However, its dependencies may have different licenses. In this example,
`get_network` depends on INDRA, which is distributed under the [BSD
2-Clause](https://opensource.org/license/bsd-2-clause) license.
Furthermore, INDRA’s knowledge sources may have different licenses for
commercial applications. Please refer to the [INDRA
README](https://github.com/sorgerlab/indra?tab=readme-ov-file#indra-modules)
for more information on its knowledge sources and their associated
licenses.

## Network visualization

`cytoscapeNetwork` draws the network. It embeds in R Markdown documents,
and also renders in the RStudio Viewer and in Shiny. Nodes are colored
by `logFC`, from blue (lower in `NAT`) to red (higher in `NAT`). Click
an edge to read the evidence behind it.

``` r

cytoscapeNetwork(network$nodes, network$edges,
                 displayLabelType = "entity_name")
```

Two of the 10 proteins, PDHX and DIAPH2, have no statement connecting
them to the others, so they are not in the network. APP and NDUFS2 are
each connected to four of the others.

`exportNetworkToHTML` saves the same view to a standalone HTML file, and
`previewNetworkInBrowser` opens it in a web browser.

## Where to go next

- **Case Study: CHEK1 Inhibition in THP-1 Cells**: adding a drug target
  to the query, curating edges, coverage metrics from a neighborhood
  query, comparing the subnetwork with random sets of proteins, and
  expanding it with the literature.
- **Case Study: IFN-gamma Stimulation of Glomerular Endothelial Cells**:
  PTM sites, sites detected in one condition only, keeping edges that
  act on a measured site, adding global profiling, and following up on
  proteins that were not measured.
- **Metabolomics Analysis**: metabolites, and networks that mix
  compounds and proteins.
- **Filtering Subnetworks by Biological Context**: keeping the edges
  whose evidence matches a biological context, and grouping them into
  topics.
- **Visualization Engine with CytoscapeJS**: every option of
  `cytoscapeNetwork`, Shiny integration, and HTML export.

## Session info

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] MSstatsBioNet_1.7.0 MSstats_4.20.0      BiocStyle_2.40.0   
#> 
#> loaded via a namespace (and not attached):
#>  [1] tidyselect_1.2.1      viridisLite_0.4.3     dplyr_1.2.1          
#>  [4] farver_2.1.2          S7_1.0.1              bitops_1.1-0         
#>  [7] fastmap_1.2.0         XML_3.99-0.25         digest_0.6.39        
#> [10] lifecycle_1.0.5       survival_3.8-12       statmod_1.5.3        
#> [13] magrittr_2.0.5        compiler_4.6.2        rlang_1.3.0          
#> [16] sass_0.5.0            tools_4.6.2           yaml_2.3.12          
#> [19] data.table_1.18.6.1   knitr_1.52            stopwords_2.3        
#> [22] htmlwidgets_1.6.4     MSstatsConvert_1.22.1 marray_1.90.0        
#> [25] xml2_1.6.0            RColorBrewer_1.1-3    KernSmooth_2.23-27   
#> [28] purrr_1.3.0           desc_1.4.3            grid_4.6.2           
#> [31] preprocessCore_1.74.0 caTools_1.18.5        ggplot2_4.0.5        
#> [34] scales_1.4.0          gtools_3.9.5          MASS_7.3-66          
#> [37] cli_3.6.6             crayon_1.5.3          rmarkdown_2.32       
#> [40] ragg_1.6.0            reformulas_0.4.4      generics_0.1.4       
#> [43] otel_0.3.0            httr_1.4.9            minqa_1.2.8          
#> [46] cachem_1.1.0          splines_4.6.2         parallel_4.6.2       
#> [49] BiocManager_1.30.27   vctrs_0.7.4           boot_1.3-32          
#> [52] Matrix_1.7-6          jsonlite_2.0.0        bookdown_0.48        
#> [55] ggrepel_0.9.8         systemfonts_1.3.6     limma_3.68.5         
#> [58] plotly_4.12.1         lgr_0.5.2             tidyr_1.3.2          
#> [61] jquerylib_0.1.4       glue_1.8.1            nloptr_2.2.1         
#> [64] pkgdown_2.2.1         gtable_0.3.6          lme4_2.1-0           
#> [67] mlapi_0.1.1           tibble_3.3.1          pillar_1.11.1        
#> [70] htmltools_0.5.9       gplots_3.3.0          float_0.3-4          
#> [73] rsparse_0.5.3         R6_2.6.1              textshaping_1.1.0    
#> [76] Rdpack_2.6.6          evaluate_1.0.5        lattice_0.23-1       
#> [79] rentrez_1.3.0         rbibutils_2.4.1       backports_1.5.1      
#> [82] RhpcBLASctl_0.23-42   bslib_0.12.0          text2vec_0.6.6       
#> [85] Rcpp_1.1.2            nlme_3.1-171          checkmate_2.3.4      
#> [88] xfun_0.63             fs_2.1.0              pkgconfig_2.0.3
```
