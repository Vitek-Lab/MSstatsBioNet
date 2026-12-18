# Case Study: CHEK1 Inhibition in THP-1 Cells

## Installation

Run this code below to install MSstatsBioNet from bioconductor

``` r

if (!require("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("MSstatsBioNet")
```

## Purpose of this vignette

This vignette reanalyzes a chromatin proteomics experiment end to end
with MSstatsBioNet, following the CHEK1 case study of the MSstatsBioNet
paper ([bioRxiv,
2026](https://www.biorxiv.org/content/10.64898/2026.07.09.737605v1)). It
shows how to:

1.  convert UniProt mnemonics to INDRA groundings,
2.  search for the subnetwork connecting the differentially abundant
    proteins to the drug’s target, and draw it,
3.  measure how well each protein is covered by the literature, with a
    neighborhood query,
4.  ask whether the subnetwork is more connected than random sets of
    proteins, and
5.  expand the subnetwork with the other statements of the papers behind
    its edges.

Every network is drawn with `cytoscapeNetwork`, which embeds in R
Markdown documents.

## Dataset

THP-1 cells, a human monocytic leukemia cell line, were treated with a
panel of small molecules or DMSO, and their chromatin-bound proteins
were profiled by data-independent acquisition and searched with DIA-NN.
The data are described in the MSstatsBioNet paper ([bioRxiv,
2026](https://www.biorxiv.org/content/10.64898/2026.07.09.737605v1)).
The results were processed with MSstats `dataProcess` and compared with
`groupComparison`.

We use the comparison of PF477736, an inhibitor of checkpoint kinase 1
(CHEK1), against DMSO. MSstats labeled it `DMSO vs PF477736`, so we
negate `log2FC` so that a positive value means more abundant with
PF477736. Proteins with an `issue`, such as those measured in only one
condition, are left out, as in the paper.

``` r

input = data.table::fread(system.file(
    "extdata/thp1-pf477736.csv",
    package = "MSstatsBioNet"
))
input$log2FC = -input$log2FC
input = input[is.na(input$issue), ]
input$Label = "PF477736 vs DMSO"
knitr::kable(head(input, 3))
```

| Protein | Label | log2FC | SE | Tvalue | DF | pvalue | adj.pvalue | issue |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|
| 1433B_HUMAN | PF477736 vs DMSO | 0.1938850 | 0.202837 | -0.955863 | 86 | 0.341821 | 0.987282 | NA |
| 1433E_HUMAN | PF477736 vs DMSO | 0.0901003 | 0.512565 | -0.175783 | 86 | 0.860878 | 0.990557 | NA |
| 1433F_HUMAN | PF477736 vs DMSO | 0.0836759 | 0.432817 | -0.193328 | 86 | 0.847158 | 0.990557 | NA |

Two proteins are differentially abundant at an adjusted p-value below
0.05.

``` r

knitr::kable(input[input$adj.pvalue < 0.05,
                   c("Protein", "log2FC", "adj.pvalue")])
```

| Protein    |   log2FC | adj.pvalue |
|:-----------|---------:|-----------:|
| RFA1_HUMAN | 1.014840 |  0.0031333 |
| RFA2_HUMAN | 0.741572 |  0.0159858 |

## ID Conversion

`prepare_entities` builds the entity table, one row per protein. The
identifiers are UniProt mnemonics, such as `RFA1_HUMAN`, so
`id_type = "uniprot_mnemonic"`. `convert_ids` maps each one to its HGNC
gene, which INDRA uses.

So that this vignette builds without network access, the chunks that
call INDRA (`convert_ids`, `get_network`, and
`random_subnetwork_baseline`) are not run when the vignette is built.
Their results were saved with `inst/script/thp1-chek1-network.R` and are
loaded from `extdata/thp1-chek1-network.rds` instead. The output below
comes from those saved results.

``` r

library(MSstatsBioNet)
entities <- prepare_entities(input, id_column = "Protein",
                             entity_type = "protein",
                             id_type = "uniprot_mnemonic")
```

``` r

indra <- indra_backend()
entities <- convert_ids(indra, entities)
```

``` r

knitr::kable(head(entities[, c("id", "namespace", "entity_id",
                               "entity_name", "logFC", "adj.pvalue")], 3))
```

| id          | namespace | entity_id | entity_name |     logFC | adj.pvalue |
|:------------|:----------|:----------|:------------|----------:|-----------:|
| 1433B_HUMAN | HGNC      | 12849     | YWHAB       | 0.1938850 |   0.987282 |
| 1433E_HUMAN | HGNC      | 12851     | YWHAE       | 0.0901003 |   0.990557 |
| 1433F_HUMAN | HGNC      | 12853     | YWHAH       | 0.0836759 |   0.990557 |

``` r

c(grounded = sum(!is.na(entities$entity_id)), of = nrow(entities))
#> grounded       of 
#>     4659     4688
```

## Subnetwork search

`select_entities` flags the proteins to send to INDRA: those with an
adjusted p-value below 0.05. PF477736 is reported to inhibit the kinase
activity of CHEK1, so we add CHEK1 to the query with `force_include`, as
an HGNC grounding. CHEK1 was measured, but did not change.

``` r

CHEK1 <- "HGNC:1925"
selected <- select_entities(entities, pvalue_cutoff = 0.05,
                            force_include = CHEK1)
knitr::kable(selected[selected$included_in_query,
                      c("id", "entity_name", "logFC", "adj.pvalue",
                        "user_added")], row.names = FALSE)
```

| id         | entity_name |    logFC | adj.pvalue | user_added |
|:-----------|:------------|---------:|-----------:|:-----------|
| CHK1_HUMAN | CHEK1       | 0.237101 |  0.9872820 | TRUE       |
| RFA1_HUMAN | RPA1        | 1.014840 |  0.0031333 | FALSE      |
| RFA2_HUMAN | RPA2        | 0.741572 |  0.0159858 | FALSE      |

`get_network` with
[`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
asks INDRA how these proteins are connected to each other. To start from
the literature most relevant to a kinase inhibitor, we keep
`Phosphorylation` statements with at least 5 pieces of evidence.

``` r

subnetwork <- get_network(indra, selected, subnetwork_query(),
                          interaction_types = "Phosphorylation",
                          min_evidence = 5)
#> INDRA subnetwork: how are 3 selected proteins connected to each other, with no other nodes added?
```

``` r

knitr::kable(subnetwork$edges[, c("source", "target", "interaction",
                                  "evidence_count")])
```

| source     | target     | interaction     | evidence_count |
|:-----------|:-----------|:----------------|---------------:|
| CHK1_HUMAN | RFA2_HUMAN | Phosphorylation |              6 |
| CHK1_HUMAN | RFA1_HUMAN | Phosphorylation |             17 |
| RFA2_HUMAN | CHK1_HUMAN | Phosphorylation |              5 |

Each edge should be read in the context of the experiment. The RPA2 to
CHEK1 edge describes a feedback loop that does not fit this one, so we
remove it with `deleteEdgeFromNetwork`.

``` r

subnetwork$edges <- deleteEdgeFromNetwork(subnetwork$edges, "RFA2_HUMAN",
                                          "CHK1_HUMAN", "Phosphorylation")
```

## Network visualization

Nodes are colored by `logFC`. A solid border marks a protein that passed
the cutoffs, and a dashed border one that was added to the query, here
CHEK1. Click an edge to read the evidence behind it.

``` r

cytoscapeNetwork(subnetwork$nodes, subnetwork$edges,
                 displayLabelType = "entity_name")
```

CHEK1 is known to phosphorylate both RPA1 and RPA2. Liu et al. reported
that CHEK1 phosphorylation of RPA1 may decrease its binding to
single-stranded DNA during DNA damage repair. Inhibiting CHEK1 may then
increase RPA1 binding, which fits the higher abundance of RPA1 in this
chromatin-bound fraction. The evidence for RPA2 points the same way.

## Coverage metrics with the neighborhood query

A subnetwork can only show what the literature has studied. Before
reading much into the edges that are present or absent, it helps to know
how well each protein is covered.
[`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)
asks INDRA for every statement about each selected protein. With
`measured_only = FALSE`, it keeps the statements whose other entities
were not measured, so the counts reflect the whole literature.

Besides the proteins of the subnetwork, we add RPA3. RPA1, RPA2, and
RPA3 form the RPA heterotrimer, and RPA3 had a large fold change that
did not pass the cutoff.

``` r

knitr::kable(entities[entities$entity_name %in% c("RPA1", "RPA2", "RPA3"),
                      c("id", "entity_name", "logFC", "adj.pvalue")],
             row.names = FALSE)
```

| id         | entity_name |    logFC | adj.pvalue |
|:-----------|:------------|---------:|-----------:|
| RFA1_HUMAN | RPA1        | 1.014840 |  0.0031333 |
| RFA2_HUMAN | RPA2        | 0.741572 |  0.0159858 |
| RFA3_HUMAN | RPA3        | 1.699040 |  0.4615200 |

``` r

RPA3 <- "HGNC:10291"
selected_neighborhood <- select_entities(entities, pvalue_cutoff = 0.05,
                                         force_include = c(CHEK1, RPA3))
neighborhood <- get_network(indra, selected_neighborhood,
                            neighborhood_query(measured_only = FALSE))
#> INDRA neighborhood: which entities are directly linked to each of 4 selected proteins?
neighborhood_edges <- neighborhood$edges
neighborhood_nodes <- neighborhood$nodes
```

The saved neighborhood keeps only the columns used below.

``` r

nrow(neighborhood_edges)
#> [1] 17051
```

Unlike the other queries, the neighborhood query keeps one edge per
statement and per pair of entities, so a Complex statement with three
members gives three edges. We count statements with `statement_id`. For
each protein we count:

- `statements`: the statements about it,
- `measured_statements`: those that link it to another protein measured
  in this experiment,
- `partners` and `measured_partners`: the entities it is linked to, and
  how many of them were measured.

``` r

measured_ids <- neighborhood_nodes$id[neighborhood_nodes$measured]
query_ids <- c(CHEK1 = "CHK1_HUMAN", RPA1 = "RFA1_HUMAN",
               RPA2 = "RFA2_HUMAN", RPA3 = "RFA3_HUMAN")
coverage <- do.call(rbind, lapply(names(query_ids), function(name) {
    node <- query_ids[[name]]
    touching <- neighborhood_edges[neighborhood_edges$source == node |
                                       neighborhood_edges$target == node, ]
    partner <- ifelse(touching$source == node, touching$target,
                      touching$source)
    is_measured <- partner %in% measured_ids & partner != node
    partners <- setdiff(unique(partner), node)
    data.frame(
        protein = name,
        statements = length(unique(touching$statement_id)),
        measured_statements = length(unique(
            touching$statement_id[is_measured])),
        partners = length(partners),
        measured_partners = sum(partners %in% measured_ids)
    )
}))
knitr::kable(coverage)
```

| protein | statements | measured_statements | partners | measured_partners |
|:--------|-----------:|--------------------:|---------:|------------------:|
| CHEK1   |       5722 |                1661 |     2449 |               550 |
| RPA1    |       3942 |                2360 |     3605 |              2195 |
| RPA2    |       3956 |                2485 |     3345 |              2132 |
| RPA3    |       3105 |                2108 |     3051 |              2083 |

``` r

counts <- t(as.matrix(coverage[, c("statements", "measured_statements")]))
colnames(counts) <- coverage$protein
barplot(counts, beside = TRUE, col = c("grey40", "steelblue"),
        ylim = c(0, 1.15 * max(counts)), ylab = "Statements")
legend("topright", legend = c("All statements", "With a measured partner"),
       fill = c("grey40", "steelblue"), bty = "n")
```

![Number of INDRA statements about each protein, and the number that
link it to another protein measured in this
experiment.](CHEK1-Case-Study_files/figure-html/unnamed-chunk-21-1.png)

Number of INDRA statements about each protein, and the number that link
it to another protein measured in this experiment.

The kind of knowledge differs between proteins, too. The share of each
statement type shows whether a protein is known mostly from complexes,
from modifications, or from regulation.

``` r

type_counts <- sapply(query_ids, function(node) {
    touching <- neighborhood_edges[neighborhood_edges$source == node |
                                       neighborhood_edges$target == node, ]
    touching <- touching[!duplicated(touching$statement_id), ]
    table(touching$interaction)[unique(neighborhood_edges$interaction)]
})
type_counts[is.na(type_counts)] <- 0
rownames(type_counts) <- unique(neighborhood_edges$interaction)
top_types <- names(sort(rowSums(type_counts), decreasing = TRUE))[1:5]
shares <- rbind(type_counts[top_types, ],
                Other = colSums(type_counts[!rownames(type_counts) %in%
                                                top_types, , drop = FALSE]))
shares <- sweep(shares, 2, colSums(shares), "/")
par(mar = c(5, 4, 1, 9), xpd = TRUE)
barplot(shares, col = hcl.colors(nrow(shares), "Set 2"),
        ylab = "Share of statements")
legend("topright", inset = c(-0.35, 0), legend = rownames(shares),
       fill = hcl.colors(nrow(shares), "Set 2"), bty = "n")
```

![Share of each statement type among the statements about each
protein.](CHEK1-Case-Study_files/figure-html/unnamed-chunk-22-1.png)

Share of each statement type among the statements about each protein.

All four proteins have thousands of statements, but of different kinds.
Those about CHEK1 are mostly about regulation and modification
(phosphorylation, activation, inhibition), and few of its partners were
measured here. Those about RPA1, RPA2, and RPA3 are mostly Complex
statements, and most of their partners were measured. A protein with
many measured partners is linked to many random sets of measured
proteins, so the number of edges alone can overstate how specific a
subnetwork is. The random baseline below accounts for this.

## Random baseline

Is the subnetwork more connected than a random set of proteins of the
same size would be? `random_subnetwork_baseline` draws random sets of
proteins from the entity table, gets the subnetwork of each set, and
compares three metrics of the observed subnetwork with those of the
random ones:

- `n_edges`: the number of edges,
- `total_evidence`: the sum of their evidence counts,
- `normalized_evidence`: the sum over edges of the evidence count
  divided by the geometric mean of the neighborhood evidence of its two
  proteins. An edge scores near 1 when it holds most of the evidence of
  both its proteins, and near 0 when it is one of many edges of a
  well-studied protein, so this metric does not grow just because a set
  holds well-studied proteins.

The observed network is the subnetwork of RPA1, RPA2, and CHEK1, with no
filters on statement type or evidence: the random sets use the filters
of the observed network, read from its provenance, and its query must
not use `include_entities`. So we select the three proteins directly in
the entity table. Each simulation sends one subnetwork request, and each
protein drawn one neighborhood request the first time it is drawn, so
500 simulations take from several minutes to an hour, depending on how
many distinct proteins are drawn and how fast INDRA responds. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first to repeat the
draws.

``` r

baseline_entities <- select_entities(entities, pvalue_cutoff = 0.05)
baseline_entities$included_in_query <- baseline_entities$id %in%
    c("RFA1_HUMAN", "RFA2_HUMAN", "CHK1_HUMAN")
sum(baseline_entities$included_in_query)
#> [1] 3
```

``` r

baseline_network <- get_network(indra, baseline_entities, subnetwork_query())
set.seed(2026)
baseline <- random_subnetwork_baseline(indra, baseline_entities,
                                       baseline_network,
                                       n_simulations = 500)
```

`baseline$summary` gives, for each metric, the observed value, the mean
and standard deviation of the simulated values, and the empirical
p-value: the share of simulated networks at least as high as the
observed one.

``` r

knitr::kable(baseline$summary, digits = 3)
```

| metric              | observed |  mean |    sd | empirical_p |
|:--------------------|---------:|------:|------:|------------:|
| n_edges             |   25.000 | 0.070 | 0.305 |       0.002 |
| total_evidence      |  205.000 | 0.126 | 0.704 |       0.002 |
| normalized_evidence |    0.047 | 0.000 | 0.001 |       0.002 |

The histograms show the simulated values, with the observed value in
red.

``` r

metric_labels <- c(n_edges = "Number of edges",
                   total_evidence = "Total evidence count",
                   normalized_evidence = "Normalized evidence count")
par(mfrow = c(1, 3))
for (metric in names(metric_labels)) {
    random_values <- baseline$simulations[[metric]]
    observed_value <- baseline$observed[[metric]]
    hist(random_values, breaks = 30,
         xlim = range(c(random_values, observed_value)),
         main = metric_labels[[metric]], xlab = metric_labels[[metric]],
         col = "grey70", border = "grey40")
    abline(v = observed_value, col = "red", lwd = 2)
}
```

![Metrics of the subnetworks of 500 random sets of 3 proteins. The red
line marks the subnetwork of RPA1, RPA2, and
CHEK1.](CHEK1-Case-Study_files/figure-html/unnamed-chunk-27-1.png)

Metrics of the subnetworks of 500 random sets of 3 proteins. The red
line marks the subnetwork of RPA1, RPA2, and CHEK1.

Most random sets of three proteins have no edge at all, and none comes
near the observed subnetwork on any metric. The empirical p-value of
each metric is therefore 1 / 501, the smallest that 500 simulations can
give. The normalized evidence shows that this is not only because CHEK1
and the RPA proteins are well studied: their edges hold a larger share
of their own evidence than the edges of any random set.

## Literature-expanded subnetwork

The subnetwork shows only the edges among the selected proteins.
Proteins that were studied together with them, but missed the cutoffs,
are left out.
[`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
gets the subnetwork, then fetches every statement of the papers (PubMed
IDs) behind its edges, and adds those whose entities are all in the
input, as `literature_neighbor` nodes with their own statistics.

Some papers, such as high-throughput screens, hold thousands of
statements that are seldom about the selected proteins in particular.
`max_statements_per_pmid = 10` leaves out the papers with more than 10
statements. We keep `Complex` and `Phosphorylation` statements with
text-mined evidence, and add CHEK1 again with `include_entities`.

``` r

literature <- get_network(
    indra, select_entities(entities, pvalue_cutoff = 0.05),
    literature_expanded_subnetwork_query(max_statements_per_pmid = 10),
    interaction_types = c("Complex", "Phosphorylation"),
    min_evidence = 5,
    evidence_sources = INDRA_TEXT_MINED_SOURCES,
    include_entities = CHEK1
)
#> INDRA literature-expanded subnetwork: how are 3 selected proteins connected to each other, and what else in the input do the papers behind those connections link?
```

``` r

c(edges = nrow(literature$edges),
  statements = length(unique(literature$edges$statement_id)))
#>      edges statements 
#>         21         18
knitr::kable(literature$nodes[, c("entity_name", "node_role", "logFC",
                                  "adj.pvalue")], row.names = FALSE)
```

| entity_name | node_role           |      logFC | adj.pvalue |
|:------------|:--------------------|-----------:|-----------:|
| ATP5F1B     | literature_neighbor |  0.0777858 |  0.9872820 |
| ATR         | literature_neighbor | -0.3476250 |  0.9872820 |
| ATRIP       | literature_neighbor |  0.6723760 |  0.9872820 |
| BLM         | literature_neighbor |  0.1291990 |  0.9872820 |
| BRCA2       | literature_neighbor | -0.0882982 |  0.9903420 |
| CHEK1       | user_added          |  0.2371010 |  0.9872820 |
| ERCC2       | literature_neighbor |  0.3380520 |  0.9872820 |
| MRE11       | literature_neighbor |  0.0303406 |  0.9872820 |
| NBN         | literature_neighbor |  0.0359711 |  0.9903420 |
| PRKDC       | literature_neighbor |  0.0847098 |  0.9872820 |
| RAD50       | literature_neighbor |  0.0922086 |  0.9872820 |
| RAD51       | literature_neighbor | -0.1107900 |  0.9905570 |
| RPA1        | passed_cutoffs      |  1.0148400 |  0.0031333 |
| RPA2        | passed_cutoffs      |  0.7415720 |  0.0159858 |
| RPA3        | literature_neighbor |  1.6990400 |  0.4615200 |
| RFC4        | literature_neighbor |  0.1221910 |  0.9761360 |
| RPS4X       | literature_neighbor |  0.0252449 |  0.9903420 |
| XRCC6       | literature_neighbor |  0.0788042 |  0.9872820 |

As before, we remove the RPA2 to CHEK1 feedback edge.

``` r

literature$edges <- deleteEdgeFromNetwork(literature$edges, "RFA2_HUMAN",
                                          "CHK1_HUMAN", "Phosphorylation")
```

``` r

cytoscapeNetwork(literature$nodes, literature$edges,
                 displayLabelType = "entity_name")
```

The expansion recovers RPA3 as a `literature_neighbor`: papers
describing CHEK1 and RPA phosphorylation also describe RPA1, RPA2, and
RPA3 forming the RPA heterotrimer. RPA3 was more abundant with PF477736,
though not significantly after multiple testing correction, which may
reflect an underpowered experiment. Together, these suggest a
hypothesis: inhibiting CHEK1 disrupted a DNA damage checkpoint that
removes the RPA heterotrimer from single-stranded DNA by
phosphorylation, so more of the complex stayed bound to chromatin. A
phosphoproteomics experiment under CHEK1 inhibition, showing lower RPA1
and RPA2 phosphorylation, would test it. Edges are prior knowledge from
INDRA, not evidence from this experiment.

This package is distributed under the
[Artistic-2.0](https://opensource.org/licenses/Artistic-2.0) license.
However, its dependencies may have different licenses. In this example,
get_network with the INDRA backend depends on INDRA, which is
distributed under the [BSD
2-Clause](https://opensource.org/license/bsd-2-clause) license.
Furthermore, INDRA’s knowledge sources may have different licenses for
commercial applications. Please refer to the [INDRA
README](https://github.com/sorgerlab/indra?tab=readme-ov-file#indra-modules)
for more information on its knowledge sources and their associated
licenses.

## References

- MSstatsBioNet preprint. *bioRxiv*. 2026.
  [doi:10.64898/2026.07.09.737605](https://www.biorxiv.org/content/10.64898/2026.07.09.737605v1).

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
#> [1] MSstatsBioNet_1.7.1 MSstats_4.20.0      BiocStyle_2.40.0   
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
