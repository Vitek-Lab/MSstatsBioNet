# Case Study: IFN-gamma Stimulation of Glomerular Endothelial Cells

## Installation

Run this code below to install MSstatsBioNet from bioconductor

``` r

if (!require("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("MSstatsBioNet")
```

## Purpose of this vignette

This vignette reanalyzes a phosphoproteomics study end to end with
MSstatsBioNet, following the IFN-gamma case study of the MSstatsBioNet
paper ([bioRxiv,
2026](https://www.biorxiv.org/content/10.64898/2026.07.09.737605v1)). It
shows how to:

1.  convert the phosphosite identifiers to INDRA groundings,
2.  search for a protein-level subnetwork of the differentially abundant
    phosphosites,
3.  search for a site-specific subnetwork, where each phosphorylation
    acts on a measured site, including the sites missing in one
    condition,
4.  add the global profiling results of the same samples to the network,
    and
5.  follow up on proteins of the canonical IFN-gamma pathway (IFNG,
    LGALS1, STAT1, STAT3) that were not measured.

Every network is drawn with `cytoscapeNetwork`, which embeds in R
Markdown documents.

## Dataset

The data come from Boshart et al., *Galectin-1 Modulates Cell Adhesions,
Cavin-1 Phosphorylation, and Vascular Permeability in Kidney Endothelial
Cells* ([Mol Cell Proteomics
2026](https://doi.org/10.1016/j.mcpro.2026.101655); [PubMed
42692155](https://pubmed.ncbi.nlm.nih.gov/42692155)). Glomerular
microvascular endothelial cells (GMECs) were exposed to one of four
conditions: LGALS1 siRNA or a non-targeting control, each followed by
IFN-gamma or vehicle. Phosphopeptide-enriched and global profiling runs
were acquired by data-dependent acquisition and searched with MaxQuant.

The results were analyzed with MSstatsPTM, with the global profiling
adjustment. We use the comparison of the non-targeting control with
IFN-gamma against the non-targeting control with vehicle
(`NT_T vs NT_V`), which isolates the effect of IFN-gamma stimulation.
Two tables of `groupComparisonPTM` are used:

- `ADJUSTED.Model`: the change of each phosphosite, adjusted for the
  change of its protein,
- `PROTEIN.Model`: the change of each protein in the global profiling
  experiment.

``` r

ptm = data.table::fread(system.file(
    "extdata/boshart-2026-ptm-adjusted.csv",
    package = "MSstatsBioNet"
))
global = data.table::fread(system.file(
    "extdata/boshart-2026-protein.csv",
    package = "MSstatsBioNet"
))
knitr::kable(head(ptm, 3))
```

| Protein | Label | log2FC | SE | Tvalue | DF | pvalue | adj.pvalue | GlobalProtein | Adjusted |
|:---|:---|---:|---:|---:|---:|---:|---:|:---|:---|
| Q6NZI2_S169_S171 | NT_T vs NT_V | -5.44112 | 0.373369 | -14.57300 | 6.90562 | 0.0000019 | 0.0016504 | Q6NZI2 | TRUE |
| Q09666_S5752 | NT_T vs NT_V | 3.74910 | 0.320567 | 11.69520 | 6.75199 | 0.0000099 | 0.0042412 | Q09666 | TRUE |
| O00443_S338 | NT_T vs NT_V | -1.74942 | 0.257740 | -6.78754 | 6.75736 | 0.0002994 | 0.0684324 | O00443 | TRUE |

The identifiers are UniProt accessions followed by the sites, such as
`Q6NZI2_S169_S171`. Sites detected in only one of the two conditions
have an infinite `log2FC`: `-Inf` when the site was not detected with
IFN-gamma, `Inf` when it was not detected with vehicle. They have no
p-value.

``` r

c(sites = nrow(ptm), infinite_log2FC = sum(is.infinite(ptm$log2FC)),
  adj.pvalue_below_0.2 = sum(ptm$adj.pvalue < 0.2, na.rm = TRUE))
#>                sites      infinite_log2FC adj.pvalue_below_0.2 
#>                 2726                  569                    5
```

## ID Conversion

`prepare_entities` builds the entity table. With
`entity_type = "ptm_site"` it parses the site from the end of each
identifier and takes the parent protein from `GlobalProtein`.
`convert_ids` then maps each parent protein’s UniProt accession to its
HGNC gene, which INDRA uses.

So that this vignette builds without network access, the chunks that
call INDRA (`convert_ids`, `get_network`, and `filter_by_curation`) are
not run when the vignette is built. Their results were saved with
`inst/script/boshart-2026-network.R` and are loaded from
`extdata/boshart-2026-network.rds` instead. The output below comes from
those saved results.

``` r

library(MSstatsBioNet)
sites <- prepare_entities(ptm, entity_type = "ptm_site", id_type = "uniprot")
proteins <- prepare_entities(global, entity_type = "protein",
                             id_type = "uniprot")
```

``` r

indra <- indra_backend()
sites <- convert_ids(indra, sites)
proteins <- convert_ids(indra, proteins)
```

``` r

knitr::kable(head(sites[, c("id", "parent_id", "site", "namespace",
                            "entity_id", "entity_name")], 3))
```

| id               | parent_id | site      | namespace | entity_id | entity_name |
|:-----------------|:----------|:----------|:----------|:----------|:------------|
| Q6NZI2_S169_S171 | Q6NZI2    | S169_S171 | HGNC      | 9688      | CAVIN1      |
| Q09666_S5752     | Q09666    | S5752     | HGNC      | 347       | AHNAK       |
| O00443_S338      | O00443    | S338      | HGNC      | 8971      | PIK3C2A     |

``` r

c(sites_grounded = sum(!is.na(sites$entity_id)), of = nrow(sites))
#> sites_grounded             of 
#>           2725           2726
c(proteins_grounded = sum(!is.na(proteins$entity_id)), of = nrow(proteins))
#> proteins_grounded                of 
#>              4138              4140
```

## Protein-level subnetwork

### Subnetwork search

`select_entities` flags the sites to send to INDRA. Following the paper,
we keep the sites with an adjusted p-value below 0.2, in both
directions. Sites with an infinite fold change have no p-value, so
`include_infinite_fc = FALSE` leaves them out here.

``` r

selected <- select_entities(sites, pvalue_cutoff = 0.2, direction = "both",
                            include_infinite_fc = FALSE)
knitr::kable(selected[selected$included_in_query,
                      c("id", "entity_name", "site", "logFC",
                        "adj.pvalue")])
```

| id               | entity_name | site      |    logFC | adj.pvalue |
|:-----------------|:------------|:----------|---------:|-----------:|
| Q6NZI2_S169_S171 | CAVIN1      | S169_S171 | -5.44112 |  0.0016504 |
| Q09666_S5752     | AHNAK       | S5752     |  3.74910 |  0.0042412 |
| O00443_S338      | PIK3C2A     | S338      | -1.74942 |  0.0684324 |
| P49407_S412      | ARRB1       | S412      | -3.27832 |  0.0684324 |
| Q9UQ35_S1083     | SRRM2       | S1083     | -1.46376 |  0.0991407 |

`get_network` with
[`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
asks INDRA how the parent proteins of these sites are connected to each
other. With no filters, every statement type and every evidence source
is kept.

``` r

network_protein <- get_network(indra, selected, subnetwork_query())
#> INDRA subnetwork: how are 5 selected PTM sites connected to each other, with no other nodes added?
```

``` r

knitr::kable(network_protein$edges[, c("source", "target", "interaction",
                                       "evidence_count",
                                       "evidence_sources")])
```

| source | target | interaction | evidence_count | evidence_sources |
|:-------|:-------|:------------|---------------:|:-----------------|
| Q09666 | Q6NZI2 | Complex     |              1 | {“sparser”: 1}   |
| O00443 | P49407 | Complex     |              1 | {“biogrid”: 1}   |
| P49407 | O00443 | Complex     |              1 | {“biogrid”: 1}   |
| P49407 | Q9UQ35 | Complex     |              1 | {“biogrid”: 1}   |
| Q9UQ35 | P49407 | Complex     |              1 | {“biogrid”: 1}   |
| Q6NZI2 | Q09666 | Complex     |              1 | {“sparser”: 1}   |

INDRA returns an undirected statement, such as `Complex`, once in each
direction, so these rows hold three statements. CAVIN1 and AHNAK are
reported in the same complex by one text-mined sentence. ARRB1 is
reported near PIK3C2A and SRRM2 by high-throughput affinity capture
experiments in BioGRID.

### Network visualization

None of these edges says which site, if any, the interaction depends on.

``` r

cytoscapeNetwork(network_protein$nodes, network_protein$edges,
                 displayLabelType = "entity_name")
```

## Site-specific subnetwork

### Subnetwork search with infinite fold changes

Few papers study single phosphosites, so a site-specific search needs a
larger starting set. Sites detected in only one condition may be the
most interesting ones: they may signal a switch from on to off.
`include_infinite_fc = TRUE` adds them to the query. We assume that a
missing site was missing because its abundance was low in that
condition, which suits data-dependent acquisition: it selects ions for
fragmentation by MS1 abundance. To make the network easier to read, we
search the down-regulated sites only, so `direction = "down"` keeps the
sites with a negative fold change, including `-Inf`.

``` r

selected_site <- select_entities(sites, pvalue_cutoff = 0.2,
                                 direction = "down",
                                 include_infinite_fc = TRUE)
table(selected = selected_site$included_in_query,
      infinite = is.infinite(selected_site$logFC))
#>         infinite
#> selected FALSE TRUE
#>    FALSE  2153  246
#>    TRUE      4  323
```

We keep only `Phosphorylation` statements.

``` r

network_site <- get_network(indra, selected_site, subnetwork_query(),
                            interaction_types = "Phosphorylation")
#> INDRA subnetwork: how are 327 selected PTM sites connected to each other, with no other nodes added?
```

``` r

nrow(network_site$edges)
#> [1] 132
```

### Keeping edges that act on a measured site

INDRA reports the site each phosphorylation acts on, in the `site`
column of the edges. `filter_by_ptm_site` keeps only the edges whose
site is one of the sites of their target in the network.

``` r

network_site <- filter_by_ptm_site(network_site)
#> Dropping 119 edge(s) whose site is not a PTM site of their target in the network.
nrow(network_site$edges)
#> [1] 13
```

### Removing evidence curated as incorrect

INDRA’s curators mark some evidence as incorrect. `filter_by_curation`
subtracts it from each edge’s evidence count and drops the edges left
with none.

``` r

network_site <- filter_by_curation(network_site, min_evidence = 1)
```

``` r

knitr::kable(network_site$edges[, c("source", "target", "site",
                                    "evidence_count")], row.names = FALSE)
```

| source | target | site | evidence_count |
|:-------|:-------|:-----|---------------:|
| Q9Y624 | P27361 | Y204 |              2 |
| Q9Y624 | P27361 | T202 |              2 |
| P23588 | P62753 | S244 |              1 |
| P23588 | P62753 | S240 |              1 |
| Q8IVT5 | P27361 | Y204 |              8 |
| Q8IVT5 | P27361 | T202 |              8 |
| P15531 | Q8IVT5 | S406 |              1 |
| P27361 | Q14247 | S405 |              4 |
| P27361 | Q16204 | S244 |             16 |
| P27361 | Q9Y613 | S498 |              1 |
| P27361 | P49407 | S412 |             14 |
| P27361 | Q05209 | S571 |              2 |
| P27361 | P29590 | S36  |              2 |

Each edge should still be read in the context of the experiment. As in
the paper, we remove the NME1 to KSR1 edge: after curation, a single
piece of evidence supports it.

``` r

network_site$edges <- deleteEdgeFromNetwork(network_site$edges, "P15531",
                                            "Q8IVT5", "Phosphorylation")
```

### Network visualization

`cytoscapeNetwork` draws a protein with sites as one node, with a small
node for each site around it. Sites missing with IFN-gamma have
`node_role = "one_condition_missing"` and are drawn at the end of the
color scale.

``` r

cytoscapeNetwork(network_site$nodes, network_site$edges,
                 displayLabelType = "entity_name")
```

MAPK3 (ERK1) is central: its activating sites T202 and Y204 were not
detected with IFN-gamma, and it is known to phosphorylate several
down-regulated sites. Among them is ARRB1 at S412, the only site of the
network measured in every condition. Lin et al. showed with several
assays that MAPK3 phosphorylates ARRB1 at S412, as part of a feedback
loop in clathrin-mediated endocytosis. Click the edge to read its
evidence.

## Adding global profiling

A site may change because its protein’s abundance changed. The global
profiling experiment on the same samples tells the two apart.
`add_entity_values` copies the `logFC` and `adj.pvalue` of an entity
table onto the matching nodes of a network, without a new query. The
entity table must come from `select_entities`, whose cutoffs set the
`node_role` of each node that gets values. We use the same cutoff as for
the sites.

``` r

proteins <- select_entities(proteins, pvalue_cutoff = 0.2)
network_site <- add_entity_values(network_site, proteins)
#> 2 row(s) of entities have no grounding and can match nodes only by id.
#> Copied the values of entities to 0 node row(s), and added a protein-level row to 11 protein(s) with only PTM site rows.
protein_rows <- network_site$nodes[is.na(network_site$nodes$site), ]
knitr::kable(protein_rows[, c("entity_name", "node_role", "logFC",
                              "adj.pvalue")], row.names = FALSE)
```

| entity_name | node_role  |     logFC | adj.pvalue |
|:------------|:-----------|----------:|-----------:|
| ARRB1       | user_added | -0.213072 |   0.961007 |
| NME1        | user_added |  0.152097 |   0.969759 |
| EIF4B       | user_added |  0.621527 |   0.961007 |
| MAPK3       | user_added | -0.193241 |   0.961007 |
| PML         | user_added |  0.913136 |   0.961007 |
| RPS6        | user_added |  0.257346 |   0.961007 |
| PTPN12      | user_added | -0.675038 |   0.961007 |
| CTTN        | user_added | -0.111315 |   0.983941 |
| CCDC6       | user_added |  0.863826 |   0.961007 |
| FHOD1       | user_added |  0.098751 |   0.982811 |
| F11R        | user_added |  0.107160 |   0.994101 |

None of these proteins changed in abundance, so their site changes are
not explained by changes in protein abundance. In the visualization,
each protein node is colored by its global change and each site node by
its adjusted change. Borders show whether the values that fill a node
passed the cutoffs of their own experiment.

``` r

cytoscapeNetwork(network_site$nodes, network_site$edges,
                 displayLabelType = "entity_name")
```

## Following up on the canonical IFN-gamma pathway

### Subnetwork search with added proteins

The site-specific network does not say why MAPK3’s sites went down.
IFN-gamma signals through JAK-STAT, and galectin-1 (LGALS1) is the
protein knocked down in this study. None of IFNG, LGALS1, STAT1, or
STAT3 has a measured phosphosite, so we add them to the query with
`include_entities`, as HGNC groundings. MAPK3 is measured, so
`force_include` keeps its sites in the query whatever their statistics.
We keep `Phosphorylation` and `Inhibition` statements with text-mined
evidence.

``` r

regulators <- c(IFNG = "HGNC:5438", LGALS1 = "HGNC:6561",
                STAT1 = "HGNC:11362", STAT3 = "HGNC:11364",
                MAPK3 = "HGNC:6877")
selected_canonical <- select_entities(sites, pvalue_cutoff = 0.2,
                                      logfc_cutoff = 0.1,
                                      direction = "both",
                                      include_infinite_fc = FALSE,
                                      force_include = unname(regulators))
#> 4 force_include value(s) match no entity: HGNC:5438, HGNC:6561, HGNC:11362, HGNC:11364. To add them as nodes, pass them to get_network(include_entities = ).
```

The message names the four regulators that match no row of `sites`,
which is expected: `include_entities` adds them.

``` r

network_canonical <- get_network(
    indra, selected_canonical, subnetwork_query(),
    interaction_types = c("Phosphorylation", "Inhibition"),
    min_evidence = 1,
    evidence_sources = INDRA_TEXT_MINED_SOURCES,
    include_entities = unname(regulators)
)
#> INDRA subnetwork: how are 6 selected PTM sites and 5 added entities connected to each other, with no other nodes added?
network_canonical <- filter_by_curation(network_canonical, min_evidence = 1)
```

``` r

nrow(network_canonical$edges)
#> [1] 34
```

### Curating the edges

The added proteins are well studied, so most edges between them, such as
the mutual inhibition of STAT1 and STAT3, say nothing about MAPK3’s
sites. Following the paper, we keep the edges that can explain the
direction of MAPK3’s sites and remove the others with
`deleteEdgeFromNetwork`.

``` r

to_remove <- data.frame(
    source = c("P49407", "P49407", "P27361", "P49407", "LGALS1", "P27361",
               "P27361", "STAT3", "IFNG", "IFNG", "P27361", "STAT1",
               "P27361", "STAT1", "STAT1", "STAT3", "IFNG", "STAT1",
               "STAT1", "LGALS1"),
    target = c("STAT1", "IFNG", "P49407", "P27361", "IFNG", "STAT3",
               "STAT3", "IFNG", "STAT3", "P27361", "IFNG", "P27361",
               "STAT1", "P27361", "STAT3", "STAT1", "STAT1", "IFNG",
               "IFNG", "P27361"),
    interaction = c("Inhibition", "Inhibition", "Inhibition",
                    "Phosphorylation", "Inhibition", "Inhibition",
                    "Phosphorylation", "Inhibition", "Inhibition",
                    "Phosphorylation", "Inhibition", "Inhibition",
                    "Phosphorylation", "Phosphorylation", "Inhibition",
                    "Inhibition", "Inhibition", "Inhibition",
                    "Phosphorylation", "Phosphorylation")
)
for (i in seq_len(nrow(to_remove))) {
    network_canonical$edges <- deleteEdgeFromNetwork(
        network_canonical$edges, to_remove$source[i], to_remove$target[i],
        to_remove$interaction[i])
}
knitr::kable(network_canonical$edges[, c("source", "target", "interaction",
                                         "site", "evidence_count")],
             row.names = FALSE)
```

| source | target | interaction     | site | evidence_count |
|:-------|:-------|:----------------|:-----|---------------:|
| STAT3  | P27361 | Inhibition      | NA   |              2 |
| IFNG   | STAT1  | Phosphorylation | NA   |           1557 |
| IFNG   | STAT1  | Phosphorylation | Y701 |             99 |
| IFNG   | STAT3  | Phosphorylation | Y705 |             10 |
| IFNG   | STAT1  | Phosphorylation | M1   |              1 |
| IFNG   | STAT3  | Phosphorylation | NA   |            227 |
| IFNG   | STAT1  | Phosphorylation | S727 |             98 |
| IFNG   | STAT3  | Phosphorylation | S727 |              1 |
| P27361 | P49407 | Phosphorylation | S412 |             14 |
| P27361 | P49407 | Phosphorylation | NA   |              2 |
| LGALS1 | STAT3  | Phosphorylation | Y705 |              2 |
| LGALS1 | STAT3  | Phosphorylation | NA   |              6 |
| LGALS1 | STAT1  | Phosphorylation | NA   |              1 |

### Adding global profiling and inferred directions

We add the global profiling values as before. The four added proteins
have no measured phosphosites, so their activity in this study is
inferred from prior knowledge: IFN-gamma stimulation activates STAT1 and
STAT3 by phosphorylation, and Boshart et al. confirmed phospho-STAT1
Y701 up-regulation by western blot under the same treatment. We encode
these inferred directions as a small entity table, as if from a separate
experiment: `+1` for up, `0` for no inferred change.
`add_entity_values(overwrite = TRUE)` writes them over any values the
nodes already have. `pvalue_cutoff = 0` marks them as not passing the
cutoffs, so they keep a dashed border.

``` r

inferred <- data.frame(Protein = c("STAT1", "STAT3", "IFNG", "LGALS1"),
                       log2FC = c(1, 1, 1, 0), adj.pvalue = 1)
inferred <- convert_ids(indra, prepare_entities(inferred,
                                                entity_type = "protein",
                                                id_type = "hgnc_symbol"))
```

``` r

network_canonical <- add_entity_values(network_canonical, proteins)
#> 2 row(s) of entities have no grounding and can match nodes only by id.
#> Copied the values of entities to 3 node row(s), and added a protein-level row to 2 protein(s) with only PTM site rows.
inferred <- select_entities(inferred, pvalue_cutoff = 0)
network_canonical <- add_entity_values(network_canonical, inferred,
                                       overwrite = TRUE)
#> Copied the values of entities to 4 node row(s), and added a protein-level row to 0 protein(s) with only PTM site rows.
```

An asterisk on the label marks the proteins whose direction is inferred.

``` r

star_inferred <- function(nodes, inferred_names) {
    starred <- nodes$entity_name %in% inferred_names
    nodes$entity_name[starred] <- paste0(nodes$entity_name[starred], "*")
    nodes
}
network_canonical$nodes <- star_inferred(network_canonical$nodes,
                                         inferred$entity_name)
knitr::kable(network_canonical$nodes[, c("entity_name", "site", "node_role",
                                         "logFC", "adj.pvalue")], row.names = FALSE)
```

| entity_name | site      | node_role      |     logFC | adj.pvalue |
|:------------|:----------|:---------------|----------:|-----------:|
| ARRB1       | NA        | user_added     | -0.213072 |  0.9610070 |
| ARRB1       | S412      | passed_cutoffs | -3.278320 |  0.0684324 |
| MAPK3       | NA        | user_added     | -0.193241 |  0.9610070 |
| MAPK3       | T202_Y204 | user_added     |      -Inf |         NA |
| STAT3\*     | NA        | user_added     |  1.000000 |  1.0000000 |
| IFNG\*      | NA        | user_added     |  1.000000 |  1.0000000 |
| STAT1\*     | NA        | user_added     |  1.000000 |  1.0000000 |
| LGALS1\*    | NA        | user_added     |  0.000000 |  1.0000000 |

### Network visualization

``` r

cytoscapeNetwork(network_canonical$nodes, network_canonical$edges,
                 displayLabelType = "entity_name")
```

### Reading the network

The network holds one inhibition from STAT3 to MAPK3. Its MAPK3-specific
evidence is sparse, but at the level of the ERK family, INDRA holds
kidney-specific evidence that STAT3 attenuates ERK activation in
proximal tubular cells. Together with the evidence that galectin-1 leads
to STAT3 phosphorylation, this suggests a hypothesis: IFN-gamma
stimulation raised STAT3 phosphorylation, which lowered MAPK3
phosphorylation and then ARRB1 S412 phosphorylation. Less phosphorylated
ARRB1 can bind SRC and trigger clathrin-mediated endocytosis. Edges are
prior knowledge from INDRA, not evidence from this experiment, and the
inferred directions are assumptions, so the hypothesis needs validation,
for example a phospho-STAT3 western blot.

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

- Boshart A, Farkona S, Rajasekar S, et al. Galectin-1 Modulates Cell
  Adhesions, Cavin-1 Phosphorylation, and Vascular Permeability in
  Kidney Endothelial Cells: Insights From Proteomics, Phosphoproteomics,
  and Functional Studies. *Mol Cell Proteomics*. 2026;25(10):101655.
  [doi:10.1016/j.mcpro.2026.101655](https://doi.org/10.1016/j.mcpro.2026.101655).
  PMID: [42692155](https://pubmed.ncbi.nlm.nih.gov/42692155).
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
