# Keep the edges that modify a PTM site in the network

Keeps an edge when its `site` is one of the PTM sites of its target,
that is, of a node row with the target's `id`. For a network built from
MSstatsPTM results, these are the edges that explain a site in the
input, e.g. a kinase phosphorylating a site whose phosphorylation
changed. Each edge is checked on its own, so the order of this filter
and
[`filter_by_curation()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filter_by_curation.md)
doesn't matter.

## Usage

``` r
filter_by_ptm_site(network)
```

## Arguments

- network:

  list of `nodes` and `edges` from
  [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
  with PTM site rows in `nodes` (entity tables with
  `entity_type = "ptm_site"`)

## Value

`network`, with the edges whose site is not a site of their target
removed, and the nodes they leave without edges. Stops when no edges
remain.

## Details

Edges without a `site` are dropped. These include every edge that isn't
a modification (`Complex`, `Activation`, ...), and every edge from a
backend that reports no sites, such as STRING: filter an INDRA network
before merging it with one from such a backend, if those edges should
stay. Nodes are dropped when they had edges and lost them all. Nodes
that had no edge, and other elements of `network`, such as `provenance`,
are kept.

Node sites are split on `"_"` (several sites of one peptide, e.g.
`"S1039_S1042"`) and `";"` (members of a protein group); edge sites on
`";"`.

## See also

[`add_entity_values()`](https://vitek-lab.github.io/MSstatsBioNet/reference/add_entity_values.md)

## Examples

``` r
# A phosphorylation network of the down-regulated sites of the IFNG
# case study, saved by inst/script/boshart-2026-network.R
saved <- readRDS(system.file("extdata/boshart-2026-network.rds",
                             package = "MSstatsBioNet"))
network <- filter_by_ptm_site(saved$network_site_raw)
#> Dropping 119 edge(s) whose site is not a PTM site of their target in the network.
head(network$edges[, c("source", "target", "site")])
#>    source target site
#> 1  Q9Y624 P27361 Y204
#> 2  Q9Y624 P27361 T202
#> 11 P23588 P62753 S244
#> 14 P23588 P62753 S240
#> 31 Q8IVT5 P27361 Y204
#> 32 Q8IVT5 P27361 T202
```
