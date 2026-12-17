# Compare a subnetwork with random sets of entities of the same size

Asks whether the selected entities are more connected than random sets
of the same size. The *observed network* is `network`, the subnetwork of
the selected entities. The function draws `n_simulations` random sets of
N rows of `entities`, where N is the number of rows with
`included_in_query = TRUE`, gets the subnetwork of each set (a
*simulated network*), and computes three metrics for the observed
network and each simulated one. Plot the histograms of the simulated
values and compare the observed values with them.

## Usage

``` r
random_subnetwork_baseline(backend, entities, network, n_simulations = 100)
```

## Arguments

- backend:

  a network backend that supports
  [`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
  and
  [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md),
  such as
  [`indra_backend()`](https://vitek-lab.github.io/MSstatsBioNet/reference/indra_backend.md)

- entities:

  entity table from
  [`convert_ids()`](https://vitek-lab.github.io/MSstatsBioNet/reference/convert_ids.md)
  and
  [`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md),
  the one `network` was retrieved with. Its selected rows set N, and all
  its grounded rows are drawn from.

- network:

  the observed network, from
  `get_network(backend, entities, subnetwork_query())`, with its
  `provenance`. It must not use `include_entities`.

- n_simulations:

  number of random sets to draw

## Value

a list with

- `simulations`:

  one row per simulated network: `simulation`, the `entities` drawn (row
  `id`s joined by `";"`), and the three metrics.

- `observed`:

  one row with the selected `entities` and the metrics of `network`.

- `summary`:

  one row per metric: `observed`, the `mean` and `sd` of the simulated
  values, and `empirical_p`, the share of simulated networks at least as
  high as the observed one, as `(1 + count) / (1 + n_simulations)`.

## Details

Sets are drawn uniformly, without replacement, from every row of
`entities` that has a grounding and an INDRA name, whether or not it was
selected. `entities` is the background: pass the list of proteins the
random sets should come from.

The *neighborhood evidence* of an entity, \\s_u\\, is the total evidence
of its edges to the rows of `entities`: the `evidence_count` of the
edges touching it in
[`neighborhood_query`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)`(measured_only = TRUE)`,
run with that entity as the only starting point. It is fetched once per
entity (once per protein for PTM site rows, which share their protein's
node).

The metrics, for the edges of a network:

- `n_edges`:

  the number of edge rows. Two entities linked by statements of several
  types or sites count once per edge row. An undirected statement (e.g.
  Complex), which the subnetwork returns once per direction with the
  same `statement_id`, counts once, here and in the other metrics and
  the neighborhood evidence.

- `total_evidence`:

  the sum of `evidence_count`.

- `normalized_evidence`:

  the sum, over edge rows, of \\e\_{uv} / \sqrt{s_u s_v}\\, where
  \\e\_{uv}\\ is the edge's `evidence_count` and \\s_u\\ the
  neighborhood evidence of entity u. An edge scores near 1 when it holds
  most of the evidence of both of its entities, and near 0 when it is
  one of many edges of a well-studied entity such as TP53, so this
  metric does not grow just because a set holds well-studied entities. A
  self-loop is not double-counted: its term is \\e\_{uu} / s_u\\.

The neighborhood evidence of an entity is raised to at least the
evidence of its edges in the network being scored, so each term is at
most 1. Without this, a term could exceed 1: for example, a Complex
whose other member is not in `entities` still gives a subnetwork edge
between two queried entities, but `measured_only = TRUE` drops the whole
statement from their neighborhoods.

The simulated networks use the filters `network` was retrieved with
(`interaction_types`, `min_evidence`, `min_confidence`,
`evidence_sources`, read from `network$provenance`), so observed and
simulated values are comparable.

Meant for small selections: N must be from 2 to 15. Each simulation is
one subnetwork request, and each entity drawn is one neighborhood
request the first time it is drawn (a few seconds for a well-studied
protein), so 100 simulations can take several minutes. Draws use R's
random number generator: call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first to repeat them.

## See also

[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
[`network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)

## Examples

``` r
# \donttest{
input <- data.frame(
    Protein = c("CHEK1", "RPA1", "RPA2", "RPA3", "ATR", "TP53", "MDM2"),
    log2FC = c(2, 1.5, 1.8, 0.4, 0.1, 0.2, -0.3),
    adj.pvalue = c(0.001, 0.01, 0.02, 0.6, 0.7, 0.5, 0.4))
indra <- indra_backend()
entities <- prepare_entities(input, entity_type = "protein",
                             id_type = "hgnc_symbol")
entities <- convert_ids(indra, entities)
entities <- select_entities(entities, pvalue_cutoff = 0.05)
network <- get_network(indra, entities, subnetwork_query())
#> INDRA subnetwork: how are 3 selected proteins connected to each other, with no other nodes added?
set.seed(1)
baseline <- random_subnetwork_baseline(indra, entities, network,
                                       n_simulations = 10)
#> Drawing 10 random sets of 3 entities from 7 rows of entities: one subnetwork request per set, and one neighborhood request per distinct entity drawn.
baseline$summary
#>                metric    observed         mean           sd empirical_p
#> 1             n_edges  37.0000000   46.8000000 2.995478e+01   0.6363636
#> 2      total_evidence 247.0000000 5623.2000000 1.078149e+04   0.7272727
#> 3 normalized_evidence   0.3757644    0.4564371 4.081581e-01   0.5454545
hist(baseline$simulations$normalized_evidence,
     main = "Simulated networks", xlab = "Normalized evidence")
abline(v = baseline$observed$normalized_evidence, col = "red")

# }
```
