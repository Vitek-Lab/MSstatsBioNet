# How are my selected entities connected, and what else do the papers behind those connections link?

Gets the subnetwork of the selected entities, as
[`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
does, then fetches every statement from the papers (PubMed IDs) behind
its edges and adds them. Use it to recover entities that were measured
but missed the cutoffs and were studied with the hits, such as the other
members of a complex.

## Usage

``` r
literature_expanded_subnetwork_query(
  measured_only = TRUE,
  max_statements_per_pmid = NULL
)
```

## Arguments

- measured_only:

  `TRUE` (default) returns only measured nodes: it keeps only the
  statements whose entities all match a row of `entities` (all rows, not
  only the selected ones) or an `include_entities` grounding, by
  namespace and identifier, so a biological process such as cell cycle
  is dropped. `FALSE` keeps the others too, as latent nodes
  (`measured = FALSE`). A message counts the dropped statements.

- max_statements_per_pmid:

  `NULL` (the default) for no limit, or the most statements a paper can
  have for its statements to be added, e.g. `20`: a paper with 25
  statements is left out.

## Value

a `LiteratureExpandedSubnetworkQuery` object, to pass to
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)

## Details

Meant for small lists: for now
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
stops when more than 15 rows of `entities` have
`included_in_query = TRUE` (`passed_cutoffs` and `user_added` rows both
count), before it sends any request. Tighten the cutoffs of
[`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md)
to select fewer. The number of papers is not capped, and a
high-throughput paper can hold many thousands of statements, so the
query can take minutes.

The expansion is one round: the papers come from the subnetwork edges
(after the
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
filters) only, not from the added edges. For INDRA, the PubMed IDs come
from CoGEx `get_pmids_for_stmt_hashes`, the statements from
`get_stmts_for_pmids` (one request per paper; a paper whose request
fails is skipped with a warning), and the evidence counts of the added
statements from `get_stmts_meta_for_stmt_hashes`. A message gives the
number of papers and of added edges.

`max_statements_per_pmid` leaves out papers with many statements, such
as high-throughput screens, whose statements are seldom about the hits
in particular. A paper is left out when CoGEx has more statements from
it than the limit. The count includes statements that `measured_only`
would drop for being outside the input. The paper is still fetched (the
count comes with its statements), and a message lists the papers left
out. Edges of the subnetwork itself are kept, whatever their papers. A
limit can also lose entities that only high-throughput papers link to
the hits: for the UTP-B complex, WDR3 was recovered only with no limit.

Nodes that are rows of `entities` but were not selected get
`measured = TRUE`, `included_in_query = FALSE`, their own statistics,
and `node_role = "literature_neighbor"`. All edges get
`query_type = "literature_expanded_subnetwork"`, so they join to the
network's `provenance` row, and the logical edge column
`literature_expansion` is `FALSE` for the subnetwork edges and `TRUE`
for the added ones.

`include_entities` is added to the subnetwork, as in
[`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md).
An added entity that is a row of `entities` is selected, as with
`select_entities(force_include = )`: it gets `node_role = "user_added"`
and counts toward the limit of 15. One that is not in the input is a
latent node (`measured = FALSE`) with `included_in_query = TRUE` and
`node_role = "user_added"`, and `measured_only = TRUE` keeps the papers'
statements about it.

## See also

[`network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)
for the other questions,
[`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)

## Examples

``` r
literature_expanded_subnetwork_query()
#> An object of class "LiteratureExpandedSubnetworkQuery"
#> Slot "measured_only":
#> [1] TRUE
#> 
#> Slot "max_statements_per_pmid":
#> [1] Inf
#> 
literature_expanded_subnetwork_query(max_statements_per_pmid = 20)
#> An object of class "LiteratureExpandedSubnetworkQuery"
#> Slot "measured_only":
#> [1] TRUE
#> 
#> Slot "max_statements_per_pmid":
#> [1] 20
#> 
# \donttest{
input <- data.frame(Protein = c("CHEK1", "RPA1", "RPA2", "RPA3"),
                    log2FC = c(2, 1.5, 1.8, 0.4),
                    adj.pvalue = c(0.001, 0.01, 0.02, 0.6))
indra <- indra_backend()
entities <- prepare_entities(input, entity_type = "protein",
                             id_type = "hgnc_symbol")
entities <- convert_ids(indra, entities)
entities <- select_entities(entities, pvalue_cutoff = 0.05)
network <- get_network(indra, entities,
                       literature_expanded_subnetwork_query())
#> INDRA literature-expanded subnetwork: how are 3 selected proteins connected to each other, and what else in the input do the papers behind those connections link?
#> Fetching the statements of 131 PubMed ID(s), one request each.
#> Warning: Skipped 2 PubMed ID(s) whose INDRA request failed: 33961781, 33127641.
#> Dropped 243575 of 243645 statement(s) with an entity that is not in the input (measured_only = TRUE).
#> Literature expansion: 131 PubMed ID(s) behind 37 subnetwork statement(s) added 33 edge(s).
table(network$edges$literature_expansion)
#> 
#> FALSE  TRUE 
#>    41    33 
# Leave out papers with more than 20 statements
network <- get_network(indra, entities,
                       literature_expanded_subnetwork_query(
                           max_statements_per_pmid = 20))
#> INDRA literature-expanded subnetwork: how are 3 selected proteins connected to each other, and what else in the input do the papers behind those connections link?
#> Fetching the statements of 131 PubMed ID(s), one request each.
#> Warning: Skipped 1 PubMed ID(s) whose INDRA request failed: 33961781.
#> Left out 69 PubMed ID(s) with more than 20 statements (max_statements_per_pmid): 37244033, 34902432, 27398742, 16412704, 15620706, ... (64 more).
#> Dropped 380 of 408 statement(s) with an entity that is not in the input (measured_only = TRUE).
#> Literature expansion: 131 PubMed ID(s) behind 37 subnetwork statement(s) added 13 edge(s).
# }
```
