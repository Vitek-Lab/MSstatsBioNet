# Which entities are directly linked to each selected entity?

Asks INDRA for every statement about each selected entity, and returns
the entities those statements link it to. Use it to recover entities
that were measured but missed the cutoffs and are linked to the hits,
such as a member of a complex whose change was not significant.

## Usage

``` r
neighborhood_query(measured_only = TRUE)
```

## Arguments

- measured_only:

  `TRUE` (default) returns only measured nodes: it keeps only the
  statements whose entities all match a row of `entities` (all rows, not
  only the selected ones) or an `include_entities` grounding, by
  namespace and identifier, so a biological process such as cell cycle
  is dropped. `FALSE` keeps the others too, as latent nodes
  (`measured = FALSE`). A message counts the dropped statements.

## Value

a `NeighborhoodQuery` object, to pass to
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)

## Details

To ask for the neighbors of proteins you did not measure, pass them to
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
as `include_entities` (HGNC groundings such as `"HGNC:1925"`, for now).
They are queried along with the selected rows; deselect every row to
query them alone. With `measured_only = TRUE`, the network then holds
their neighbors in your data, with their statistics. An added entity
that is not in the input is a latent node (`measured = FALSE`) with
`node_role = "user_added"`, named by INDRA; one that is a row of
`entities` is selected, as with
[`select_entities`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md)`(force_include = )`.

For INDRA, each selected entity is one request to CoGEx
`get_statements`, which asks for all of its statements: a few seconds
each for a well-studied protein. The number of selected entities is not
limited. The entity is sent by its INDRA name (`entity_name` from
[`convert_ids()`](https://vitek-lab.github.io/MSstatsBioNet/reference/convert_ids.md)),
so
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
stops when a selected row has none. Statements are kept only when one of
their entities carries the selected row's grounding, so a statement
about another entity with the same name is dropped. A statement returned
for several selected entities is counted once.

Nodes that are rows of `entities` but were not selected get
`measured = TRUE`, `included_in_query = FALSE`, their own statistics,
and `node_role = "neighbor"`. Edges get `query_type = "neighborhood"`.

Every statement keeps its own edge (a Complex gives one per member
pair): unlike the other queries, statements with the same entities,
type, and site are not merged into one edge, so statements that differ
only in entity state (e.g. a mutated enzyme) each show. A statement with
only a residue or only a position has that as its `site` (e.g. `"S"` or
`"345"`).

## See also

[`network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)
for the other questions,
[`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)

## Examples

``` r
neighborhood_query()
#> An object of class "NeighborhoodQuery"
#> Slot "measured_only":
#> [1] TRUE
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
network <- get_network(indra, entities, neighborhood_query())
#> INDRA neighborhood: which entities in the input are directly linked to each of 3 selected proteins?
#> Dropped 64 statement(s) that match a selected entity by name only, without its namespace and identifier.
#> Dropped 14366 of 14490 statement(s) with an entity that is not in the input (measured_only = TRUE).
network$nodes[, c("id", "included_in_query", "node_role")]
#>      id included_in_query      node_role
#> 1 CHEK1              TRUE passed_cutoffs
#> 2  RPA1              TRUE passed_cutoffs
#> 3  RPA2              TRUE passed_cutoffs
#> 4  RPA3             FALSE       neighbor
# The neighbors in the data of ATR, which was not measured
entities$included_in_query <- FALSE
atr <- get_network(indra, entities, neighborhood_query(),
                   include_entities = "HGNC:882")
#> INDRA neighborhood: which entities in the input are directly linked to each of 1 added entity?
#> Dropped 26 statement(s) that match a selected entity by name only, without its namespace and identifier.
#> Dropped 5676 of 5791 statement(s) with an entity that is not in the input (measured_only = TRUE).
atr$nodes[, c("id", "measured", "node_role")]
#>      id measured  node_role
#> 1 CHEK1     TRUE   neighbor
#> 2  RPA1     TRUE   neighbor
#> 3  RPA2     TRUE   neighbor
#> 4  RPA3     TRUE   neighbor
#> 5   ATR    FALSE user_added
# }
```
