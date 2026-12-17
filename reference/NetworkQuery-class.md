# Network query classes

A query says which question
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
asks of the backend. `NetworkQuery` is virtual: create a query with a
constructor such as
[`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md).
See
[`network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)
for the questions each query answers.

## Details

`NeighborhoodQuery` and `LiteratureExpandedSubnetworkQuery` have the
slot `measured_only`; `LiteratureExpandedSubnetworkQuery` also has
`max_statements_per_pmid`:

## Slots

- `measured_only`:

  `TRUE` returns only measured nodes, by keeping only the statements
  whose entities are all rows of the entity table; `FALSE` adds the
  others as latent nodes

- `max_statements_per_pmid`:

  papers with more statements than this are left out of the expansion;
  `Inf` for no limit

## See also

[`network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)
