# Questions you can ask of a network backend

Each query constructor asks one question of a backend. Pass the query to
[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md).
Every query returns the same `nodes` and `edges` tables (see
[`validate_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/validate_network.md)),
so visualization and filtering work the same whichever question produced
the network. The `query_type` column of `edges` names the query, without
`_query`.

## Details

|  |  |  |  |
|----|----|----|----|
| **Constructor** | **Question** | **Nodes added** | **`query_type`** |
| [`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md) | How are my selected entities connected to each other, with no other nodes added? | none, other than `include_entities` | `"subnetwork"` |
| [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md) | Which entities are directly linked to each selected entity? | entities of the input that were not selected (`node_role = "neighbor"`), and `include_entities` | `"neighborhood"` |
| [`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md) | How are my selected entities connected, and what else do the papers behind those connections link? | entities of the input that were not selected (`node_role = "literature_neighbor"`) | `"literature_expanded_subnetwork"` |

[`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)
and
[`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
both recover entities that were measured but missed the cutoffs, such as
a complex member whose change was not significant. By default they add
no entity outside the input (`measured_only = TRUE`).
[`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
is meant for small lists: for now it stops when more than 15 rows of the
entity table are selected.

More queries (shared regulators, regulator enrichment, paths, and
others) are planned. `backend_capabilities(backend)$query_types` lists
the ones a backend supports.

## Glossary

- entity:

  One row of the entity table from
  [`prepare_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/prepare_entities.md):
  one analyte of the input, such as a protein, a PTM site, or a
  metabolite.

- selected:

  An entity with `included_in_query = TRUE`, set by
  [`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md):
  it passed the cutoffs, or was forced in. Only selected entities are
  sent to the backend.

- in the input (`measured`):

  A node that matches a row of the entity table, whether or not it was
  selected. It carries that row's statistics.

- latent:

  A node that matches no row of the entity table, such as an entity
  added through `include_entities`. It has `measured = FALSE` and `NA`
  statistics. It may still have been measured in another experiment, or
  filtered out before the entity table was built.

- grounding:

  A `"namespace:identifier"` pair that names an entity in a backend,
  such as `"HGNC:11998"` (TP53).

- neighbor:

  A node of the input that was not selected, but that
  [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)
  (`"neighbor"`) or
  [`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
  (`"literature_neighbor"`) found linked to the selected entities. It
  has `measured = TRUE`, `included_in_query = FALSE`, and its own
  statistics.

## See also

[`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
[`backend_capabilities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/backend_capabilities.md)
