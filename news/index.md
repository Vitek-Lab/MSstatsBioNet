# Changelog

## MSstatsBioNet (development version)

### New features

- A new API for building networks from MSstats results, which separates
  the steps that
  [`annotateProteinInfoFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/annotateProteinInfoFromIndra.md)
  and
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  combine, and works for proteins, PTM sites, and metabolites:

  - [`prepare_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/prepare_entities.md)
    builds an entity table with one row per analyte, its entity type
    (`"protein"`, `"ptm_site"`, `"metabolite"`, …), identifier system,
    organism, and statistics. It copies `log2FC`, `log10FC`, or `logFC`
    to `logFC`, parses PTM sites (with the parent protein from
    `GlobalProtein`, except where MSstatsPTM wrote `"missing"`), and
    stops when the input has several comparisons in `Label` unless
    `label` names one.
  - [`indra_backend()`](https://vitek-lab.github.io/MSstatsBioNet/reference/indra_backend.md)
    creates the INDRA backend, and
    [`backend_capabilities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/backend_capabilities.md)
    lists what a backend supports.
  - [`convert_ids()`](https://vitek-lab.github.io/MSstatsBioNet/reference/convert_ids.md)
    grounds the entity table (CoGEx for UniProt IDs and mnemonics, Gilda
    for gene symbols and chemical names), and
    [`get_entity_properties()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_entity_properties.md)
    adds `is_transcription_factor`, `is_kinase`, and `is_phosphatase`.
    UniProt IDs may be FASTA headers, as FragPipe writes them
    (`sp|P32004|L1CAM_HUMAN`, or `sp|P32004|L1CAM_HUMAN_S1194` for a
    site): `id` keeps the header and the accession is converted.
  - [`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md)
    flags the rows that pass the cutoffs, and drops none, so that nodes
    in the input are recognized even when they fail the cutoffs.
  - `get_network(backend, entities, query = subnetwork_query())` queries
    the backend and returns `nodes` and `edges` that meet the contract.
    It takes `interaction_types`, `min_evidence`, `min_confidence` (new:
    drops edges below it, and edges with no score), `evidence_sources`,
    and `include_entities`. It prints the question it asks as a message,
    e.g. “INDRA subnetwork: how are 42 selected proteins connected to
    each other, with no other nodes added?”.
  - [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
    also returns `provenance`, a one-row table recording when the
    network was retrieved (`retrieved_at`, UTC), from which backend,
    URL, and data version (`NA` for INDRA, which has none), for which
    organism, with which arguments, and with which MSstatsBioNet
    version. INDRA’s data changes over time, so this is the only record
    of which data a network came from.
    [`merge_networks()`](https://vitek-lab.github.io/MSstatsBioNet/reference/merge_networks.md)
    combines the provenance of its networks.
  - `save_network(network, file)` saves a network, with its provenance,
    to an `.rds` file (warning when the provenance was lost by
    rebuilding the list), and `load_network(file)` reads it back and
    checks it with
    [`validate_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/validate_network.md).
  - [`?network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)
    describes the questions a query can ask, with a glossary.
    [`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
    is the first; more are planned.
  - `get_evidence(backend, edges)` returns the evidence sentences and
    PubMed IDs behind each edge, looked up by `statement_id`.
  - `get_curations(backend, edges)` counts, for each statement, the
    evidence curated as incorrect, and
    `filter_by_curation(network, min_evidence = 1)` subtracts it from
    `evidence_count`, drops the edges left below `min_evidence` (and
    edges left with no evidence), and drops the nodes left without
    edges. Like
    [`get_evidence()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_evidence.md),
    it uses the backend named in each edge’s `backend_database` unless
    `backend` is given. `indra_backend(curation_url = )` sets the INDRA
    database URL.
  - `merge_networks(..., entities = NULL)` combines networks from
    several queries or backends. An edge from two queries (same
    `source`, `target`, `backend_database`, and `statement_id`) becomes
    one row with the `query_type` values joined by `;`, keeping the copy
    with the most evidence; the same relation from two backends stays
    two rows. Node roles are joined by `;`, and `included_in_query` is
    `TRUE` if the node was in any query. `has_measured_sites` is set on
    every row of a protein with sites in any network, so merging a
    protein network with a PTM network marks the protein-level rows too.
    `measured`, `logFC`, and `adj.pvalue` must agree across the networks
    unless `entities` is passed, in which case they (and
    `has_measured_sites`) are recomputed from it.
  - `INDRA_DATABASE_SOURCES` and `INDRA_TEXT_MINED_SOURCES` list INDRA’s
    evidence sources (curated databases, and text-mining systems), so
    `get_network(evidence_sources = INDRA_DATABASE_SOURCES)` keeps only
    edges with curated-database evidence. They use INDRA’s internal
    names (`"psp"` for PhosphoSitePlus, `"pc"` for Pathway Commons, …),
    which are the names in `edges$evidence_sources`.
    `backend_capabilities()$evidence_sources` lists both. A name in
    neither list, in `get_network(evidence_sources =)` or
    `getSubnetworkFromIndra(sources_filter =)`, gives a warning that
    suggests the internal name where there is one (e.g. `"psp"` for
    `"phosphosite"`).
  - `filter_by_ptm_site(network)` keeps the edges whose `site` is a PTM
    site of their target in the network, checking each edge on its own,
    and drops the nodes left without edges; it stops when no edges
    remain. Unlike `getSubnetworkFromIndra(filter_by_ptm_site = TRUE)`,
    which is unchanged, it doesn’t keep an edge for an unmeasured site
    because another statement between the same two nodes hits a measured
    one, splits node sites of protein groups on `;`, and keeps isolated
    nodes and `provenance`.
  - `add_entity_values(network, entities, overwrite = FALSE)` copies the
    `logFC` and `adj.pvalue` of a grounded entity table onto the
    matching nodes of a network, without a query: for example, global
    profiling results (MSstatsPTM’s `PROTEIN.Model`) onto a network
    built from PTM results. Nodes match by `id` and `site`, then by
    grounding, so a node named by the backend (e.g. a kinase added with
    `include_entities`) matches too. A protein with only PTM site rows
    gets a protein-level row, so its node is colored by the global
    result. Nodes that already have values stop the call unless
    `overwrite = TRUE`.
  - The S4 classes `NetworkBackend`, `IndraBackend`, `NetworkQuery`, and
    `SubnetworkQuery` are exported, so other packages can add backends.

- New INDRA query
  [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)
  recovers entities that were measured but missed the cutoffs and are
  linked to the hits, such as RPA3 next to RPA1 and RPA2. It asks CoGEx
  `get_statements` for every statement about each selected entity (one
  request each, by INDRA name, with no limit), keeps those in which an
  entity carries the selected row’s namespace and identifier, and
  returns the entities they link to. Edges have
  `query_type = "neighborhood"`.

  - Each statement keeps its own edge (statements with the same
    entities, type, and site are not merged, as they are in the
    subnetwork query), and a statement with only a residue or only a
    position has that as its `site`.
  - By default it keeps only statements whose entities are all rows of
    the entity table (`measured_only = TRUE`), matched by namespace and
    identifier; `FALSE` adds the others as latent nodes.
  - A recovered row gets `measured = TRUE`, `included_in_query = FALSE`,
    its own statistics, and `node_role = "neighbor"`.
  - `include_entities` (HGNC groundings, for now) adds proteins that
    were not measured as starting points: with every row deselected, the
    network holds their neighbors in the data.
  - The S4 class `NeighborhoodQuery` is exported.

- New INDRA query
  [`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
  recovers entities that were studied with the hits. It gets the
  subnetwork of the selected entities, then the statements of the papers
  (PubMed IDs) behind its edges, one CoGEx request per paper, and adds
  them. It is meant for small lists for now:
  [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
  stops, before any request, when more than 15 rows have
  `included_in_query = TRUE`.

  - Edges have `query_type = "literature_expanded_subnetwork"`, and the
    new logical edge column `literature_expansion` says which edges were
    added by the papers.
  - `max_statements_per_pmid` (default `NULL`, no limit) leaves out
    papers with more statements than the limit, such as high-throughput
    screens. The count is taken before `measured_only` drops statements
    outside the input, and subnetwork edges are kept whatever their
    papers.
  - `measured_only` works as in
    [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md).
    A recovered row gets `node_role = "literature_neighbor"`.
  - The S4 class `LiteratureExpandedSubnetworkQuery` is exported.

- New function
  `random_subnetwork_baseline(backend, entities, network, n_simulations = 100)`
  compares a subnetwork with random sets of the same size (N, the number
  of selected rows, from 2 to 15). It draws N rows uniformly from every
  grounded row of `entities`, gets each set’s subnetwork (a simulated
  network) with the filters `network` was retrieved with, and returns
  per-simulation metrics, the observed values, and a summary (mean, SD,
  empirical p-value). The metrics are the number of edge rows, the total
  `evidence_count`, and a normalized evidence: the sum of
  `e_uv / sqrt(s_u * s_v)` over edges, where `s_u` is entity u’s
  neighborhood evidence, its total evidence to the rows of `entities`,
  so that well-studied entities such as TP53 don’t dominate.

- New function
  [`validate_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/validate_network.md)
  checks a `list(nodes, edges)` network against the edge and node
  contract (v1.0): required columns and types, the statement-type and
  entity-type vocabularies, value ranges, `NA` statistics on nodes that
  are not in the input data, and that every edge’s source and target are
  nodes. It stops with an error listing every problem found.

- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  draws the node status columns. Nodes not in the input data
  (`measured = FALSE`) have no fill and a grey border, and the legend
  lists them as “not in input data”; nodes with an `NA` `logFC` have no
  fill. `node_role` sets the border: solid for nodes that passed the
  cutoffs, dashed for nodes in the network for another reason, such as
  `"user_added"` nodes from `force_include_other` or `include_entities`.
  A missing or `NA` `node_role` draws a solid border. `entity_type` sets
  the node shape: hexagon for metabolites and lipids, diamond for drugs,
  octagon for complexes, barrel for families. The legend shows only the
  node styles, shapes, and edge types present, and covers every
  statement type of the contract.

- [`filterSubnetworkByContext()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filterSubnetworkByContext.md),
  [`decomposeSubnetworkByTopic()`](https://vitek-lab.github.io/MSstatsBioNet/reference/decomposeSubnetworkByTopic.md),
  [`decomposeSubnetworkIntoHierarchicalTopics()`](https://vitek-lab.github.io/MSstatsBioNet/reference/decomposeSubnetworkIntoHierarchicalTopics.md),
  [`compareTopicModels()`](https://vitek-lab.github.io/MSstatsBioNet/reference/compareTopicModels.md),
  and
  [`bootstrapTopicModels()`](https://vitek-lab.github.io/MSstatsBioNet/reference/bootstrapTopicModels.md)
  take a `backend` argument. By default each edge’s evidence comes from
  the backend named in its `backend_database` column, so a network
  subset or rebuilt with `list(nodes =, edges =)` still works. Pass
  `backend` to use one built with non-default settings, such as
  `indra_backend(cogex_url = )`.

- The introduction vignette (MSstatsBioNet) is rewritten as a quick
  start with the new API:
  [`prepare_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/prepare_entities.md),
  [`convert_ids()`](https://vitek-lab.github.io/MSstatsBioNet/reference/convert_ids.md),
  [`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md),
  [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
  and
  [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  on `extdata/groupComparisonModel.csv`, ending with a guide to the
  other vignettes. It no longer runs MSstatsConvert and MSstats, and
  builds without network access: the INDRA results it shows are saved by
  `inst/script/quickstart-network.R` in
  `extdata/quickstart-network.rds`.

- The PTM-Analysis vignette is removed; the IFNG case study covers PTM
  sites and global profiling. `extdata/garrido-2024.csv`, used only by
  it, is removed.

- Two case-study vignettes reanalyze the studies of the MSstatsBioNet
  paper end to end. CHEK1-Case-Study (THP-1 cells treated with the CHEK1
  inhibitor PF477736, `extdata/thp1-pf477736.csv`) covers ID conversion,
  the subnetwork search, coverage metrics from
  [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md),
  the
  [`random_subnetwork_baseline()`](https://vitek-lab.github.io/MSstatsBioNet/reference/random_subnetwork_baseline.md)
  histograms, and the
  [`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
  network. IFNG-Case-Study (IFN-gamma stimulation of glomerular
  endothelial cells, Boshart et al. 2026,
  `extdata/boshart-2026-ptm-adjusted.csv`,
  `extdata/boshart-2026-protein.csv`) covers protein-level and
  site-specific subnetworks with infinite fold changes, global profiling
  values, and a follow-up on IFNG, LGALS1, STAT1, and STAT3. The INDRA
  results they load are saved by `inst/script/thp1-chek1-network.R` and
  `inst/script/boshart-2026-network.R`.

### Breaking changes

- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  reads the edge `directed` column: an undirected edge has no arrow and
  is drawn once for both directions, even when the reverse edge is
  missing. Edges without the column treat `Complex` and `Association` as
  undirected. Previously a `Complex` edge without its reverse was drawn
  as directed.

- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  colours a protein with PTM `site` rows from its row with no `site`. A
  protein with only site rows is drawn as an uncoloured container, and
  its site nodes keep their own colours. Previously it took the colour
  of its first row, often a site’s fold change.

- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  no longer draws an `NA` `logFC` as the grey of a zero fold change.

- The edges returned by
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  follow the edge contract. Columns are renamed, with no aliases:
  `stmt_hash` to `statement_id` (now always character, taken from
  INDRA’s full-precision `matches_hash`), `evidenceLink` to
  `evidence_url`, `evidenceCount` to `evidence_count` (now integer), and
  `sourceCounts` to `evidence_sources`. New columns: `directed` (`FALSE`
  for symmetric types such as `Complex`), `confidence` (INDRA belief
  score), `backend_database` (`"INDRA"`), and `query_type`
  (`"subnetwork"`).
  [`filterSubnetworkByContext()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filterSubnetworkByContext.md),
  the topic-model functions, and
  [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  read the new names, so edges built by hand for them must use
  `statement_id` and `evidence_url`.

- `evidence_url` links to the INDRA page for that one statement. The old
  `evidenceLink` listed every statement between the two agents.

- The
  [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  widget’s `_edge_clicked` Shiny input reports `evidence_url` in place
  of `evidenceLink`.

- The nodes returned by
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  follow the node contract. Columns are renamed, with no aliases:
  `entityName` to `entity_name`, `entityId` to `entity_id`, and `Site`
  to `site`. `logFC` keeps its name, whatever the log base of the input.
  New column: `namespace`, the grounding namespace(s) aligned with
  `entity_id`. The ID columns are always character, even when every
  grounded ID is numeric.

- [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  calls
  [`validate_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/validate_network.md)
  on its result, so it stops with an error instead of returning a
  network that breaks the contract.

- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md),
  [`exportNetworkToHTML()`](https://vitek-lab.github.io/MSstatsBioNet/reference/exportNetworkToHTML.md),
  and
  [`previewNetworkInBrowser()`](https://vitek-lab.github.io/MSstatsBioNet/reference/previewNetworkInBrowser.md)
  read the new node column names (`entity_name`, `site`). Nodes built by
  hand for them must use these names.

- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  now errors when `displayLabelType` is not `"id"` or `"entity_name"`.
  Other values used to fall back to `"id"` silently.

- The nodes returned by
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  say whether each node is in the input data and why it is in the
  network. New columns: `entity_type` (`"protein"`, `"ptm_site"`,
  `"metabolite"`, `"family"`, …), `measured` (`TRUE` for analytes in
  `input`), `included_in_query`, `node_role` (`"passed_cutoffs"`, or
  `"user_added"` for nodes there only through `force_include_other`),
  and `has_measured_sites` (`TRUE` for proteins with PTM site rows).
  `nodes` is now always a data.frame, also when `input` is a data.table.

- Nodes added through `force_include_other` that are not in `input` have
  `NA` for `logFC` and `adj.pvalue`, and `measured = FALSE`. They used
  to get `logFC = 0` and `adj.pvalue = 1`, which looked like a protein
  in the input data with no change. They now also carry INDRA’s
  namespace and identifier, and an `entity_type` from the namespace
  (FamPlex families are `"family"`).

- INDRA statements between identifiers that are equal but in different
  namespaces (`HGNC:1234` and `CHEBI:1234`) are no longer merged into
  one edge. The order of the edge rows can differ from earlier versions.

- When several rows of `input` share a grounding, e.g. two isoforms of
  one gene (`P04637` and `P04637-2`) or a protein and a protein group
  that contains it (`P04637` and `P04637;P02342`), each row is its own
  node, with its own statistics, and gets the INDRA edges of that
  grounding. One statement can therefore give several edges with the
  same `statement_id`. A statement from a grounding to itself (a
  homodimer) gives each such node a self-loop, not edges between them.
  Before, the rows were merged into one node named after the INDRA gene
  (`TP53`) with `logFC = 0` and `adj.pvalue = 1`.

- [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  stops when `input` has more than one comparison in its `Label` column,
  or repeats a `Protein` value. Filter `input` to one comparison first.

- PTM sites are parsed from the end of each `;`-separated member of
  `Protein`: `CLH1_HUMAN_S148` gives site `S148` (was `HUMAN_S148`),
  `P1_S148;P2_T5` gives sites `S148;T5` (was `S148;P2_T5`), and an
  identifier whose last part is not a site (`P1_S148_extra`) has none. A
  PTM row without a `GlobalProtein` column is drawn on its parent
  protein’s node (`P1`), not on a node of its own (`P1_S148`).

- The message about rows with no grounding now counts only the rows that
  pass the cutoffs, since only those are sent to INDRA.

- [`validate_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/validate_network.md)
  requires the node columns `entity_type`, `entity_name`, `namespace`,
  `entity_id`, `measured`, `included_in_query`, and `node_role`.

### Bug fixes

- [`annotateProteinInfoFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/annotateProteinInfoFromIndra.md)
  grounds PTM sites whose `GlobalProtein` is `"missing"`, MSstatsPTM’s
  value in `ADJUSTED.Model` for sites whose protein has no global
  profiling result. They were left ungrounded, and so were missing from
  the network of
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md).
  Their `GlobalProtein` is now the protein without its site.

### Deprecated

- `cytoscapeNetwork(displayLabelType = "entityName")` (and the same
  argument of
  [`exportNetworkToHTML()`](https://vitek-lab.github.io/MSstatsBioNet/reference/exportNetworkToHTML.md)
  and
  [`previewNetworkInBrowser()`](https://vitek-lab.github.io/MSstatsBioNet/reference/previewNetworkInBrowser.md))
  is deprecated. It gives a warning and is treated as `"entity_name"`,
  the renamed nodes column. It will become defunct in the next
  Bioconductor release.
- In
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md),
  the arguments `paper_count_cutoff`, `correlation_cutoff`, and
  `protein_level_data` are deprecated. Supplying any of them gives a
  warning. They will become defunct in the next Bioconductor release and
  be removed in the one after.
  - `paper_count_cutoff` is now ignored. INDRA does not return paper
    counts (the `paperCount` column is always 1), so the default had no
    effect and values of 2 or more removed every edge and raised an
    error.
  - `correlation_cutoff` and `protein_level_data` still work during the
    deprecation period. The `paperCount` and `correlation` columns of
    the returned edges will be removed when the arguments become
    defunct.

### Internal changes

- The JavaScript libraries of the
  [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  widget (Cytoscape.js, cytoscape-dagre, dagre, html2canvas) are now
  bundled in `inst/htmlwidgets/lib/` in place of being loaded from
  unpkg.com and cdnjs.cloudflare.com, so the widget and the vignettes
  render without network access. Their MIT licenses are listed in
  `inst/htmlwidgets/lib/LICENSES.md`. The widget no longer loads
  graphlib separately, since the dagre bundle includes it, and leaves
  out html2canvas while knitr renders a document. Each vignette page
  with a widget is about 370 KB smaller as a result; in R Markdown
  output, the *Export PNG* button saves the network but not the legend.
  htmltools is a new import.
- [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  now runs through an internal INDRA backend object and the S4 generic
  [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
  the first step toward supporting network databases other than INDRA.
- The error for a non-character `sources_filter` in
  [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  now reads “evidence_sources must be a character vector”, the name of
  the argument in the new API.
- [`annotateProteinInfoFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/annotateProteinInfoFromIndra.md)
  now runs through
  [`convert_ids()`](https://vitek-lab.github.io/MSstatsBioNet/reference/convert_ids.md)
  and
  [`get_entity_properties()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_entity_properties.md).
  Its output is unchanged. The INDRA backend now also holds the Gilda
  URL, and the organism of the entity table is passed to Gilda in place
  of a hard-coded human taxon ID.
- [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  builds an entity table from `input`, flags the rows to query with
  [`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md),
  and passes all rows to
  [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
  which matches the nodes INDRA returns against every row. Like
  [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md),
  it now prints the question it asks as a message.
- The context and topic functions get edge evidence through
  [`get_evidence()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_evidence.md).
  The INDRA evidence lookup now uses the backend’s `cogex_url` in place
  of a hard-coded URL. Its output is unchanged.
- `getSubnetworkFromIndra(filter_by_curation = TRUE)` runs
  [`filter_by_curation()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filter_by_curation.md).
  It looks up each statement hash once, where it used to look up every
  edge, uses the backend’s `curation_url`, prints how many edges it
  drops, and also drops edges left with no evidence when
  `evidence_count_cutoff` is below 1. The curation lookup reads evidence
  hashes as character, so two hashes can no longer round to one number
  and be counted once.

## MSstatsBioNet 0.99.0

- Added function `getSubnetworkFromIndra` to extract biomolecular
  subnetworks from the INDRA database.
- Added function `visualizeNetworks` to visualize networks in Cytoscape
  desktop.
- Added vignette

## MSstatsBioNet 0.1.0

- Added a `NEWS.md` file to track changes to the package.
