# Package index

## All functions

- [`NetworkBackend-class`](https://vitek-lab.github.io/MSstatsBioNet/reference/NetworkBackend-class.md)
  [`IndraBackend-class`](https://vitek-lab.github.io/MSstatsBioNet/reference/NetworkBackend-class.md)
  : Network backend classes
- [`NetworkQuery-class`](https://vitek-lab.github.io/MSstatsBioNet/reference/NetworkQuery-class.md)
  [`SubnetworkQuery-class`](https://vitek-lab.github.io/MSstatsBioNet/reference/NetworkQuery-class.md)
  [`NeighborhoodQuery-class`](https://vitek-lab.github.io/MSstatsBioNet/reference/NetworkQuery-class.md)
  [`LiteratureExpandedSubnetworkQuery-class`](https://vitek-lab.github.io/MSstatsBioNet/reference/NetworkQuery-class.md)
  : Network query classes
- [`add_entity_values()`](https://vitek-lab.github.io/MSstatsBioNet/reference/add_entity_values.md)
  : Copy the values of an entity table onto a network's nodes
- [`annotateProteinInfoFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/annotateProteinInfoFromIndra.md)
  : Annotate Protein Information from Indra
- [`backend_capabilities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/backend_capabilities.md)
  : What a backend supports
- [`bootstrapTopicModels()`](https://vitek-lab.github.io/MSstatsBioNet/reference/bootstrapTopicModels.md)
  : Bootstrap the topic decomposition to find each topic's robust top
  words
- [`compareTopicModels()`](https://vitek-lab.github.io/MSstatsBioNet/reference/compareTopicModels.md)
  : Test whether including PPIs changes topic structure beyond random
  chance
- [`convert_ids()`](https://vitek-lab.github.io/MSstatsBioNet/reference/convert_ids.md)
  : Ground entities in a backend's namespaces
- [`cytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetwork.md)
  : Render a Cytoscape network visualisation
- [`cytoscapeNetworkOutput()`](https://vitek-lab.github.io/MSstatsBioNet/reference/cytoscapeNetworkOutput.md)
  : Shiny output binding for cytoscapeNetwork
- [`decomposeSubnetworkByTopic()`](https://vitek-lab.github.io/MSstatsBioNet/reference/decomposeSubnetworkByTopic.md)
  : Decompose a subnetwork into topic-specific subnetworks via joint NMF
- [`decomposeSubnetworkIntoHierarchicalTopics()`](https://vitek-lab.github.io/MSstatsBioNet/reference/decomposeSubnetworkIntoHierarchicalTopics.md)
  : Recursively decompose a subnetwork into a hierarchy of topic
  subnetworks
- [`deleteEdgeFromNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/deleteEdgeFromNetwork.md)
  : Delete an edge from a network edges data frame
- [`.validateAnnotateProteinInfoFromIndraInput()`](https://vitek-lab.github.io/MSstatsBioNet/reference/dot-validateAnnotateProteinInfoFromIndraInput.md)
  : Validate Annotate Protein Info Input
- [`exportNetworkToHTML()`](https://vitek-lab.github.io/MSstatsBioNet/reference/exportNetworkToHTML.md)
  : Export network data with Cytoscape visualization
- [`filterSubnetworkByContext()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filterSubnetworkByContext.md)
  : Filter a subnetwork by contextual relevance
- [`filter_by_curation()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filter_by_curation.md)
  : Remove evidence curated as incorrect
- [`filter_by_ptm_site()`](https://vitek-lab.github.io/MSstatsBioNet/reference/filter_by_ptm_site.md)
  : Keep the edges that modify a PTM site in the network
- [`getSubnetworkFromIndra()`](https://vitek-lab.github.io/MSstatsBioNet/reference/getSubnetworkFromIndra.md)
  : Get subnetwork from INDRA database
- [`get_curations()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_curations.md)
  : Get the curations of edges from a backend
- [`get_entity_properties()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_entity_properties.md)
  : Add a backend's properties of each entity
- [`get_evidence()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_evidence.md)
  : Get the evidence behind network edges
- [`get_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/get_network.md)
  : Get a network from a backend
- [`indra_backend()`](https://vitek-lab.github.io/MSstatsBioNet/reference/indra_backend.md)
  : Create an INDRA backend
- [`INDRA_DATABASE_SOURCES`](https://vitek-lab.github.io/MSstatsBioNet/reference/indra_evidence_sources.md)
  [`INDRA_TEXT_MINED_SOURCES`](https://vitek-lab.github.io/MSstatsBioNet/reference/indra_evidence_sources.md)
  : Evidence sources of INDRA
- [`literature_expanded_subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/literature_expanded_subnetwork_query.md)
  : How are my selected entities connected, and what else do the papers
  behind those connections link?
- [`load_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/load_network.md)
  : Load a network saved with save_network()
- [`merge_networks()`](https://vitek-lab.github.io/MSstatsBioNet/reference/merge_networks.md)
  : Combine networks from several queries or backends
- [`neighborhood_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/neighborhood_query.md)
  : Which entities are directly linked to each selected entity?
- [`network_queries`](https://vitek-lab.github.io/MSstatsBioNet/reference/network_queries.md)
  : Questions you can ask of a network backend
- [`prepare_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/prepare_entities.md)
  : Prepare an entity table from MSstats results
- [`previewNetworkInBrowser()`](https://vitek-lab.github.io/MSstatsBioNet/reference/previewNetworkInBrowser.md)
  : Preview network in browser
- [`print(`*`<topicHierarchy>`*`)`](https://vitek-lab.github.io/MSstatsBioNet/reference/print.topicHierarchy.md)
  : Print a topic hierarchy as an indented tree
- [`random_subnetwork_baseline()`](https://vitek-lab.github.io/MSstatsBioNet/reference/random_subnetwork_baseline.md)
  : Compare a subnetwork with random sets of entities of the same size
- [`renderCytoscapeNetwork()`](https://vitek-lab.github.io/MSstatsBioNet/reference/renderCytoscapeNetwork.md)
  : Render a Cytoscape network in a Shiny application. This function is
  used to render a Cytoscape network visualization within a Shiny
  application.
- [`save_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/save_network.md)
  : Save a network to a file
- [`select_entities()`](https://vitek-lab.github.io/MSstatsBioNet/reference/select_entities.md)
  : Flag the entities to query
- [`subnetwork_query()`](https://vitek-lab.github.io/MSstatsBioNet/reference/subnetwork_query.md)
  : How are my selected entities connected to each other?
- [`validate_network()`](https://vitek-lab.github.io/MSstatsBioNet/reference/validate_network.md)
  : Validate a network against the edge and node contract
