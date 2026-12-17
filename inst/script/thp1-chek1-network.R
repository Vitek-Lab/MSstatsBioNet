# Script to create thp1-chek1-network.rds in extdata folder
# The CHEK1-Case-Study vignette loads these results instead of calling
# INDRA CoGEx, so that building the vignette needs no network access. Run
# from the package root after changing the vignette's queries. The random
# baseline sends one subnetwork request per simulation and one
# neighborhood request per protein drawn, so the script can take from
# several minutes to an hour.
#
# extdata/thp1-pf477736.csv is the "DMSO vs PF477736" comparison of the
# MSstats groupComparison output for plate 1 of the THP-1 screen
# (model_final.csv), restricted to the columns the vignette uses and
# rounded to 6 significant digits.
library(MSstatsBioNet)
input = data.table::fread(system.file(
    "extdata/thp1-pf477736.csv",
    package = "MSstatsBioNet"
))
input$log2FC = -input$log2FC
input = input[is.na(input$issue), ]
input$Label = "PF477736 vs DMSO"

indra = indra_backend()
entities = prepare_entities(input, id_column = "Protein",
                            entity_type = "protein",
                            id_type = "uniprot_mnemonic")
entities = convert_ids(indra, entities)

CHEK1 = "HGNC:1925"
RPA3 = "HGNC:10291"

# Subnetwork of the differentially abundant proteins and CHEK1
selected = select_entities(entities, pvalue_cutoff = 0.05,
                           force_include = CHEK1)
subnetwork = get_network(indra, selected, subnetwork_query(),
                         interaction_types = "Phosphorylation",
                         min_evidence = 5)

# Neighborhood of the selected proteins, with RPA3 added, for the coverage
# metrics. Only the columns the vignette uses are kept, and statement IDs
# are recoded as integers, so that the file stays small.
selected_neighborhood = select_entities(entities, pvalue_cutoff = 0.05,
                                        force_include = c(CHEK1, RPA3))
neighborhood = get_network(indra, selected_neighborhood,
                           neighborhood_query(measured_only = FALSE))
neighborhood_edges = neighborhood$edges[, c("source", "target",
                                            "interaction", "statement_id",
                                            "evidence_count")]
neighborhood_edges$statement_id = as.integer(factor(
    neighborhood_edges$statement_id))
neighborhood_nodes = neighborhood$nodes[, c("id", "entity_name",
                                            "measured", "node_role")]

# Literature-expanded subnetwork. Papers with more than 10 statements, such
# as high-throughput screens, are left out.
literature = get_network(
    indra, select_entities(entities, pvalue_cutoff = 0.05),
    literature_expanded_subnetwork_query(max_statements_per_pmid = 10),
    interaction_types = c("Complex", "Phosphorylation"),
    min_evidence = 5,
    evidence_sources = INDRA_TEXT_MINED_SOURCES,
    include_entities = CHEK1
)

# Random baseline for RPA1, RPA2, and CHEK1, with no filters on the
# subnetwork
baseline_entities = select_entities(entities, pvalue_cutoff = 0.05)
baseline_entities$included_in_query = baseline_entities$id %in%
    c("RFA1_HUMAN", "RFA2_HUMAN", "CHK1_HUMAN")
baseline_network = get_network(indra, baseline_entities, subnetwork_query())
set.seed(2026)
baseline = random_subnetwork_baseline(indra, baseline_entities,
                                      baseline_network,
                                      n_simulations = 500)

saved = list(
    entities = entities,
    subnetwork = subnetwork,
    neighborhood_edges = neighborhood_edges,
    neighborhood_nodes = neighborhood_nodes,
    literature = literature,
    baseline_network = baseline_network,
    baseline = baseline
)
saveRDS(saved, "inst/extdata/thp1-chek1-network.rds", compress = "xz")
