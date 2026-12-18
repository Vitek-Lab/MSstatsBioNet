# Script to create quickstart-network.rds in extdata folder
# The MSstatsBioNet (introduction) vignette loads these results instead of
# calling INDRA, so that building the vignette needs no network access. Run
# from the package root after changing the vignette's queries.
#
# extdata/groupComparisonModel.csv is MSstats groupComparison output, made by
# inst/script/groupComparisonModel.R.
library(MSstatsBioNet)
input = data.table::fread(system.file(
    "extdata/groupComparisonModel.csv",
    package = "MSstatsBioNet"
))

indra = indra_backend()
entities = prepare_entities(input, entity_type = "protein",
                            id_type = "uniprot")
entities = convert_ids(indra, entities)
selected = select_entities(entities, pvalue_cutoff = 0.05)
network = get_network(indra, selected, subnetwork_query())

saved = list(
    entities = entities,
    network = network
)
saveRDS(saved, "inst/extdata/quickstart-network.rds", compress = "xz")
