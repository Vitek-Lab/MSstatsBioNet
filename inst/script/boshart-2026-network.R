# Script to create boshart-2026-network.rds in extdata folder
# The IFNG-Case-Study vignette loads these results instead of calling
# INDRA CoGEx, so that building the vignette needs no network access. Run
# from the package root after changing the vignette's queries.
#
# extdata/boshart-2026-ptm-adjusted.csv and extdata/boshart-2026-protein.csv
# are the "NT_T vs NT_V" comparison of the MSstatsPTM groupComparisonPTM
# output (ADJUSTED.Model and PROTEIN.Model) for the GMEC LGALS1 knockdown
# and IFNG stimulation study, restricted to the columns the vignette uses
# and rounded to 6 significant digits.
library(MSstatsBioNet)
ptm = data.table::fread(system.file(
    "extdata/boshart-2026-ptm-adjusted.csv",
    package = "MSstatsBioNet"
))
global = data.table::fread(system.file(
    "extdata/boshart-2026-protein.csv",
    package = "MSstatsBioNet"
))

indra = indra_backend()
sites = convert_ids(indra, prepare_entities(ptm, entity_type = "ptm_site",
                                            id_type = "uniprot"))
proteins = convert_ids(indra, prepare_entities(global,
                                               entity_type = "protein",
                                               id_type = "uniprot"))

# Protein-level subnetwork
selected_protein = select_entities(sites, pvalue_cutoff = 0.2,
                                   direction = "both",
                                   include_infinite_fc = FALSE)
network_protein = get_network(indra, selected_protein, subnetwork_query())

# Site-specific subnetwork of the down-regulated sites, including the sites
# missing in one condition
selected_site = select_entities(sites, pvalue_cutoff = 0.2,
                                direction = "down",
                                include_infinite_fc = TRUE)
network_site_raw = get_network(indra, selected_site, subnetwork_query(),
                               interaction_types = "Phosphorylation")
network_site = filter_by_curation(filter_by_ptm_site(network_site_raw),
                                  min_evidence = 1)

# Canonical IFNG pathway proteins: IFNG, LGALS1, STAT1, STAT3, and the
# measured MAPK3
regulators = c(IFNG = "HGNC:5438", LGALS1 = "HGNC:6561",
               STAT1 = "HGNC:11362", STAT3 = "HGNC:11364",
               MAPK3 = "HGNC:6877")
selected_canonical = select_entities(sites, pvalue_cutoff = 0.2,
                                     logfc_cutoff = 0.1,
                                     direction = "both",
                                     include_infinite_fc = FALSE,
                                     force_include = unname(regulators))
network_canonical = get_network(
    indra, selected_canonical, subnetwork_query(),
    interaction_types = c("Phosphorylation", "Inhibition"),
    min_evidence = 1,
    evidence_sources = INDRA_TEXT_MINED_SOURCES,
    include_entities = unname(regulators)
)
network_canonical = filter_by_curation(network_canonical, min_evidence = 1)

# Direction of regulation inferred from the literature for the canonical
# pathway proteins, grounded so that add_entity_values() can match them
inferred = data.frame(Protein = c("STAT1", "STAT3", "IFNG", "LGALS1"),
                      log2FC = c(1, 1, 1, 0), adj.pvalue = 1)
inferred = convert_ids(indra, prepare_entities(inferred,
                                               entity_type = "protein",
                                               id_type = "hgnc_symbol"))

saved = list(
    sites = sites,
    proteins = proteins,
    network_protein = network_protein,
    network_site_raw = network_site_raw,
    network_site = network_site,
    network_canonical = network_canonical,
    inferred = inferred
)
saveRDS(saved, "inst/extdata/boshart-2026-network.rds", compress = "xz")
