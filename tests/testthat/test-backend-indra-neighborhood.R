# ----- neighborhood_query() -----

# --- constructor and capabilities ---

test_that("neighborhood_query() returns a NeighborhoodQuery with measured_only = TRUE by default", {
    query <- neighborhood_query()
    expect_s4_class(query, "NeighborhoodQuery")
    expect_s4_class(query, "NetworkQuery")
    expect_true(query@measured_only)
    expect_false(neighborhood_query(measured_only = FALSE)@measured_only)
})

test_that("neighborhood_query() errors when measured_only is not a single TRUE or FALSE", {
    expect_error(neighborhood_query(NA), "measured_only")
    expect_error(neighborhood_query(c(TRUE, FALSE)), "measured_only")
    expect_error(neighborhood_query("yes"))
})

test_that("backend_capabilities() for INDRA lists the neighborhood query with no node limit", {
    capabilities <- backend_capabilities(indra_backend())
    expect_true("neighborhood" %in% capabilities$query_types)
    expect_equal(unname(capabilities$max_nodes[["neighborhood"]]), Inf)
})

# --- size ---

# n selected entities and one that is not
.select_n_entities <- function(n) {
    symbols <- paste0("GENE", seq_len(n + 1))
    input <- data.frame(Protein = symbols, log2FC = 1,
                        adj.pvalue = c(rep(0.001, n), 0.9))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities$namespace <- "HGNC"
    entities$entity_id <- as.character(seq_along(symbols))
    entities$entity_name <- symbols
    select_entities(entities, pvalue_cutoff = 0.05)
}

test_that("get_network() with neighborhood_query() sends one request per selected entity, with no size limit", {
    entities <- .select_n_entities(450)
    statement <- .complex_statement(
        "11", list(.hgnc_agent("GENE1", "1"), .hgnc_agent("GENE11", "11")))
    sent <- .mock_get_statements(list(
        GENE1 = list(statements = list(statement),
                     source_counts = list("11" = list(biogrid = 2L)))))
    network <- suppressMessages(
        get_network(indra_backend(), entities, neighborhood_query()))
    # More than the subnetwork query's 399 groundings
    expect_equal(sent$agents, paste0("GENE", seq_len(450)))
    expect_no_error(validate_network(network))
})

# --- agent ID check ---

test_that("get_network() with neighborhood_query() drops statements that match a selected entity by name but not by grounding", {
    statements <- list(
        .complex_statement("1", list(.rpa_agents$RPA1, .rpa_agents$RPA2)),
        # Same name, another HGNC ID
        .complex_statement("2", list(.hgnc_agent("RPA1", "99999"),
                                     .rpa_agents$RPA3)),
        # Same name, no HGNC ID
        .complex_statement("3", list(.hgnc_agent("RPA1"), .rpa_agents$RPA3)))
    .mock_get_statements(list(RPA1 = list(
        statements = statements,
        source_counts = list("1" = list(biogrid = 1L),
                             "2" = list(biogrid = 1L),
                             "3" = list(biogrid = 1L)))))
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   neighborhood_query()),
            "Dropped 2 statement\\(s\\) that match a selected entity by name only"))
    expect_equal(unique(network$edges$statement_id), "1")
    expect_false("RPA3" %in% network$nodes$id)
})

test_that("get_network() with neighborhood_query() errors before any request when a selected entity has no entity name", {
    entities <- .rpa_entities()
    entities$entity_name[entities$id == "RPA1"] <- NA
    .mock_get_statements(list())
    local_mocked_bindings(
        .call_indra_cogex_get_statements = function(...) {
            stop("request was sent")
        })
    expect_error(
        suppressMessages(get_network(indra_backend(), entities,
                                     neighborhood_query())),
        "by its name \\(entity_name\\), and these rows have none: RPA1")
})

# --- include_entities: proteins added to the query ---

.atr_agent <- .hgnc_agent("ATR", "882")

# Mocks the CoGEx HGNC name lookup; records the IDs asked for
.mock_hgnc_names <- function(names_by_id, env = parent.frame()) {
    asked <- new.env()
    asked$ids <- character(0)
    local_mocked_bindings(
        .callGetHgncNamesFromHgncIdsApi = function(hgnc_ids, cogex_url) {
            asked$ids <- c(asked$ids, unlist(hgnc_ids))
            names_by_id[intersect(unlist(hgnc_ids), names(names_by_id))]
        },
        .env = env
    )
    asked
}

.deselect_all <- function(entities) {
    entities$included_in_query <- FALSE
    entities$user_added <- FALSE
    entities
}

.atr_responses <- function() {
    cell_cycle <- list(name = "cell cycle", db_refs = list(GO = "GO:0007049"))
    list(ATR = list(
        statements = list(
            .modification_statement("10", .atr_agent, .rpa_agents$RPA3,
                                    "S", "33"),
            .modification_statement("11", .atr_agent, .rpa_agents$CHEK1,
                                    "S", "345"),
            .two_agent_statement("12", "Activation", .atr_agent,
                                 cell_cycle)),
        source_counts = list("10" = list(signor = 2L),
                             "11" = list(psp = 30L),
                             "12" = list(reach = 4L))))
}

test_that("get_network() with neighborhood_query() and include_entities queries an unmeasured protein and adds it as a user_added node", {
    asked <- .mock_hgnc_names(list("882" = "ATR"))
    sent <- .mock_get_statements(.atr_responses())
    network <- suppressMessages(get_network(
        indra_backend(), .deselect_all(.rpa_entities()),
        neighborhood_query(), include_entities = "HGNC:882"))
    expect_equal(asked$ids, "882")
    expect_equal(sent$agents, "ATR")
    expect_no_error(validate_network(network))
    atr <- network$nodes[network$nodes$id == "ATR", ]
    expect_false(atr$measured)
    expect_true(atr$included_in_query)
    expect_equal(atr$node_role, "user_added")
    expect_equal(c(atr$namespace, atr$entity_id), c("HGNC", "882"))
    expect_true(is.na(atr$logFC))
    # Its neighbors in the data, with their statistics
    neighbors <- network$nodes[network$nodes$id != "ATR", ]
    expect_setequal(neighbors$id, c("RPA3", "CHEK1"))
    expect_true(all(neighbors$measured))
    expect_false(any(neighbors$included_in_query))
    expect_true(all(neighbors$node_role == "neighbor"))
    expect_equal(neighbors$logFC[neighbors$id == "CHEK1"], 2)
    # measured_only lets the added protein through, not cell cycle
    expect_false("cell cycle" %in% network$nodes$id)
    expect_setequal(network$edges$target, c("RPA3", "CHEK1"))
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_equal(parameters$include_entities, "HGNC:882")
})

test_that("get_network() with neighborhood_query() and include_entities queries the added proteins along with the selected rows", {
    .mock_hgnc_names(list("882" = "ATR"))
    responses <- .atr_responses()
    responses$CHEK1 <- list(
        statements = list(.complex_statement(
            "20", list(.rpa_agents$CHEK1, .rpa_agents$RPA1))),
        source_counts = list("20" = list(biogrid = 1L)))
    sent <- .mock_get_statements(responses)
    expect_message(
        network <- get_network(indra_backend(), .rpa_entities(),
                               neighborhood_query(),
                               include_entities = "HGNC:882"),
        "each of 3 selected proteins and 1 added entity\\?")
    expect_setequal(sent$agents, c("CHEK1", "RPA1", "RPA2", "ATR"))
    expect_true(all(c("ATR", "RPA3") %in% network$nodes$id))
    expect_equal(network$nodes$node_role[network$nodes$id == "CHEK1"],
                 "passed_cutoffs")
})

test_that("get_network() with neighborhood_query(), include_entities, and no selected rows mentions only the added entities in its message", {
    .mock_hgnc_names(list("882" = "ATR"))
    .mock_get_statements(.atr_responses())
    expect_message(
        get_network(indra_backend(), .deselect_all(.rpa_entities()),
                    neighborhood_query(), include_entities = "HGNC:882"),
        "directly linked to each of 1 added entity\\?")
})

test_that("get_network() with neighborhood_query() and include_entities marks the unselected input row with that grounding as user_added", {
    asked <- .mock_hgnc_names(list())
    responses <- list(RPA3 = list(
        statements = list(.complex_statement(
            "30", list(.rpa_agents$RPA3, .rpa_agents$RPA2))),
        source_counts = list("30" = list(biogrid = 3L))))
    sent <- .mock_get_statements(responses)
    network <- suppressMessages(get_network(
        indra_backend(), .deselect_all(.rpa_entities()),
        neighborhood_query(), include_entities = "HGNC:10291"))
    expect_length(asked$ids, 0)
    expect_equal(sent$agents, "RPA3")
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_true(rpa3$measured)
    expect_true(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "user_added")
    expect_equal(rpa3$logFC, 0.4)
    expect_equal(network$nodes$node_role[network$nodes$id == "RPA2"],
                 "neighbor")
})

test_that("get_network() with neighborhood_query(measured_only = FALSE) and include_entities keeps the added protein's neighbors that are outside the input", {
    .mock_hgnc_names(list("882" = "ATR"))
    .mock_get_statements(.atr_responses())
    network <- suppressMessages(get_network(
        indra_backend(), .deselect_all(.rpa_entities()),
        neighborhood_query(measured_only = FALSE),
        include_entities = "HGNC:882"))
    cell_cycle <- network$nodes[network$nodes$id == "cell cycle", ]
    expect_equal(cell_cycle$node_role, "neighbor")
    expect_equal(network$nodes$node_role[network$nodes$id == "ATR"],
                 "user_added")
})

test_that("get_network() with neighborhood_query() errors before any request when include_entities is malformed or outside HGNC", {
    local_mocked_bindings(
        .call_indra_cogex_get_statements = function(...) {
            stop("request was sent")
        },
        .callGetHgncNamesFromHgncIdsApi = function(...) {
            stop("request was sent")
        }
    )
    entities <- .deselect_all(.rpa_entities())
    expect_error(get_network(indra_backend(), entities, neighborhood_query(),
                             include_entities = "CHEBI:15422"),
                 "in the namespace HGNC only for now.*Support for other namespaces is planned.*CHEBI:15422")
    expect_error(get_network(indra_backend(), entities, neighborhood_query(),
                             include_entities = "HGNC882"),
                 "Invalid identifier format: HGNC882")
    expect_error(get_network(indra_backend(), entities, neighborhood_query(),
                             include_entities = 882),
                 "must be a character vector")
})

test_that("get_network() with neighborhood_query() errors when an include_entities identifier has no entity name", {
    .mock_hgnc_names(list())
    local_mocked_bindings(
        .call_indra_cogex_get_statements = function(...) {
            stop("request was sent")
        })
    expect_error(
        suppressMessages(get_network(
            indra_backend(), .deselect_all(.rpa_entities()),
            neighborhood_query(), include_entities = "HGNC:99999999")),
        "INDRA has no name for these include_entities.*HGNC:99999999")
})

test_that("get_network() with neighborhood_query() errors when no rows are selected and include_entities is empty", {
    expect_error(
        suppressMessages(get_network(indra_backend(),
                                     .deselect_all(.rpa_entities()),
                                     neighborhood_query())),
        "at least one protein")
})

# --- one edge per statement, partial sites ---

# CHEK1 -> RPA2 phosphorylations: two with no site that differ only in the
# enzyme's state (a mutation), one with a residue only, one with a position
# only, and one with both
.chek1_rpa2_phosphorylations <- function() {
    mutated_chek1 <- .rpa_agents$CHEK1
    mutated_chek1$mutations <- list(list(position = "45",
                                         residue_from = "D",
                                         residue_to = "A"))
    list(CHEK1 = list(
        statements = list(
            .modification_statement("1", .rpa_agents$CHEK1,
                                    .rpa_agents$RPA2),
            .modification_statement("2", mutated_chek1, .rpa_agents$RPA2),
            .modification_statement("3", .rpa_agents$CHEK1,
                                    .rpa_agents$RPA2, residue = "S"),
            .modification_statement("4", .rpa_agents$CHEK1,
                                    .rpa_agents$RPA2, position = "33"),
            .modification_statement("5", .rpa_agents$CHEK1,
                                    .rpa_agents$RPA2, residue = "S",
                                    position = "33")),
        source_counts = list("1" = list(signor = 3L),
                             "2" = list(reach = 1L),
                             "3" = list(reach = 1L),
                             "4" = list(reach = 1L),
                             "5" = list(reach = 1L))))
}

test_that("get_network() with neighborhood_query() returns one edge per statement, with partial sites", {
    .mock_get_statements(.chek1_rpa2_phosphorylations())
    network <- suppressMessages(get_network(indra_backend(), .rpa_entities(),
                                            neighborhood_query()))
    edges <- network$edges[order(as.integer(network$edges$statement_id)), ]
    expect_equal(edges$statement_id, as.character(1:5))
    expect_true(all(edges$source == "CHEK1" & edges$target == "RPA2"))
    expect_equal(edges$site, c(NA, NA, "S", "33", "S33"))
    expect_equal(edges$evidence_count, c(3L, 1L, 1L, 1L, 1L))
    expect_no_error(validate_network(network))
})

# --- measured_only ---

.rpa_with_cell_cycle <- function() {
    cell_cycle <- list(name = "cell cycle",
                       db_refs = list(GO = "GO:0007049", TEXT = "cell cycle"))
    list(CHEK1 = list(
        statements = list(
            .modification_statement("1", .rpa_agents$CHEK1,
                                    .rpa_agents$RPA2, "S", "33"),
            .two_agent_statement("2", "Activation", .rpa_agents$CHEK1,
                                 cell_cycle)),
        source_counts = list("1" = list(signor = 2L),
                             "2" = list(reach = 1L))))
}

test_that("get_network() with neighborhood_query(measured_only = TRUE) drops statements with an entity outside the input", {
    .mock_get_statements(.rpa_with_cell_cycle())
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   neighborhood_query()),
            "Dropped 1 of 2 statement\\(s\\) with an entity that is not in the input"))
    expect_false("cell cycle" %in% network$nodes$id)
    expect_true(all(network$nodes$measured))
})

test_that("get_network() with neighborhood_query(measured_only = FALSE) keeps entities outside the input as latent neighbor nodes", {
    .mock_get_statements(.rpa_with_cell_cycle())
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        neighborhood_query(measured_only = FALSE)))
    latent <- network$nodes[network$nodes$id == "cell cycle", ]
    expect_equal(nrow(latent), 1)
    expect_false(latent$measured)
    expect_false(latent$included_in_query)
    expect_equal(latent$node_role, "neighbor")
    expect_equal(latent$namespace, "GO")
    expect_equal(latent$entity_type, "other")
    expect_no_error(validate_network(network))
})

# --- neighborhood network ---

test_that("get_network() with neighborhood_query() marks an unselected input entity it reaches as a measured neighbor", {
    .mock_get_statements(list(RPA1 = list(
        statements = list(.complex_statement(
            "9004471569940130", list(.rpa_agents$RPA3, .rpa_agents$RPA1))),
        source_counts = list("9004471569940130" = list(biogrid = 19L)))))
    network <- suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query()))
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_true(rpa3$measured)
    expect_false(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "neighbor")
    expect_equal(rpa3$logFC, 0.4)
    expect_equal(rpa3$adj.pvalue, 0.6)
    rpa1 <- network$nodes[network$nodes$id == "RPA1", ]
    expect_true(rpa1$included_in_query)
    expect_equal(rpa1$node_role, "passed_cutoffs")
})

test_that("get_network() with neighborhood_query() returns one edge for a statement returned for two selected entities", {
    shared <- .complex_statement("7", list(.rpa_agents$RPA1,
                                           .rpa_agents$RPA2))
    counts <- list("7" = list(biogrid = 4L))
    .mock_get_statements(list(
        RPA1 = list(statements = list(shared), source_counts = counts),
        RPA2 = list(statements = list(shared), source_counts = counts)))
    network <- suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query()))
    expect_equal(nrow(network$edges), 1)
    expect_equal(network$edges$statement_id, "7")
})

test_that("get_network() with neighborhood_query() prints a message that describes the query", {
    .mock_get_statements(.rpa_with_cell_cycle())
    suppressMessages(expect_message(
            get_network(indra_backend(), .rpa_entities(), neighborhood_query()),
            paste("INDRA neighborhood: which entities in the input are directly",
                  "linked to each of 3 selected proteins\\?")))
})

test_that("get_network() with neighborhood_query() applies the interaction, evidence, source, and confidence filters", {
    .mock_get_statements(.rpa_with_cell_cycle())
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        neighborhood_query(measured_only = FALSE),
        interaction_types = "Phosphorylation", min_evidence = 2,
        evidence_sources = "signor", min_confidence = 0.5))
    expect_equal(network$edges$interaction, "Phosphorylation")
    expect_error(suppressMessages(get_network(
        indra_backend(), .rpa_entities(), neighborhood_query(),
        min_evidence = 3)), "No edges remain")
})

test_that("get_network() with neighborhood_query() errors when INDRA returns no statements", {
    .mock_get_statements(list())
    expect_error(suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query())),
        "No edges remain")
})

test_that("get_network() with neighborhood_query() records the query type, retrieval time, and measured_only in the provenance", {
    .mock_get_statements(.rpa_with_cell_cycle())
    network <- suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query()))
    expect_equal(network$provenance$query_type, "neighborhood")
    expect_equal(network$provenance$retrieved_at,
                 .query_type_retrieval_time())
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_true(parameters$measured_only)
})

test_that("merge_networks() combines a neighborhood network with a subnetwork network", {
    .mock_get_statements(list(RPA1 = list(
        statements = list(
            .complex_statement("5", list(.rpa_agents$RPA3,
                                         .rpa_agents$RPA1)),
            .complex_statement("6", list(.rpa_agents$RPA1,
                                         .rpa_agents$RPA2))),
        source_counts = list("5" = list(biogrid = 1L),
                             "6" = list(biogrid = 2L)))))
    neighborhood <- suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query()))
    subnetwork <- neighborhood
    subnetwork$edges <- subnetwork$edges[subnetwork$edges$statement_id == "6", ]
    subnetwork$edges$query_type <- "subnetwork"
    subnetwork$nodes <- subnetwork$nodes[subnetwork$nodes$id != "RPA3", ]
    subnetwork$nodes$node_role <- "passed_cutoffs"
    merged <- merge_networks(neighborhood, subnetwork)
    expect_no_error(validate_network(merged))
    expect_equal(merged$edges$query_type[merged$edges$statement_id == "6"],
                 "neighborhood;subnetwork")
    expect_equal(merged$nodes$node_role[merged$nodes$id == "RPA3"],
                 "neighbor")
})

# --- recorded test cases ---

test_that("get_network() with neighborhood_query() recovers RPA3 from CHEK1, RPA1, and RPA2 in the recorded RPA case", {
    fixture <- .read_query_type_fixture("rpa")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("rpa", fixture)
    network <- suppressMessages(
        get_network(indra_backend(), entities, neighborhood_query()))
    expect_no_error(validate_network(network))
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_equal(nrow(rpa3), 1)
    expect_true(rpa3$measured)
    expect_false(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "neighbor")
    rpa3_edges <- network$edges$source == "RPA3" |
        network$edges$target == "RPA3"
    neighbors <- c(network$edges$source[rpa3_edges],
                   network$edges$target[rpa3_edges])
    expect_true(any(c("CHEK1", "RPA1", "RPA2") %in% neighbors))
    # measured_only: no node outside the four entities
    expect_true(all(network$nodes$id %in% entities$id))
    expect_true(all(network$nodes$measured))
})

test_that("get_network() with neighborhood_query() recovers PWP2, TBL3, UTP18, and WDR36 in the recorded UTP-B case", {
    fixture <- .read_query_type_fixture("utp")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("utp", fixture)
    network <- suppressMessages(suppressWarnings(get_network(
        indra_backend(), entities, neighborhood_query())))
    expect_no_error(validate_network(network))
    not_selected <- .query_type_cases$utp$not_selected
    recovered <- sort(intersect(network$nodes$id, not_selected))
    expect_equal(recovered, c("PWP2", "TBL3", "UTP18", "WDR36"))
})

# --- live ---

test_that("get_network() with neighborhood_query() recovers RPA3 from CHEK1, RPA1, and RPA2 in live INDRA", {
    skip_on_cran()
    skip_on_bioc()
    skip_if_offline("discovery.indra.bio")
    skip_if(Sys.getenv("MSSTATSBIONET_LIVE_TESTS") != "true",
            "set MSSTATSBIONET_LIVE_TESTS=true to run the live INDRA tests")
    indra <- indra_backend()
    input <- data.frame(Protein = c("CHEK1", "RPA1", "RPA2", "RPA3"),
                        log2FC = c(2, 1.5, 1.8, 0.4),
                        adj.pvalue = c(0.001, 0.01, 0.02, 0.6))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities <- select_entities(convert_ids(indra, entities),
                                pvalue_cutoff = 0.05)
    network <- suppressMessages(
        get_network(indra, entities, neighborhood_query()))
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_equal(nrow(rpa3), 1)
    expect_false(rpa3$included_in_query)
    expect_true(all(network$nodes$id %in% entities$id))
})
