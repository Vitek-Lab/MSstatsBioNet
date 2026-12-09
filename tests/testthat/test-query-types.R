# ----- neighborhood_query() and literature_expanded_subnetwork_query() -----

# --- constructors and capabilities ---

test_that("the query constructors make their classes, measured_only by default", {
    query <- neighborhood_query()
    expect_s4_class(query, "NeighborhoodQuery")
    expect_s4_class(query, "NetworkQuery")
    expect_true(query@measured_only)
    query <- literature_expanded_subnetwork_query(measured_only = FALSE)
    expect_s4_class(query, "LiteratureExpandedSubnetworkQuery")
    expect_false(query@measured_only)
})

test_that("literature_expanded_subnetwork_query() has no paper size limit by default", {
    expect_equal(literature_expanded_subnetwork_query()@max_statements_per_pmid,
                 Inf)
    query <- literature_expanded_subnetwork_query(max_statements_per_pmid = 20)
    expect_equal(query@max_statements_per_pmid, 20)
})

test_that("literature_expanded_subnetwork_query() rejects an invalid max_statements_per_pmid", {
    for (limit in list(0, 2.5, -1, NA_real_, c(10, 20), "20")) {
        expect_error(
            literature_expanded_subnetwork_query(max_statements_per_pmid = limit),
            "max_statements_per_pmid must be NULL or a whole number")
    }
})

test_that("the query constructors reject an invalid measured_only", {
    expect_error(neighborhood_query(NA), "measured_only")
    expect_error(neighborhood_query(c(TRUE, FALSE)), "measured_only")
    expect_error(literature_expanded_subnetwork_query("yes"))
})

test_that("backend_capabilities() lists both query types; only the literature query is limited", {
    capabilities <- backend_capabilities(indra_backend())
    expect_true(all(c("neighborhood", "literature_expanded_subnetwork") %in%
                    capabilities$query_types))
    expect_equal(unname(capabilities$max_nodes[["neighborhood"]]), Inf)
    expect_equal(unname(
        capabilities$max_nodes[["literature_expanded_subnetwork"]]), 15)
})

test_that("the new node roles are in the contract vocabulary", {
    expect_true(all(c("neighbor", "literature_neighbor") %in% NODE_ROLES))
})

# --- size check ---

.select_n_entities <- function(n, user_added = 0) {
    symbols <- paste0("GENE", seq_len(n + user_added + 1))
    input <- data.frame(Protein = symbols, log2FC = 1,
                        adj.pvalue = c(rep(0.001, n),
                                       rep(0.9, user_added + 1)))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities$namespace <- "HGNC"
    entities$entity_id <- as.character(seq_along(symbols))
    entities$entity_name <- symbols
    select_entities(entities, pvalue_cutoff = 0.05,
                    force_include = utils::head(symbols[-seq_len(n)],
                                                user_added))
}

test_that("the literature query stops before any request when 16 entities are selected", {
    local_mocked_bindings(
        .callIndraCogexApi = function(...) stop("request was sent"),
        .post_indra_json = function(...) stop("request was sent")
    )
    entities <- .select_n_entities(16)
    expect_error(get_network(indra_backend(), entities,
                             literature_expanded_subnetwork_query()),
                 "at most 15 selected entities, and 16 rows.*select_entities")
})

test_that("user_added rows count toward the size limit", {
    local_mocked_bindings(
        .callIndraCogexApi = function(...) stop("request was sent")
    )
    entities <- .select_n_entities(14, user_added = 2)
    expect_equal(sum(entities$included_in_query), 16)
    expect_error(get_network(indra_backend(), entities,
                             literature_expanded_subnetwork_query()),
                 "16 rows of entities have included_in_query = TRUE")
})

test_that("15 selected entities run the literature query", {
    .mock_literature_expansion(pmids_for_hashes = list(),
                               stmts_for_pmids = list())
    local_mocked_bindings(
        .callIndraCogexApi = function(...) {
            list(.subnetwork_relation("100", "GENE1", "GENE2", "1", "2"))
        })
    network <- suppressMessages(get_network(
        indra_backend(), .select_n_entities(15),
        literature_expanded_subnetwork_query()))
    expect_no_error(validate_network(network))
})

test_that("the neighborhood query has no size limit, one request per entity", {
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

# --- request ---

test_that("get_statements is sent the name with no limit (2147483647)", {
    sent_body <- NULL
    sent_url <- NULL
    local_mocked_bindings(
        POST = function(url, body, ...) {
            sent_url <<- url
            sent_body <<- body
            structure(list(), class = "response")
        },
        status_code = function(x) 200L,
        content = function(x, ...) '[[], {}]'
    )
    response <- .call_indra_get_statements("CHEK1", "https://cogex.example.org")
    expect_equal(sent_url, "https://cogex.example.org/api/get_statements")
    body <- jsonlite::fromJSON(as.character(sent_body))
    expect_equal(body$agent, "CHEK1")
    expect_identical(body$limit, 2147483647L)
    expect_true(body$return_source_counts)
    expect_true(grepl('"limit":2147483647', as.character(sent_body)))
    expect_false(grepl('"limit":(10|null)[,}]', as.character(sent_body)))
    expect_equal(response, list(statements = list(),
                                source_counts = setNames(list(),
                                                         character(0))))
})

test_that("statement hashes are sent as a JSON array, even when only one", {
    sent_body <- NULL
    local_mocked_bindings(
        POST = function(url, body, ...) {
            sent_body <<- body
            structure(list(), class = "response")
        },
        status_code = function(x) 200L,
        content = function(x, ...) "{}"
    )
    .call_indra_pmids_for_stmt_hashes("-123", "https://cogex.example.org")
    expect_equal(as.character(sent_body), '{"stmt_hashes":["-123"]}')
    .call_indra_stmts_for_pmids("9461578", "https://cogex.example.org")
    expect_equal(as.character(sent_body), '{"pmids":["9461578"]}')
})

test_that("a failed CoGEx request stops with its status", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 500L
    )
    expect_error(.call_indra_get_statements("CHEK1", INDRA_API_URL),
                 "HTTP status 500")
})

test_that("statement hashes keep full precision when parsed", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 200L,
        content = function(x, ...) {
            '[{"data": {"stmt_hash": -33440540264321973, "evidence_count": 4}}]'
        }
    )
    response <- .call_indra_stmts_meta_for_stmt_hashes("-33440540264321973",
                                                       INDRA_API_URL)
    expect_identical(response[[1]]$data$stmt_hash, "-33440540264321973")
})

# --- agent ID check ---

test_that("agents that match by name only are dropped", {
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

test_that("a selected entity with no INDRA name stops before any request", {
    entities <- .rpa_entities()
    entities$entity_name[entities$id == "RPA1"] <- NA
    .mock_get_statements(list())
    local_mocked_bindings(
        .call_indra_get_statements = function(...) stop("request was sent"))
    expect_error(
        suppressMessages(get_network(indra_backend(), entities,
                                     neighborhood_query())),
        "by its name \\(entity_name\\), and these rows have none: RPA1")
})

# --- include_entities: starting points outside the input ---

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

test_that("include_entities queries a protein that was not measured", {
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

test_that("include_entities adds starting points to the selected rows", {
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

test_that("the question names only the added entities when none is selected", {
    .mock_hgnc_names(list("882" = "ATR"))
    .mock_get_statements(.atr_responses())
    expect_message(
        get_network(indra_backend(), .deselect_all(.rpa_entities()),
                    neighborhood_query(), include_entities = "HGNC:882"),
        "directly linked to each of 1 added entity\\?")
})

test_that("an include_entities grounding in the input selects its row", {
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

test_that("measured_only = FALSE keeps the added protein's other neighbors", {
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

test_that("include_entities outside HGNC, or malformed, stop before any request", {
    local_mocked_bindings(
        .call_indra_get_statements = function(...) stop("request was sent"),
        .callGetHgncNamesFromHgncIdsApi = function(...) {
            stop("request was sent")
        }
    )
    entities <- .deselect_all(.rpa_entities())
    expect_error(get_network(indra_backend(), entities, neighborhood_query(),
                             include_entities = "CHEBI:15422"),
                 "in the namespace HGNC for now.*CHEBI:15422")
    expect_error(get_network(indra_backend(), entities, neighborhood_query(),
                             include_entities = "HGNC882"),
                 "Invalid identifier format: HGNC882")
    expect_error(get_network(indra_backend(), entities, neighborhood_query(),
                             include_entities = 882),
                 "must be a character vector")
})

test_that("an include_entities grounding INDRA can't name stops", {
    .mock_hgnc_names(list())
    local_mocked_bindings(
        .call_indra_get_statements = function(...) stop("request was sent"))
    expect_error(
        suppressMessages(get_network(
            indra_backend(), .deselect_all(.rpa_entities()),
            neighborhood_query(), include_entities = "HGNC:99999999")),
        "INDRA has no name for these include_entities.*HGNC:99999999")
})

test_that("a neighborhood with nothing selected and nothing added stops", {
    expect_error(
        suppressMessages(get_network(indra_backend(),
                                     .deselect_all(.rpa_entities()),
                                     neighborhood_query())),
        "at least one protein")
})

# --- Statement JSON parser ---

.parse_one <- function(statement, source_counts = list()) {
    lookup <- .build_grounding_lookup(.rpa_entities())
    relations <- .statements_to_relations(
        list(statement), lookup, .metadata_from_source_counts(source_counts))
    .constructEdgesDataFrame(relations, lookup, "neighborhood")
}

test_that("a Complex gives one undirected edge per member pair", {
    statement <- .complex_statement(
        "-27854856016676857",
        list(.rpa_agents$RPA1, .rpa_agents$RPA2, .rpa_agents$RPA3))
    edges <- .parse_one(statement, list("-27854856016676857" =
                                            list(biogrid = 3L, reach = 2L)))
    expect_equal(nrow(edges), 3)
    expect_setequal(paste(edges$source, edges$target),
                    c("RPA1 RPA2", "RPA1 RPA3", "RPA2 RPA3"))
    expect_true(all(edges$interaction == "Complex"))
    expect_false(any(edges$directed))
    expect_identical(edges$statement_id, rep("-27854856016676857", 3))
    expect_equal(edges$evidence_count, rep(5L, 3))
    expect_equal(edges$confidence, rep(0.9, 3))
    expect_true(all(is.na(edges$site)))
    expect_equal(edges$evidence_url[1], paste0(
        "https://db.indra.bio/statements/from_hash/-27854856016676857",
        "?format=html"))
    expect_equal(jsonlite::fromJSON(edges$evidence_sources[1]),
                 list(biogrid = 3L, reach = 2L))
    expect_true(all(edges$query_type == "neighborhood"))
})

test_that("an enzyme-substrate statement gives a directed edge with its site", {
    statement <- .modification_statement("42", .rpa_agents$CHEK1,
                                         .rpa_agents$RPA2, residue = "S",
                                         position = "33")
    edges <- .parse_one(statement, list("42" = list(signor = 1L)))
    expect_equal(nrow(edges), 1)
    expect_equal(edges$source, "CHEK1")
    expect_equal(edges$target, "RPA2")
    expect_equal(edges$interaction, "Phosphorylation")
    expect_true(edges$directed)
    expect_equal(edges$site, "S33")
    expect_equal(edges$confidence, 0.7)
})

test_that("a modification without a residue has an NA site", {
    statement <- .modification_statement("43", .rpa_agents$CHEK1,
                                         .rpa_agents$RPA2)
    edges <- .parse_one(statement)
    expect_true(is.na(edges$site))
    expect_equal(edges$evidence_count, 1L)
    expect_equal(jsonlite::fromJSON(edges$evidence_sources),
                 list(signor = 1L))
})

test_that("a subject-object statement maps subj to source, obj to target", {
    statement <- .two_agent_statement("44", "Activation", .rpa_agents$RPA1,
                                      .rpa_agents$RPA3)
    edges <- .parse_one(statement, list("44" = list(reach = 7L)))
    expect_equal(c(edges$source, edges$target), c("RPA1", "RPA3"))
    expect_equal(edges$interaction, "Activation")
    expect_equal(edges$evidence_count, 7L)
})

test_that("statements with no agent pair or an unknown type give no edges", {
    no_enzyme <- .modification_statement("45", NULL, .rpa_agents$RPA2)
    active_form <- list(type = "ActiveForm", agent = .rpa_agents$RPA1,
                        matches_hash = "46", belief = 0.5)
    translocation <- list(type = "Translocation", agent = .rpa_agents$RPA1,
                          matches_hash = "47", belief = 0.5)
    lookup <- .build_grounding_lookup(.rpa_entities())
    expect_length(.statements_to_relations(
        list(no_enzyme, active_form, translocation), lookup, list()), 0)
})

test_that("an Autophosphorylation gives a self-loop", {
    statement <- list(type = "Autophosphorylation", enz = .rpa_agents$CHEK1,
                      residue = "S", position = "296", belief = 0.6,
                      matches_hash = "48")
    edges <- .parse_one(statement)
    expect_equal(c(edges$source, edges$target), c("CHEK1", "CHEK1"))
    expect_equal(edges$site, "S296")
})

# --- Neighborhood: one edge per statement, partial sites ---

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

test_that("a neighborhood keeps one edge per statement, with partial sites", {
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

test_that("other queries still merge statements and need a full site", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    response <- .chek1_rpa2_phosphorylations()$CHEK1
    relations <- .statements_to_relations(
        response$statements, lookup,
        .metadata_from_source_counts(response$source_counts))
    expect_equal(vapply(relations, `[[`, "", "site"),
                 c(NA, NA, NA, NA, "S33"))
    edges <- .constructEdgesDataFrame(relations, lookup, "subnetwork")
    # Statements 1-4 share the key (CHEK1, RPA2, Phosphorylation, no site);
    # the one with the most evidence is kept
    expect_equal(edges$statement_id, c("1", "5"))
})

test_that("a statement with a partial site gets the residue or position", {
    expect_equal(.format_statement_site("S", NULL, allow_partial = TRUE), "S")
    expect_equal(.format_statement_site(NULL, "33", allow_partial = TRUE),
                 "33")
    expect_equal(.format_statement_site("S", "33", allow_partial = TRUE),
                 "S33")
    expect_true(is.na(.format_statement_site(NULL, NULL,
                                             allow_partial = TRUE)))
    expect_true(is.na(.format_statement_site("S", NULL)))
    expect_true(is.na(.format_statement_site(NULL, "33")))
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

test_that("measured_only drops statements with an agent outside the input", {
    .mock_get_statements(.rpa_with_cell_cycle())
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   neighborhood_query()),
            "Dropped 1 of 2 statement\\(s\\) with an entity that is not in the input"))
    expect_false("cell cycle" %in% network$nodes$id)
    expect_true(all(network$nodes$measured))
})

test_that("measured_only = FALSE keeps them as latent neighbor nodes", {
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

test_that("measured_only matching uses namespace and identifier, not the name", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    same_id_other_name <- .hgnc_agent("RPA70", "10289")
    other_namespace <- list(name = "RPA1",
                            db_refs = list(CHEBI = "CHEBI:10289"))
    statements <- list(
        .complex_statement("1", list(.rpa_agents$RPA2, same_id_other_name)),
        .complex_statement("2", list(.rpa_agents$RPA2, other_namespace)))
    expect_equal(.statements_in_entities(statements, lookup, TRUE),
                 c(TRUE, FALSE))
    expect_equal(.statements_in_entities(statements, lookup, FALSE),
                 c(TRUE, TRUE))
})

# --- neighborhood network ---

test_that("a recovered entity is measured, not in the query, and a neighbor", {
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

test_that("a statement returned for two selected entities is one edge", {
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

test_that("get_network() prints the neighborhood question", {
    .mock_get_statements(.rpa_with_cell_cycle())
    suppressMessages(expect_message(
            get_network(indra_backend(), .rpa_entities(), neighborhood_query()),
            paste("INDRA neighborhood: which entities in the input are directly",
                  "linked to each of 3 selected proteins\\?")))
})

test_that("the neighborhood filters apply to the parsed statements", {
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

test_that("an empty neighborhood stops with no edges", {
    .mock_get_statements(list())
    expect_error(suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query())),
        "No edges remain")
})

test_that("the neighborhood network records its provenance", {
    .mock_get_statements(.rpa_with_cell_cycle())
    network <- suppressMessages(
        get_network(indra_backend(), .rpa_entities(), neighborhood_query()))
    expect_equal(network$provenance$query_type, "neighborhood")
    expect_equal(network$provenance$retrieved_at,
                 .query_type_retrieval_time())
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_true(parameters$measured_only)
})

test_that("a neighborhood network merges with a subnetwork network", {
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

# --- literature-expanded subnetwork ---

.meta_record <- function(hash, evidence_count, source_counts,
                         belief = 0.85) {
    list(data = list(stmt_hash = hash, evidence_count = evidence_count,
                     source_counts = source_counts, belief = belief))
}

test_that("the literature expansion adds the papers' statements to the subnetwork", {
    calls <- .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("9461578", "111")),
        stmts_for_pmids = list(
            "9461578" = list(
                # The subnetwork statement again: not added twice
                .complex_statement("100", list(.rpa_agents$RPA1,
                                               .rpa_agents$RPA2)),
                .complex_statement("200", list(.rpa_agents$RPA3,
                                               .rpa_agents$RPA2))),
            "111" = list(
                .complex_statement("200", list(.rpa_agents$RPA3,
                                               .rpa_agents$RPA2)))),
        stmts_meta = list(.meta_record("200", 48L,
                                       '{"biogrid": 19, "reach": 29}')))
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   literature_expanded_subnetwork_query()),
            paste("Literature expansion: 2 PubMed ID\\(s\\) behind 1 subnetwork",
                  "statement\\(s\\) added 1 edge\\(s\\)")))
    expect_equal(calls$pmids, c("9461578", "111"))
    expect_equal(nrow(network$edges), 2)
    expect_equal(network$edges$statement_id, c("100", "200"))
    expect_equal(network$edges$literature_expansion, c(FALSE, TRUE))
    expect_true(all(network$edges$query_type ==
                    "literature_expanded_subnetwork"))
    added <- network$edges[network$edges$statement_id == "200", ]
    expect_equal(added$evidence_count, 48L)
    expect_equal(added$confidence, 0.85)
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_true(rpa3$measured)
    expect_false(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "literature_neighbor")
    expect_no_error(validate_network(network))
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_equal(parameters$pmid_count, 2)
    expect_true(parameters$measured_only)
    expect_equal(network$provenance$query_type,
                 "literature_expanded_subnetwork")
})

test_that("the literature expansion drops statements outside the input", {
    cell_cycle <- list(name = "cell cycle", db_refs = list(GO = "GO:0007049"))
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 cell_cycle))))
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   literature_expanded_subnetwork_query()),
            "Dropped 1 of 1 statement"))
    expect_equal(network$edges$statement_id, "100")
    expect_false(any(network$edges$literature_expansion))
})

test_that("with measured_only = FALSE, added latent nodes are literature neighbors", {
    cell_cycle <- list(name = "cell cycle", db_refs = list(GO = "GO:0007049"))
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 cell_cycle))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query(measured_only = FALSE)))
    latent <- network$nodes[network$nodes$id == "cell cycle", ]
    expect_false(latent$measured)
    expect_equal(latent$node_role, "literature_neighbor")
    # Inline evidence is counted when CoGEx has no metadata for the statement
    added <- network$edges[network$edges$literature_expansion, ]
    expect_equal(added$evidence_count, 1L)
})

test_that("a paper whose request fails is skipped with a warning", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1", "2")),
        stmts_for_pmids = list(
            "1" = "fail",
            "2" = list(.complex_statement("200", list(.rpa_agents$RPA3,
                                                      .rpa_agents$RPA1)))))
    expect_warning(
        network <- suppressMessages(get_network(
            indra_backend(), .rpa_entities(),
            literature_expanded_subnetwork_query())),
        "Skipped 1 PubMed ID\\(s\\) whose INDRA request failed: 1")
    expect_true("200" %in% network$edges$statement_id)
})

# A paper's statements: one RPA3-RPA2 Complex plus n - 1 statements with
# an entity outside the input, which measured_only drops after counting
.paper_statements <- function(first_hash, n) {
    cell_cycle <- list(name = "cell cycle", db_refs = list(GO = "GO:0007049"))
    others <- lapply(seq_len(n - 1), function(i) {
        .two_agent_statement(paste0(first_hash, "_", i), "Activation",
                             .rpa_agents$RPA1, cell_cycle)
    })
    c(list(.complex_statement(first_hash, list(.rpa_agents$RPA3,
                                               .rpa_agents$RPA2))),
      others)
}

test_that("max_statements_per_pmid leaves out papers with more statements than the limit", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("small", "large")),
        stmts_for_pmids = list(
            # At the limit: kept
            "small" = .paper_statements("200", 20),
            # Over it, though only one statement is among the entities
            "large" = .paper_statements("300", 25)))
    messages <- character(0)
    network <- withCallingHandlers(
        get_network(indra_backend(), .rpa_entities(),
                    literature_expanded_subnetwork_query(
                        max_statements_per_pmid = 20)),
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    expect_true(any(grepl(paste("Left out 1 PubMed ID\\(s\\) with more than",
                                "20 statements \\(max_statements_per_pmid\\):",
                                "large"), messages)))
    expect_setequal(network$edges$statement_id, c("100", "200"))
    # The subnetwork edge stays, whatever its papers
    expect_equal(network$edges$literature_expansion[
        network$edges$statement_id == "100"], FALSE)
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_equal(parameters$max_statements_per_pmid, 20)
    expect_equal(parameters$pmid_count, 2)
    expect_equal(parameters$skipped_pmid_count, 1)
    expect_no_error(validate_network(network))
})

test_that("without max_statements_per_pmid, large papers are added", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("large")),
        stmts_for_pmids = list("large" = .paper_statements("300", 25)))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query()))
    expect_true("300" %in% network$edges$statement_id)
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_null(parameters$max_statements_per_pmid)
    expect_equal(parameters$skipped_pmid_count, 0)
})

test_that("a subnetwork with no papers gives the subnetwork edges only", {
    .mock_literature_expansion(pmids_for_hashes = list(),
                               stmts_for_pmids = list())
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   literature_expanded_subnetwork_query()),
            "0 PubMed ID\\(s\\)"))
    expect_equal(network$edges$statement_id, "100")
    expect_true(all(network$nodes$included_in_query))
})

test_that("an empty subnetwork stops before the PMID lookup", {
    local_mocked_bindings(
        .callIndraCogexApi = function(...) list(),
        .call_indra_pmids_for_stmt_hashes = function(...) {
            stop("request was sent")
        }
    )
    expect_error(suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query())), "No edges remain")
})

test_that("get_network() prints the literature-expanded question", {
    .mock_literature_expansion(pmids_for_hashes = list(),
                               stmts_for_pmids = list())
    suppressMessages(expect_message(
            get_network(indra_backend(), .rpa_entities(),
                        literature_expanded_subnetwork_query()),
            paste("INDRA literature-expanded subnetwork: how are 3 selected",
                  "proteins connected to each other, and what else in the input",
                  "do the papers behind those connections link\\?")))
})

# --- widget ---

test_that("the widget draws neighbors like other measured, non-significant nodes", {
    nodes <- data.frame(
        id = c("RPA1", "RPA3", "X"), logFC = c(1, 0.2, 0.1),
        measured = TRUE, included_in_query = c(TRUE, FALSE, FALSE),
        node_role = c("passed_cutoffs", "literature_neighbor", "user_added"))
    expect_equal(.node_display_status(nodes),
                 c("measured", "measured", "not_queried"))
    expect_equal(.node_passed_cutoffs(nodes), c(TRUE, FALSE, FALSE))
})

test_that("a neighbor's widget node is filled, dashed, and has no status of its own", {
    nodes <- data.frame(
        id = c("RPA1", "RPA3", "RPA4", "GO1"),
        logFC = c(1.5, 0.4, -0.3, NA),
        measured = c(TRUE, TRUE, TRUE, FALSE),
        included_in_query = c(TRUE, FALSE, TRUE, FALSE),
        node_role = c("passed_cutoffs", "neighbor", "user_added", "neighbor"))
    edges <- data.frame(source = c("RPA1", "RPA1", "RPA1"),
                        target = c("RPA3", "RPA4", "GO1"),
                        interaction = "Complex", directed = FALSE)
    elements <- .buildElements(nodes, edges)
    node_data <- lapply(Filter(function(element) {
        identical(element$data$node_type, "protein")
    }, elements), `[[`, "data")
    names(node_data) <- vapply(node_data, `[[`, "", "id")
    # Drawn exactly like the user_added node: logFC fill, dashed border
    expect_equal(node_data$RPA3$status, "measured")
    expect_equal(node_data$RPA3$status, node_data$RPA4$status)
    expect_false(node_data$RPA3$passed_cutoffs)
    expect_equal(node_data$RPA3$color, .mapLogFCToColor(nodes$logFC)[2])
    expect_true(node_data$RPA1$passed_cutoffs)
    # A neighbor not in the input stays white ("Not in input data")
    expect_equal(node_data$GO1$status, "latent")
})

# --- recorded test cases ---

test_that("test case 1 (RPA): both queries recover RPA3", {
    fixture <- .read_query_type_fixture("rpa")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("rpa", fixture)
    for (query in list(neighborhood_query(),
                       literature_expanded_subnetwork_query())) {
        network <- suppressMessages(suppressWarnings(
            get_network(indra_backend(), entities, query)))
        expect_no_error(validate_network(network))
        rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
        expect_equal(nrow(rpa3), 1)
        expect_true(rpa3$measured)
        expect_false(rpa3$included_in_query)
        expected_role <- if (is(query, "NeighborhoodQuery")) "neighbor" else
            "literature_neighbor"
        expect_equal(rpa3$node_role, expected_role)
        rpa3_edges <- network$edges$source == "RPA3" |
            network$edges$target == "RPA3"
        neighbors <- c(network$edges$source[rpa3_edges],
                       network$edges$target[rpa3_edges])
        expect_true(any(c("CHEK1", "RPA1", "RPA2") %in% neighbors))
        # measured_only: no node outside the four entities
        expect_true(all(network$nodes$id %in% entities$id))
        expect_true(all(network$nodes$measured))
    }
})

test_that("test case 1 (RPA): the fixture's CHEK1 statements outside the input are dropped", {
    fixture <- .read_query_type_fixture("rpa")
    entities <- .query_type_case_entities("rpa", fixture)
    statements <- fixture$get_statements$CHEK1$statements
    lookup <- .build_grounding_lookup(entities)
    inside <- .statements_in_entities(statements, lookup, TRUE)
    expect_true(any(!inside))
    outside_agents <- unlist(lapply(statements[!inside], function(statement) {
        vapply(.statement_agents(statement), function(agent) {
            if (is.null(agent$name)) NA_character_ else agent$name
        }, character(1))
    }))
    expect_true(any(!outside_agents %in% entities$id))
})

test_that("test case 2 (UTP-B): the literature expansion recovers all six", {
    fixture <- .read_query_type_fixture("utp")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("utp", fixture)
    network <- suppressMessages(suppressWarnings(get_network(
        indra_backend(), entities, literature_expanded_subnetwork_query())))
    expect_no_error(validate_network(network))
    not_selected <- .query_type_cases$utp$not_selected
    recovered <- network$nodes[network$nodes$id %in% not_selected, ]
    expect_setequal(recovered$id, not_selected)
    expect_true(all(recovered$measured))
    expect_false(any(recovered$included_in_query))
    expect_true(all(recovered$node_role == "literature_neighbor"))
    with_edges <- not_selected %in% c(network$edges$source,
                                      network$edges$target)
    expect_true(all(with_edges))
})

test_that("test case 2 (UTP-B): the neighborhood recovers a recorded set", {
    fixture <- .read_query_type_fixture("utp")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("utp", fixture)
    network <- suppressMessages(suppressWarnings(get_network(
        indra_backend(), entities, neighborhood_query())))
    expect_no_error(validate_network(network))
    not_selected <- .query_type_cases$utp$not_selected
    recovered <- sort(intersect(network$nodes$id, not_selected))
    expect_snapshot(recovered)
})

# --- live ---

test_that("live: both queries recover RPA3 from CHEK1, RPA1, and RPA2", {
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
    for (query in list(neighborhood_query(),
                       literature_expanded_subnetwork_query())) {
        network <- suppressMessages(suppressWarnings(
            get_network(indra, entities, query)))
        rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
        expect_equal(nrow(rpa3), 1)
        expect_false(rpa3$included_in_query)
        expect_true(all(network$nodes$id %in% entities$id))
    }
})

test_that("live: the literature expansion recovers the UTP-B proteins", {
    skip_on_cran()
    skip_on_bioc()
    skip_if_offline("discovery.indra.bio")
    skip_if(Sys.getenv("MSSTATSBIONET_LIVE_TESTS") != "true",
            "set MSSTATSBIONET_LIVE_TESTS=true to run the live INDRA tests")
    indra <- indra_backend()
    case <- .query_type_cases$utp
    proteins <- c(case$selected, case$not_selected)
    selected <- proteins %in% case$selected
    input <- data.frame(Protein = proteins,
                        log2FC = ifelse(selected, 2, 0.2),
                        adj.pvalue = ifelse(selected, 0.001, 0.6))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities <- select_entities(convert_ids(indra, entities),
                                pvalue_cutoff = 0.05)
    network <- suppressMessages(suppressWarnings(get_network(
        indra, entities, literature_expanded_subnetwork_query())))
    expect_true(all(case$not_selected %in% network$nodes$id))
})
