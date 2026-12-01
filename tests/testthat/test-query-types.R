# ----- neighborhood_query() and literature_expanded_subnetwork_query() -----

# --- constructors and capabilities ---

test_that("the query constructors make their classes, restricted by default", {
    query <- neighborhood_query()
    expect_s4_class(query, "NeighborhoodQuery")
    expect_s4_class(query, "NetworkQuery")
    expect_true(query@restrict_to_entities)
    query <- literature_expanded_subnetwork_query(restrict_to_entities = FALSE)
    expect_s4_class(query, "LiteratureExpandedSubnetworkQuery")
    expect_false(query@restrict_to_entities)
})

test_that("the query constructors reject an invalid restrict_to_entities", {
    expect_error(neighborhood_query(NA), "restrict_to_entities")
    expect_error(neighborhood_query(c(TRUE, FALSE)), "restrict_to_entities")
    expect_error(literature_expanded_subnetwork_query("yes"))
})

test_that("backend_capabilities() lists both query types, limited to 10", {
    capabilities <- backend_capabilities(indra_backend())
    expect_true(all(c("neighborhood", "literature_expanded_subnetwork") %in%
                    capabilities$query_types))
    expect_equal(unname(capabilities$max_nodes[["neighborhood"]]), 10)
    expect_equal(unname(
        capabilities$max_nodes[["literature_expanded_subnetwork"]]), 10)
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

test_that("both queries stop before any request when 11 entities are selected", {
    local_mocked_bindings(
        .call_indra_get_statements = function(...) stop("request was sent"),
        .callIndraCogexApi = function(...) stop("request was sent"),
        .post_indra_json = function(...) stop("request was sent")
    )
    entities <- .select_n_entities(11)
    expect_error(get_network(indra_backend(), entities, neighborhood_query()),
                 "at most 10 selected entities, and 11 rows")
    expect_error(get_network(indra_backend(), entities,
                             literature_expanded_subnetwork_query()),
                 "select_entities")
})

test_that("user_added rows count toward the size limit", {
    local_mocked_bindings(
        .call_indra_get_statements = function(...) stop("request was sent")
    )
    entities <- .select_n_entities(9, user_added = 2)
    expect_equal(sum(entities$included_in_query), 11)
    expect_error(get_network(indra_backend(), entities, neighborhood_query()),
                 "11 rows of entities have included_in_query = TRUE")
})

test_that("10 selected entities are queried, one request each", {
    entities <- .select_n_entities(10)
    statement <- .complex_statement(
        "11", list(.hgnc_agent("GENE1", "1"), .hgnc_agent("GENE11", "11")))
    sent <- .mock_get_statements(list(
        GENE1 = list(statements = list(statement),
                     source_counts = list("11" = list(biogrid = 2L)))))
    network <- suppressMessages(
        get_network(indra_backend(), entities, neighborhood_query()))
    expect_equal(sent$agents, paste0("GENE", seq_len(10)))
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

test_that("neighborhood_query() rejects include_entities", {
    expect_error(get_network(indra_backend(), .rpa_entities(),
                             neighborhood_query(),
                             include_entities = "HGNC:1234"),
                 "does not take include_entities")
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
    expect_true(all(edges$interaction == "Binding"))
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

# --- restrict_to_entities ---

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

test_that("restrict_to_entities drops statements with an agent outside the input", {
    .mock_get_statements(.rpa_with_cell_cycle())
    suppressMessages(expect_message(
            network <- get_network(indra_backend(), .rpa_entities(),
                                   neighborhood_query()),
            "Dropped 1 of 2 statement\\(s\\) with an entity that is not in the input"))
    expect_false("cell cycle" %in% network$nodes$id)
    expect_true(all(network$nodes$measured))
})

test_that("restrict_to_entities = FALSE keeps them as latent neighbor nodes", {
    .mock_get_statements(.rpa_with_cell_cycle())
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        neighborhood_query(restrict_to_entities = FALSE)))
    latent <- network$nodes[network$nodes$id == "cell cycle", ]
    expect_equal(nrow(latent), 1)
    expect_false(latent$measured)
    expect_false(latent$included_in_query)
    expect_equal(latent$node_role, "neighbor")
    expect_equal(latent$namespace, "GO")
    expect_equal(latent$entity_type, "other")
    expect_no_error(validate_network(network))
})

test_that("restrict matching uses namespace and identifier, not the name", {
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
        neighborhood_query(restrict_to_entities = FALSE),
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
    expect_true(parameters$restrict_to_entities)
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

# A subnetwork relation in the indra_subnetwork_relations form
.subnetwork_relation <- function(hash, source, target, source_id, target_id,
                                 evidence_count = 2L) {
    list(source_ns = "HGNC", source_id = source_id, source_name = source,
         target_ns = "HGNC", target_id = target_id, target_name = target,
         data = list(stmt_type = "Complex", belief = 0.95,
                     evidence_count = evidence_count,
                     source_counts = '{"biogrid": 2}',
                     stmt_json = paste0('{"type": "Complex", "matches_hash": "',
                                        hash, '"}')))
}

.mock_literature_expansion <- function(pmids_for_hashes, stmts_for_pmids,
                                       stmts_meta = list(),
                                       env = parent.frame()) {
    calls <- new.env()
    calls$pmids <- character(0)
    local_mocked_bindings(
        .callIndraCogexApi = function(namespaces, ids, force_include_other,
                                      cogex_url) {
            list(.subnetwork_relation("100", "RPA1", "RPA2", "10289",
                                      "10290"))
        },
        .call_indra_pmids_for_stmt_hashes = function(statement_ids,
                                                     cogex_url) {
            pmids_for_hashes[intersect(statement_ids,
                                       names(pmids_for_hashes))]
        },
        .call_indra_stmts_for_pmids = function(pmids, cogex_url) {
            calls$pmids <- c(calls$pmids, pmids)
            response <- stmts_for_pmids[[pmids]]
            if (identical(response, "fail")) {
                stop("HTTP status 504")
            }
            response
        },
        .call_indra_stmts_meta_for_stmt_hashes = function(statement_ids,
                                                          cogex_url) {
            Filter(function(record) record$data$stmt_hash %in% statement_ids,
                   stmts_meta)
        },
        .pause_between_requests = function() NULL,
        .get_current_time = function() .query_type_retrieval_time(),
        .env = env
    )
    calls
}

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
    expect_true(parameters$restrict_to_entities)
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

test_that("without restriction, added latent nodes are literature neighbors", {
    cell_cycle <- list(name = "cell cycle", db_refs = list(GO = "GO:0007049"))
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 cell_cycle))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query(restrict_to_entities = FALSE)))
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

test_that("the widget shows neighbor nodes with their own status", {
    nodes <- data.frame(
        id = c("RPA1", "RPA3", "X"), logFC = c(1, 0.2, 0.1),
        measured = TRUE, included_in_query = c(TRUE, FALSE, FALSE),
        node_role = c("passed_cutoffs", "literature_neighbor", "user_added"))
    expect_equal(.node_display_status(nodes),
                 c("measured", "neighbor", "not_queried"))
    expect_equal(.node_passed_cutoffs(nodes), c(TRUE, FALSE, FALSE))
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
        # restrict_to_entities: no node outside the four entities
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
