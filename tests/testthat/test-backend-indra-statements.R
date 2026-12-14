# ----- INDRA Statement JSON: CoGEx calls and parser -----

# --- CoGEx calls ---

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

test_that("get_statements splits the statements from their source counts", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 200L,
        content = function(x, ...) {
            paste0('[[{"type": "Complex", "matches_hash": "1"}], ',
                   '{"1": {"biogrid": 2}}]')
        }
    )
    response <- .call_indra_get_statements("RPA1", INDRA_API_URL)
    expect_equal(response$statements[[1]]$type, "Complex")
    expect_equal(response$source_counts, list("1" = list(biogrid = 2L)))
})

test_that("statement hashes and PubMed IDs are sent as a JSON array, even when only one", {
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
    .call_indra_stmts_meta_for_stmt_hashes("-123",
                                           "https://cogex.example.org")
    expect_equal(as.character(sent_body), '{"stmt_hashes":["-123"]}')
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

test_that("hashes are split into batches of at most the batch size", {
    expect_equal(.split_into_batches(as.character(1:5), 2),
                 list(c("1", "2"), c("3", "4"), "5"))
    expect_equal(.split_into_batches(character(0), 2), list())
})

# --- agents and groundings ---

test_that("the agents of a statement are its members and role agents", {
    complex <- .complex_statement("1", list(.rpa_agents$RPA1,
                                            .rpa_agents$RPA2))
    no_enzyme <- .modification_statement("2", NULL, .rpa_agents$RPA2)
    expect_equal(vapply(.statement_agents(complex), `[[`, "", "name"),
                 c("RPA1", "RPA2"))
    expect_equal(vapply(.statement_agents(no_enzyme), `[[`, "", "name"),
                 "RPA2")
})

test_that("a statement has a grounding only by namespace and identifier", {
    statement <- .two_agent_statement("1", "Activation", .rpa_agents$CHEK1,
                                      .hgnc_agent("RPA1"))
    expect_true(.statement_has_grounding(statement, "HGNC", "1925"))
    # RPA1 by name only, with no HGNC identifier
    expect_false(.statement_has_grounding(statement, "HGNC", "10289"))
    expect_false(.statement_has_grounding(statement, "UP", "1925"))
})

test_that("an agent takes its grounding in the input, else by namespace priority", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    in_input <- list(name = "RPA1",
                     db_refs = list(UP = "P27694", HGNC = "10289",
                                    TEXT = "RPA70"))
    outside <- list(name = "TP53",
                    db_refs = list(UP = "P04637", HGNC = "11998",
                                   TEXT = "p53"))
    ungrounded <- list(name = "p70", db_refs = list(TEXT = "p70"))
    expect_equal(.choose_agent_grounding(in_input, lookup),
                 list(namespace = "HGNC", entity_id = "10289",
                      name = "RPA1", in_input = TRUE))
    expect_equal(.choose_agent_grounding(outside, lookup),
                 list(namespace = "HGNC", entity_id = "11998",
                      name = "TP53", in_input = FALSE))
    expect_equal(.choose_agent_grounding(ungrounded, lookup),
                 list(namespace = NA_character_, entity_id = NA_character_,
                      name = "p70", in_input = FALSE))
})

# --- Statement JSON parser ---

.parse_one <- function(statement, source_counts = list()) {
    lookup <- .build_grounding_lookup(.rpa_entities())
    relations <- .statements_to_relations(
        list(statement), lookup, .metadata_from_source_counts(source_counts))
    .constructEdgesDataFrame(relations, lookup)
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
    # No source counts: the statement's inline evidence is counted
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

# CHEK1 -> RPA2 phosphorylations: two with no site that differ only in the
# enzyme's state (a mutation), one with a residue only, one with a position
# only, and one with both
.chek1_rpa2_phosphorylations <- function() {
    mutated_chek1 <- .rpa_agents$CHEK1
    mutated_chek1$mutations <- list(list(position = "45",
                                         residue_from = "D",
                                         residue_to = "A"))
    list(statements = list(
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
                              "5" = list(reach = 1L)))
}

test_that("partial_site gives a statement its residue or position alone", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    response <- .chek1_rpa2_phosphorylations()
    metadata <- .metadata_from_source_counts(response$source_counts)
    full_only <- .statements_to_relations(response$statements, lookup,
                                          metadata)
    partial <- .statements_to_relations(response$statements, lookup,
                                        metadata, partial_site = TRUE)
    expect_equal(vapply(full_only, `[[`, "", "site"),
                 c(NA, NA, NA, NA, "S33"))
    expect_equal(vapply(partial, `[[`, "", "site"),
                 c(NA, NA, "S", "33", "S33"))
})

test_that("parsed statements merge by key, or keep one edge each with collapse = FALSE", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    response <- .chek1_rpa2_phosphorylations()
    metadata <- .metadata_from_source_counts(response$source_counts)
    merged <- .constructEdgesDataFrame(
        .statements_to_relations(response$statements, lookup, metadata),
        lookup)
    # Statements 1-4 share the key (CHEK1, RPA2, Phosphorylation, no site);
    # the one with the most evidence is kept
    expect_equal(merged$statement_id, c("1", "5"))
    separate <- .constructEdgesDataFrame(
        .statements_to_relations(response$statements, lookup, metadata,
                                 partial_site = TRUE),
        lookup, collapse = FALSE)
    expect_equal(separate$statement_id, as.character(1:5))
    expect_equal(separate$site, c(NA, NA, "S", "33", "S33"))
    expect_equal(separate$evidence_count, c(3L, 1L, 1L, 1L, 1L))
})

test_that("an agent outside the input keeps its own grounding and name", {
    cell_cycle <- list(name = "cell cycle",
                       db_refs = list(GO = "GO:0007049", TEXT = "cell cycle"))
    statement <- .two_agent_statement("2", "Activation", .rpa_agents$CHEK1,
                                      cell_cycle)
    lookup <- .build_grounding_lookup(.rpa_entities())
    relation <- .statements_to_relations(list(statement), lookup, list())[[1]]
    expect_equal(relation[c("target_ns", "target_id", "target_name")],
                 list(target_ns = "GO", target_id = "GO:0007049",
                      target_name = "cell cycle"))
    latent <- .list_latent_backend_nodes(list(relation), lookup)
    expect_equal(latent$id, "cell cycle")
})

test_that("a network built from parsed statements meets the contract", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    statements <- list(
        .complex_statement("1", list(.rpa_agents$RPA1, .rpa_agents$RPA2)),
        .modification_statement("2", .rpa_agents$CHEK1, .rpa_agents$RPA2,
                                residue = "S", position = "33"))
    relations <- .statements_to_relations(statements, lookup, list())
    edges <- .constructEdgesDataFrame(relations, lookup)
    nodes <- .build_network_nodes(
        lookup, edges, .list_latent_backend_nodes(relations, lookup))
    expect_no_error(validate_network(list(nodes = nodes, edges = edges)))
})

# --- measured_only ---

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

test_that("measured_only matches every row of the entity table, not only selected ones", {
    lookup <- .build_grounding_lookup(.rpa_entities())
    # RPA3 is measured but not selected
    statement <- .complex_statement("1", list(.rpa_agents$RPA1,
                                              .rpa_agents$RPA3))
    expect_true(.statements_in_entities(list(statement), lookup, TRUE))
})

test_that("the measured_only filter drops statements outside the input with a message", {
    cell_cycle <- list(name = "cell cycle",
                       db_refs = list(GO = "GO:0007049", TEXT = "cell cycle"))
    statements <- list(
        .modification_statement("1", .rpa_agents$CHEK1, .rpa_agents$RPA2,
                                "S", "33"),
        .two_agent_statement("2", "Activation", .rpa_agents$CHEK1,
                             cell_cycle))
    lookup <- .build_grounding_lookup(.rpa_entities())
    expect_message(
        kept <- .filter_statements_to_entities(statements, lookup, TRUE),
        "Dropped 1 of 2 statement\\(s\\) with an entity that is not in the input")
    expect_equal(.statement_hashes(kept), "1")
    expect_silent(kept <- .filter_statements_to_entities(statements, lookup,
                                                         FALSE))
    expect_length(kept, 2)
})

# --- recorded test case ---

test_that("test case 1 (RPA): the fixture's CHEK1 statements outside the input are dropped", {
    fixture <- .read_query_type_fixture("rpa")
    entities <- .query_type_case_entities("rpa", fixture)
    statements <- fixture$get_statements$CHEK1$statements
    lookup <- .build_grounding_lookup(entities)
    inside <- .statements_in_entities(statements, lookup, TRUE)
    expect_true(any(inside))
    expect_true(any(!inside))
    outside_agents <- unlist(lapply(statements[!inside], function(statement) {
        vapply(.statement_agents(statement), function(agent) {
            if (is.null(agent$name)) NA_character_ else agent$name
        }, character(1))
    }))
    expect_true(any(!outside_agents %in% entities$id))
    relations <- .statements_to_relations(
        statements[inside], lookup,
        .metadata_from_source_counts(fixture$get_statements$CHEK1$source_counts))
    edges <- .constructEdgesDataFrame(relations, lookup, collapse = FALSE)
    expect_true(all(c(edges$source, edges$target) %in% entities$id))
})
