# ----- literature_expanded_subnetwork_query() -----

# --- constructor and capabilities ---

test_that("literature_expanded_subnetwork_query() returns a LiteratureExpandedSubnetworkQuery with measured_only = TRUE and no paper size limit by default", {
    query <- literature_expanded_subnetwork_query()
    expect_s4_class(query, "LiteratureExpandedSubnetworkQuery")
    expect_s4_class(query, "NetworkQuery")
    expect_true(query@measured_only)
    expect_equal(query@max_statements_per_pmid, Inf)
    query <- literature_expanded_subnetwork_query(
        measured_only = FALSE, max_statements_per_pmid = 20)
    expect_false(query@measured_only)
    expect_equal(query@max_statements_per_pmid, 20)
})

test_that("literature_expanded_subnetwork_query() errors when max_statements_per_pmid is not NULL or a whole number of at least 1", {
    for (limit in list(0, 2.5, -1, NA_real_, c(10, 20), "20")) {
        expect_error(
            literature_expanded_subnetwork_query(max_statements_per_pmid = limit),
            "max_statements_per_pmid must be NULL or a whole number")
    }
})

test_that("literature_expanded_subnetwork_query() errors when measured_only is not a single TRUE or FALSE", {
    expect_error(literature_expanded_subnetwork_query(NA), "measured_only")
    expect_error(literature_expanded_subnetwork_query(c(TRUE, FALSE)),
                 "measured_only")
    expect_error(literature_expanded_subnetwork_query("yes"))
})

test_that("backend_capabilities() for INDRA lists the literature-expanded subnetwork query with a limit of 15", {
    capabilities <- backend_capabilities(indra_backend())
    expect_true("literature_expanded_subnetwork" %in% capabilities$query_types)
    expect_equal(unname(
        capabilities$max_nodes[["literature_expanded_subnetwork"]]), 15)
})

# --- size ---

test_that("get_network() with literature_expanded_subnetwork_query() errors before any request when 16 entities are selected", {
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(...) {
            stop("request was sent")
        },
        .post_indra_json = function(...) stop("request was sent")
    )
    entities <- .select_n_entities(16)
    expect_error(get_network(indra_backend(), entities,
                             literature_expanded_subnetwork_query()),
                 "at most 15 selected entities, and 16 rows.*select_entities")
})

test_that("get_network() with literature_expanded_subnetwork_query() counts user_added rows toward the limit of 15", {
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(...) {
            stop("request was sent")
        }
    )
    entities <- .select_n_entities(14, user_added = 2)
    expect_equal(sum(entities$included_in_query), 16)
    expect_error(get_network(indra_backend(), entities,
                             literature_expanded_subnetwork_query()),
                 "16 rows of entities have included_in_query = TRUE")
})

test_that("get_network() with literature_expanded_subnetwork_query() runs with 15 selected entities", {
    .mock_literature_expansion(pmids_for_hashes = list(),
                               stmts_for_pmids = list())
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(...) {
            list(.subnetwork_relation("100", "GENE1", "GENE2", "1", "2"))
        })
    network <- suppressMessages(get_network(
        indra_backend(), .select_n_entities(15),
        literature_expanded_subnetwork_query()))
    expect_no_error(validate_network(network))
})

# --- expansion ---

.meta_record <- function(hash, evidence_count, source_counts,
                         belief = 0.85) {
    list(data = list(stmt_hash = hash, evidence_count = evidence_count,
                     source_counts = source_counts, belief = belief))
}

.cell_cycle <- list(name = "cell cycle", db_refs = list(GO = "GO:0007049"))

test_that("get_network() with literature_expanded_subnetwork_query() adds the papers' statements to the subnetwork, once each", {
    calls <- .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("9461578", "111")),
        stmts_for_pmids = list(
            "9461578" = list(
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
    expect_equal(network$edges$statement_id, c("100", "200"))
    expect_equal(network$edges$literature_expansion, c(FALSE, TRUE))
    expect_true(all(network$edges$query_type ==
                    "literature_expanded_subnetwork"))
    added <- network$edges[network$edges$statement_id == "200", ]
    expect_equal(added$evidence_count, 48L)
    expect_equal(added$confidence, 0.85)
    expect_no_error(validate_network(network))
})

test_that("get_network() with literature_expanded_subnetwork_query() marks an unselected input entity it reaches as a measured literature neighbor", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .complex_statement("200", list(.rpa_agents$RPA3,
                                           .rpa_agents$RPA2)))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query()))
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_true(rpa3$measured)
    expect_false(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "literature_neighbor")
    expect_equal(rpa3$logFC, 0.4)
})

test_that("get_network() with literature_expanded_subnetwork_query(measured_only = TRUE) drops statements with an entity outside the input", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 .cell_cycle))))
    suppressMessages(expect_message(
        network <- get_network(indra_backend(), .rpa_entities(),
                               literature_expanded_subnetwork_query()),
        "Dropped 1 of 1 statement"))
    expect_equal(network$edges$statement_id, "100")
    expect_false(any(network$edges$literature_expansion))
})

test_that("get_network() with literature_expanded_subnetwork_query(measured_only = FALSE) keeps entities outside the input as latent literature neighbors", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 .cell_cycle))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query(measured_only = FALSE)))
    latent <- network$nodes[network$nodes$id == "cell cycle", ]
    expect_false(latent$measured)
    expect_equal(latent$node_role, "literature_neighbor")
    expect_true("300" %in% network$edges$statement_id[
        network$edges$literature_expansion])
})

test_that("get_network() with literature_expanded_subnetwork_query() counts the evidence from the fetched papers when CoGEx has no metadata for an added statement", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .complex_statement("200", list(.rpa_agents$RPA3,
                                           .rpa_agents$RPA2)))),
        stmts_meta = list())
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query()))
    added <- network$edges[network$edges$statement_id == "200", ]
    expect_equal(added$evidence_count, 1L)
})

test_that("get_network() with literature_expanded_subnetwork_query() warns and skips a paper whose request fails", {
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

test_that("get_network() with literature_expanded_subnetwork_query() warns and counts the evidence from the fetched papers when the metadata request fails", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .complex_statement("200", list(.rpa_agents$RPA3,
                                           .rpa_agents$RPA2)))))
    local_mocked_bindings(
        .call_indra_cogex_stmts_meta_for_stmt_hashes = function(...) {
            stop("HTTP status 504")
        })
    expect_warning(
        network <- suppressMessages(get_network(
            indra_backend(), .rpa_entities(),
            literature_expanded_subnetwork_query())),
        "Could not get the evidence counts of 1 statement")
    added <- network$edges[network$edges$statement_id == "200", ]
    expect_equal(added$evidence_count, 1L)
})

# A paper's statements: one RPA3-RPA2 Complex plus n - 1 statements with
# an entity outside the input
.paper_statements <- function(first_hash, n) {
    others <- lapply(seq_len(n - 1), function(i) {
        .two_agent_statement(paste0(first_hash, "_", i), "Activation",
                             .rpa_agents$RPA1, .cell_cycle)
    })
    c(list(.complex_statement(first_hash, list(.rpa_agents$RPA3,
                                               .rpa_agents$RPA2))),
      others)
}

test_that("get_network() with literature_expanded_subnetwork_query(max_statements_per_pmid = 20) leaves out papers with more than 20 statements, counting statements that measured_only would drop", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("small", "large")),
        stmts_for_pmids = list(
            "small" = .paper_statements("200", 20),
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
    expect_false(network$edges$literature_expansion[
        network$edges$statement_id == "100"])
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_equal(parameters$max_statements_per_pmid, 20)
    expect_equal(parameters$pmid_count, 2)
    expect_equal(parameters$skipped_pmid_count, 1)
    expect_no_error(validate_network(network))
})

test_that("get_network() with literature_expanded_subnetwork_query() adds the statements of large papers when max_statements_per_pmid is NULL", {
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

test_that("get_network() with literature_expanded_subnetwork_query() returns only the subnetwork edges when they have no papers", {
    .mock_literature_expansion(pmids_for_hashes = list(),
                               stmts_for_pmids = list())
    suppressMessages(expect_message(
        network <- get_network(indra_backend(), .rpa_entities(),
                               literature_expanded_subnetwork_query()),
        "0 PubMed ID\\(s\\)"))
    expect_equal(network$edges$statement_id, "100")
    expect_true(all(network$nodes$included_in_query))
})

test_that("get_network() with literature_expanded_subnetwork_query() errors before the PubMed ID request when the subnetwork has no edges", {
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(...) list(),
        .call_indra_cogex_pmids_for_stmt_hashes = function(...) {
            stop("request was sent")
        }
    )
    expect_error(suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query())), "No edges remain")
})

test_that("get_network() with literature_expanded_subnetwork_query() adds the new pairs of a Complex whose projection is in the subnetwork, without repeating the subnetwork edge", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .complex_statement("100", list(.rpa_agents$RPA2,
                                           .rpa_agents$RPA1,
                                           .rpa_agents$RPA3)))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query()))
    pairs <- apply(network$edges[, c("source", "target")], 1, function(x) {
        paste(sort(x), collapse = "-")
    })
    expect_equal(pairs[!network$edges$literature_expansion], "RPA1-RPA2")
    expect_setequal(pairs[network$edges$literature_expansion],
                    c("RPA1-RPA3", "RPA2-RPA3"))
    expect_true(all(network$edges$statement_id == "100"))
    expect_true("RPA3" %in% network$nodes$id)
})

test_that("get_network() with literature_expanded_subnetwork_query() counts the evidence of the paper with the most when several papers return the same statement and CoGEx has no metadata", {
    statement_with <- function(evidence) {
        statement <- .complex_statement("200", list(.rpa_agents$RPA3,
                                                    .rpa_agents$RPA2))
        statement$evidence <- evidence
        statement
    }
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1", "2", "3")),
        stmts_for_pmids = list(
            "1" = list(statement_with(list(
                list(source_api = "reach", pmid = "1")))),
            "2" = list(statement_with(list(
                list(source_api = "reach", pmid = "2"),
                list(source_api = "sparser", pmid = "2")))),
            "3" = list(statement_with(list(
                list(source_api = "reach", pmid = "3"))))),
        stmts_meta = list())
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query()))
    added <- network$edges[network$edges$statement_id == "200", ]
    expect_equal(nrow(added), 1)
    expect_equal(added$evidence_count, 2L)
    expect_equal(jsonlite::fromJSON(added$evidence_sources),
                 list(reach = 1, sparser = 1))
})

test_that(".keep_statement_with_most_evidence() keeps the copy of each statement with the most evidence, the first on a tie, in first-seen order", {
    copy_with <- function(hash, n_evidence, paper) {
        list(type = "Complex", matches_hash = hash, paper = paper,
             evidence = rep(list(list(source_api = "reach")), n_evidence))
    }
    statements <- list(copy_with("200", 1, "a"), copy_with("300", 1, "b"),
                       copy_with("200", 3, "c"), copy_with("300", 1, "d"))
    kept <- .keep_statement_with_most_evidence(statements)
    expect_equal(.get_statement_hashes(kept), c("200", "300"))
    expect_equal(vapply(kept, `[[`, "", "paper"), c("c", "b"))
    expect_equal(.keep_statement_with_most_evidence(list()), list())
})

# --- include_entities ---

test_that("get_network() with literature_expanded_subnetwork_query(measured_only = TRUE) keeps the papers' statements about an include_entities protein outside the input, as a latent user_added node", {
    brca1 <- .hgnc_agent("BRCA1", "1100")
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 brca1),
            .two_agent_statement("400", "Activation", .rpa_agents$RPA1,
                                 .cell_cycle))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query(),
        include_entities = "HGNC:1100"))
    expect_true("300" %in% network$edges$statement_id)
    expect_false("400" %in% network$edges$statement_id)
    node <- network$nodes[network$nodes$id == "BRCA1", ]
    expect_false(node$measured)
    expect_true(node$included_in_query)
    expect_equal(node$node_role, "user_added")
})

test_that("get_network() with literature_expanded_subnetwork_query() selects an include_entities row of the input as a user_added query entity", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .complex_statement("200", list(.rpa_agents$RPA3,
                                           .rpa_agents$RPA2)))))
    sent <- new.env()
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(
                namespaces, ids, force_include_other, cogex_url) {
            sent$ids <- ids
            sent$include <- force_include_other
            list(.subnetwork_relation("100", "RPA1", "RPA2", "10289",
                                      "10290"))
        })
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query(),
        include_entities = "HGNC:10291"))
    expect_true("10291" %in% sent$ids)
    expect_length(sent$include, 0)
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_true(rpa3$measured)
    expect_true(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "user_added")
    expect_equal(rpa3$logFC, 0.4)
})

test_that("get_network() with literature_expanded_subnetwork_query() counts include_entities rows of the input toward the limit of 15", {
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(...) {
            stop("request was sent")
        }
    )
    expect_error(get_network(indra_backend(), .select_n_entities(15),
                             literature_expanded_subnetwork_query(),
                             include_entities = "HGNC:16"),
                 "16 rows of entities have included_in_query = TRUE")
})

test_that("get_network() with literature_expanded_subnetwork_query() applies the interaction filter to the added statements", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("1")),
        stmts_for_pmids = list("1" = list(
            .complex_statement("200", list(.rpa_agents$RPA3,
                                           .rpa_agents$RPA2)),
            .two_agent_statement("300", "Activation", .rpa_agents$RPA1,
                                 .rpa_agents$RPA3))))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query(),
        interaction_types = "Complex"))
    expect_setequal(network$edges$statement_id, c("100", "200"))
})

test_that("get_network() with literature_expanded_subnetwork_query() prints a message that describes the query", {
    .mock_literature_expansion(pmids_for_hashes = list(),
                               stmts_for_pmids = list())
    suppressMessages(expect_message(
        get_network(indra_backend(), .rpa_entities(),
                    literature_expanded_subnetwork_query()),
        paste("INDRA literature-expanded subnetwork: how are 3 selected",
              "proteins connected to each other, and what else in the input",
              "do the papers behind those connections link\\?")))
})

test_that("get_network() with literature_expanded_subnetwork_query() records the query type, measured_only, max_statements_per_pmid, and PubMed ID counts in the provenance", {
    .mock_literature_expansion(
        pmids_for_hashes = list("100" = list("9461578", "111")),
        stmts_for_pmids = list("9461578" = list(), "111" = list()))
    network <- suppressMessages(get_network(
        indra_backend(), .rpa_entities(),
        literature_expanded_subnetwork_query()))
    expect_equal(network$provenance$query_type,
                 "literature_expanded_subnetwork")
    expect_equal(network$provenance$retrieved_at,
                 .query_type_retrieval_time())
    parameters <- jsonlite::fromJSON(network$provenance$parameters)
    expect_true(parameters$measured_only)
    expect_true("max_statements_per_pmid" %in% names(parameters))
    expect_null(parameters$max_statements_per_pmid)
    expect_equal(parameters$pmid_count, 2)
    expect_equal(parameters$skipped_pmid_count, 0)
})

test_that(".fetch_pmids_for_statements() sends the hashes in batches and returns each PubMed ID once", {
    sent <- list()
    local_mocked_bindings(
        .call_indra_cogex_pmids_for_stmt_hashes = function(statement_ids,
                                                           cogex_url) {
            sent[[length(sent) + 1]] <<- statement_ids
            stats::setNames(rep(list(list("1", "2")), length(statement_ids)),
                            statement_ids)
        },
        .pause_between_requests = function() NULL
    )
    pmids <- .fetch_pmids_for_statements(as.character(seq_len(150)),
                                         INDRA_API_URL)
    expect_equal(lengths(sent), c(100, 50))
    expect_equal(pmids, c("1", "2"))
})

# --- recorded test cases ---

test_that("get_network() with literature_expanded_subnetwork_query() recovers RPA3 from CHEK1, RPA1, and RPA2 in the recorded RPA case", {
    fixture <- .read_query_type_fixture("rpa", "literature")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("rpa", fixture)
    network <- suppressMessages(get_network(
        indra_backend(), entities, literature_expanded_subnetwork_query()))
    expect_no_error(validate_network(network))
    rpa3 <- network$nodes[network$nodes$id == "RPA3", ]
    expect_equal(nrow(rpa3), 1)
    expect_true(rpa3$measured)
    expect_false(rpa3$included_in_query)
    expect_equal(rpa3$node_role, "literature_neighbor")
    rpa3_edges <- network$edges$source == "RPA3" |
        network$edges$target == "RPA3"
    expect_true(all(network$edges$literature_expansion[rpa3_edges]))
    expect_true(all(network$nodes$id %in% entities$id))
    expect_true(all(network$nodes$measured))
})

test_that("get_network() with literature_expanded_subnetwork_query() recovers all six unselected UTP-B proteins in the recorded UTP-B case", {
    fixture <- .read_query_type_fixture("utp", "literature")
    .mock_query_type_fixture(fixture)
    entities <- .query_type_case_entities("utp", fixture)
    network <- suppressMessages(get_network(
        indra_backend(), entities, literature_expanded_subnetwork_query()))
    expect_no_error(validate_network(network))
    not_selected <- .query_type_cases$utp$not_selected
    recovered <- network$nodes[network$nodes$id %in% not_selected, ]
    expect_setequal(recovered$id, not_selected)
    expect_false(any(recovered$included_in_query))
    expect_true(all(recovered$node_role == "literature_neighbor"))
    expect_true(all(not_selected %in% c(network$edges$source,
                                        network$edges$target)))
})

# --- live ---

test_that("get_network() with literature_expanded_subnetwork_query() recovers the UTP-B proteins in live INDRA", {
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
