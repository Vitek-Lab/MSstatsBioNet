.baseline_edges <- function(source, target, evidence_count) {
    data.frame(source = source, target = target,
               evidence_count = as.integer(evidence_count),
               stringsAsFactors = FALSE)
}

.baseline_network <- function(edges, parameters = list(
        interaction_types = NULL, min_evidence = 1, min_confidence = NULL,
        evidence_sources = NULL, include_entities = NULL),
        query_type = "subnetwork") {
    list(nodes = data.frame(), edges = edges,
         provenance = .build_provenance(
             backend_database = "INDRA", query_type = query_type,
             backend_url = "https://cogex.example.org", organism = NA,
             parameters = parameters,
             retrieved_at = as.POSIXct("2026-12-02", tz = "UTC")))
}

.baseline_entities <- function(n = 8, n_selected = 3) {
    input <- data.frame(Protein = paste0("GENE", seq_len(n)),
                        log2FC = 1,
                        adj.pvalue = ifelse(seq_len(n) <= n_selected,
                                            0.001, 0.6))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities$namespace <- "HGNC"
    entities$entity_id <- as.character(seq_len(n))
    entities$entity_name <- entities$id
    select_entities(entities, pvalue_cutoff = 0.05)
}

test_that(".baseline_metrics() with the neighborhood evidence of each entity returns the edge row count, the total evidence, and the sum of e_uv / sqrt(s_u * s_v) over edge rows as the normalized evidence", {
    edges <- .baseline_edges(c("A", "A", "B"), c("B", "C", "C"), c(4, 1, 1))
    metrics <- .baseline_metrics(edges, c(A = 5, B = 5, C = 2))
    expect_equal(metrics$n_edges, 3L)
    expect_equal(metrics$total_evidence, 6)
    expect_equal(metrics$normalized_evidence, 4 / 5 + 2 * 1 / sqrt(10))
})

test_that(".baseline_metrics() scores an edge of an entity with high neighborhood evidence near 0, and an edge holding most of both entities' neighborhood evidence near 1", {
    edges <- .baseline_edges(c("TP53", "X"), c("Y", "Z"), c(200, 15))
    metrics_hub <- .baseline_metrics(edges[1, ],
                                     c(TP53 = 100000, Y = 400))
    metrics_specific <- .baseline_metrics(edges[2, ], c(X = 16, Z = 15))
    expect_lt(metrics_hub$normalized_evidence, 0.05)
    expect_gt(metrics_specific$normalized_evidence, 0.9)
})

test_that(".baseline_metrics() counts both directions of one pair as two edge rows", {
    edges <- .baseline_edges(c("A", "B", "A"), c("B", "A", "B"), c(2, 3, 1))
    metrics <- .baseline_metrics(edges, c(A = 6, B = 6))
    expect_equal(metrics$n_edges, 3L)
    expect_equal(metrics$total_evidence, 6)
    expect_equal(metrics$normalized_evidence, 1)
})

test_that(".baseline_metrics() with neighborhood evidence below the entity's edge evidence raises it to that evidence, so each term is at most 1", {
    edges <- .baseline_edges("A", "B", 10)
    metrics <- .baseline_metrics(edges, c(B = 3))
    expect_equal(metrics$normalized_evidence, 1)
})

test_that(".drop_reverse_duplicate_edges() with undirected and directed edges drops only the reverse copy of each undirected statement", {
    edges <- data.frame(
        source = c("A", "B", "A", "B", "A", "B"),
        target = c("B", "A", "B", "A", "B", "A"),
        interaction = c("Complex", "Complex", "Complex", "Complex",
                        "Phosphorylation", "Phosphorylation"),
        directed = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
        statement_id = c("1", "1", "2", "3", "4", "4"),
        evidence_count = c(145L, 145L, 2L, 3L, 5L, 5L),
        stringsAsFactors = FALSE)
    kept <- .drop_reverse_duplicate_edges(edges)
    expect_equal(kept$statement_id, c("1", "2", "3", "4", "4"))
    expect_equal(.baseline_metrics(kept, c(A = 160, B = 160))$total_evidence,
                 160)
    plain <- .baseline_edges(c("A", "B"), c("B", "A"), c(1, 1))
    expect_identical(.drop_reverse_duplicate_edges(plain), plain)
})

test_that("random_subnetwork_baseline() counts a Complex returned in both directions once in the observed network, the simulated networks, and the neighborhood evidence", {
    entities <- .baseline_entities()
    complex_edges <- function(source, target) {
        data.frame(source = c(source, target), target = c(target, source),
                   interaction = "Complex", directed = FALSE,
                   statement_id = "9", evidence_count = 10L,
                   stringsAsFactors = FALSE)
    }
    local_mocked_bindings(
        get_network = function(backend, entities, query, ...) {
            list(edges = complex_edges("GENE4", "GENE5"))
        }
    )
    filters <- .baseline_filters(.baseline_network(
        .baseline_edges("GENE1", "GENE2", 1)))
    expect_equal(nrow(.fetch_simulated_edges(indra_backend(), entities, 4:6,
                                          filters)), 1)
    expect_equal(.fetch_neighborhood_evidence(indra_backend(), entities, 4,
                                        filters), 10)
    network <- .baseline_network(complex_edges("GENE1", "GENE2"))
    baseline <- suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_simulations = 1))
    expect_equal(baseline$observed$n_edges, 1L)
    expect_equal(baseline$observed$total_evidence, 10)
})

test_that(".baseline_metrics() does not double-count a self-loop: its term is e_uu / s_u", {
    metrics <- .baseline_metrics(.baseline_edges("A", "A", 2), c(A = 8))
    expect_equal(metrics$normalized_evidence, 2 / 8)
})

test_that(".baseline_metrics() with no edges returns zeros, not NA or NaN", {
    metrics <- .baseline_metrics(.baseline_edges(character(0), character(0),
                                                 integer(0)),
                                 c(A = 5))
    expect_equal(unlist(metrics),
                 c(n_edges = 0, total_evidence = 0, normalized_evidence = 0))
})

test_that("random_subnetwork_baseline() with two PTM site rows of one protein fetches the protein's neighborhood evidence once", {
    entities <- .baseline_entities(n = 5)
    entities$entity_type[4:5] <- "ptm_site"
    entities$parent_id <- NA_character_
    entities$parent_id[4:5] <- "PROT4"
    evidence_rows <- integer(0)
    local_mocked_bindings(
        .fetch_neighborhood_evidence = function(backend, entities, row,
                                                filters) {
            evidence_rows <<- c(evidence_rows, row)
            1
        },
        .fetch_simulated_edges = function(backend, entities, rows, filters) {
            node_ids <- .get_node_ids(entities)[rows]
            .baseline_edges(node_ids[1], node_ids[2], 1)
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    set.seed(5)
    suppressMessages(random_subnetwork_baseline(indra_backend(), entities,
                                                network, n_simulations = 30))
    expect_length(evidence_rows, 4)
    expect_equal(sum(evidence_rows %in% 4:5), 1)
})

test_that(".summarize_baseline() with simulated and observed metrics returns the mean, sd, and empirical p as (1 + count) / (1 + n_simulations)", {
    simulations <- data.frame(n_edges = c(1, 2, 3),
                              total_evidence = c(2, 2, 2),
                              normalized_evidence = c(0.1, 0.2, 0.3))
    observed <- data.frame(n_edges = 5, total_evidence = 2,
                           normalized_evidence = 0.2)
    summary <- .summarize_baseline(simulations, observed)
    expect_equal(summary$metric, BASELINE_METRICS)
    expect_named(summary, c("metric", "observed", "mean", "sd",
                            "empirical_p"))
    expect_equal(summary$mean, c(2, 2, 0.2))
    expect_equal(summary$sd, c(1, 0, 0.1))
    expect_equal(summary$empirical_p, c(1 / 4, 4 / 4, 3 / 4))
})

test_that("random_subnetwork_baseline(n_simulations = 20) draws 20 sets from every grounded row, selected or not, and fetches each entity's neighborhood evidence once", {
    entities <- .baseline_entities()
    evidence_rows <- integer(0)
    drawn_rows <- list()
    local_mocked_bindings(
        .fetch_neighborhood_evidence = function(backend, entities, row, filters) {
            evidence_rows <<- c(evidence_rows, row)
            10
        },
        .fetch_simulated_edges = function(backend, entities, rows, filters) {
            drawn_rows[[length(drawn_rows) + 1]] <<- rows
            node_ids <- entities$id[rows]
            .baseline_edges(node_ids[1], node_ids[2], 5)
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 10))
    set.seed(1)
    baseline <- suppressMessages(
        random_subnetwork_baseline(indra_backend(), entities, network,
                                   n_simulations = 20))
    expect_equal(nrow(baseline$simulations), 20)
    expect_equal(baseline$simulations$simulation, seq_len(20))
    expect_true(all(lengths(drawn_rows) == 3))
    expect_true(all(vapply(drawn_rows, anyDuplicated, integer(1)) == 0))
    expect_true(any(unlist(drawn_rows) > 3))
    expect_equal(anyDuplicated(evidence_rows), 0)
    expect_setequal(evidence_rows, union(1:3, unlist(drawn_rows)))
    expect_equal(baseline$simulations$normalized_evidence, rep(0.5, 20))
    expect_equal(baseline$observed$entities, "GENE1;GENE2;GENE3")
    expect_equal(baseline$observed$normalized_evidence, 1)
    expect_equal(baseline$summary$observed, c(1, 10, 1))
})

test_that("random_subnetwork_baseline() returns identical simulations after the same set.seed()", {
    entities <- .baseline_entities()
    local_mocked_bindings(
        .fetch_neighborhood_evidence = function(backend, entities, row, filters) 1,
        .fetch_simulated_edges = function(backend, entities, rows, filters) {
            .baseline_edges(character(0), character(0), integer(0))
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    run <- function() {
        set.seed(42)
        suppressMessages(random_subnetwork_baseline(
            indra_backend(), entities, network, n_simulations = 5))$simulations
    }
    expect_identical(run(), run())
})

test_that("random_subnetwork_baseline() never draws rows without a grounding or an entity name", {
    entities <- .baseline_entities(n = 5)
    entities$entity_id[4] <- NA
    entities$entity_name[5] <- NA
    drawn <- integer(0)
    local_mocked_bindings(
        .fetch_neighborhood_evidence = function(backend, entities, row, filters) 1,
        .fetch_simulated_edges = function(backend, entities, rows, filters) {
            drawn <<- c(drawn, rows)
            .baseline_edges(character(0), character(0), integer(0))
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    suppressMessages(random_subnetwork_baseline(indra_backend(), entities,
                                                network, n_simulations = 10))
    expect_setequal(drawn, 1:3)
})

# Mocks get_network() and records each call's query, selected rows, and
# filters
.record_get_network_calls <- function(env = parent.frame()) {
    calls <- new.env()
    calls$list <- list()
    local_mocked_bindings(
        get_network = function(backend, entities, query, interaction_types,
                               min_evidence, min_confidence,
                               evidence_sources, ...) {
            calls$list[[length(calls$list) + 1]] <- list(
                query = query, selected = which(entities$included_in_query),
                interaction_types = interaction_types,
                min_evidence = min_evidence,
                min_confidence = min_confidence,
                evidence_sources = evidence_sources)
            list(edges = .baseline_edges(character(0), character(0),
                                         integer(0)))
        },
        .env = env
    )
    calls
}

test_that("random_subnetwork_baseline() sends the filters in the network's provenance with every subnetwork and neighborhood request", {
    calls <- .record_get_network_calls()
    network <- .baseline_network(
        .baseline_edges("GENE1", "GENE2", 1),
        parameters = list(interaction_types = c("Activation", "Inhibition"),
                          min_evidence = 3, min_confidence = 0.5,
                          evidence_sources = "reach",
                          include_entities = NULL))
    set.seed(3)
    suppressMessages(random_subnetwork_baseline(
        indra_backend(), .baseline_entities(), network, n_simulations = 2))
    expect_gt(length(calls$list), 2)
    for (call in calls$list) {
        expect_equal(call$interaction_types, c("Activation", "Inhibition"))
        expect_equal(call$min_evidence, 3)
        expect_equal(call$min_confidence, 0.5)
        expect_equal(call$evidence_sources, "reach")
    }
})

test_that("random_subnetwork_baseline() gets each entity's neighborhood evidence from neighborhood_query(measured_only = TRUE) with that entity as the only starting point", {
    calls <- .record_get_network_calls()
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    set.seed(3)
    suppressMessages(random_subnetwork_baseline(
        indra_backend(), .baseline_entities(), network, n_simulations = 2))
    is_neighborhood <- vapply(calls$list, function(call) {
        is(call$query, "NeighborhoodQuery")
    }, logical(1))
    expect_true(any(is_neighborhood))
    for (call in calls$list[is_neighborhood]) {
        expect_length(call$selected, 1)
        expect_true(call$query@measured_only)
    }
    subnetwork_calls <- calls$list[!is_neighborhood]
    expect_length(subnetwork_calls, 2)
    for (call in subnetwork_calls) {
        expect_s4_class(call$query, "SubnetworkQuery")
        expect_length(call$selected, 3)
    }
})

test_that("random_subnetwork_baseline() raises neighborhood evidence that measured_only = TRUE leaves below the subnetwork edge's evidence, for a Complex with a member outside the input", {
    entities <- .baseline_entities()
    complex <- .complex_statement("9", list(.hgnc_agent("GENE1", "1"),
                                            .hgnc_agent("GENE2", "2"),
                                            .hgnc_agent("OUTSIDE", "999")))
    .mock_get_statements(list(
        GENE1 = list(statements = list(complex),
                     source_counts = list("9" = list(biogrid = 10L))),
        GENE2 = list(statements = list(complex),
                     source_counts = list("9" = list(biogrid = 10L)))))
    local_mocked_bindings(
        .fetch_simulated_edges = function(backend, entities, rows, filters) {
            .baseline_edges(character(0), character(0), integer(0))
        }
    )
    filters <- .baseline_filters(.baseline_network(
        .baseline_edges("GENE1", "GENE2", 1)))
    expect_equal(.fetch_neighborhood_evidence(indra_backend(), entities, 1,
                                              filters), 0)
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 10))
    baseline <- suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_simulations = 1))
    expect_equal(baseline$observed$normalized_evidence, 1)
})

test_that(".fetch_neighborhood_evidence() for one entity row sums the evidence of the neighborhood edges that touch it", {
    entities <- .baseline_entities()
    local_mocked_bindings(
        get_network = function(backend, entities, query, ...) {
            list(edges = .baseline_edges(c("GENE2", "GENE5", "GENE6"),
                                         c("GENE7", "GENE2", "GENE8"),
                                         c(4, 3, 50)))
        }
    )
    filters <- .baseline_filters(.baseline_network(
        .baseline_edges("GENE1", "GENE2", 1)))
    expect_equal(.fetch_neighborhood_evidence(indra_backend(), entities, 2,
                                        filters),
                 7)
})

test_that("random_subnetwork_baseline() returns n_edges, total_evidence, and normalized_evidence of 0 for a simulated network with no edges, and neighborhood evidence of 0 for an entity with none", {
    entities <- .baseline_entities()
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(...) list(),
        .call_indra_cogex_get_statements = function(...) {
            list(statements = list(), source_counts = list())
        },
        .pause_between_requests = function() NULL
    )
    filters <- .baseline_filters(.baseline_network(
        .baseline_edges("GENE1", "GENE2", 1)))
    expect_equal(nrow(.fetch_simulated_edges(indra_backend(), entities, 4:6,
                                          filters)), 0)
    expect_equal(.fetch_neighborhood_evidence(indra_backend(), entities, 4,
                                        filters), 0)
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    baseline <- suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_simulations = 3))
    expect_equal(baseline$simulations$normalized_evidence, c(0, 0, 0))
    expect_equal(baseline$observed$normalized_evidence, 1)
})

test_that("random_subnetwork_baseline() errors when get_network() fails for a reason other than no edges", {
    entities <- .baseline_entities()
    local_mocked_bindings(
        get_network = function(...) stop("HTTP 504 from CoGEx")
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    expect_error(suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_simulations = 1)),
        "HTTP 504")
})

test_that("random_subnetwork_baseline() errors when fewer than 2 or more than 15 rows are selected", {
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    expect_error(random_subnetwork_baseline(
        indra_backend(), .baseline_entities(n_selected = 1), network),
        "from 2 to 15 selected entities, and 1 rows")
    expect_error(random_subnetwork_baseline(
        indra_backend(), .baseline_entities(n = 20, n_selected = 16),
        network),
        "from 2 to 15 selected entities, and 16 rows")
})

test_that("random_subnetwork_baseline() errors when network is not one subnetwork with provenance, or its subnetwork used include_entities", {
    entities <- .baseline_entities()
    edges <- .baseline_edges("GENE1", "GENE2", 1)
    expect_error(random_subnetwork_baseline(
        indra_backend(), entities, list(nodes = data.frame(), edges = edges)),
        "must be one subnetwork")
    expect_error(random_subnetwork_baseline(
        indra_backend(), entities,
        .baseline_network(edges, query_type = "neighborhood")),
        "must be one subnetwork")
    expect_error(random_subnetwork_baseline(
        indra_backend(), entities,
        .baseline_network(edges, parameters = list(
            min_evidence = 1, include_entities = "HGNC:882"))),
        "include_entities")
})

test_that("random_subnetwork_baseline() errors when n_simulations is not a whole number of at least 1", {
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    for (bad in list(0, 2.5, NA_real_, "10", c(1, 2))) {
        expect_error(random_subnetwork_baseline(
            indra_backend(), .baseline_entities(), network,
            n_simulations = bad),
            "n_simulations must be a whole number")
    }
})

test_that("random_subnetwork_baseline() errors when fewer rows have a grounding than are selected", {
    entities <- .baseline_entities(n = 4)
    entities$entity_id[2:4] <- NA
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    expect_error(random_subnetwork_baseline(indra_backend(), entities,
                                            network),
                 "Only 1 rows of entities have a grounding")
})
