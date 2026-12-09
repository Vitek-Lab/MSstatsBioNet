# random_subnetwork_baseline(): metrics, sampling, and validation. The
# network requests are mocked: get_network() for the wiring tests, and
# the per-set / per-entity fetch helpers for the sampling tests.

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

# Eight proteins, GENE1-GENE3 selected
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

# --- metrics ---

test_that("normalized evidence is e_uv / sqrt(s_u * s_v), summed over edges", {
    edges <- .baseline_edges(c("A", "A", "B"), c("B", "C", "C"), c(4, 1, 1))
    metrics <- .baseline_metrics(edges, c(A = 5, B = 5, C = 2))
    expect_equal(metrics$n_edges, 3L)
    expect_equal(metrics$total_evidence, 6)
    expect_equal(metrics$normalized_evidence, 4 / 5 + 2 * 1 / sqrt(10))
})

test_that("an edge of a well-studied entity scores low despite high evidence", {
    edges <- .baseline_edges(c("TP53", "X"), c("Y", "Z"), c(200, 15))
    metrics_hub <- .baseline_metrics(edges[1, ],
                                     c(TP53 = 100000, Y = 400))
    metrics_specific <- .baseline_metrics(edges[2, ], c(X = 16, Z = 15))
    expect_lt(metrics_hub$normalized_evidence, 0.05)
    expect_gt(metrics_specific$normalized_evidence, 0.9)
})

test_that("each edge row counts, including both directions of one pair", {
    edges <- .baseline_edges(c("A", "B", "A"), c("B", "A", "B"), c(2, 3, 1))
    metrics <- .baseline_metrics(edges, c(A = 6, B = 6))
    expect_equal(metrics$n_edges, 3L)
    expect_equal(metrics$total_evidence, 6)
    expect_equal(metrics$normalized_evidence, 1)
})

test_that("strength is raised to the subnetwork evidence, so terms are at most 1", {
    edges <- .baseline_edges("A", "B", 10)
    # B's neighborhood counted less evidence than the subnetwork edge, and
    # A has no strength at all
    metrics <- .baseline_metrics(edges, c(B = 3))
    expect_equal(metrics$normalized_evidence, 1)
})

test_that("the reverse copy of an undirected statement is dropped", {
    edges <- data.frame(
        source = c("A", "B", "A", "B", "A", "B"),
        target = c("B", "A", "B", "A", "B", "A"),
        interaction = c("Complex", "Complex", "Complex", "Complex",
                        "Phosphorylation", "Phosphorylation"),
        directed = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE),
        # 1: one Complex seen both ways; 2 and 3: two Complex statements;
        # 4: a directed statement both ways (kept)
        statement_id = c("1", "1", "2", "3", "4", "4"),
        evidence_count = c(145L, 145L, 2L, 3L, 5L, 5L),
        stringsAsFactors = FALSE)
    kept <- .drop_reverse_duplicate_edges(edges)
    expect_equal(kept$statement_id, c("1", "2", "3", "4", "4"))
    expect_equal(.baseline_metrics(kept, c(A = 160, B = 160))$total_evidence,
                 160)
    # Tables without directed / statement_id are unchanged
    plain <- .baseline_edges(c("A", "B"), c("B", "A"), c(1, 1))
    expect_identical(.drop_reverse_duplicate_edges(plain), plain)
})

test_that("observed, sampled, and strength edges all drop reverse copies", {
    entities <- .baseline_entities()
    binding <- function(source, target) {
        data.frame(source = c(source, target), target = c(target, source),
                   directed = FALSE, statement_id = "9",
                   evidence_count = 10L, stringsAsFactors = FALSE)
    }
    local_mocked_bindings(
        get_network = function(backend, entities, query, ...) {
            list(edges = binding("GENE4", "GENE5"))
        }
    )
    filters <- .baseline_filters(.baseline_network(
        .baseline_edges("GENE1", "GENE2", 1)))
    expect_equal(nrow(.fetch_sample_edges(indra_backend(), entities, 4:6,
                                          filters)), 1)
    expect_equal(.fetch_entity_strength(indra_backend(), entities, 4,
                                        filters), 10)
    network <- .baseline_network(binding("GENE1", "GENE2"))
    baseline <- suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_samples = 1))
    expect_equal(baseline$observed$n_edges, 1L)
    expect_equal(baseline$observed$total_evidence, 10)
})

test_that("a self-loop uses its entity's strength once", {
    metrics <- .baseline_metrics(.baseline_edges("A", "A", 2), c(A = 8))
    expect_equal(metrics$normalized_evidence, 2 / 8)
})

test_that("a set with no edges gives zeros, not NA or NaN", {
    metrics <- .baseline_metrics(.baseline_edges(character(0), character(0),
                                                 integer(0)),
                                 c(A = 5))
    expect_equal(unlist(metrics),
                 c(n_edges = 0, total_evidence = 0, normalized_evidence = 0))
})

test_that("PTM rows on one node share the node's highest strength", {
    expect_equal(.strength_by_node(c(3, 7, 2), c("P1", "P1", "P2")),
                 c(P1 = 7, P2 = 2))
})

test_that("the summary gives mean, sd, z-score, and empirical p", {
    samples <- data.frame(n_edges = c(1, 2, 3), total_evidence = c(2, 2, 2),
                          normalized_evidence = c(0.1, 0.2, 0.3))
    observed <- data.frame(n_edges = 5, total_evidence = 2,
                           normalized_evidence = 0.2)
    summary <- .summarize_baseline(samples, observed)
    expect_equal(summary$metric, BASELINE_METRICS)
    expect_equal(summary$mean, c(2, 2, 0.2))
    expect_equal(summary$z_score[1], 3)
    # No spread: no z-score
    expect_true(is.na(summary$z_score[2]))
    # (1 + number of random values >= observed) / (1 + n_samples)
    expect_equal(summary$empirical_p, c(1 / 4, 4 / 4, 3 / 4))
})

# --- sampling ---

test_that("sets are drawn from every grounded row, one strength request per entity", {
    entities <- .baseline_entities()
    strength_rows <- integer(0)
    sample_rows <- list()
    local_mocked_bindings(
        .fetch_entity_strength = function(backend, entities, row, filters) {
            strength_rows <<- c(strength_rows, row)
            10
        },
        .fetch_sample_edges = function(backend, entities, rows, filters) {
            sample_rows[[length(sample_rows) + 1]] <<- rows
            node_ids <- entities$id[rows]
            .baseline_edges(node_ids[1], node_ids[2], 5)
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 10))
    set.seed(1)
    baseline <- suppressMessages(
        random_subnetwork_baseline(indra_backend(), entities, network,
                                   n_samples = 20))
    expect_equal(nrow(baseline$samples), 20)
    expect_equal(baseline$samples$sample, seq_len(20))
    expect_true(all(lengths(sample_rows) == 3))
    expect_true(all(vapply(sample_rows, anyDuplicated, integer(1)) == 0))
    # Unselected rows are drawn too
    expect_true(any(unlist(sample_rows) > 3))
    # Each entity's neighborhood is fetched once
    expect_equal(anyDuplicated(strength_rows), 0)
    expect_setequal(strength_rows, union(1:3, unlist(sample_rows)))
    expect_equal(baseline$samples$normalized_evidence, rep(0.5, 20))
    expect_equal(baseline$observed$entities, "GENE1;GENE2;GENE3")
    expect_equal(baseline$observed$normalized_evidence, 1)
    expect_equal(baseline$summary$observed, c(1, 10, 1))
})

test_that("the same seed draws the same sets", {
    entities <- .baseline_entities()
    local_mocked_bindings(
        .fetch_entity_strength = function(backend, entities, row, filters) 1,
        .fetch_sample_edges = function(backend, entities, rows, filters) {
            .baseline_edges(character(0), character(0), integer(0))
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    run <- function() {
        set.seed(42)
        suppressMessages(random_subnetwork_baseline(
            indra_backend(), entities, network, n_samples = 5))$samples
    }
    expect_identical(run(), run())
})

test_that("ungrounded rows are never drawn", {
    entities <- .baseline_entities(n = 5)
    entities$entity_id[4] <- NA
    entities$entity_name[5] <- NA
    drawn <- integer(0)
    local_mocked_bindings(
        .fetch_entity_strength = function(backend, entities, row, filters) 1,
        .fetch_sample_edges = function(backend, entities, rows, filters) {
            drawn <<- c(drawn, rows)
            .baseline_edges(character(0), character(0), integer(0))
        }
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    suppressMessages(random_subnetwork_baseline(indra_backend(), entities,
                                                network, n_samples = 10))
    expect_setequal(drawn, 1:3)
})

test_that("the queries use the observed network's filters", {
    entities <- .baseline_entities()
    calls <- list()
    local_mocked_bindings(
        get_network = function(backend, entities, query, interaction_types,
                               min_evidence, min_confidence,
                               evidence_sources, ...) {
            calls[[length(calls) + 1]] <<- list(
                query = query, selected = which(entities$included_in_query),
                interaction_types = interaction_types,
                min_evidence = min_evidence,
                min_confidence = min_confidence,
                evidence_sources = evidence_sources)
            list(edges = .baseline_edges(character(0), character(0),
                                         integer(0)))
        }
    )
    network <- .baseline_network(
        .baseline_edges("GENE1", "GENE2", 1),
        parameters = list(interaction_types = c("Activation", "Inhibition"),
                          min_evidence = 3, min_confidence = 0.5,
                          evidence_sources = "reach",
                          include_entities = NULL))
    set.seed(3)
    suppressMessages(random_subnetwork_baseline(indra_backend(), entities,
                                                network, n_samples = 2))
    for (call in calls) {
        expect_equal(call$interaction_types, c("Activation", "Inhibition"))
        expect_equal(call$min_evidence, 3)
        expect_equal(call$min_confidence, 0.5)
        expect_equal(call$evidence_sources, "reach")
    }
    is_neighborhood <- vapply(calls, function(call) {
        is(call$query, "NeighborhoodQuery")
    }, logical(1))
    # A neighborhood request selects one row, with measured_only = TRUE
    for (call in calls[is_neighborhood]) {
        expect_length(call$selected, 1)
        expect_true(call$query@measured_only)
    }
    subnetwork_calls <- calls[!is_neighborhood]
    expect_length(subnetwork_calls, 2)
    for (call in subnetwork_calls) {
        expect_s4_class(call$query, "SubnetworkQuery")
        expect_length(call$selected, 3)
    }
})

test_that("strength is the evidence of the entity's neighborhood edges", {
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
    # GENE6-GENE8 (a Complex pair without GENE2) doesn't count
    expect_equal(.fetch_entity_strength(indra_backend(), entities, 2,
                                        filters),
                 7)
})

test_that("a set or entity with no edges scores 0 through the real get_network()", {
    # Regression: get_network() stops when no edges remain, which is the
    # usual case for a random set drawn from thousands of proteins
    entities <- .baseline_entities()
    local_mocked_bindings(
        .callIndraCogexApi = function(...) list(),
        .call_indra_get_statements = function(...) {
            list(statements = list(), source_counts = list())
        },
        .pause_between_requests = function() NULL
    )
    filters <- .baseline_filters(.baseline_network(
        .baseline_edges("GENE1", "GENE2", 1)))
    expect_equal(nrow(.fetch_sample_edges(indra_backend(), entities, 4:6,
                                          filters)), 0)
    expect_equal(.fetch_entity_strength(indra_backend(), entities, 4,
                                        filters), 0)
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    baseline <- suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_samples = 3))
    expect_equal(baseline$samples$normalized_evidence, c(0, 0, 0))
    # The observed edge has no neighborhood strength: raised to its own
    expect_equal(baseline$observed$normalized_evidence, 1)
})

test_that("errors other than no edges still stop the baseline", {
    entities <- .baseline_entities()
    local_mocked_bindings(
        get_network = function(...) stop("HTTP 504 from CoGEx")
    )
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    expect_error(suppressMessages(random_subnetwork_baseline(
        indra_backend(), entities, network, n_samples = 1)),
        "HTTP 504")
})

# --- validation ---

test_that("the selection must be 2 to 15 entities", {
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    expect_error(random_subnetwork_baseline(
        indra_backend(), .baseline_entities(n_selected = 1), network),
        "from 2 to 15 selected entities, and 1 rows")
    expect_error(random_subnetwork_baseline(
        indra_backend(), .baseline_entities(n = 20, n_selected = 16),
        network),
        "from 2 to 15 selected entities, and 16 rows")
})

test_that("network must be a subnetwork with provenance and no include_entities", {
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

test_that("n_samples must be a whole number of at least 1", {
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    for (bad in list(0, 2.5, NA_real_, "10", c(1, 2))) {
        expect_error(random_subnetwork_baseline(
            indra_backend(), .baseline_entities(), network,
            n_samples = bad),
            "n_samples must be a whole number")
    }
})

test_that("too few grounded rows to fill a set is an error", {
    entities <- .baseline_entities(n = 4)
    entities$entity_id[2:4] <- NA
    network <- .baseline_network(.baseline_edges("GENE1", "GENE2", 1))
    expect_error(random_subnetwork_baseline(indra_backend(), entities,
                                            network),
                 "Only 1 rows of entities have a grounding")
})
