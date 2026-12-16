test_that("getSubnetworkFromIndra works correctly", {
    input <- data.table::fread(
        system.file("extdata/groupComparisonModel.csv", package = "MSstatsBioNet")
    )
    local_mocked_bindings(.call_indra_cogex_subnetwork_relations = function(ns, ids, fio, cogex_url) {
        return(readRDS(system.file("extdata/indraResponse.rds", package = "MSstatsBioNet")))
    })
    suppressWarnings(subnetwork <- getSubnetworkFromIndra(input, statement_types = c("Activation", "Phosphorylation")))
    expect_equal(nrow(subnetwork$nodes), 3)
    expect_equal(nrow(subnetwork$edges), 2)
})

test_that("getSubnetworkFromIndra with different statement type works correctly", {
    input <- data.table::fread(
        system.file("extdata/groupComparisonModel.csv", package = "MSstatsBioNet")
    )
    local_mocked_bindings(.call_indra_cogex_subnetwork_relations = function(ns, ids, fio, cogex_url) {
        return(readRDS(system.file("extdata/indraResponse.rds", package = "MSstatsBioNet")))
    })
    suppressWarnings(
        subnetwork <- getSubnetworkFromIndra(input, statement_types = c("Complex"))
    )
    expect_equal(nrow(subnetwork$nodes), 8)
    expect_equal(nrow(subnetwork$edges), 16)
})

test_that("Exception is thrown for 400+ proteins in dataframe", {
    input_400 <- data.frame(
        Protein         = paste0("Protein", 1:400),
        log2FC          = rep(1.0, 400),
        adj.pvalue      = rep(0.05, 400),
        EntityNamespace = rep("HGNC", 400),
        EntityId        = paste0("HGNCID", 1:400),
        EntityName      = paste0("HGNCNAME", 1:400),
        issue           = NA
    )
    expect_error(
        getSubnetworkFromIndra(input_400),
        "Invalid Input Error: INDRA query must contain less than 400 proteins.  Consider lowering your p-value cutoff"
    )
})

test_that("Exception is thrown for missing columns in input", {
    input_missing_cols <- data.frame(
        Protein = paste0("Protein", 1:10),
        issue = NA,
        adj.pvalue = 0.05
    )
    expect_error(
        getSubnetworkFromIndra(input_missing_cols),
        "Invalid Input Error: input is missing required column\\(s\\): log2FC, EntityNamespace, EntityId, EntityName\\."
    )
})

# Build a subnetwork from the saved INDRA response, with the API call mocked
.run_mocked_subnetwork <- function(..., statement_types = c("Complex")) {
    input <- data.table::fread(
        system.file("extdata/groupComparisonModel.csv", package = "MSstatsBioNet")
    )
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(ns, ids, fio, cogex_url) {
            readRDS(system.file("extdata/indraResponse.rds", package = "MSstatsBioNet"))
        },
        .env = parent.frame()
    )
    getSubnetworkFromIndra(input, statement_types = statement_types, ...)
}

# ----- Deprecated arguments (Phase 0 of the API refactor) -----

test_that("paper_count_cutoff warns as deprecated and is ignored", {
    suppressWarnings(baseline <- .run_mocked_subnetwork())
    suppressWarnings(expect_warning(
        subnetwork <- .run_mocked_subnetwork(paper_count_cutoff = 1),
        "'paper_count_cutoff'.*deprecated"
    ))
    expect_equal(subnetwork, baseline)
    # Values >= 2 used to remove every edge and error; now they are ignored
    suppressWarnings(expect_warning(
        subnetwork <- .run_mocked_subnetwork(paper_count_cutoff = 2),
        "'paper_count_cutoff'.*deprecated"
    ))
    expect_equal(subnetwork, baseline)
})

test_that("correlation_cutoff warns as deprecated", {
    suppressWarnings(expect_warning(
        .run_mocked_subnetwork(correlation_cutoff = 0.5),
        "'correlation_cutoff'.*deprecated"
    ))
})

test_that("protein_level_data warns as deprecated and still adds correlations", {
    input <- data.table::fread(
        system.file("extdata/groupComparisonModel.csv", package = "MSstatsBioNet")
    )
    proteins <- unique(input$Protein)
    protein_level_data <- data.frame(
        Protein        = rep(proteins, each = 3),
        originalRUN    = rep(paste0("run", 1:3), times = length(proteins)),
        LogIntensities = sin(seq_len(3 * length(proteins)))
    )
    suppressWarnings(expect_warning(
        subnetwork <- .run_mocked_subnetwork(
            protein_level_data = protein_level_data, correlation_cutoff = 0
        ),
        "'protein_level_data'.*deprecated"
    ))
    expect_true("correlation" %in% colnames(subnetwork$edges))
})

test_that("default and explicit NULL arguments give no deprecation warning", {
    warns <- capture_warnings(.run_mocked_subnetwork())
    expect_false(any(grepl("deprecated", warns)))
    warns <- capture_warnings(.run_mocked_subnetwork(protein_level_data = NULL))
    expect_false(any(grepl("deprecated", warns)))
})

# ----- Edge and node contract (Phase 1 of the API refactor) -----

test_that("getSubnetworkFromIndra returns edges and nodes that meet the contract", {
    suppressWarnings(subnetwork <- .run_mocked_subnetwork())
    expect_silent(validate_network(subnetwork))
    expect_equal(
        colnames(subnetwork$edges),
        c("source", "target", "interaction", "directed", "site", "confidence",
          "evidence_count", "evidence_url", "statement_id", "backend_database",
          "query_type", "evidence_sources", "paperCount")
    )
    expect_equal(
        colnames(subnetwork$nodes),
        c("id", "entity_type", "entity_name", "namespace", "entity_id",
          "measured", "included_in_query", "node_role", "site",
          "has_measured_sites", "logFC", "adj.pvalue")
    )
})

test_that("getSubnetworkFromIndra maps INDRA fields onto the contract columns", {
    res <- readRDS(system.file("extdata/indraResponse.rds", package = "MSstatsBioNet"))
    suppressWarnings(subnetwork <- .run_mocked_subnetwork())
    edges <- subnetwork$edges

    expect_true(all(edges$interaction == "Complex"))
    expect_true(all(!edges$directed))
    expect_true(all(edges$backend_database == "INDRA"))
    expect_true(all(edges$query_type == "subnetwork"))
    expect_type(edges$evidence_count, "integer")
    expect_type(edges$statement_id, "character")

    # statement_id comes from stmt_json$matches_hash, which keeps full
    # precision, and confidence from data$belief
    by_hash <- lapply(res, function(stmt) {
        list(hash = jsonlite::fromJSON(stmt$data$stmt_json)$matches_hash,
             belief = stmt$data$belief)
    })
    hashes <- vapply(by_hash, function(x) x$hash, "")
    beliefs <- vapply(by_hash, function(x) x$belief, 1)
    expect_true(all(edges$statement_id %in% hashes))
    expect_equal(edges$confidence, unname(beliefs[match(edges$statement_id, hashes)]))

    expect_equal(
        edges$evidence_url,
        paste0("https://db.indra.bio/statements/from_hash/",
               edges$statement_id, "?format=html")
    )
})

test_that("getSubnetworkFromIndra marks only symmetric statement types undirected", {
    suppressWarnings(subnetwork <- .run_mocked_subnetwork(
        statement_types = c("Activation", "IncreaseAmount", "DecreaseAmount")
    ))
    expect_true(all(subnetwork$edges$directed))
})

test_that("getSubnetworkFromIndra returns character node IDs when fread reads them as integers", {
    suppressWarnings(subnetwork <- .run_mocked_subnetwork())
    expect_type(subnetwork$nodes$entity_id, "character")
})

test_that("getSubnetworkFromIndra subtracts incorrect curations when filter_by_curation = TRUE", {
    local_mocked_bindings(
        .get_incorrect_curation_count = function(statement_id, curation_url) 1
    )
    suppressWarnings({
        uncurated <- .run_mocked_subnetwork(statement_types = "Activation")
        curated <- suppressMessages(.run_mocked_subnetwork(
            statement_types = "Activation", filter_by_curation = TRUE))
    })
    kept <- uncurated$edges$evidence_count - 1L >= 1L
    expect_equal(curated$edges$statement_id, uncurated$edges$statement_id[kept])
    expect_equal(curated$edges$evidence_count,
                 uncurated$edges$evidence_count[kept] - 1L)
    expect_true(all(curated$nodes$id %in%
                    c(curated$edges$source, curated$edges$target)))
})

test_that("filter_by_curation() output of a real network meets the contract", {
    local_mocked_bindings(
        .get_incorrect_curation_count = function(statement_id, curation_url) 1
    )
    suppressWarnings(network <- .run_mocked_subnetwork(
        statement_types = "Activation"))
    result <- suppressMessages(filter_by_curation(network))
    expect_silent(validate_network(result))
    expect_lt(nrow(result$edges), nrow(network$edges))
    expect_true(all(result$nodes$id %in%
                    c(result$edges$source, result$edges$target)))
})

# ----- Golden output (pinned after Phase 1 of the API refactor) -----

# Later phases must reproduce this output exactly. Regenerate the fixture
# with _fixtures/make_golden_subnetwork.R only when a change is intended
test_that("getSubnetworkFromIndra reproduces the pinned golden output", {
    suppressWarnings(subnetwork <- .run_mocked_subnetwork(statement_types = NULL))
    golden <- readRDS(test_path("_fixtures", "golden_subnetwork.rds"))
    expect_identical(subnetwork, golden)
})

# ----- Node status (Phase 3c of the API refactor) -----

# A minimal INDRA statement, as .call_indra_cogex_subnetwork_relations() returns it. source and
# target are c(namespace, identifier, INDRA name).
.make_statement <- function(source, target, stmt_type = "Activation",
                            hash = "1", evidence_count = 1L) {
    list(
        data = list(belief = 0.9, evidence_count = evidence_count,
                    source_counts = '{"reach": 1}',
                    stmt_json = paste0('{"matches_hash": "', hash, '"}'),
                    stmt_type = stmt_type),
        source_ns = source[1], source_id = source[2], source_name = source[3],
        target_ns = target[1], target_id = target[2], target_name = target[3]
    )
}

# Annotated input: Protein, statistics, and groundings
.make_annotated_input <- function(Protein, EntityNamespace, EntityId,
                                  log2FC = rep(1, length(Protein)),
                                  adj.pvalue = rep(0.01, length(Protein)),
                                  ...) {
    data.frame(Protein = Protein, log2FC = log2FC, adj.pvalue = adj.pvalue,
               EntityNamespace = EntityNamespace, EntityId = EntityId,
               EntityName = paste0("name_", Protein), ...,
               stringsAsFactors = FALSE)
}

.run_with_statements <- function(input, statements, ...) {
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(ns, ids, fio, cogex_url) statements,
        .env = parent.frame()
    )
    suppressWarnings(getSubnetworkFromIndra(input, ...))
}

test_that("nodes in the input are measured, with their statistics", {
    suppressWarnings(subnetwork <- .run_mocked_subnetwork())
    nodes <- subnetwork$nodes
    input <- data.table::fread(
        system.file("extdata/groupComparisonModel.csv", package = "MSstatsBioNet")
    )
    expect_true(all(nodes$measured))
    expect_true(all(nodes$included_in_query))
    expect_true(all(nodes$node_role == "passed_cutoffs"))
    expect_true(all(nodes$entity_type == "protein"))
    expect_false(any(nodes$has_measured_sites))
    expect_equal(nodes$logFC, input$log2FC[match(nodes$id, input$Protein)])
    expect_equal(nodes$adj.pvalue,
                 input$adj.pvalue[match(nodes$id, input$Protein)])
})

test_that("force_include_other outside the input gives latent nodes with NA statistics", {
    input <- .make_annotated_input(c("A", "B"), "HGNC", c("1", "2"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"), hash = "1"),
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "99", "GENEZ"), hash = "2"),
        .make_statement(c("FPLX", "AKT", "AKT"), c("HGNC", "2", "GENEB"), hash = "3")
    )
    subnetwork <- .run_with_statements(input, statements,
                                       force_include_other = c("HGNC:99", "FPLX:AKT"))
    nodes <- subnetwork$nodes
    expect_setequal(nodes$id, c("A", "B", "GENEZ", "AKT"))
    latent <- nodes[nodes$id %in% c("GENEZ", "AKT"), ]
    expect_false(any(latent$measured))
    expect_true(all(is.na(latent$logFC)))
    expect_true(all(is.na(latent$adj.pvalue)))
    expect_true(all(latent$included_in_query))
    expect_true(all(latent$node_role == "user_added"))
    expect_equal(latent$entity_type[latent$id == "AKT"], "family")
    expect_equal(latent$entity_type[latent$id == "GENEZ"], "protein")
    expect_equal(latent$namespace[latent$id == "GENEZ"], "HGNC")
    expect_equal(latent$entity_id[latent$id == "GENEZ"], "99")
    expect_equal(latent$entity_name[latent$id == "GENEZ"], "GENEZ")
})

test_that("force_include_other in the input keeps the row's statistics, as user_added", {
    input <- .make_annotated_input(c("A", "B"), "HGNC", c("1", "2"),
                                   log2FC = c(2, 0.01),
                                   adj.pvalue = c(0.001, 0.9))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB")))
    subnetwork <- .run_with_statements(input, statements, pvalueCutoff = 0.05,
                                       force_include_other = "HGNC:2")
    nodes <- subnetwork$nodes
    node_b <- nodes[nodes$id == "B", ]
    expect_true(node_b$measured)
    expect_equal(node_b$logFC, 0.01)
    expect_equal(node_b$adj.pvalue, 0.9)
    expect_equal(node_b$node_role, "user_added")
    expect_equal(nodes$node_role[nodes$id == "A"], "passed_cutoffs")
})

test_that("infinite fold changes from include_infinite_fc are one_condition_missing", {
    input <- .make_annotated_input(c("A", "B", "C"), "HGNC", c("1", "2", "3"),
                                   log2FC = c(2, Inf, -Inf),
                                   adj.pvalue = c(0.001, NA, NA))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"), hash = "1"),
        .make_statement(c("HGNC", "3", "GENEC"), c("HGNC", "1", "GENEA"), hash = "2"))
    subnetwork <- .run_with_statements(input, statements, pvalueCutoff = 0.05,
                                       include_infinite_fc = TRUE)
    roles <- setNames(subnetwork$nodes$node_role, subnetwork$nodes$id)
    expect_equal(roles[["A"]], "passed_cutoffs")
    expect_equal(roles[["B"]], "one_condition_missing")
    expect_equal(roles[["C"]], "one_condition_missing")
    expect_silent(validate_network(subnetwork))
})

test_that("an infinite fold change selected only through force_include_other is user_added", {
    input <- .make_annotated_input(c("A", "B"), "HGNC", c("1", "2"),
                                   log2FC = c(2, Inf),
                                   adj.pvalue = c(0.001, NA))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB")))
    subnetwork <- .run_with_statements(input, statements, pvalueCutoff = 0.05,
                                       force_include_other = "HGNC:2")
    nodes <- subnetwork$nodes
    expect_equal(nodes$node_role[nodes$id == "B"], "user_added")
})

test_that("a node is matched to the rows in the query before other rows", {
    # A2 grounds like A but fails the cutoff, so it doesn't make A ambiguous
    input <- .make_annotated_input(c("A", "A2", "B"), "HGNC", c("1", "1", "2"),
                                   adj.pvalue = c(0.01, 0.9, 0.01))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB")))
    subnetwork <- .run_with_statements(input, statements, pvalueCutoff = 0.05)
    expect_equal(subnetwork$edges$source, "A")
    expect_setequal(subnetwork$nodes$id, c("A", "B"))
})

test_that("rows that share a grounding each get the edge, with their own statistics", {
    # A1 and A2 are two isoforms of one gene
    input <- .make_annotated_input(c("A1", "A2", "B"), "HGNC", c("1", "1", "2"),
                                   log2FC = c(2, -1.5, 1))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"),
                        hash = "7", evidence_count = 3L))
    expect_no_message(
        subnetwork <- .run_with_statements(input, statements),
        message = "several nodes")
    edges <- subnetwork$edges
    expect_equal(edges$source, c("A1", "A2"))
    expect_equal(edges$target, c("B", "B"))
    expect_equal(edges$statement_id, c("7", "7"))
    expect_equal(edges$evidence_count, c(3L, 3L))
    nodes <- subnetwork$nodes
    expect_setequal(nodes$id, c("A1", "A2", "B"))
    expect_true(all(nodes$measured))
    expect_true(all(nodes$node_role == "passed_cutoffs"))
    expect_equal(nodes$logFC[match(c("A1", "A2"), nodes$id)], c(2, -1.5))
    expect_silent(validate_network(subnetwork))
})

test_that("a protein group and a protein in it each get the edge", {
    input <- .make_annotated_input(c("A;C", "A", "B"),
                                   c("HGNC;HGNC", "HGNC", "HGNC"),
                                   c("1;3", "1", "2"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB")))
    subnetwork <- .run_with_statements(input, statements)
    expect_equal(subnetwork$edges$source, c("A;C", "A"))
    expect_equal(subnetwork$edges$target, c("B", "B"))
    expect_setequal(subnetwork$nodes$id, c("A;C", "A", "B"))
    expect_silent(validate_network(subnetwork))
})

test_that("a statement between two shared groundings connects every pair of their nodes", {
    input <- .make_annotated_input(c("A1", "A2", "B1", "B2"), "HGNC",
                                   c("1", "1", "2", "2"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB")))
    edges <- .run_with_statements(input, statements)$edges
    expect_equal(paste(edges$source, edges$target),
                 c("A1 B1", "A1 B2", "A2 B1", "A2 B2"))
})

test_that("a statement from a shared grounding to itself gives self-loops only", {
    # A TP53 homodimer doesn't say that two TP53 isoforms bind each other
    input <- .make_annotated_input(c("A1", "A2", "B"), "HGNC", c("1", "1", "2"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "1", "GENEA"),
                        stmt_type = "Complex", hash = "1"),
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"),
                        hash = "2"))
    subnetwork <- .run_with_statements(input, statements)
    edges <- subnetwork$edges
    self_edges <- edges[edges$statement_id == "1", ]
    expect_equal(self_edges$source, c("A1", "A2"))
    expect_equal(self_edges$target, c("A1", "A2"))
    expect_silent(validate_network(subnetwork))
})

test_that("rows that share a grounding each get an edge to a latent node", {
    input <- .make_annotated_input(c("A1", "A2"), "HGNC", c("1", "1"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "99", "GENEZ")))
    subnetwork <- .run_with_statements(input, statements,
                                       force_include_other = "HGNC:99")
    expect_equal(subnetwork$edges$source, c("A1", "A2"))
    expect_equal(subnetwork$edges$target, c("GENEZ", "GENEZ"))
    latent <- subnetwork$nodes[subnetwork$nodes$id == "GENEZ", ]
    expect_equal(nrow(latent), 1)
    expect_false(latent$measured)
})

test_that("evidence and curation follow every edge of a statement shared by several nodes", {
    input <- .make_annotated_input(c("A1", "A2", "B"), "HGNC", c("1", "1", "2"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"),
                        hash = "7", evidence_count = 1L),
        .make_statement(c("HGNC", "2", "GENEB"), c("HGNC", "1", "GENEA"),
                        hash = "8", evidence_count = 1L))
    subnetwork <- .run_with_statements(input, statements)
    requested_hashes <- NULL
    local_mocked_bindings(
        .query_indra_evidence = function(stmt_hashes, cogex_url, ...) {
            requested_hashes <<- stmt_hashes
            list("7" = list(list(text = "A binds B", pmid = "11")),
                 "8" = list(list(text = "B activates A", pmid = "12")))
        },
        .get_incorrect_curation_count = function(statement_id, curation_url) {
            c("7" = 1, "8" = 0)[[statement_id]]
        }
    )
    evidence <- suppressMessages(get_evidence(indra_backend(),
                                              subnetwork$edges))
    expect_setequal(requested_hashes, c("7", "8"))
    expect_equal(evidence$source[evidence$statement_id == "7"], c("A1", "A2"))
    filtered <- suppressMessages(filter_by_curation(subnetwork))
    expect_equal(unique(filtered$edges$statement_id), "8")
    expect_equal(nrow(filtered$edges), 2)
    expect_silent(validate_network(filtered))
})

test_that("statements between identifiers shared by two namespaces stay separate edges", {
    # HGNC:2 and CHEBI:2 are different entities with the same identifier
    input <- .make_annotated_input(c("A", "B", "glucose"),
                                   c("HGNC", "HGNC", "CHEBI"), c("1", "2", "2"))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"), hash = "1"),
        .make_statement(c("HGNC", "1", "GENEA"), c("CHEBI", "2", "glucose"), hash = "2")
    )
    subnetwork <- .run_with_statements(input, statements)
    expect_equal(nrow(subnetwork$edges), 2)
    expect_setequal(subnetwork$edges$target, c("B", "glucose"))
    expect_equal(subnetwork$nodes$entity_type[subnetwork$nodes$id == "glucose"],
                 "metabolite")
})

test_that("duplicate statements keep the first with the most evidence, in response order", {
    input <- .make_annotated_input(c("A", "B", "C"), "HGNC", c("1", "2", "3"))
    a <- c("HGNC", "1", "GENEA")
    b <- c("HGNC", "2", "GENEB")
    c <- c("HGNC", "3", "GENEC")
    statements <- list(
        .make_statement(a, b, hash = "1", evidence_count = 2L),
        .make_statement(b, c, hash = "2", evidence_count = 1L),
        .make_statement(a, b, hash = "3", evidence_count = 5L),
        .make_statement(a, b, hash = "4", evidence_count = 5L),
        .make_statement(b, c, hash = "5", evidence_count = 1L))
    subnetwork <- .run_with_statements(input, statements)
    expect_equal(subnetwork$edges$source, c("A", "B"))
    expect_equal(subnetwork$edges$target, c("B", "C"))
    expect_equal(subnetwork$edges$statement_id, c("3", "2"))
    expect_equal(subnetwork$edges$evidence_count, c(5L, 1L))
})

test_that("statements at different sites stay separate edges", {
    statement <- function(hash, site_json) {
        s <- .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"),
                             stmt_type = "Phosphorylation", hash = hash)
        s$data$stmt_json <- paste0('{"matches_hash": "', hash, '"',
                                   site_json, '}')
        s
    }
    statements <- list(
        statement("1", ', "residue": "S", "position": "15"'),
        statement("2", ', "residue": "S", "position": "20"'),
        statement("3", ', "residue": "S", "position": "15"'),
        statement("4", ', "residue": "S"'))
    edges <- .constructEdgesDataFrame(
        statements,
        .build_grounding_lookup(.build_entities_from_annotated_input(
            .make_annotated_input(c("A", "B"), "HGNC", c("1", "2")))))
    expect_equal(edges$statement_id, c("1", "2", "4"))
    expect_equal(edges$site, c("S15", "S20", NA))
    expect_equal(nrow(.constructEdgesDataFrame(list(), NULL)), 0)
})

# A -> B phosphorylations: two with no site, one with a residue only, one
# with a position only, and one with both
.partial_site_statements <- function() {
    statement <- function(hash, evidence_count, site_json = "") {
        s <- .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB"),
                             stmt_type = "Phosphorylation", hash = hash,
                             evidence_count = evidence_count)
        s$data$stmt_json <- paste0('{"matches_hash": "', hash, '"',
                                   site_json, '}')
        s
    }
    list(statement("1", 3L),
         statement("2", 1L),
         statement("3", 1L, ', "residue": "S"'),
         statement("4", 1L, ', "position": "33"'),
         statement("5", 1L, ', "residue": "S", "position": "33"'))
}

.partial_site_lookup <- function() {
    .build_grounding_lookup(.build_entities_from_annotated_input(
        .make_annotated_input(c("A", "B"), "HGNC", c("1", "2"))))
}

test_that("collapse = FALSE keeps one edge per statement", {
    edges <- .constructEdgesDataFrame(.partial_site_statements(),
                                      .partial_site_lookup(),
                                      query_type = "neighborhood",
                                      collapse = FALSE)
    expect_equal(edges$statement_id, as.character(1:5))
    expect_true(all(edges$source == "A" & edges$target == "B"))
    expect_equal(edges$evidence_count, c(3L, 1L, 1L, 1L, 1L))
    expect_equal(unique(edges$query_type), "neighborhood")
})

test_that("by default, statements with the same key merge and need a full site", {
    edges <- .constructEdgesDataFrame(.partial_site_statements(),
                                      .partial_site_lookup())
    # Statements 1-4 share the key (A, B, Phosphorylation, no site); the one
    # with the most evidence is kept
    expect_equal(edges$statement_id, c("1", "5"))
    expect_equal(edges$site, c(NA, "S33"))
    expect_equal(unique(edges$query_type), "subnetwork")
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

test_that("source and target groundings come as two rows per statement, in order", {
    statements <- list(
        .make_statement(c("HGNC", "1100", "BRCA1"), c("HGNC", "11998", "TP53")),
        .make_statement(c("HGNC", "11998", "TP53"),
                        c("CHEBI", "CHEBI:15422", "ATP")))
    groundings <- .list_source_and_target_groundings(statements)
    expect_equal(groundings, data.frame(
        namespace = c("HGNC", "HGNC", "HGNC", "CHEBI"),
        entity_id = c("1100", "11998", "11998", "CHEBI:15422"),
        entity_name = c("BRCA1", "TP53", "TP53", "ATP"),
        stringsAsFactors = FALSE))
    expect_equal(nrow(.list_source_and_target_groundings(list())), 0)
})

test_that("PTM site rows become rows of the protein's node, with has_measured_sites", {
    input <- .make_annotated_input(c("P1_S10", "P1_S20", "P2"), "HGNC",
                                   c("1", "1", "2"), log2FC = c(1, 2, 3),
                                   GlobalProtein = c("P1", "P1", "P2"))
    statements <- list(
        .make_statement(c("HGNC", "2", "GENEB"), c("HGNC", "1", "GENEA")))
    subnetwork <- .run_with_statements(input, statements)
    nodes <- subnetwork$nodes
    p1_rows <- nodes[nodes$id == "P1", ]
    expect_equal(p1_rows$site, c("S10", "S20"))
    expect_equal(p1_rows$logFC, c(1, 2))
    expect_true(all(p1_rows$entity_type == "ptm_site"))
    expect_true(all(p1_rows$has_measured_sites))
    expect_true(all(p1_rows$measured))
    expect_false(nodes$has_measured_sites[nodes$id == "P2"])
    expect_equal(subnetwork$edges$target, "P1")
})

test_that("rows in the query with no grounding are dropped with a message", {
    input <- .make_annotated_input(c("A", "B", "C"), c("HGNC", "HGNC", NA),
                                   c("1", "2", NA))
    statements <- list(
        .make_statement(c("HGNC", "1", "GENEA"), c("HGNC", "2", "GENEB")))
    expect_message(.run_with_statements(input, statements),
                   "Dropping 1 row\\(s\\) with no entity grounding")
})

test_that("getSubnetworkFromIndra stops on input with several comparisons", {
    input <- .make_annotated_input(c("A", "B"), "HGNC", c("1", "2"),
                                   Label = c("T vs C", "U vs C"))
    expect_error(getSubnetworkFromIndra(input),
                 "input has 2 comparisons in its Label column: T vs C, U vs C")
})

test_that("getSubnetworkFromIndra checks force_include_other's type", {
    input <- .make_annotated_input(c("A", "B"), "HGNC", c("1", "2"))
    expect_error(getSubnetworkFromIndra(input, force_include_other = 1),
                 "force_include_other must be a character vector")
})
