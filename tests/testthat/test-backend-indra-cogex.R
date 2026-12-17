# ----- CoGEx get_statements -----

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
    response <- .call_indra_cogex_get_statements("CHEK1", "https://cogex.example.org")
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
    response <- .call_indra_cogex_get_statements("RPA1", INDRA_API_URL)
    expect_equal(response$statements[[1]]$type, "Complex")
    expect_equal(response$source_counts, list("1" = list(biogrid = 2L)))
})

test_that("a failed CoGEx request stops with its status", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 500L
    )
    expect_error(.call_indra_cogex_get_statements("CHEK1", INDRA_API_URL),
                 "HTTP status 500")
})

test_that("a failed subnetwork request stops with its status", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 503L
    )
    expect_error(.call_indra_cogex_subnetwork_relations("HGNC", "1925", NULL),
                 "indra_subnetwork_relations failed with HTTP status 503")
})

test_that("the subnetwork request sends each grounding as a pair", {
    sent_body <- NULL
    local_mocked_bindings(
        POST = function(url, body, ...) {
            sent_body <<- body
            structure(list(), class = "response")
        },
        status_code = function(x) 200L,
        content = function(x, ...) "[]"
    )
    .call_indra_cogex_subnetwork_relations(c("HGNC", "CHEBI"), c("10289", "CHEBI:4911"), NULL)
    expect_equal(as.character(sent_body),
                 '{"nodes":[["HGNC","10289"],["CHEBI","CHEBI:4911"]]}')
})

test_that("statement hashes keep full precision when parsed", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 200L,
        content = function(x, ...) {
            '[{"type": "Complex", "matches_hash": -33440540264321973}]'
        }
    )
    response <- .post_indra_json("https://cogex.example.org/api/x", list())
    expect_identical(response[[1]]$matches_hash, "-33440540264321973")
})

# ----- CoGEx literature endpoints -----

test_that(".call_indra_cogex_pmids_for_stmt_hashes() and .call_indra_cogex_stmts_for_pmids() send a JSON array, even for one value", {
    sent_body <- NULL
    sent_url <- NULL
    local_mocked_bindings(
        POST = function(url, body, ...) {
            sent_url <<- url
            sent_body <<- body
            structure(list(), class = "response")
        },
        status_code = function(x) 200L,
        content = function(x, ...) "{}"
    )
    .call_indra_cogex_pmids_for_stmt_hashes("-123", "https://cogex.example.org")
    expect_equal(sent_url,
                 "https://cogex.example.org/api/get_pmids_for_stmt_hashes")
    expect_equal(as.character(sent_body), '{"stmt_hashes":["-123"]}')
    .call_indra_cogex_stmts_for_pmids("9461578", "https://cogex.example.org")
    expect_equal(sent_url, "https://cogex.example.org/api/get_stmts_for_pmids")
    expect_equal(as.character(sent_body), '{"pmids":["9461578"]}')
    .call_indra_cogex_stmts_meta_for_stmt_hashes(c("-1", "2"),
                                                 "https://cogex.example.org")
    expect_equal(sent_url,
                 "https://cogex.example.org/api/get_stmts_meta_for_stmt_hashes")
    expect_equal(as.character(sent_body), '{"stmt_hashes":["-1","2"]}')
})

test_that(".call_indra_cogex_stmts_meta_for_stmt_hashes() keeps the full precision of stmt_hash", {
    local_mocked_bindings(
        POST = function(url, body, ...) structure(list(), class = "response"),
        status_code = function(x) 200L,
        content = function(x, ...) {
            '[{"data": {"stmt_hash": -33440540264321973, "evidence_count": 4}}]'
        }
    )
    response <- .call_indra_cogex_stmts_meta_for_stmt_hashes(
        "-33440540264321973", INDRA_API_URL)
    expect_identical(response[[1]]$data$stmt_hash, "-33440540264321973")
})

test_that(".split_into_batches() splits values into batches of at most the given size", {
    expect_equal(.split_into_batches(character(0), 100), list())
    expect_equal(.split_into_batches(c("a", "b"), 100), list(c("a", "b")))
    expect_equal(.split_into_batches(as.character(1:5), 2),
                 list(c("1", "2"), c("3", "4"), "5"))
})
