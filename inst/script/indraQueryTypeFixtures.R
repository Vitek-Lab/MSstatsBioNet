# Records the live INDRA CoGEx responses behind neighborhood_query() and
# literature_expanded_subnetwork_query() for the two test cases of their
# tests, and saves them, trimmed, to
# tests/testthat/_fixtures/indra/query_types_<case>.json.gz. The unit tests
# replay them through mocks, without network access.
#
# Test cases:
#   rpa: CHEK1, RPA1, RPA2 selected; RPA3 measured but not selected.
#   utp: HEATR1, UTP4, WDR43, UTP15, WDR75, NOL11 selected; WDR36, UTP6,
#        UTP18, PWP2, WDR3, TBL3 measured but not selected (UTP-B / SSU
#        processome).
#
# Live responses are large (CHEK1 has about 5,700 statements, and a
# high-throughput paper tens of thousands), so each response is trimmed to
# the statements whose agents all have the name of a test entity, plus a
# few others (statements with an agent outside the input, which the
# restrict_to_entities filter must drop, and statements whose agent has a
# test entity's name but not its HGNC ID), and each statement keeps one
# evidence without annotations. Source counts and metadata are kept for the
# kept statements only.
#
# Run from the package root (takes several minutes: one request per paper):
#   Rscript inst/script/indraQueryTypeFixtures.R

devtools::load_all(quiet = TRUE)

FIXTURE_DIR <- "tests/testthat/_fixtures/indra"
OTHER_STATEMENTS_PER_RESPONSE <- 5

test_cases <- list(
    rpa = list(selected = c("CHEK1", "RPA1", "RPA2"),
               not_selected = "RPA3"),
    utp = list(selected = c("HEATR1", "UTP4", "WDR43", "UTP15", "WDR75",
                            "NOL11"),
               not_selected = c("WDR36", "UTP6", "UTP18", "PWP2", "WDR3",
                                "TBL3"))
)

# Entity table of a test case, grounded live with Gilda
build_case_entities <- function(case) {
    proteins <- c(case$selected, case$not_selected)
    selected <- proteins %in% case$selected
    input <- data.frame(Protein = proteins,
                        log2FC = ifelse(selected, 2, 0.2),
                        adj.pvalue = ifelse(selected, 0.001, 0.6))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities <- convert_ids(indra_backend(), entities)
    select_entities(entities, pvalue_cutoff = 0.05)
}

agent_names <- function(statement) {
    vapply(.statement_agents(statement), function(agent) {
        if (is.null(agent$name)) NA_character_ else agent$name
    }, character(1))
}

has_hgnc_id <- function(agent, hgnc_ids) {
    !is.null(agent$db_refs$HGNC) && agent$db_refs$HGNC %in% hgnc_ids
}

# Keep the statements among test entities, plus a few that the filters
# must drop
trim_statements <- function(statements, entities) {
    if (length(statements) == 0) {
        return(statements)
    }
    # Split the ";"-joined groundings of multi-grounded rows
    groundings <- build_grounding_table(entities)
    names_in_case <- groundings$entity_name
    hgnc_ids <- groundings$entity_id[groundings$namespace == "HGNC"]
    among_entities <- vapply(statements, function(statement) {
        agents <- .statement_agents(statement)
        length(agents) > 0 && all(vapply(agents, has_hgnc_id, logical(1),
                                         hgnc_ids = hgnc_ids))
    }, logical(1))
    name_only <- vapply(statements, function(statement) {
        any(vapply(.statement_agents(statement), function(agent) {
            isTRUE(agent$name %in% names_in_case) &&
                !has_hgnc_id(agent, hgnc_ids)
        }, logical(1)))
    }, logical(1))
    outside <- !among_entities & !name_only
    keep <- among_entities |
        seq_along(statements) %in% utils::head(which(name_only),
                                               OTHER_STATEMENTS_PER_RESPONSE) |
        seq_along(statements) %in% utils::head(which(outside),
                                               OTHER_STATEMENTS_PER_RESPONSE)
    lapply(statements[keep], function(statement) {
        evidence <- utils::head(statement$evidence, 1)
        statement$evidence <- lapply(evidence, function(e) {
            e[intersect(names(e), c("source_api", "pmid", "text"))]
        })
        statement
    })
}

record_case <- function(case_name) {
    case <- test_cases[[case_name]]
    entities <- build_case_entities(case)
    cogex_url <- INDRA_API_URL
    selected <- build_grounding_table(entities[entities$included_in_query, ])

    # Neighborhood: one get_statements response per selected protein
    get_statements <- list()
    for (i in seq_len(nrow(selected))) {
        response <- .call_indra_get_statements(selected$entity_name[i],
                                               cogex_url)
        kept <- trim_statements(response$statements, entities)
        get_statements[[selected$entity_name[i]]] <- list(
            statements = kept,
            source_counts = response$source_counts[.statement_hashes(kept)],
            n_live_statements = length(response$statements))
        Sys.sleep(INDRA_REQUEST_PAUSE)
    }

    # Literature expansion: subnetwork, its PMIDs, their statements, and
    # the metadata of the added statements
    subnetwork <- .callIndraCogexApi(selected$namespace, selected$entity_id,
                                     NULL, cogex_url)
    hashes <- unique(vapply(subnetwork, function(relation) {
        as.character(jsonlite::fromJSON(relation$data$stmt_json)$matches_hash)
    }, character(1)))
    pmids_for_hashes <- .call_indra_pmids_for_stmt_hashes(hashes, cogex_url)
    pmids <- unique(unlist(pmids_for_hashes, use.names = FALSE))
    stmts_for_pmids <- list()
    for (pmid in pmids) {
        statements <- tryCatch(.call_indra_stmts_for_pmids(pmid, cogex_url),
                               error = function(e) list())
        stmts_for_pmids[[pmid]] <- trim_statements(statements, entities)
        Sys.sleep(INDRA_REQUEST_PAUSE)
    }
    added_hashes <- setdiff(unique(unlist(lapply(stmts_for_pmids,
                                                 .statement_hashes))),
                            hashes)
    stmts_meta <- list()
    for (batch in .split_into_batches(added_hashes,
                                      INDRA_HASHES_PER_REQUEST)) {
        records <- .call_indra_stmts_meta_for_stmt_hashes(batch, cogex_url)
        # stmt_json repeats the statement; the tests need the counts only
        stmts_meta <- c(stmts_meta, lapply(records, function(record) {
            record$data$stmt_json <- NULL
            record
        }))
    }

    fixture <- list(
        recorded_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
        entities = entities[, c("id", "entity_type", "id_type", "namespace",
                                "entity_id", "entity_name", "logFC",
                                "adj.pvalue", "included_in_query",
                                "user_added")],
        get_statements = get_statements,
        subnetwork = subnetwork,
        pmids_for_hashes = pmids_for_hashes,
        stmts_for_pmids = stmts_for_pmids,
        stmts_meta = stmts_meta)
    dir.create(FIXTURE_DIR, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(FIXTURE_DIR, paste0("query_types_", case_name,
                                          ".json.gz"))
    connection <- gzfile(path, "w")
    on.exit(close(connection))
    writeLines(jsonlite::toJSON(fixture, auto_unbox = TRUE, null = "null",
                                digits = NA, dataframe = "rows"),
               connection)
    message("Saved ", path)
}

for (case_name in names(test_cases)) {
    record_case(case_name)
}
