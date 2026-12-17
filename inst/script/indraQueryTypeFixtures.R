# Records the live INDRA CoGEx responses behind neighborhood_query() and
# literature_expanded_subnetwork_query() for the two test cases of the INDRA
# query tests, and saves them, trimmed, to
# tests/testthat/_fixtures/indra/neighborhood_<case>.json and
# literature_<case>.json. The unit tests replay them without network access.
#
# Test cases:
#   rpa: CHEK1, RPA1, RPA2 selected; RPA3 measured but not selected.
#   utp: HEATR1, UTP4, WDR43, UTP15, WDR75, NOL11 selected; WDR36, UTP6,
#        UTP18, PWP2, WDR3, TBL3 measured but not selected (UTP-B / SSU
#        processome).
#
# Run from the package root (takes several minutes: one request per paper):
#   Rscript inst/script/indraQueryTypeFixtures.R

devtools::load_all(quiet = TRUE)

FIXTURE_DIR <- "tests/testthat/_fixtures/indra"

test_cases <- list(
    rpa = list(selected = c("CHEK1", "RPA1", "RPA2"),
               not_selected = "RPA3",
               fixture_focus = c("RPA3", "ATR", "ATM", "PRKDC", "RFWD3",
                                 "XPA", "TP53")),
    utp = list(selected = c("HEATR1", "UTP4", "WDR43", "UTP15", "WDR75",
                            "NOL11"),
               not_selected = c("WDR36", "UTP6", "UTP18", "PWP2", "WDR3",
                                "TBL3"),
               fixture_focus = c("WDR36", "UTP6", "UTP18", "PWP2", "WDR3",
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
    vapply(.get_statement_agents(statement), function(agent) {
        if (is.null(agent$name)) NA_character_ else agent$name
    }, character(1))
}

STATEMENT_FIELDS <- c("type", "matches_hash", "belief", "residue",
                      "position")

# An agent with only the fields the parser reads
trim_agent <- function(agent) {
    if (is.null(agent)) {
        return(NULL)
    }
    refs <- agent$db_refs
    list(name = agent$name,
         db_refs = refs[!names(refs) %in% INDRA_NON_GROUNDING_REFS])
}

# A statement with only the fields the parser reads
trim_statement_fields <- function(statement) {
    trimmed <- statement[intersect(STATEMENT_FIELDS, names(statement))]
    if (!is.null(statement$members)) {
        trimmed$members <- lapply(statement$members, trim_agent)
    }
    for (role in intersect(INDRA_AGENT_ROLES, names(statement))) {
        trimmed[[role]] <- trim_agent(statement[[role]])
    }
    trimmed$evidence <- lapply(utils::head(statement$evidence, 1),
                               function(evidence) {
        list(source_api = evidence$source_api)
    })
    trimmed
}

# Keep the statements with an agent named in focus
trim_statements <- function(statements, focus) {
    keep <- vapply(statements, function(statement) {
        any(agent_names(statement) %in% focus)
    }, logical(1))
    lapply(statements[keep], trim_statement_fields)
}

record_case <- function(case_name) {
    case <- test_cases[[case_name]]
    entities <- build_case_entities(case)
    cogex_url <- INDRA_API_URL
    selected <- build_grounding_table(entities[entities$included_in_query, ])

    # Neighborhood: one get_statements response per selected protein
    get_statements <- list()
    for (i in seq_len(nrow(selected))) {
        response <- .call_indra_cogex_get_statements(selected$entity_name[i],
                                               cogex_url)
        kept <- trim_statements(response$statements, case$fixture_focus)
        get_statements[[selected$entity_name[i]]] <- list(
            statements = kept,
            source_counts = response$source_counts[.get_statement_hashes(kept)],
            n_live_statements = length(response$statements))
        Sys.sleep(INDRA_REQUEST_PAUSE)
    }

    entity_columns <- entities[, c("id", "entity_type", "id_type",
                                   "namespace", "entity_id", "entity_name",
                                   "logFC", "adj.pvalue",
                                   "included_in_query", "user_added")]
    recorded_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    save_fixture(list(recorded_at = recorded_at, entities = entity_columns,
                      get_statements = get_statements),
                 "neighborhood", case_name)

    # Literature expansion: subnetwork, its PMIDs, their statements, and
    # the metadata of the added statements
    subnetwork <- .call_indra_cogex_subnetwork_relations(
        selected$namespace, selected$entity_id, NULL, cogex_url)
    hashes <- unique(vapply(subnetwork, function(relation) {
        as.character(jsonlite::fromJSON(relation$data$stmt_json)$matches_hash)
    }, character(1)))
    pmids_for_hashes <- .call_indra_cogex_pmids_for_stmt_hashes(hashes,
                                                                cogex_url)
    stmts_for_pmids <- list()
    for (pmid in unique(unlist(pmids_for_hashes, use.names = FALSE))) {
        stmts_for_pmids[[pmid]] <- tryCatch(
            .call_indra_cogex_stmts_for_pmids(pmid, cogex_url),
            error = function(e) list())
        Sys.sleep(INDRA_REQUEST_PAUSE)
    }
    stmts_meta <- list()
    for (batch in .split_into_batches(
            setdiff(unique(unlist(lapply(stmts_for_pmids,
                                         .get_statement_hashes))), hashes),
            INDRA_HASHES_PER_REQUEST)) {
        stmts_meta <- c(stmts_meta,
                        .call_indra_cogex_stmts_meta_for_stmt_hashes(
                            batch, cogex_url))
    }
    save_fixture(
        trim_literature_fixture(
            list(recorded_at = recorded_at, entities = entity_columns,
                 subnetwork = subnetwork,
                 pmids_for_hashes = pmids_for_hashes,
                 stmts_for_pmids = stmts_for_pmids,
                 stmts_meta = stmts_meta),
            entities),
        "literature", case_name)
}

RELATION_DATA_FIELDS <- c("stmt_type", "belief", "evidence_count",
                          "source_counts", "stmt_json")
META_DATA_FIELDS <- c("stmt_hash", "evidence_count", "source_counts",
                      "belief")

# A subnetwork relation with only the fields the subnetwork pipeline reads
trim_relation <- function(relation) {
    statement <- jsonlite::fromJSON(relation$data$stmt_json,
                                    simplifyVector = FALSE,
                                    bigint_as_char = TRUE)
    relation$data <- relation$data[intersect(RELATION_DATA_FIELDS,
                                             names(relation$data))]
    relation$data$stmt_json <- as.character(jsonlite::toJSON(
        statement[intersect(STATEMENT_FIELDS, names(statement))],
        auto_unbox = TRUE, digits = NA))
    relation
}

# Keep the statements each paper adds inside the input, once each (the
# query drops the statements of the subnetwork edges and duplicates), the
# papers that add one, and the metadata of the added statements
trim_literature_fixture <- function(fixture, entities) {
    lookup <- .build_grounding_lookup(entities)
    fixture$subnetwork <- lapply(fixture$subnetwork, trim_relation)
    base_hashes <- unique(.constructEdgesDataFrame(
        fixture$subnetwork, lookup, "subnetwork")$statement_id)
    seen <- base_hashes
    for (pmid in names(fixture$stmts_for_pmids)) {
        statements <- fixture$stmts_for_pmids[[pmid]]
        hashes <- .get_statement_hashes(statements)
        keep <- !hashes %in% seen & !duplicated(hashes) &
            .check_statements_in_entities(statements, lookup, TRUE)
        seen <- c(seen, hashes[keep])
        fixture$stmts_for_pmids[[pmid]] <- lapply(statements[keep],
                                                  trim_statement_fields)
    }
    fixture$stmts_for_pmids <- Filter(length, fixture$stmts_for_pmids)
    added <- setdiff(seen, base_hashes)
    meta_hashes <- vapply(fixture$stmts_meta, function(record) {
        as.character(record$data$stmt_hash)
    }, character(1))
    keep_meta <- meta_hashes %in% added & !duplicated(meta_hashes)
    fixture$stmts_meta <- lapply(fixture$stmts_meta[keep_meta],
                                 function(record) {
        list(data = record$data[intersect(META_DATA_FIELDS,
                                          names(record$data))])
    })
    fixture
}

save_fixture <- function(fixture, query, case_name) {
    dir.create(FIXTURE_DIR, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(FIXTURE_DIR, paste0(query, "_", case_name, ".json"))
    jsonlite::write_json(fixture, path, auto_unbox = TRUE, null = "null",
                         digits = NA, dataframe = "rows", pretty = 1)
    message("Saved ", path)
}

for (case_name in names(test_cases)) {
    record_case(case_name)
}
