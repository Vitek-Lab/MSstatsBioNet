# Fixtures, hand-built INDRA Statement JSON, and CoGEx mocks for the
# statement parser and the INDRA queries built on it. The fixtures are live
# CoGEx responses recorded by inst/script/indraQueryTypeFixtures.R.

# The input of a test case: selected proteins pass select_entities(
# pvalue_cutoff = 0.05), the others fail
.query_type_cases <- list(
    rpa = list(selected = c("CHEK1", "RPA1", "RPA2"),
               not_selected = "RPA3"),
    utp = list(selected = c("HEATR1", "UTP4", "WDR43", "UTP15", "WDR75",
                            "NOL11"),
               not_selected = c("WDR36", "UTP6", "UTP18", "PWP2", "WDR3",
                                "TBL3"))
)

# The recorded responses of a test case, from one fixture file per query;
# with several queries, their fields are combined
.read_query_type_fixture <- function(case_name,
                                     query = c("neighborhood", "literature")) {
    fixture <- list()
    for (query_name in query) {
        path <- test_path("_fixtures", "indra",
                          paste0(query_name, "_", case_name, ".json"))
        recorded <- jsonlite::read_json(path, bigint_as_char = TRUE)
        new_fields <- setdiff(names(recorded), names(fixture))
        fixture[new_fields] <- recorded[new_fields]
    }
    fixture
}

# The entity table of a test case, with the groundings recorded in the
# fixture, so that no grounding request is sent
.query_type_case_entities <- function(case_name, fixture) {
    case <- .query_type_cases[[case_name]]
    proteins <- c(case$selected, case$not_selected)
    selected <- proteins %in% case$selected
    input <- data.frame(Protein = proteins,
                        log2FC = ifelse(selected, 2, 0.2),
                        adj.pvalue = ifelse(selected, 0.001, 0.6))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    groundings <- do.call(rbind, lapply(fixture$entities, function(row) {
        data.frame(id = row$id, namespace = row$namespace,
                   entity_id = row$entity_id, entity_name = row$entity_name,
                   stringsAsFactors = FALSE)
    }))
    rows <- match(entities$id, groundings$id)
    entities$namespace <- groundings$namespace[rows]
    entities$entity_id <- groundings$entity_id[rows]
    entities$entity_name <- groundings$entity_name[rows]
    select_entities(entities, pvalue_cutoff = 0.05)
}

.query_type_retrieval_time <- function() {
    as.POSIXct("2026-12-01 12:00:00", tz = "UTC")
}

.mock_query_type_fixture <- function(fixture, env = parent.frame()) {
    local_mocked_bindings(
        .call_indra_cogex_get_statements = function(agent_name, cogex_url) {
            response <- fixture$get_statements[[agent_name]]
            list(statements = as.list(response$statements),
                 source_counts = as.list(response$source_counts))
        },
        .call_indra_cogex_subnetwork_relations = function(
                namespaces, ids, force_include_other, cogex_url) {
            fixture$subnetwork
        },
        .call_indra_cogex_pmids_for_stmt_hashes = function(statement_ids,
                                                           cogex_url) {
            fixture$pmids_for_hashes[intersect(
                statement_ids, names(fixture$pmids_for_hashes))]
        },
        .call_indra_cogex_stmts_for_pmids = function(pmids, cogex_url) {
            as.list(unlist(unname(fixture$stmts_for_pmids[pmids]),
                           recursive = FALSE))
        },
        .call_indra_cogex_stmts_meta_for_stmt_hashes = function(statement_ids,
                                                                cogex_url) {
            Filter(function(record) record$data$stmt_hash %in% statement_ids,
                   fixture$stmts_meta)
        },
        .pause_between_requests = function() NULL,
        .get_current_time = function() .query_type_retrieval_time(),
        .env = env
    )
}

# Mocks the literature expansion of the RPA entities with hand-built
# responses: the subnetwork is one RPA1-RPA2 Complex (hash "100"). A paper
# whose response is "fail" fails. Returns an environment whose `pmids`
# records the papers asked for.
.mock_literature_expansion <- function(pmids_for_hashes, stmts_for_pmids,
                                       stmts_meta = list(),
                                       env = parent.frame()) {
    calls <- new.env()
    calls$pmids <- character(0)
    local_mocked_bindings(
        .call_indra_cogex_subnetwork_relations = function(
                namespaces, ids, force_include_other, cogex_url) {
            list(.subnetwork_relation("100", "RPA1", "RPA2", "10289",
                                      "10290"))
        },
        .call_indra_cogex_pmids_for_stmt_hashes = function(statement_ids,
                                                           cogex_url) {
            pmids_for_hashes[intersect(statement_ids,
                                       names(pmids_for_hashes))]
        },
        .call_indra_cogex_stmts_for_pmids = function(pmids, cogex_url) {
            calls$pmids <- c(calls$pmids, pmids)
            response <- stmts_for_pmids[[pmids]]
            if (identical(response, "fail")) {
                stop("HTTP status 504")
            }
            response
        },
        .call_indra_cogex_stmts_meta_for_stmt_hashes = function(statement_ids,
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

# One indra_subnetwork_relations record of a Complex between two HGNC
# proteins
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

# Mocks get_statements with hand-built responses, by agent name. Returns
# an environment whose `agents` records the names sent.
.mock_get_statements <- function(responses, env = parent.frame()) {
    sent <- new.env()
    sent$agents <- character(0)
    local_mocked_bindings(
        .call_indra_cogex_get_statements = function(agent_name, cogex_url) {
            sent$agents <- c(sent$agents, agent_name)
            response <- responses[[agent_name]]
            if (is.null(response)) {
                return(list(statements = list(), source_counts = list()))
            }
            response
        },
        .pause_between_requests = function() NULL,
        .get_current_time = function() .query_type_retrieval_time(),
        .env = env
    )
    sent
}

# Hand-built INDRA Statement JSON, as parse_json() reads it

.hgnc_agent <- function(name, hgnc_id = NULL) {
    db_refs <- list(TEXT = name)
    if (!is.null(hgnc_id)) {
        db_refs$HGNC <- hgnc_id
    }
    list(name = name, db_refs = db_refs)
}

.complex_statement <- function(hash, agents, belief = 0.9) {
    list(type = "Complex", members = agents, belief = belief,
         matches_hash = hash,
         evidence = list(list(source_api = "biogrid", pmid = "1")))
}

.two_agent_statement <- function(hash, type, subj, obj, belief = 0.8) {
    list(type = type, subj = subj, obj = obj, belief = belief,
         matches_hash = hash,
         evidence = list(list(source_api = "reach", pmid = "2")))
}

.modification_statement <- function(hash, enz, sub, residue = NULL,
                                    position = NULL,
                                    type = "Phosphorylation") {
    statement <- list(type = type, enz = enz, sub = sub, belief = 0.7,
                      matches_hash = hash,
                      evidence = list(list(source_api = "signor",
                                           pmid = "3")))
    statement$residue <- residue
    statement$position <- position
    statement
}

# n selected entities (GENE1, GENE2, ...), user_added more forced in, and
# one that is not selected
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

# CHEK1, RPA1, and RPA2 selected; RPA3 measured, not selected
.rpa_entities <- function() {
    input <- data.frame(Protein = c("CHEK1", "RPA1", "RPA2", "RPA3"),
                        log2FC = c(2, 1.5, 1.8, 0.4),
                        adj.pvalue = c(0.001, 0.01, 0.02, 0.6))
    entities <- prepare_entities(input, entity_type = "protein",
                                 id_type = "hgnc_symbol")
    entities$namespace <- "HGNC"
    entities$entity_id <- c("1925", "10289", "10290", "10291")
    entities$entity_name <- entities$id
    select_entities(entities, pvalue_cutoff = 0.05)
}

.rpa_agents <- list(
    CHEK1 = .hgnc_agent("CHEK1", "1925"),
    RPA1  = .hgnc_agent("RPA1", "10289"),
    RPA2  = .hgnc_agent("RPA2", "10290"),
    RPA3  = .hgnc_agent("RPA3", "10291")
)
