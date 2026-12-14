# Records the live INDRA CoGEx get_statements responses behind
# neighborhood_query() for the two test cases of the INDRA query tests, and
# saves them, trimmed, to
# tests/testthat/_fixtures/indra/neighborhood_<case>.json. The unit tests
# replay them without network access.
#
# Test cases:
#   rpa: CHEK1, RPA1, RPA2 selected; RPA3 measured but not selected.
#   utp: HEATR1, UTP4, WDR43, UTP15, WDR75, NOL11 selected; WDR36, UTP6,
#        UTP18, PWP2, WDR3, TBL3 measured but not selected (UTP-B / SSU
#        processome).
#
# Live responses are large (CHEK1 has about 5,700 statements), so each
# response is trimmed to the statements whose agents all have the HGNC ID of
# a test entity, plus a few others (statements with an agent outside the
# input, which the measured_only filter must drop, and statements whose
# agent has a test entity's name but not its HGNC ID). Each statement keeps
# only the fields the statement parser reads: type, matches_hash, belief,
# residue, position, its agents' name and db_refs (without TEXT), and one
# evidence with only its source_api. Source counts are kept for the kept
# statements only.
#
# Run from the package root:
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
        kept <- trim_statements(response$statements, entities)
        get_statements[[selected$entity_name[i]]] <- list(
            statements = kept,
            source_counts = response$source_counts[.statement_hashes(kept)],
            n_live_statements = length(response$statements))
        Sys.sleep(INDRA_REQUEST_PAUSE)
    }

    fixture <- list(
        recorded_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
        entities = entities[, c("id", "entity_type", "id_type", "namespace",
                                "entity_id", "entity_name", "logFC",
                                "adj.pvalue", "included_in_query",
                                "user_added")],
        get_statements = get_statements)
    dir.create(FIXTURE_DIR, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(FIXTURE_DIR, paste0("neighborhood_", case_name,
                                          ".json"))
    jsonlite::write_json(fixture, path, auto_unbox = TRUE, null = "null",
                         digits = NA, dataframe = "rows", pretty = 1)
    message("Saved ", path)
}

for (case_name in names(test_cases)) {
    record_case(case_name)
}
