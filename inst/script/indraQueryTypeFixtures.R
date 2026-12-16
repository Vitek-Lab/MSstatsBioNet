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
# response is trimmed to the statements with an agent named in the case's
# fixture_focus list: the measured but not selected proteins the queries
# should recover (RPA3; the UTP-B members), and for RPA a few DNA damage
# response proteins outside the input (ATR, ATM, PRKDC, RFWD3, XPA, TP53),
# which measured_only must drop. Matching by name also keeps statements
# whose agent has a focus name but not its HGNC ID (for example non-human
# RPA3), which the grounding check must drop. Each statement keeps
# only the fields the statement parser reads: type, matches_hash, belief,
# residue, position, its agents' name and db_refs (without TEXT), and one
# evidence with only its source_api. Source counts are kept for the kept
# statements only.
#
# Run from the package root:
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
    vapply(.statement_agents(statement), function(agent) {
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
