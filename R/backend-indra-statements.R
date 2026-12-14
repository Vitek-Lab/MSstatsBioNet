# INDRA Statement JSON: the CoGEx calls that return statements
# (get_statements, get_stmts_for_pmids) or statement metadata, and the
# parser that turns statements into Relation-like records
# (.statements_to_relations()), in the form of the indra_subnetwork_relations
# response, so that the subnetwork filters, edge builder, and node builder
# read them unchanged.

#' "No limit" for CoGEx get_statements
#'
#' Leaving \code{limit} out gives the server default of 10, and
#' \code{"limit": null} gives HTTP 500, so the largest 32-bit integer is
#' sent.
#' @keywords internal
#' @noRd
INDRA_NO_LIMIT <- .Machine$integer.max

#' Seconds to wait between consecutive INDRA requests of one query
#' @keywords internal
#' @noRd
INDRA_REQUEST_PAUSE <- 0.1

#' Statement hashes per request to the CoGEx hash endpoints
#' @keywords internal
#' @noRd
INDRA_HASHES_PER_REQUEST <- 100L

#' Statement roles that hold one agent, by statement type family
#' @keywords internal
#' @noRd
INDRA_AGENT_PAIR_ROLES <- list(c("subj", "obj"), c("enz", "sub"),
                               c("gef", "ras"), c("gap", "ras"))

#' Statement roles that hold agents, for the measured_only check
#' @keywords internal
#' @noRd
INDRA_AGENT_ROLES <- c("subj", "obj", "enz", "sub", "gef", "gap", "ras",
                       "agent")

#' db_refs entries that are not groundings
#' @keywords internal
#' @noRd
INDRA_NON_GROUNDING_REFS <- c("TEXT", "TEXT_NORM")

#' Namespace order for naming an agent that matches no entity row
#' @keywords internal
#' @noRd
INDRA_GROUNDING_PRIORITY <- c("HGNC", "UP", "UPPRO", "FPLX", "CHEBI", "HMDB",
                              "PUBCHEM", "LIPIDMAPS", "CHEMBL", "DRUGBANK",
                              "MESH", "GO", "EGID")

#' Evidence metadata from a get_statements source count map
#' @param source_counts named list: hash -> named list of source -> count
#' @return named list like \code{.fetch_statement_metadata()}'s
#' @keywords internal
#' @noRd
.metadata_from_source_counts <- function(source_counts) {
    lapply(source_counts, function(counts) {
        list(evidence_count = sum(as.numeric(unlist(counts))),
             source_counts = .source_counts_json(counts))
    })
}

#' A source count map as the JSON string edges$evidence_sources holds
#' @param counts named list or vector of source -> count
#' @return a single JSON string, \code{"{}"} when empty
#' @keywords internal
#' @noRd
.source_counts_json <- function(counts) {
    if (length(counts) == 0) {
        return("{}")
    }
    as.character(jsonlite::toJSON(as.list(counts), auto_unbox = TRUE))
}

#' Split a vector into batches of at most a given size
#' @keywords internal
#' @noRd
.split_into_batches <- function(values, batch_size) {
    if (length(values) == 0) {
        return(list())
    }
    unname(split(values, ceiling(seq_along(values) / batch_size)))
}

#' Wait between consecutive INDRA requests of one query
#'
#' A function, so that tests can mock it.
#' @keywords internal
#' @noRd
.pause_between_requests <- function() {
    Sys.sleep(INDRA_REQUEST_PAUSE)
}

#' The matches_hash of each statement, as character
#' @param statements list of INDRA statements
#' @return character vector, one per statement
#' @keywords internal
#' @noRd
.statement_hashes <- function(statements) {
    vapply(statements, function(statement) {
        as.character(statement$matches_hash)
    }, character(1))
}

#' The agents of a statement
#'
#' \code{members} of a Complex, and the agent of each role in
#' \code{INDRA_AGENT_ROLES}. An empty role (e.g. a modification with no
#' enzyme) is left out.
#' @param statement one INDRA statement
#' @return list of agents, each a list with \code{name} and \code{db_refs}
#' @keywords internal
#' @noRd
.statement_agents <- function(statement) {
    agents <- statement$members
    for (role in INDRA_AGENT_ROLES) {
        if (!is.null(statement[[role]])) {
            agents <- c(agents, list(statement[[role]]))
        }
    }
    Filter(Negate(is.null), agents)
}

#' The (source, target) agent pairs of a statement
#'
#' Every pair of members of a Complex, the two agents of a two-agent
#' statement, and a self-pair for Autophosphorylation. One-agent statements
#' (Translocation, ActiveForm) and statements with an empty role give no
#' pairs.
#' @param statement one INDRA statement
#' @return list of \code{list(source = agent, target = agent)}
#' @keywords internal
#' @noRd
.statement_agent_pairs <- function(statement) {
    members <- statement$members
    if (length(members) >= 2) {
        n_members <- length(members)
        first <- rep(seq_len(n_members), times = n_members)
        second <- rep(seq_len(n_members), each = n_members)
        is_pair <- first < second
        return(Map(function(i, j) {
            list(source = members[[i]], target = members[[j]])
        }, first[is_pair], second[is_pair]))
    }
    for (roles in INDRA_AGENT_PAIR_ROLES) {
        source <- statement[[roles[1]]]
        target <- statement[[roles[2]]]
        if (!is.null(source) && !is.null(target)) {
            return(list(list(source = source, target = target)))
        }
    }
    if (identical(statement$type, "Autophosphorylation") &&
        !is.null(statement$enz)) {
        return(list(list(source = statement$enz, target = statement$enz)))
    }
    list()
}

#' The groundings of an agent, from its db_refs
#' @param agent an INDRA agent
#' @return list of character vectors \code{namespace} and
#' \code{entity_id}, without \code{TEXT} entries
#' @keywords internal
#' @noRd
.agent_groundings <- function(agent) {
    refs <- agent$db_refs
    refs <- refs[!names(refs) %in% INDRA_NON_GROUNDING_REFS &
                     lengths(refs) == 1]
    list(namespace = as.character(names(refs)),
         entity_id = as.character(unlist(refs, use.names = FALSE)))
}

#' Whether some agent of a statement carries a grounding
#' @param statement one INDRA statement
#' @param namespace,entity_id the grounding
#' @return \code{TRUE} or \code{FALSE}
#' @keywords internal
#' @noRd
.statement_has_grounding <- function(statement, namespace, entity_id) {
    any(vapply(.statement_agents(statement), function(agent) {
        identical(as.character(agent$db_refs[[namespace]]),
                  as.character(entity_id))
    }, logical(1)))
}

#' The grounding a statement agent gets in the network
#'
#' The first of its groundings that a row of the entity table has, so that
#' it maps onto that row's node; otherwise its first grounding in
#' \code{INDRA_GROUNDING_PRIORITY} order.
#' @param agent an INDRA agent
#' @param grounding_lookup from \code{.build_grounding_lookup()}
#' @return list of \code{namespace}, \code{entity_id} (both \code{NA} for
#' an agent with no grounding), \code{name}, and \code{in_input}
#' @keywords internal
#' @noRd
.choose_agent_grounding <- function(agent, grounding_lookup) {
    groundings <- .agent_groundings(agent)
    keys <- paste(groundings$namespace, groundings$entity_id, sep = ":")
    in_input <- keys %in% names(grounding_lookup$rows_by_grounding)
    name <- if (is.null(agent$name)) NA_character_ else
        as.character(agent$name)
    if (any(in_input)) {
        chosen <- which(in_input)[1]
    } else if (length(groundings$namespace) > 0) {
        namespace_rank <- match(groundings$namespace,
                                INDRA_GROUNDING_PRIORITY,
                                nomatch = length(INDRA_GROUNDING_PRIORITY) + 1)
        chosen <- which.min(namespace_rank)
    } else {
        return(list(namespace = NA_character_, entity_id = NA_character_,
                    name = name, in_input = FALSE))
    }
    list(namespace = groundings$namespace[chosen],
         entity_id = groundings$entity_id[chosen], name = name,
         in_input = any(in_input))
}

#' Whether every agent of each statement is a row of the entity table
#' @param statements list of INDRA statements
#' @param grounding_lookup from \code{.build_grounding_lookup()}
#' @param measured_only \code{FALSE} keeps every statement
#' @return logical vector, one per statement
#' @keywords internal
#' @noRd
.statements_in_entities <- function(statements, grounding_lookup,
                                    measured_only) {
    if (!measured_only) {
        return(rep(TRUE, length(statements)))
    }
    vapply(statements, function(statement) {
        agents <- .statement_agents(statement)
        length(agents) > 0 && all(vapply(agents, function(agent) {
            .choose_agent_grounding(agent, grounding_lookup)$in_input
        }, logical(1)))
    }, logical(1))
}

#' Keep the statements whose agents are all rows of the entity table
#'
#' Matching is by namespace and identifier, against every row of the
#' entity table, not only the selected ones.
#' @param statements list of INDRA statements
#' @param grounding_lookup from \code{.build_grounding_lookup()}
#' @param measured_only \code{FALSE} keeps every statement
#' @return the kept statements; a message counts the dropped ones
#' @keywords internal
#' @noRd
.filter_statements_to_entities <- function(statements, grounding_lookup,
                                           measured_only) {
    keep <- .statements_in_entities(statements, grounding_lookup,
                                    measured_only)
    .message_unmeasured_statements(sum(!keep), length(statements))
    statements[keep]
}

#' Message the number of statements measured_only dropped
#' @keywords internal
#' @noRd
.message_unmeasured_statements <- function(n_dropped, n_total) {
    if (n_dropped > 0) {
        message("Dropped ", n_dropped, " of ", n_total, " statement(s) ",
                "with an entity that is not in the input ",
                "(measured_only = TRUE).")
    }
    invisible(NULL)
}

#' Turn INDRA statements into Relation-like records
#'
#' One record per agent pair (\code{.statement_agent_pairs()}), in the form
#' of the indra_subnetwork_relations response, so that
#' \code{.filterIndraResponse()}, \code{.constructEdgesDataFrame()}, and
#' \code{.list_latent_backend_nodes()} read them. Records carry
#' \code{statement_id} (\code{matches_hash}) and \code{site}
#' (\code{residue} + \code{position}) already. Statement types outside
#' \code{INTERACTION_TYPES} and pairs with an unnamed agent are left out.
#' @param statements list of INDRA statements
#' @param grounding_lookup from \code{.build_grounding_lookup()}
#' @param metadata named list: hash -> \code{evidence_count},
#' \code{source_counts}, and optionally \code{belief}. A statement without
#' an entry counts its inline evidence.
#' @param partial_site \code{TRUE} gives a statement with only a residue or
#' only a position that one as its site (see \code{.format_statement_site()})
#' @return list of records
#' @keywords internal
#' @noRd
.statements_to_relations <- function(statements, grounding_lookup,
                                     metadata, partial_site = FALSE) {
    relations <- lapply(statements, function(statement) {
        if (!statement$type %in% INTERACTION_TYPES) {
            return(list())
        }
        hash <- as.character(statement$matches_hash)
        data <- .statement_relation_data(statement, metadata[[hash]])
        site <- .format_statement_site(statement$residue, statement$position,
                                       allow_partial = partial_site)
        lapply(.statement_agent_pairs(statement), function(pair) {
            source <- .choose_agent_grounding(pair$source, grounding_lookup)
            target <- .choose_agent_grounding(pair$target, grounding_lookup)
            if (is.na(source$name) || is.na(target$name)) {
                return(NULL)
            }
            list(source_ns = source$namespace, source_id = source$entity_id,
                 source_name = source$name,
                 target_ns = target$namespace, target_id = target$entity_id,
                 target_name = target$name,
                 statement_id = hash, site = site, data = data)
        })
    })
    Filter(Negate(is.null), unlist(relations, recursive = FALSE))
}

#' The data element of a Relation-like record
#' @param statement one INDRA statement
#' @param metadata the statement's metadata entry, or \code{NULL}
#' @return list of \code{stmt_type}, \code{belief}, \code{evidence_count},
#' and \code{source_counts}
#' @keywords internal
#' @noRd
.statement_relation_data <- function(statement, metadata) {
    if (is.null(metadata)) {
        evidence_sources <- vapply(statement$evidence, function(evidence) {
            if (is.null(evidence$source_api)) NA_character_ else
                as.character(evidence$source_api)
        }, character(1))
        counts <- table(evidence_sources[!is.na(evidence_sources)])
        metadata <- list(
            evidence_count = max(1L, length(statement$evidence)),
            source_counts = .source_counts_json(
                stats::setNames(as.list(as.integer(counts)), names(counts))))
    }
    belief <- if (!is.null(metadata$belief)) metadata$belief else
        statement$belief
    list(stmt_type = statement$type,
         belief = if (is.null(belief)) NULL else as.numeric(belief),
         evidence_count = as.integer(metadata$evidence_count),
         source_counts = metadata$source_counts)
}

# CoGEx calls that return Statement JSON or its metadata. Each posts JSON
# and returns the parsed response, with big integers (statement hashes) as
# character; a failed request stops.

#' POST a JSON body to CoGEx and parse the response
#' @param url endpoint URL
#' @param body list, sent with \code{auto_unbox = TRUE} (wrap arrays in
#' \code{I()})
#' @return the parsed response
#' @importFrom httr POST add_headers content status_code
#' @keywords internal
#' @noRd
.post_indra_json <- function(url, body) {
    response <- POST(
        url,
        body = jsonlite::toJSON(body, auto_unbox = TRUE, digits = NA),
        add_headers("Content-Type" = "application/json"),
        encode = "raw"
    )
    if (status_code(response) != 200) {
        stop("INDRA request to ", url, " failed with HTTP status ",
             status_code(response), ".", call. = FALSE)
    }
    jsonlite::parse_json(content(response, as = "text", encoding = "UTF-8"),
                         bigint_as_char = TRUE)
}

#' Get every statement of an agent from CoGEx get_statements
#' @param agent_name the agent's INDRA name, e.g. "CHEK1"
#' @param cogex_url base URL of INDRA CoGEx
#' @return list with \code{statements} and \code{source_counts}
#' @keywords internal
#' @noRd
.call_indra_get_statements <- function(agent_name, cogex_url) {
    response <- .post_indra_json(
        file.path(cogex_url, "api/get_statements"),
        list(agent = agent_name, limit = INDRA_NO_LIMIT,
             evidence_limit = 1L, return_source_counts = TRUE))
    # With return_source_counts, the response is [statements, counts]
    if (length(response) == 2 && is.null(names(response)) &&
        !is.null(names(response[[2]])) && is.null(response[[2]]$type)) {
        return(list(statements = response[[1]],
                    source_counts = response[[2]]))
    }
    list(statements = response, source_counts = list())
}

#' Get the PubMed IDs of statements from CoGEx get_pmids_for_stmt_hashes
#' @param statement_ids statement hashes
#' @param cogex_url base URL of INDRA CoGEx
#' @return named list: hash -> PubMed IDs
#' @keywords internal
#' @noRd
.call_indra_pmids_for_stmt_hashes <- function(statement_ids, cogex_url) {
    .post_indra_json(file.path(cogex_url, "api/get_pmids_for_stmt_hashes"),
                     list(stmt_hashes = I(as.character(statement_ids))))
}

#' Get the statements of papers from CoGEx get_stmts_for_pmids
#' @param pmids PubMed IDs
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of INDRA statements
#' @keywords internal
#' @noRd
.call_indra_stmts_for_pmids <- function(pmids, cogex_url) {
    .post_indra_json(file.path(cogex_url, "api/get_stmts_for_pmids"),
                     list(pmids = I(as.character(pmids))))
}

#' Get statement metadata from CoGEx get_stmts_meta_for_stmt_hashes
#' @param statement_ids statement hashes
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of records with \code{data$stmt_hash},
#' \code{data$evidence_count}, \code{data$source_counts}, and
#' \code{data$belief}
#' @keywords internal
#' @noRd
.call_indra_stmts_meta_for_stmt_hashes <- function(statement_ids,
                                                   cogex_url) {
    .post_indra_json(
        file.path(cogex_url, "api/get_stmts_meta_for_stmt_hashes"),
        list(stmt_hashes = I(as.character(statement_ids))))
}
