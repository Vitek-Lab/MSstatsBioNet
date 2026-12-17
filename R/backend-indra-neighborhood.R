# INDRA neighborhood query. One CoGEx get_statements request per selected
# grounding, sent by name with no limit. Statements are kept when an agent
# carries the selected grounding, deduplicated on matches_hash, filtered to
# the entity table (measured_only), and built into a network whose
# unselected rows are "neighbor" nodes. include_entities are queried too:
# those that are rows of the entity table are selected (as with
# select_entities(force_include = )), and the others are latent
# "user_added" nodes, named through CoGEx, that measured_only lets through.
#' @rdname get_network
#' @export
setMethod("get_network", signature("IndraBackend", "NeighborhoodQuery"),
    function(backend, entities, query, interaction_types = NULL,
             min_evidence = 1, min_confidence = NULL,
             evidence_sources = NULL, include_entities = NULL, ...) {
        .validate_entities(entities)
        added <- .parse_neighborhood_include_entities(include_entities)
        entities <- .select_included_entity_rows(entities, added)
        in_input <- added$id %in% .get_entity_grounding_keys(entities)
        outside <- added[!in_input, , drop = FALSE]
        groundings <- .get_groundings_to_query(entities)
        .validate_indra_network_input(
            .combine_query_groundings(groundings, outside),
            evidence_sources, NULL,
            max_nodes = INDRA_MAX_NODES[["neighborhood"]])
        .check_min_confidence(min_confidence)
        outside <- .name_outside_entities(outside, backend@cogex_url)
        agents <- .get_query_agents(
            .combine_query_groundings(groundings, outside),
            "neighborhood_query()")
        message(.describe_neighborhood_question(entities, groundings,
                                                outside$id,
                                                query@measured_only))
        grounding_lookup <- .add_outside_groundings_to_lookup(
            .build_grounding_lookup(entities), outside$id)
        response <- .fetch_neighborhood_statements(agents, backend@cogex_url)
        retrieved_at <- .get_current_time()
        statements <- .filter_statements_to_entities(
            response$statements, grounding_lookup, query@measured_only)
        relations <- .convert_statements_to_relations(
            statements, grounding_lookup,
            .get_metadata_from_source_counts(response$source_counts[intersect(
                .get_statement_hashes(statements),
                names(response$source_counts))]),
            partial_site = TRUE)
        network <- .build_indra_network(
            relations, grounding_lookup, "neighborhood", "neighbor",
            interaction_types, min_evidence, min_confidence,
            evidence_sources, include_entities = outside$id,
            collapse = FALSE)
        network$provenance <- .build_provenance(
            backend_database = "INDRA", query_type = "neighborhood",
            backend_url = backend@cogex_url,
            organism = .get_column_or_default(
                entities, "organism",
                NA_character_)[entities$included_in_query],
            parameters = list(
                interaction_types = interaction_types,
                min_evidence = min_evidence,
                min_confidence = min_confidence,
                evidence_sources = evidence_sources,
                include_entities = include_entities,
                measured_only = query@measured_only),
            retrieved_at = retrieved_at)
        validate_network(network)
        network
    })

#' The INDRA names to send for the selected groundings
#'
#' CoGEx get_statements matches a JSON \code{agent} by name only (a
#' (namespace, ID) tuple is only reachable from the Python client), so each
#' grounding is sent by its INDRA name and checked by ID in the response.
#' @param groundings from \code{.get_groundings_to_query()}
#' @param query_name the constructor, for the message
#' @return data.frame of the unique \code{namespace}, \code{entity_id}, and
#' \code{entity_name}; errors when a grounding has no name
#' @keywords internal
#' @noRd
.get_query_agents <- function(groundings, query_name) {
    no_name <- is.na(groundings$entity_name) | !nzchar(groundings$entity_name)
    if (any(no_name)) {
        stop(query_name, " sends each selected entity to INDRA by its name ",
             "(entity_name), and these rows have none: ",
             .list_values_for_message(unique(groundings$id[no_name])),
             ". Ground them with convert_ids(), or deselect them.",
             call. = FALSE)
    }
    agents <- groundings[, c("namespace", "entity_id", "entity_name")]
    agents <- agents[!duplicated(paste(agents$namespace, agents$entity_id,
                                       sep = ":")), , drop = FALSE]
    rownames(agents) <- NULL
    agents
}

#' The question a neighborhood query asks, with the entity counts
#' @param entities entity table
#' @param groundings groundings of the rows to query
#' @param include_entities groundings added to the query from outside the
#' input
#' @param measured_only the query's setting
#' @return a single string
#' @keywords internal
#' @noRd
.describe_neighborhood_question <- function(entities, groundings,
                                            include_entities,
                                            measured_only) {
    paste0("INDRA neighborhood: which entities ",
           if (measured_only) "in the input " else "",
           "are directly linked to each of ",
           .describe_query_selection(entities, groundings, include_entities),
           "?")
}

#' Namespaces neighborhood_query() takes in include_entities
#'
#' CoGEx get_statements matches agents by name, and CoGEx names HGNC IDs
#' (get_hgnc_names_from_hgnc_ids). Other namespaces need a name lookup.
#' @keywords internal
#' @noRd
NEIGHBORHOOD_INCLUDE_NAMESPACES <- "HGNC"

#' Parse the include_entities of a neighborhood query
#' @param include_entities \code{"namespace:identifier"} strings, or
#' \code{NULL}
#' @return data.frame of \code{id} (the string), \code{namespace}, and
#' \code{entity_id}, one row per unique grounding; errors on a malformed
#' string or a namespace outside \code{NEIGHBORHOOD_INCLUDE_NAMESPACES}
#' @keywords internal
#' @noRd
.parse_neighborhood_include_entities <- function(include_entities) {
    include_entities <- unique(include_entities)
    if (length(include_entities) > 0 && !is.character(include_entities)) {
        stop("include_entities must be a character vector of ",
             "\"namespace:identifier\" groundings, e.g. \"HGNC:1925\".",
             call. = FALSE)
    }
    parts <- strsplit(as.character(include_entities), ":", fixed = TRUE)
    malformed <- lengths(parts) != 2 |
        !vapply(parts, function(p) all(nzchar(p)), logical(1))
    if (any(malformed)) {
        stop("Invalid identifier format: ",
             .list_values_for_message(include_entities[malformed]),
             ". Expected format is 'namespace:identifier', e.g. ",
             "'HGNC:1925'.", call. = FALSE)
    }
    added <- data.frame(
        id = as.character(include_entities),
        namespace = vapply(parts, `[`, "", 1),
        entity_id = vapply(parts, `[`, "", 2),
        stringsAsFactors = FALSE)
    unsupported <- !added$namespace %in% NEIGHBORHOOD_INCLUDE_NAMESPACES
    if (any(unsupported)) {
        stop("neighborhood_query() takes include_entities in the namespace ",
             paste(NEIGHBORHOOD_INCLUDE_NAMESPACES, collapse = ", "),
             " only for now: INDRA is queried by entity name, and only ",
             "HGNC identifiers can be converted to names. Support for ",
             "other namespaces is planned. Got: ",
             .list_values_for_message(added$id[unsupported]), ".",
             call. = FALSE)
    }
    added
}

#' Select the entity rows named by include_entities
#'
#' An added grounding that a row of the entity table has is in the input:
#' the row is selected and \code{user_added}, as with
#' \code{select_entities(force_include = )}, so that it gets its
#' statistics. Used by the neighborhood and literature-expanded queries.
#' @param entities entity table
#' @param added data.frame whose \code{id} column holds the
#' \code{"namespace:identifier"} groundings, e.g. from
#' \code{.parse_neighborhood_include_entities()}
#' @return \code{entities}, with those rows selected
#' @keywords internal
#' @noRd
.select_included_entity_rows <- function(entities, added) {
    if (nrow(added) == 0) {
        return(entities)
    }
    long <- build_grounding_table(entities)
    rows <- entities$id %in%
        long$id[paste(long$namespace, long$entity_id, sep = ":") %in%
                    added$id]
    newly_selected <- rows & !entities$included_in_query
    entities$included_in_query[rows] <- TRUE
    user_added <- .get_column_or_default(entities, "user_added", FALSE)
    user_added[newly_selected] <- TRUE
    entities$user_added <- user_added %in% TRUE
    entities
}

#' Combine the groundings of the selected rows and the added entities
#'
#' Either table may have no rows (\code{build_grounding_table()} of no rows
#' has no columns), and the added entities have no \code{entity_name}
#' until \code{.name_outside_entities()}.
#' @param groundings from \code{.get_groundings_to_query()}
#' @param outside added groundings that are not in the input
#' @return data.frame of \code{id}, \code{namespace}, \code{entity_id},
#' and \code{entity_name}
#' @keywords internal
#' @noRd
.combine_query_groundings <- function(groundings, outside) {
    columns <- c("id", "namespace", "entity_id", "entity_name")
    tables <- lapply(list(groundings, outside), function(table) {
        table <- as.data.frame(table, stringsAsFactors = FALSE)
        for (column in setdiff(columns, colnames(table))) {
            table[[column]] <- rep(NA_character_, nrow(table))
        }
        table[, columns, drop = FALSE]
    })
    do.call(rbind, tables)
}

#' The "namespace:identifier" groundings of an entity table
#' @param entities entity table
#' @return character vector
#' @keywords internal
#' @noRd
.get_entity_grounding_keys <- function(entities) {
    long <- build_grounding_table(entities)
    unique(paste(long$namespace, long$entity_id, sep = ":"))
}

#' Name the added groundings that are not in the input, through CoGEx
#' @param outside rows of \code{.parse_neighborhood_include_entities()}
#' that no entity row has
#' @param cogex_url base URL of INDRA CoGEx
#' @return \code{outside} with \code{entity_name}; errors naming the
#' groundings CoGEx has no name for
#' @keywords internal
#' @noRd
.name_outside_entities <- function(outside, cogex_url) {
    outside$entity_name <- rep(NA_character_, nrow(outside))
    if (nrow(outside) == 0) {
        return(outside)
    }
    names_by_id <- .callGetHgncNamesFromHgncIdsApi(as.list(outside$entity_id),
                                                   cogex_url)
    outside$entity_name <- vapply(outside$entity_id, function(entity_id) {
        name <- names_by_id[[entity_id]]
        if (is.null(name) || !nzchar(name[[1]])) NA_character_ else
            as.character(name[[1]])
    }, character(1), USE.NAMES = FALSE)
    unnamed <- is.na(outside$entity_name)
    if (any(unnamed)) {
        stop("INDRA has no name for these include_entities, so ",
             "neighborhood_query() can't query them: ",
             .list_values_for_message(outside$id[unnamed]), ".",
             call. = FALSE)
    }
    outside
}

#' Let the added groundings through measured_only
#'
#' Adds them to the lookup with no entity rows, so that an agent carrying
#' one counts as allowed and gets that grounding, but maps to a latent node.
#' @param grounding_lookup from \code{.build_grounding_lookup()}
#' @param outside_keys \code{"namespace:identifier"} of the added groundings
#' that no entity row has
#' @return \code{grounding_lookup}
#' @keywords internal
#' @noRd
.add_outside_groundings_to_lookup <- function(grounding_lookup, outside_keys) {
    new_keys <- setdiff(outside_keys, names(grounding_lookup$rows_by_grounding))
    grounding_lookup$rows_by_grounding[new_keys] <-
        rep(list(integer(0)), length(new_keys))
    grounding_lookup
}

#' Get the statements of each selected grounding from CoGEx
#'
#' One get_statements request per grounding, with a pause between them.
#' Statements in which no agent carries the grounding (another entity with
#' the same name, or an agent with no ID) are dropped, with a message.
#' @param agents from \code{.get_query_agents()}
#' @param cogex_url base URL of INDRA CoGEx
#' @return list with \code{statements} (unique by \code{matches_hash}) and
#' \code{source_counts} (hash -> source -> count)
#' @keywords internal
#' @noRd
.fetch_neighborhood_statements <- function(agents, cogex_url) {
    statements <- list()
    source_counts <- list()
    n_name_only <- 0L
    for (i in seq_len(nrow(agents))) {
        if (i > 1) {
            .pause_between_requests()
        }
        response <- .call_indra_cogex_get_statements(agents$entity_name[i],
                                                     cogex_url)
        has_grounding <- vapply(response$statements,
                                .has_agent_with_grounding, logical(1),
                                namespace = agents$namespace[i],
                                entity_id = agents$entity_id[i])
        n_name_only <- n_name_only + sum(!has_grounding)
        statements <- c(statements, response$statements[has_grounding])
        source_counts[names(response$source_counts)] <- response$source_counts
    }
    if (n_name_only > 0) {
        message("Dropped ", n_name_only, " statement(s) that match a ",
                "selected entity by name only, without its namespace and ",
                "identifier.")
    }
    statements <- statements[!duplicated(.get_statement_hashes(statements))]
    list(statements = statements, source_counts = source_counts)
}
