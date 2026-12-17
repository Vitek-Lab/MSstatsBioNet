# INDRA CoGEx HTTP calls and the parsers that turn their responses into
# the edge contract. Moved from utils_getSubnetworkFromIndra.R in Phase 2
# of the API refactor.

#' Build the list of (namespace, id) groundings for the INDRA Cogex query
#'
#' Splits each row's semicolon-joined \code{EntityNamespace} / \code{EntityId}
#' positionally, fans out each pair into its own grounding node, then appends
#' any \code{force_include_other} entries (parsed as \code{"namespace:id"}),
#' returning the unique set.
#' @param namespaces character vector aligned with \code{ids}
#' @param ids character vector aligned with \code{namespaces}
#' @param force_include_other optional character vector of
#'        \code{"namespace:id"} strings
#' @return list of two-element \code{list(namespace, id)} groundings
#' @keywords internal
#' @noRd
.buildCogexGroundings <- function(namespaces, ids, force_include_other = NULL) {
    if (length(namespaces) != length(ids)) {
        stop("EntityNamespace and EntityId must have the same length")
    }

    pairs <- list()
    for (i in seq_along(namespaces)) {
        ns_i <- strsplit(as.character(namespaces[i]), ";")[[1]]
        id_i <- strsplit(as.character(ids[i]),        ";")[[1]]
        if (length(ns_i) != length(id_i)) {
            stop("EntityNamespace and EntityId entries must be positionally aligned ",
                 "after splitting on ';' (mismatch at row ", i, ")")
        }
        for (k in seq_along(ns_i)) {
            pairs <- c(pairs, list(list(ns_i[k], id_i[k])))
        }
    }

    if (!is.null(force_include_other)) {
        for (x in force_include_other) {
            parts <- unlist(strsplit(x, ":"))
            if (length(parts) != 2) {
                stop(paste0("Invalid identifier format: ", x,
                            ". Expected format is 'namespace:identifier', e.g. 'HGNC:1234' or 'CHEBI:4911'."))
            }
            pairs <- c(pairs, list(list(parts[1], parts[2])))
        }
    }

    unique(pairs)
}

#' Call INDRA Cogex API and return response
#' @param namespaces character vector of entity namespaces (semicolon-joined
#'        for multi-grounded rows), aligned with \code{ids}
#' @param ids character vector of entity ids (semicolon-joined for
#'        multi-grounded rows), aligned with \code{namespaces}
#' @param force_include_other list of \code{"namespace:id"} identifiers to
#'        include in the network
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of INDRA statements; a failed request stops
#' @keywords internal
#' @noRd
.call_indra_cogex_subnetwork_relations <- function(namespaces, ids,
                                                   force_include_other,
                                                   cogex_url = INDRA_API_URL) {
    pairs <- .buildCogexGroundings(namespaces, ids, force_include_other)
    .post_indra_json(file.path(cogex_url, "api/indra_subnetwork_relations"),
                     list(nodes = pairs))
}

#' Call INDRA Cogex API and return response
#' @param res response from INDRA
#' @param statement_types interaction types to filter by
#' @param evidence_count_cutoff number of evidence to filter on for each paper
#' @param sources_filter list of sources to filter by. Default is NULL, i.e. no filter
#' @return filtered list of INDRA statements
#' @importFrom jsonlite fromJSON
#' @keywords internal
#' @noRd
.filterIndraResponse <- function(res, statement_types, evidence_count_cutoff,
                                 sources_filter = NULL) {
    if (!is.null(statement_types)) {
        res = Filter(
            function(statement) statement$data$stmt_type %in% statement_types,
            res)
    }
    if (!is.null(sources_filter)) {
        res = Filter(
            function(statement) {
                parsed <- tryCatch(fromJSON(statement$data$source_counts), error = function(e) NULL)
                if (is.null(parsed)) return(FALSE)
                return(any(names(parsed) %in% sources_filter))
            },
            res
        )
    }
    res = Filter(
        function(statement) statement$data$evidence_count >= evidence_count_cutoff,
        res
    )
    return(res)
}

#' Add additional metadata to an edge
#' @param edge object representation of an INDRA statement
#' @param grounding_lookup the entity rows of each grounding, from
#' \code{.build_grounding_lookup()}
#' @return edge with additional metadata
#' @keywords internal
#' @noRd
.addAdditionalMetadataToIndraEdge <- function(edge, grounding_lookup) {
    edge$evidence_url <- .indraStatementUrl(edge$statement_id)
    # Map the statement's source and target back to the nodes of their
    # entity rows, matching namespace and identifier, so a multi-grounded row
    # is found by any of its groundings. A grounding can match several nodes.
    edge$source_node_ids <- .find_node_ids_for_grounding(
        grounding_lookup, edge$source_ns, edge$source_id, edge$source_name)
    edge$target_node_ids <- .find_node_ids_for_grounding(
        grounding_lookup, edge$target_ns, edge$target_id, edge$target_name)
    return(edge)
}

#' Build the INDRA DB page URL for one statement
#' @param statement_id INDRA statement hash, as character
#' @return character URL
#' @keywords internal
#' @noRd
.indraStatementUrl <- function(statement_id) {
    paste0("https://db.indra.bio/statements/from_hash/", statement_id,
           "?format=html")
}


#' Collapse duplicate INDRA statements to one edge per key
#'
#' The key is the source and target (each by
#' \code{.build_indra_node_key()}), the statement type, and the site. Per
#' key, the first statement with the highest \code{evidence_count} is kept.
#' @param res INDRA response
#' @param grounding_lookup the entity rows of each grounding, from
#' \code{.build_grounding_lookup()}
#' @param collapse \code{FALSE} adds the statement ID to the key, so every
#' statement keeps its own edge (statements that differ only in agent state,
#' such as mods or mutations, are not merged)
#' @return list of the kept statements, in the order their keys first
#' appear, with \code{statement_id}, \code{site}, the node IDs from
#' \code{.addAdditionalMetadataToIndraEdge()}, and \code{data$paper_count}
#' @keywords internal
#' @noRd
.collapseDuplicateEdgesIntoEdgeToMetadataMapping <- function(res, grounding_lookup,
                                                             collapse = TRUE) {
    if (length(res) == 0) {
        return(list())
    }
    res <- lapply(res, .add_statement_id_and_site)
    # Identifiers are only unique within a namespace (HGNC:1234 is not
    # CHEBI:1234)
    edge_keys <- vapply(res, function(edge) {
        key <- paste(.build_indra_node_key(edge, "source"),
                     .build_indra_node_key(edge, "target"),
                     edge$data$stmt_type, sep = "_")
        if (!is.na(edge$site)) {
            key <- paste(key, edge$site, sep = "_")
        }
        if (!collapse) {
            key <- paste(key, edge$statement_id, sep = "_")
        }
        key
    }, character(1))
    evidence_counts <- vapply(res, function(edge) {
        as.numeric(edge$data$evidence_count)
    }, numeric(1))
    key_index_among_unique_keys <- match(edge_keys, unique(edge_keys))
    response_position <- seq_along(res)
    sorted_positions <- order(key_index_among_unique_keys, -evidence_counts,
                              response_position)
    is_first_of_its_key <- !duplicated(edge_keys[sorted_positions])
    kept <- sorted_positions[is_first_of_its_key]
    lapply(res[kept], function(edge) {
        edge <- .addAdditionalMetadataToIndraEdge(edge, grounding_lookup)
        edge$data$paper_count <- 1 # TODO: fix paper count
        edge
    })
}

#' Give a Relation record its statement_id and site
#'
#' Relations built from Statement JSON
#' (\code{.convert_statements_to_relations()}) carry them already; Relations
#' from indra_subnetwork_relations have them in \code{data$stmt_json}.
#' @param edge one Relation record
#' @return the record with \code{statement_id} and \code{site}
#' @importFrom jsonlite fromJSON
#' @keywords internal
#' @noRd
.add_statement_id_and_site <- function(edge) {
    if (is.null(edge$statement_id)) {
        json_object <- fromJSON(edge$data$stmt_json)
        # matches_hash is a JSON string, so it keeps full precision. The
        # numeric data$stmt_hash does not: hashes exceed 2^53.
        edge$statement_id <- as.character(json_object$matches_hash)
        edge$site <- .format_statement_site(json_object$residue,
                                            json_object$position)
    }
    edge
}

#' The site of a modification statement, e.g. "S148"
#' @param residue,position the statement's residue and position, or
#' \code{NULL}
#' @param allow_partial \code{TRUE} gives the residue or the position alone
#' (e.g. "S" or "148") when only one is given
#' @return a single string; \code{NA} when neither is given, or, unless
#' \code{allow_partial}, when either is missing
#' @keywords internal
#' @noRd
.format_statement_site <- function(residue, position, allow_partial = FALSE) {
    if (allow_partial && (!is.null(residue) || !is.null(position))) {
        return(paste0(residue, position))
    }
    if (is.null(residue) || is.null(position)) {
        return(NA_character_)
    }
    paste0(residue, position)
}

#' Construct edges data.frame from INDRA response
#' @param res INDRA response
#' @param grounding_lookup the entity rows of each grounding, from
#' \code{.build_grounding_lookup()}
#' @param query_type the \code{query_type} of the edges
#' @param collapse \code{FALSE} keeps one edge per statement, see
#' \code{.collapseDuplicateEdgesIntoEdgeToMetadataMapping()}
#' @return edge data.frame
#' @keywords internal
#' @noRd
.constructEdgesDataFrame <- function(res, grounding_lookup,
                                     query_type = "subnetwork",
                                     collapse = TRUE) {
    statements <- .collapseDuplicateEdgesIntoEdgeToMetadataMapping(
        res, grounding_lookup, collapse = collapse)
    interaction <- vapply(statements, function(x) x$data$stmt_type, "")
    edges <- data.frame(
        source = character(length(statements)),
        target = character(length(statements)),
        interaction = interaction,
        directed = !interaction %in% UNDIRECTED_INTERACTION_TYPES,
        site = vapply(statements, function(x) x$site, ""),
        confidence = vapply(statements, function(x) {
            if (is.null(x$data$belief)) NA_real_ else as.numeric(x$data$belief)
        }, 1),
        evidence_count = vapply(statements, function(x) {
            as.integer(x$data$evidence_count)
        }, 1L),
        evidence_url = vapply(statements, function(x) x$evidence_url, ""),
        statement_id = vapply(statements, function(x) x$statement_id, ""),
        backend_database = rep("INDRA", length(statements)),
        query_type = rep(query_type, length(statements)),
        evidence_sources = vapply(statements, function(x) {
            x$data$source_counts
        }, ""),
        paperCount = vapply(statements, function(x) x$data$paper_count, 1),
        stringsAsFactors = FALSE
    )
    .add_edge_per_node_pair(edges, statements)
}

#' Give an edge to every pair of nodes its statement connects
#'
#' A statement whose source or target grounding matches several nodes
#' becomes one edge per (source node, target node) pair. The copies share
#' the statement's columns, including \code{statement_id} and
#' \code{evidence_count}. A statement from an agent to itself (e.g. a
#' homodimer) gives each matching node a self-loop, and no edges between
#' those nodes, which the statement doesn't name.
#' @param edges edges data.frame, one row per statement, \code{source} and
#' \code{target} not yet filled in
#' @param statements the statements, with \code{source_node_ids} and
#' \code{target_node_ids} from \code{.addAdditionalMetadataToIndraEdge()}
#' @return edges data.frame, with the copies of a statement next to each
#' other
#' @keywords internal
#' @noRd
.add_edge_per_node_pair <- function(edges, statements) {
    node_pairs <- lapply(statements, function(statement) {
        source_ids <- statement$source_node_ids
        target_ids <- statement$target_node_ids
        is_same_node <- identical(.build_indra_node_key(statement, "source"),
                                  .build_indra_node_key(statement, "target"))
        if (is_same_node) {
            return(list(source = source_ids, target = source_ids))
        }
        list(source = rep(source_ids, each = length(target_ids)),
             target = rep(target_ids, times = length(source_ids)))
    })
    n_pairs <- vapply(node_pairs, function(x) length(x$source), integer(1))
    edges <- edges[rep(seq_len(nrow(edges)), n_pairs), , drop = FALSE]
    edges$source <- as.character(unlist(lapply(node_pairs, `[[`, "source")))
    edges$target <- as.character(unlist(lapply(node_pairs, `[[`, "target")))
    key_columns <- intersect(c("source", "target", "statement_id", "site"),
                             colnames(edges))
    edges <- edges[!duplicated(edges[, key_columns, drop = FALSE]), ,
                   drop = FALSE]
    rownames(edges) <- NULL
    edges
}

#' The identity of one end of a Relation record
#'
#' Its grounding (\code{"HGNC:10289"}), or, for an agent with a name but no
#' grounding (\code{db_refs} with only \code{TEXT}), its name, so that two
#' different ungrounded agents stay apart.
#' @param relation one Relation record
#' @param end \code{"source"} or \code{"target"}
#' @return a single string
#' @keywords internal
#' @noRd
.build_indra_node_key <- function(relation, end) {
    namespace <- relation[[paste0(end, "_ns")]]
    entity_id <- relation[[paste0(end, "_id")]]
    is_grounded <- length(namespace) == 1 && !is.na(namespace) &&
        length(entity_id) == 1 && !is.na(entity_id)
    if (!is_grounded) {
        return(paste0("name:", relation[[paste0(end, "_name")]]))
    }
    paste(namespace, as.character(entity_id), sep = ":")
}

# CoGEx ID-mapping and entity-property calls, used by convert_ids() and
# get_entity_properties(). Moved from utils_annotateProteinInfoFromIndra.R in
# Phase 3 of the API refactor.

#' Call API to get UniProt IDs from UniProt mnemonic IDs
#' @param uniprotMnemonicIds list of UniProt mnemonic ids
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of UniProt IDs
#' @importFrom jsonlite toJSON
#' @importFrom httr POST add_headers content
#' @keywords internal
#' @noRd
.callGetUniprotIdsFromUniprotMnemonicIdsApi <- function(uniprotMnemonicIds, cogex_url = INDRA_API_URL) {

    if (!is.list(uniprotMnemonicIds)) {
        stop("Input must be a list.")
    }

    if (length(uniprotMnemonicIds) == 0) {
        stop("Input list must not be empty.")
    }

    tryCatch({
        # Attempt to convert all elements to character if not already character
        uniprotMnemonicIds <- lapply(uniprotMnemonicIds, function(x) {
            if (!is.character(x)) {
                as.character(x)
            } else {
                x
            }
        })

        # Check if conversion was successful
        if (any(!sapply(uniprotMnemonicIds, is.character))) {
            stop("All elements in the list must be character strings representing UniProt mnemonic IDs.")
        }
    }, error = function(e) {
        stop("An error occurred converting uniprot mnemonic IDs to character strings: ", e$message)
    })

    apiUrl <- file.path(cogex_url, "api/get_uniprot_ids_from_uniprot_mnemonic_ids")

    requestBody <- list(uniprot_mnemonic_ids = uniprotMnemonicIds)
    requestBody <- jsonlite::toJSON(requestBody, auto_unbox = TRUE)
    res <- tryCatch({
        response <- POST(
            apiUrl,
            body = requestBody,
            add_headers("Content-Type" = "application/json"),
            encode = "raw"
        )
        content(response)
    }, error = function(e) {
        message("Error in API call: ", e)
        NULL
    })
    return(res)
}

#' Call API to get HGNC IDs from UniProt IDs
#' @param uniprotIds list of UniProt IDs
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of HGNC IDs
#' @importFrom jsonlite toJSON
#' @importFrom httr POST add_headers content
#' @keywords internal
#' @noRd
.callGetHgncIdsFromUniprotIdsApi <- function(uniprotIds, cogex_url = INDRA_API_URL) {

    if (!is.list(uniprotIds)) {
        stop("Input must be a list.")
    }

    if (any(!sapply(uniprotIds, is.character))) {
        stop("All elements in the list must be character strings representing UniProt IDs.")
    }

    if (length(uniprotIds) == 0) {
        stop("Input list must not be empty.")
    }

    apiUrl <- file.path(cogex_url, "api/get_hgnc_ids_from_uniprot_ids")

    requestBody <- list(uniprot_ids = uniprotIds)
    requestBody <- jsonlite::toJSON(requestBody, auto_unbox = TRUE)
    res <- tryCatch({
        response <- POST(
            apiUrl,
            body = requestBody,
            add_headers("Content-Type" = "application/json"),
            encode = "raw"
        )
        content(response)
    }, error = function(e) {
        message("Error in API call: ", e)
        NULL
    })
    return(res)
}

#' Call API to get HGNC names from HGNC IDs
#' @param hgncIds list of HGNC IDs
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of HGNC names
#' @importFrom jsonlite toJSON
#' @importFrom httr POST add_headers content
#' @keywords internal
#' @noRd
.callGetHgncNamesFromHgncIdsApi <- function(hgncIds, cogex_url = INDRA_API_URL) {

    if (!is.list(hgncIds)) {
        stop("Input must be a list.")
    }

    if (any(!sapply(hgncIds, is.character))) {
        stop("All elements in the list must be character strings representing HGNC IDs.")
    }

    if (length(hgncIds) == 0) {
        stop("Input list must not be empty.")
    }

    apiUrl <- file.path(cogex_url, "api/get_hgnc_names_from_hgnc_ids")

    requestBody <- list(hgnc_ids = hgncIds)
    requestBody <- jsonlite::toJSON(requestBody, auto_unbox = TRUE)
    res <- tryCatch({
        response <- POST(
            apiUrl,
            body = requestBody,
            add_headers("Content-Type" = "application/json"),
            encode = "raw"
        )
        content(response)
    }, error = function(e) {
        message("Error in API call: ", e)
        NULL
    })
    return(res)
}

#' Call API to check if genes are kinases
#' @param genes list of gene names
#' @param cogex_url base URL of INDRA CoGEx
#' @return list indicating if genes are kinases
#' @importFrom jsonlite toJSON
#' @importFrom httr POST add_headers content
#' @keywords internal
#' @noRd
.callIsKinaseApi <- function(genes, cogex_url = INDRA_API_URL) {

    if (!is.list(genes)) {
        stop("Input must be a list.")
    }

    if (any(!sapply(genes, is.character))) {
        stop("All elements in the list must be character strings representing gene names.")
    }

    if (length(genes) == 0) {
        stop("Input list must not be empty.")
    }

    apiUrl <- file.path(cogex_url, "api/is_kinase")

    requestBody <- list(genes = genes)
    requestBody <- jsonlite::toJSON(requestBody, auto_unbox = TRUE)
    res <- tryCatch({
        response <- POST(
            apiUrl,
            body = requestBody,
            add_headers("Content-Type" = "application/json"),
            encode = "raw"
        )
        content(response)
    }, error = function(e) {
        message("Error in API call: ", e)
        NULL
    })
    return(res)
}

#' Call API to check if genes are phosphatases
#' @param genes list of gene names
#' @param cogex_url base URL of INDRA CoGEx
#' @return list indicating if genes are phosphatases
#' @importFrom jsonlite toJSON
#' @importFrom httr POST add_headers content
#' @keywords internal
#' @noRd
.callIsPhosphataseApi <- function(genes, cogex_url = INDRA_API_URL) {

    if (!is.list(genes)) {
        stop("Input must be a list.")
    }

    if (any(!sapply(genes, is.character))) {
        stop("All elements in the list must be character strings representing gene names.")
    }

    if (length(genes) == 0) {
        stop("Input list must not be empty.")
    }

    apiUrl <- file.path(cogex_url, "api/is_phosphatase")

    requestBody <- list(genes = genes)
    requestBody <- jsonlite::toJSON(requestBody, auto_unbox = TRUE)
    res <- tryCatch({
        response <- POST(
            apiUrl,
            body = requestBody,
            add_headers("Content-Type" = "application/json"),
            encode = "raw"
        )
        content(response)
    }, error = function(e) {
        message("Error in API call: ", e)
        NULL
    })
    return(res)
}

#' Call API to check if genes are transcription factors
#' @param genes list of gene names
#' @param cogex_url base URL of INDRA CoGEx
#' @return list indicating if genes are transcription factors
#' @importFrom jsonlite toJSON
#' @importFrom httr POST add_headers content
#' @keywords internal
#' @noRd
.callIsTranscriptionFactorApi <- function(genes, cogex_url = INDRA_API_URL) {

    if (!is.list(genes)) {
        stop("Input must be a list.")
    }

    if (any(!sapply(genes, is.character))) {
        stop("All elements in the list must be character strings representing gene names.")
    }

    if (length(genes) == 0) {
        stop("Input list must not be empty.")
    }

    apiUrl <- file.path(cogex_url, "api/is_transcription_factor")

    requestBody <- list(genes = genes)
    requestBody <- jsonlite::toJSON(requestBody, auto_unbox = TRUE)
    res <- tryCatch({
        response <- POST(
            apiUrl,
            body = requestBody,
            add_headers("Content-Type" = "application/json"),
            encode = "raw"
        )
        content(response)
    }, error = function(e) {
        message("Error in API call: ", e)
        NULL
    })
    return(res)
}


#' Query INDRA CoGEx for the evidence of statements
#'
#' Hashes that are missing from the response (unknown hashes, or a
#' batch whose request failed) are absent from the returned list.
#'
#' @param stmt_hashes Character vector of statement hash strings
#' @param cogex_url   base URL of INDRA CoGEx
#' @param batch_size  Number of hashes to request per API call
#' @param sleep       Seconds to pause between API calls
#' @return Named list: statement_id -> list of evidence objects. Empty list when
#'         no evidence could be retrieved.
#' @keywords internal
#' @noRd
#' @importFrom httr POST status_code content content_type_json
.query_indra_evidence <- function(stmt_hashes, cogex_url = INDRA_API_URL,
                                  batch_size = 100, sleep = 1) {
    url <- file.path(cogex_url, "api/get_evidences_for_stmt_hashes")

    stmt_hashes <- unique(as.character(stmt_hashes))
    if (length(stmt_hashes) == 0) return(list())

    batches   <- split(stmt_hashes, ceiling(seq_along(stmt_hashes) / batch_size))
    n_batches <- length(batches)
    results   <- list()

    cat(sprintf("Fetching evidence for %d hashes in %d batch(es) of up to %d...\n",
                length(stmt_hashes), n_batches, batch_size))

    for (i in seq_along(batches)) {
        batch <- batches[[i]]

        parsed <- tryCatch({
            response <- POST(
                url,
                body   = list(stmt_hashes = I(batch)),
                encode = "json",
                content_type_json()
            )

            if (status_code(response) != 200) {
                warning(sprintf("API returned status %d for stmt_hashes: %s",
                                status_code(response),
                                paste(batch, collapse = ", ")))
                NULL
            } else {
                content(response, as = "parsed")
            }
        }, error = function(e) {
            warning(sprintf("Error querying stmt_hashes %s: %s",
                            paste(batch, collapse = ", "), e$message))
            return(NULL)
        })

        cat(sprintf("Progress: %d/%d batches (%.1f%%)\n",
                    i, n_batches, (i / n_batches) * 100))

        if (!is.null(parsed)) {
            matched <- intersect(names(parsed), batch)
            results[matched] <- parsed[matched]
        }

        if (i < n_batches) Sys.sleep(sleep)
    }

    cat("Done fetching evidence!\n")
    results
}

#' "No limit" for CoGEx get_statements
#' @keywords internal
#' @noRd
INDRA_NO_LIMIT <- .Machine$integer.max

#' Seconds to wait between consecutive INDRA requests of one query
#' @keywords internal
#' @noRd
INDRA_REQUEST_PAUSE <- 0.1

#' Wait between consecutive INDRA requests of one query
#'
#' A function, so that tests can mock it.
#' @keywords internal
#' @noRd
.pause_between_requests <- function() {
    Sys.sleep(INDRA_REQUEST_PAUSE)
}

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
.call_indra_cogex_get_statements <- function(agent_name, cogex_url) {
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

#' Statement hashes per request to the CoGEx hash endpoints
#' @keywords internal
#' @noRd
INDRA_HASHES_PER_REQUEST <- 100L

#' Split a vector into batches of at most a given size
#' @param values vector to split
#' @param batch_size largest batch
#' @return unnamed list of batches, empty for no values
#' @keywords internal
#' @noRd
.split_into_batches <- function(values, batch_size) {
    if (length(values) == 0) {
        return(list())
    }
    unname(split(values, ceiling(seq_along(values) / batch_size)))
}

#' Get the PubMed IDs of statements from CoGEx get_pmids_for_stmt_hashes
#' @param statement_ids statement hashes
#' @param cogex_url base URL of INDRA CoGEx
#' @return named list: hash -> PubMed IDs
#' @keywords internal
#' @noRd
.call_indra_cogex_pmids_for_stmt_hashes <- function(statement_ids,
                                                    cogex_url) {
    .post_indra_json(file.path(cogex_url, "api/get_pmids_for_stmt_hashes"),
                     list(stmt_hashes = I(as.character(statement_ids))))
}

#' Get the statements of papers from CoGEx get_stmts_for_pmids
#' @param pmids PubMed IDs
#' @param cogex_url base URL of INDRA CoGEx
#' @return list of INDRA statements
#' @keywords internal
#' @noRd
.call_indra_cogex_stmts_for_pmids <- function(pmids, cogex_url) {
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
.call_indra_cogex_stmts_meta_for_stmt_hashes <- function(statement_ids,
                                                         cogex_url) {
    .post_indra_json(
        file.path(cogex_url, "api/get_stmts_meta_for_stmt_hashes"),
        list(stmt_hashes = I(as.character(statement_ids))))
}
