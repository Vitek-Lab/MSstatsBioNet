# INDRA literature-expanded subnetwork query. The subnetwork of the
# selected groundings, as for SubnetworkQuery; the PubMed IDs of its edges;
# the statements of those papers, filtered to the entity table
# (measured_only); and the union, with unselected rows as
# "literature_neighbor" nodes. One round: the added edges' papers are not
# fetched. include_entities that are rows of the entity table are selected
# (as with select_entities(force_include = )); the others are latent
# "user_added" nodes, which measured_only lets through.
#' @rdname get_network
#' @export
setMethod("get_network",
    signature("IndraBackend", "LiteratureExpandedSubnetworkQuery"),
    function(backend, entities, query, interaction_types = NULL,
             min_evidence = 1, min_confidence = NULL,
             evidence_sources = NULL, include_entities = NULL, ...) {
        .validate_entities(entities)
        entities <- .select_included_entity_rows(
            entities, data.frame(id = as.character(include_entities),
                                 stringsAsFactors = FALSE))
        outside <- setdiff(include_entities,
                           .get_entity_grounding_keys(entities))
        .check_small_query_size(entities,
                                "literature_expanded_subnetwork_query()")
        groundings <- .get_groundings_to_query(entities)
        .validate_indra_network_input(groundings, evidence_sources, outside)
        .check_min_confidence(min_confidence)
        message(.describe_literature_question(entities, groundings, outside,
                                              query@measured_only))
        grounding_lookup <- .add_outside_groundings_to_lookup(
            .build_grounding_lookup(entities), outside)
        filters <- list(interaction_types = interaction_types,
                        min_evidence = min_evidence,
                        min_confidence = min_confidence,
                        evidence_sources = evidence_sources)
        query_type <- "literature_expanded_subnetwork"

        base <- .filter_relations_to_edges(
            .call_indra_cogex_subnetwork_relations(
                groundings$namespace, groundings$entity_id,
                outside, backend@cogex_url),
            grounding_lookup, query_type, filters)
        base$edges <- .filterEdgesDataFrame(base$edges)
        base_hashes <- unique(base$edges$statement_id)

        pmids <- .fetch_pmids_for_statements(base_hashes, backend@cogex_url)
        fetched <- .fetch_statements_for_pmids(
            pmids, backend@cogex_url, grounding_lookup,
            query@measured_only, query@max_statements_per_pmid)
        metadata <- .fetch_statement_metadata(
            .get_statement_hashes(fetched$statements), backend@cogex_url)
        retrieved_at <- .get_current_time()
        added <- .filter_relations_to_edges(
            .convert_statements_to_relations(fetched$statements,
                                             grounding_lookup, metadata),
            grounding_lookup, query_type, filters)
        added$edges <- .drop_edges_in_base(added$edges, base$edges)

        base$edges$literature_expansion <- rep(FALSE, nrow(base$edges))
        added$edges$literature_expansion <- rep(TRUE, nrow(added$edges))
        message("Literature expansion: ", length(pmids), " PubMed ID(s) ",
                "behind ", length(base_hashes), " subnetwork statement(s) ",
                "added ", nrow(added$edges), " edge(s).")
        edges <- rbind(base$edges, added$edges)
        rownames(edges) <- NULL
        nodes <- .build_network_nodes(
            grounding_lookup, edges,
            .list_latent_backend_nodes(c(base$relations, added$relations),
                                       grounding_lookup),
            neighbor_role = "literature_neighbor",
            include_entities = outside)
        provenance <- .build_provenance(
            backend_database = "INDRA",
            query_type = query_type,
            backend_url = backend@cogex_url,
            organism = .get_column_or_default(
                entities, "organism",
                NA_character_)[entities$included_in_query],
            parameters = c(filters, list(
                include_entities = include_entities,
                measured_only = query@measured_only,
                max_statements_per_pmid = if (is.finite(
                    query@max_statements_per_pmid))
                    query@max_statements_per_pmid else NULL,
                pmid_count = length(pmids),
                skipped_pmid_count = length(fetched$too_large))),
            retrieved_at = retrieved_at)
        network <- list(nodes = nodes, edges = edges, provenance = provenance)
        validate_network(network)
        network
    })

#' Drop the added edges that the base subnetwork has already
#'
#' A fetched statement can be one whose projection is in the base: a
#' Complex of RPA1, RPA2, and RPA3 whose RPA1-RPA2 pair the subnetwork
#' returned. Its other pairs are new, so statements are compared by edge:
#' the statement, its site, and its two nodes, in either order for an
#' undirected edge.
#' @param edges the added edges
#' @param base_edges the edges of the base subnetwork
#' @return \code{edges} without those the base has
#' @keywords internal
#' @noRd
.drop_edges_in_base <- function(edges, base_edges) {
    edge_keys <- function(table) {
        swap <- !table$directed & table$source > table$target
        first <- ifelse(swap, table$target, table$source)
        second <- ifelse(swap, table$source, table$target)
        paste(table$statement_id, table$site, first, second, sep = "|")
    }
    edges[!edge_keys(edges) %in% edge_keys(base_edges), , drop = FALSE]
}

#' Stop when a small-list query has too many selected rows
#'
#' Used by the literature-expanded subnetwork query, whose requests grow
#' with the papers behind the selection. Runs before any request is sent.
#' @param entities entity table
#' @param query_name the constructor, for the message
#' @return \code{NULL}, invisibly; errors otherwise
#' @keywords internal
#' @noRd
.check_small_query_size <- function(entities, query_name) {
    .validate_entities(entities)
    n_selected <- sum(entities$included_in_query %in% TRUE)
    if (n_selected > SMALL_QUERY_MAX_SELECTED) {
        stop(query_name, " is meant for small lists for now: it takes at ",
             "most ", SMALL_QUERY_MAX_SELECTED, " selected entities, and ",
             n_selected, " rows of entities have included_in_query = TRUE ",
             "(rows that passed the cutoffs and user_added rows). Tighten ",
             "the cutoffs of select_entities() to select fewer.",
             call. = FALSE)
    }
    invisible(NULL)
}

#' The question a literature-expanded subnetwork query asks
#' @param entities entity table
#' @param groundings groundings of the rows to query
#' @param include_entities groundings added to the query
#' @param measured_only the query's setting
#' @return a single string
#' @keywords internal
#' @noRd
.describe_literature_question <- function(entities, groundings,
                                          include_entities,
                                          measured_only) {
    paste0("INDRA literature-expanded subnetwork: how are ",
           .describe_query_selection(entities, groundings, include_entities),
           " connected to each other, and what else ",
           if (measured_only) "in the input " else "",
           "do the papers behind those connections link?")
}

#' Get the PubMed IDs behind statements from CoGEx
#' @param statement_ids statement hashes
#' @param cogex_url base URL of INDRA CoGEx
#' @return character vector of unique PubMed IDs
#' @keywords internal
#' @noRd
.fetch_pmids_for_statements <- function(statement_ids, cogex_url) {
    batches <- .split_into_batches(unique(statement_ids),
                                   INDRA_HASHES_PER_REQUEST)
    pmids <- character(0)
    for (i in seq_along(batches)) {
        if (i > 1) {
            .pause_between_requests()
        }
        response <- .call_indra_cogex_pmids_for_stmt_hashes(batches[[i]],
                                                            cogex_url)
        pmids <- c(pmids, as.character(unlist(response, use.names = FALSE)))
    }
    unique(pmids[!is.na(pmids) & nzchar(pmids)])
}

#' Get the statements of papers from CoGEx, one request per paper
#'
#' A high-throughput paper can hold tens of thousands of statements, so each
#' paper's statements are filtered to the entity table as they arrive (with
#' \code{measured_only}), and a paper whose request fails is skipped
#' with a warning. A paper with more distinct statements than
#' \code{max_statements_per_pmid} is left out, with a message. The count
#' includes statements that the entity filter (\code{measured_only}) would
#' drop.
#' @param pmids PubMed IDs
#' @param cogex_url base URL of INDRA CoGEx
#' @param grounding_lookup from \code{.build_grounding_lookup()}
#' @param measured_only the query's setting
#' @param max_statements_per_pmid the query's setting, \code{Inf} for no
#' limit
#' @return list of \code{statements} (unique by \code{matches_hash}, see
#' \code{.merge_duplicate_statements()}) and \code{too_large}, the PubMed
#' IDs left out for their size
#' @keywords internal
#' @noRd
.fetch_statements_for_pmids <- function(pmids, cogex_url, grounding_lookup,
                                        measured_only,
                                        max_statements_per_pmid = Inf) {
    statements <- list()
    dropped_hashes <- character(0)
    failed <- character(0)
    too_large <- character(0)
    if (length(pmids) > 0) {
        message("Fetching the statements of ", length(pmids),
                " PubMed ID(s), one request each.")
    }
    for (i in seq_along(pmids)) {
        if (i > 1) {
            .pause_between_requests()
        }
        paper_statements <- tryCatch(
            .call_indra_cogex_stmts_for_pmids(pmids[i], cogex_url),
            error = function(e) NULL)
        if (is.null(paper_statements)) {
            failed <- c(failed, pmids[i])
            next
        }
        n_statements <- length(unique(.get_statement_hashes(paper_statements)))
        if (n_statements > max_statements_per_pmid) {
            too_large <- c(too_large, pmids[i])
            next
        }
        keep <- .check_statements_in_entities(paper_statements,
                                              grounding_lookup, measured_only)
        dropped_hashes <- c(dropped_hashes,
                            .get_statement_hashes(paper_statements[!keep]))
        statements <- c(statements, paper_statements[keep])
    }
    if (length(failed) > 0) {
        warning("Skipped ", length(failed), " PubMed ID(s) whose INDRA ",
                "request failed: ", .list_values_for_message(failed), ".",
                call. = FALSE)
    }
    if (length(too_large) > 0) {
        message("Left out ", length(too_large), " PubMed ID(s) with more ",
                "than ", max_statements_per_pmid, " statements ",
                "(max_statements_per_pmid): ",
                .list_values_for_message(too_large), ".")
    }
    statements <- .merge_duplicate_statements(statements)
    n_dropped <- length(unique(dropped_hashes))
    .message_unmeasured_statements(n_dropped, n_dropped + length(statements))
    list(statements = statements, too_large = too_large)
}

#' Keep one copy of each statement, with the evidence of every copy
#'
#' get_stmts_for_pmids gives a statement only the evidence from the paper
#' asked for, so a statement that two fetched papers support comes back
#' twice, once with each paper's evidence. The copy kept gets the distinct
#' evidence of all of them, so that the evidence from the fetched papers
#' counts both papers. Evidence entries are the same when their
#' \code{source_hash} is, or, without one, when all their fields are.
#' @param statements list of INDRA statements
#' @return list of statements, unique by \code{matches_hash}, in the order
#' their hashes first appear
#' @keywords internal
#' @noRd
.merge_duplicate_statements <- function(statements) {
    hashes <- .get_statement_hashes(statements)
    lapply(unique(hashes), function(hash) {
        copies <- statements[hashes == hash]
        statement <- copies[[1]]
        if (length(copies) > 1) {
            evidence <- unlist(lapply(copies, function(copy) copy$evidence),
                               recursive = FALSE)
            statement$evidence <- evidence[
                !duplicated(.get_evidence_keys(evidence))]
        }
        statement
    })
}

#' The key that identifies each evidence entry
#' @param evidence list of INDRA evidence entries
#' @return character vector: the \code{source_hash}, or, without one, the
#' entry as JSON
#' @keywords internal
#' @noRd
.get_evidence_keys <- function(evidence) {
    vapply(evidence, function(entry) {
        if (!is.null(entry$source_hash)) {
            return(paste0("source_hash:", entry$source_hash))
        }
        as.character(jsonlite::toJSON(entry, auto_unbox = TRUE, digits = NA))
    }, character(1))
}

#' Get the evidence counts and sources of statements from CoGEx
#'
#' get_stmts_for_pmids gives only the evidence from the papers asked for,
#' so the totals come from get_stmts_meta_for_stmt_hashes. A failed request
#' warns, and its statements fall back on the evidence from the papers
#' fetched (the evidence entries in each statement's JSON).
#' @param statement_ids statement hashes
#' @param cogex_url base URL of INDRA CoGEx
#' @return named list: hash -> list of \code{evidence_count},
#' \code{source_counts} (JSON string), and \code{belief}
#' @keywords internal
#' @noRd
.fetch_statement_metadata <- function(statement_ids, cogex_url) {
    batches <- .split_into_batches(unique(statement_ids),
                                   INDRA_HASHES_PER_REQUEST)
    metadata <- list()
    for (i in seq_along(batches)) {
        if (i > 1) {
            .pause_between_requests()
        }
        response <- tryCatch(
            .call_indra_cogex_stmts_meta_for_stmt_hashes(batches[[i]],
                                                         cogex_url),
            error = function(e) {
                warning("Could not get the evidence counts of ",
                        length(batches[[i]]), " statement(s); counting their ",
                        "evidence from the papers fetched: ",
                        conditionMessage(e), call. = FALSE)
                list()
            })
        for (record in response) {
            hash <- as.character(record$data$stmt_hash)
            if (length(hash) == 1) {
                metadata[[hash]] <- list(
                    evidence_count = record$data$evidence_count,
                    source_counts = record$data$source_counts,
                    belief = record$data$belief)
            }
        }
    }
    metadata
}
