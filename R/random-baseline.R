#' Compare a subnetwork with random sets of entities of the same size
#'
#' Asks whether the selected entities are more connected than random sets
#' of the same size. Draws \code{n_samples} sets of N rows of
#' \code{entities} at random, where N is the number of rows with
#' \code{included_in_query = TRUE}, gets the subnetwork of each set, and
#' computes three metrics for each. Plot their histograms and compare the
#' observed values with the random mean and standard deviation.
#'
#' Sets are drawn uniformly, without replacement, from every row of
#' \code{entities} that has a grounding and an INDRA name, whether or not
#' it was selected. \code{entities} is the background: pass the list of
#' proteins the random sets should come from.
#'
#' The metrics, for the edges of the subnetwork:
#' \describe{
#'   \item{\code{n_edges}}{the number of edge rows. Two entities linked by
#'     statements of several types or sites count once per edge row. An
#'     undirected statement (e.g. Complex), which the subnetwork returns
#'     once per direction with the same \code{statement_id}, counts once,
#'     here and in the other metrics and strengths.}
#'   \item{\code{total_evidence}}{the sum of \code{evidence_count}.}
#'   \item{\code{normalized_evidence}}{the sum, over edge rows, of
#'     \eqn{e_{uv} / \sqrt{s_u s_v}}, where \eqn{e_{uv}} is the edge's
#'     \code{evidence_count} and \eqn{s_u} is the strength of entity u: the
#'     total evidence of its edges to the rows of \code{entities}, from
#'     \code{\link{neighborhood_query}(measured_only = TRUE)}. An edge
#'     scores near 1 when it holds most of the evidence of both of its
#'     entities, and near 0 when it is one of many edges of a
#'     well-studied entity such as TP53, so this metric does not grow just
#'     because a set holds well-studied entities.}
#' }
#' The strength of an entity is at least the evidence of its edges in the
#' subnetwork, so each term is at most 1 even when the two INDRA endpoints
#' count evidence differently.
#'
#' The observed values come from \code{network}, with the same strengths.
#' The random subnetworks use the filters \code{network} was retrieved with
#' (\code{interaction_types}, \code{min_evidence}, \code{min_confidence},
#' \code{evidence_sources}, read from \code{network$provenance}), so
#' observed and random values are comparable.
#'
#' Meant for small selections: N must be from 2 to 15. Each random set is
#' one subnetwork request, and each entity drawn is one neighborhood
#' request the first time it is drawn (a few seconds for a well-studied
#' protein), so 100 samples can take several minutes. Draws use R's random
#' number generator: call \code{set.seed()} first to repeat them.
#'
#' @param backend a network backend that supports
#' \code{\link{subnetwork_query}()} and \code{\link{neighborhood_query}()},
#' such as \code{\link{indra_backend}()}
#' @param entities entity table from \code{\link{convert_ids}()} and
#' \code{\link{select_entities}()}, the one \code{network} was retrieved
#' with. Its selected rows set N, and all its grounded rows are drawn from.
#' @param network the observed network, from
#' \code{get_network(backend, entities, subnetwork_query())}, with its
#' \code{provenance}. It must not use \code{include_entities}.
#' @param n_samples number of random sets to draw
#' @return a list with
#' \describe{
#'   \item{\code{samples}}{one row per random set: \code{sample}, the
#'     \code{entities} drawn (row \code{id}s joined by \code{";"}), and the
#'     three metrics.}
#'   \item{\code{observed}}{one row with the selected \code{entities} and
#'     the metrics of \code{network}.}
#'   \item{\code{summary}}{one row per metric: \code{observed}, the random
#'     \code{mean} and \code{sd}, \code{z_score}
#'     (\code{(observed - mean) / sd}), and \code{empirical_p}, the share of
#'     random sets at least as high as observed, as
#'     \code{(1 + count) / (1 + n_samples)}.}
#' }
#' @seealso \code{\link{get_network}()}, \code{\link{network_queries}}
#' @export
#' @examples
#' \donttest{
#' input <- data.frame(
#'     Protein = c("CHEK1", "RPA1", "RPA2", "RPA3", "ATR", "TP53", "MDM2"),
#'     log2FC = c(2, 1.5, 1.8, 0.4, 0.1, 0.2, -0.3),
#'     adj.pvalue = c(0.001, 0.01, 0.02, 0.6, 0.7, 0.5, 0.4))
#' indra <- indra_backend()
#' entities <- prepare_entities(input, entity_type = "protein",
#'                              id_type = "hgnc_symbol")
#' entities <- convert_ids(indra, entities)
#' entities <- select_entities(entities, pvalue_cutoff = 0.05)
#' network <- get_network(indra, entities, subnetwork_query())
#' set.seed(1)
#' baseline <- random_subnetwork_baseline(indra, entities, network,
#'                                        n_samples = 10)
#' baseline$summary
#' hist(baseline$samples$normalized_evidence,
#'      main = "Random sets", xlab = "Normalized evidence")
#' abline(v = baseline$observed$normalized_evidence, col = "red")
#' }
random_subnetwork_baseline <- function(backend, entities, network,
                                       n_samples = 100) {
    .validate_entities(entities)
    .check_baseline_n_samples(n_samples)
    filters <- .baseline_filters(network)
    selected_rows <- which(entities$included_in_query %in% TRUE)
    n_selected <- length(selected_rows)
    pool <- .baseline_pool(entities, n_selected)
    message("Drawing ", n_samples, " random sets of ", n_selected,
            " entities from ", length(pool), " rows of entities: one ",
            "subnetwork request per set, and one neighborhood request per ",
            "distinct entity drawn.")

    strength_cache <- new.env(parent = emptyenv())
    get_strength <- function(rows) {
        for (row in rows) {
            key <- entities$id[row]
            if (!exists(key, envir = strength_cache, inherits = FALSE)) {
                assign(key, .fetch_entity_strength(backend, entities, row,
                                                   filters),
                       envir = strength_cache)
            }
        }
        strength <- vapply(entities$id[rows], get, numeric(1),
                           envir = strength_cache, inherits = FALSE)
        .strength_by_node(strength, .get_node_ids(entities)[rows])
    }

    observed <- .baseline_metrics(
        .drop_reverse_duplicate_edges(network$edges),
        get_strength(selected_rows))
    observed <- cbind(
        data.frame(entities = paste(entities$id[selected_rows],
                                    collapse = ";"),
                   stringsAsFactors = FALSE),
        observed)

    samples <- vector("list", n_samples)
    for (i in seq_len(n_samples)) {
        rows <- pool[sample.int(length(pool), n_selected)]
        edges <- .fetch_sample_edges(backend, entities, rows, filters)
        samples[[i]] <- cbind(
            data.frame(sample = i,
                       entities = paste(entities$id[rows], collapse = ";"),
                       stringsAsFactors = FALSE),
            .baseline_metrics(edges, get_strength(rows)))
        if (i %% 10 == 0 && i < n_samples) {
            message("Drew ", i, " of ", n_samples, " random sets.")
        }
    }
    samples <- do.call(rbind, samples)
    list(samples = samples, observed = observed,
         summary = .summarize_baseline(samples, observed))
}

#' Most rows with included_in_query = TRUE that a small query takes
#' @keywords internal
#' @noRd
SMALL_QUERY_MAX_SELECTED <- 15L

#' Metrics of a random baseline
#' @keywords internal
#' @noRd
BASELINE_METRICS <- c("n_edges", "total_evidence", "normalized_evidence")

#' Check n_samples of random_subnetwork_baseline()
#' @keywords internal
#' @noRd
.check_baseline_n_samples <- function(n_samples) {
    if (!is.numeric(n_samples) || length(n_samples) != 1 ||
        is.na(n_samples) || n_samples < 1 || n_samples %% 1 != 0) {
        stop("n_samples must be a whole number of at least 1", call. = FALSE)
    }
    invisible(NULL)
}

#' The filters a subnetwork was retrieved with
#'
#' Read from its provenance, so that the random subnetworks use the same.
#' @param network observed network
#' @return list of \code{interaction_types}, \code{min_evidence},
#' \code{min_confidence}, and \code{evidence_sources}
#' @keywords internal
#' @noRd
.baseline_filters <- function(network) {
    provenance <- network$provenance
    if (!is.data.frame(provenance) || nrow(provenance) != 1 ||
        !identical(provenance$query_type, "subnetwork")) {
        stop("network must be one subnetwork from get_network(backend, ",
             "entities, subnetwork_query()), with its provenance, so that ",
             "the random sets use the same filters.", call. = FALSE)
    }
    parameters <- jsonlite::fromJSON(provenance$parameters)
    if (length(parameters$include_entities) > 0) {
        stop("network was retrieved with include_entities, which random ",
             "sets can't reproduce. Retrieve it without include_entities.",
             call. = FALSE)
    }
    min_evidence <- parameters$min_evidence
    list(interaction_types = parameters$interaction_types,
         min_evidence = if (is.null(min_evidence)) 1 else min_evidence,
         min_confidence = parameters$min_confidence,
         evidence_sources = parameters$evidence_sources)
}

#' The rows random sets are drawn from
#'
#' Every row with a grounding and an INDRA name, which the subnetwork and
#' neighborhood queries need.
#' @param entities entity table
#' @param n_selected number of selected rows, the size of each set
#' @return integer vector of row numbers
#' @keywords internal
#' @noRd
.baseline_pool <- function(entities, n_selected) {
    if (n_selected < 2 || n_selected > SMALL_QUERY_MAX_SELECTED) {
        stop("random_subnetwork_baseline() is meant for small selections ",
             "for now: it takes from 2 to ", SMALL_QUERY_MAX_SELECTED,
             " selected entities, and ", n_selected, " rows of entities ",
             "have included_in_query = TRUE.", call. = FALSE)
    }
    pool <- which(!is.na(entities$namespace) & !is.na(entities$entity_id) &
                      !is.na(entities$entity_name))
    if (length(pool) < n_selected) {
        stop("Only ", length(pool), " rows of entities have a grounding and ",
             "an INDRA name, fewer than the ", n_selected,
             " selected entities in each set. Run convert_ids() first.",
             call. = FALSE)
    }
    pool
}

#' The strength of one entity row
#'
#' The total evidence of the edges between the row and the rows of
#' \code{entities}, from its neighborhood.
#' @param backend network backend
#' @param entities entity table
#' @param row row number
#' @param filters from \code{.baseline_filters()}
#' @return numeric
#' @keywords internal
#' @noRd
.fetch_entity_strength <- function(backend, entities, row, filters) {
    entities$included_in_query <- seq_len(nrow(entities)) == row
    edges <- .fetch_baseline_edges(backend, entities,
                                   neighborhood_query(measured_only = TRUE),
                                   filters)
    node_id <- .get_node_ids(entities)[row]
    touches <- edges$source == node_id | edges$target == node_id
    sum(as.numeric(edges$evidence_count[touches]))
}

#' The subnetwork edges of a random set of rows
#' @param backend network backend
#' @param entities entity table
#' @param rows row numbers of the set
#' @param filters from \code{.baseline_filters()}
#' @return edge table
#' @keywords internal
#' @noRd
.fetch_sample_edges <- function(backend, entities, rows, filters) {
    entities$included_in_query <- seq_len(nrow(entities)) %in% rows
    .fetch_baseline_edges(backend, entities, subnetwork_query(), filters)
}

#' The edges of one query of a random baseline, without its messages
#'
#' The reverse copies of undirected statements are dropped
#' (\code{.drop_reverse_duplicate_edges()}).
#' Most random sets drawn from a large entity table have no edges, and
#' get_network() stops when none remain, so that error gives an empty edge
#' table here. Other errors (e.g. a failed request) still stop.
#' @keywords internal
#' @noRd
.fetch_baseline_edges <- function(backend, entities, query, filters) {
    tryCatch({
        network <- suppressMessages(get_network(
            backend, entities, query,
            interaction_types = filters$interaction_types,
            min_evidence = filters$min_evidence,
            min_confidence = filters$min_confidence,
            evidence_sources = filters$evidence_sources))
        .drop_reverse_duplicate_edges(network$edges)
    }, error = function(condition) {
        if (!grepl(NO_EDGES_ERROR, conditionMessage(condition),
                   fixed = TRUE)) {
            stop(condition)
        }
        data.frame(source = character(0), target = character(0),
                   evidence_count = integer(0), stringsAsFactors = FALSE)
    })
}

#' Drop the reverse copy of each undirected statement
#'
#' The subnetwork query returns an undirected statement (e.g. Complex) as
#' two rows, one per direction, with the same \code{statement_id}. Counting
#' both would count one statement twice, so one row is kept per statement
#' and unordered pair of endpoints. Directed rows, and undirected rows of
#' different statements, are all kept.
#' @param edges edge table
#' @return \code{edges} without the reverse copies
#' @keywords internal
#' @noRd
.drop_reverse_duplicate_edges <- function(edges) {
    if (is.null(edges) || nrow(edges) == 0 ||
        !all(c("directed", "statement_id") %in% colnames(edges))) {
        return(edges)
    }
    undirected <- edges$directed %in% FALSE
    key <- paste(pmin(edges$source, edges$target),
                 pmax(edges$source, edges$target),
                 edges$statement_id, sep = "\r")
    edges[!(undirected & duplicated(ifelse(undirected, key, NA_character_),
                                    incomparables = NA)), , drop = FALSE]
}

#' Start of the error get_network() gives when no edges remain
#' @keywords internal
#' @noRd
NO_EDGES_ERROR <- "No edges remain after applying filters"

#' Strength by node ID
#'
#' Rows drawn on one node (PTM sites of a protein) share its strength: the
#' highest of theirs.
#' @param strength numeric, one per row
#' @param node_ids character, one per row
#' @return numeric named by node ID
#' @keywords internal
#' @noRd
.strength_by_node <- function(strength, node_ids) {
    if (length(strength) == 0) {
        return(stats::setNames(numeric(0), character(0)))
    }
    by_node <- tapply(unname(strength), node_ids, max)
    stats::setNames(as.numeric(by_node), names(by_node))
}

#' The baseline metrics of an edge table
#'
#' The strength of each node is raised to at least the evidence of its edges
#' in the table, so each normalized term is at most 1.
#' @param edges edge table
#' @param strength numeric named by node ID, from \code{.strength_by_node()}
#' @return one-row data frame of \code{BASELINE_METRICS}
#' @keywords internal
#' @noRd
.baseline_metrics <- function(edges, strength) {
    if (is.null(edges) || nrow(edges) == 0) {
        return(data.frame(n_edges = 0L, total_evidence = 0,
                          normalized_evidence = 0))
    }
    evidence <- as.numeric(edges$evidence_count)
    node_ids <- unique(c(edges$source, edges$target))
    edge_strength <- vapply(node_ids, function(node_id) {
        sum(evidence[edges$source == node_id | edges$target == node_id])
    }, numeric(1))
    node_strength <- unname(strength[node_ids])
    node_strength[is.na(node_strength)] <- 0
    node_strength <- stats::setNames(pmax(node_strength, edge_strength),
                                     node_ids)
    specificity <- evidence / sqrt(node_strength[edges$source] *
                                       node_strength[edges$target])
    data.frame(n_edges = nrow(edges), total_evidence = sum(evidence),
               normalized_evidence = sum(specificity))
}

#' Summary of a random baseline
#' @param samples per-sample metrics
#' @param observed one-row data frame of the observed metrics
#' @return one row per metric
#' @keywords internal
#' @noRd
.summarize_baseline <- function(samples, observed) {
    rows <- lapply(BASELINE_METRICS, function(metric) {
        random <- as.numeric(samples[[metric]])
        observed_value <- as.numeric(observed[[metric]])
        random_mean <- mean(random)
        random_sd <- if (length(random) > 1) stats::sd(random) else NA_real_
        z_score <- if (is.na(random_sd) || random_sd == 0) NA_real_ else
            (observed_value - random_mean) / random_sd
        data.frame(metric = metric, observed = observed_value,
                   mean = random_mean, sd = random_sd, z_score = z_score,
                   empirical_p = (1 + sum(random >= observed_value)) /
                       (1 + length(random)),
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}
