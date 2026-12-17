#' Questions you can ask of a network backend
#'
#' Each query constructor asks one question of a backend. Pass the query to
#' \code{\link{get_network}()}. Every query returns the same \code{nodes}
#' and \code{edges} tables (see \code{\link{validate_network}()}), so
#' visualization and filtering work the same whichever question produced
#' the network. The \code{query_type} column of \code{edges} names the
#' query, without \code{_query}.
#'
#' \tabular{llll}{
#'   \strong{Constructor} \tab \strong{Question} \tab
#'   \strong{Nodes added} \tab \strong{\code{query_type}} \cr
#'   \code{\link{subnetwork_query}()} \tab How are my selected entities
#'   connected to each other, with no other nodes added? \tab none, other
#'   than \code{include_entities} \tab \code{"subnetwork"} \cr
#'   \code{\link{neighborhood_query}()} \tab Which entities are directly
#'   linked to each selected entity? \tab entities of the input that were
#'   not selected (\code{node_role = "neighbor"}), and
#'   \code{include_entities} \tab
#'   \code{"neighborhood"} \cr
#'   \code{\link{literature_expanded_subnetwork_query}()} \tab How are my
#'   selected entities connected, and what else do the papers behind those
#'   connections link? \tab entities of the input that were not selected
#'   (\code{node_role = "literature_neighbor"}) \tab
#'   \code{"literature_expanded_subnetwork"} \cr
#' }
#'
#' \code{neighborhood_query()} and
#' \code{literature_expanded_subnetwork_query()} both recover entities that
#' were measured but missed the cutoffs, such as a complex member whose
#' change was not significant. By default they add no entity outside the
#' input (\code{measured_only = TRUE}).
#' \code{literature_expanded_subnetwork_query()} is meant for small lists:
#' for now it stops when more than 15 rows of the entity table are
#' selected.
#'
#' More queries (shared regulators, regulator enrichment, paths, and
#' others) are planned. \code{backend_capabilities(backend)$query_types} lists the
#' ones a backend supports.
#'
#' @section Glossary:
#' \describe{
#'   \item{entity}{One row of the entity table from
#'     \code{\link{prepare_entities}()}: one analyte of the input, such as a
#'     protein, a PTM site, or a metabolite.}
#'   \item{selected}{An entity with \code{included_in_query = TRUE}, set by
#'     \code{\link{select_entities}()}: it passed the cutoffs, or was forced
#'     in. Only selected entities are sent to the backend.}
#'   \item{in the input (\code{measured})}{A node that matches a row of the
#'     entity table, whether or not it was selected. It carries that row's
#'     statistics.}
#'   \item{latent}{A node that matches no row of the entity table, such as
#'     an entity added through \code{include_entities}. It has
#'     \code{measured = FALSE} and \code{NA} statistics. It may still have
#'     been measured in another experiment, or filtered out before the
#'     entity table was built.}
#'   \item{grounding}{A \code{"namespace:identifier"} pair that names an
#'     entity in a backend, such as \code{"HGNC:11998"} (TP53).}
#'   \item{neighbor}{A node of the input that was not selected, but that
#'     \code{neighborhood_query()} (\code{"neighbor"}) or
#'     \code{literature_expanded_subnetwork_query()}
#'     (\code{"literature_neighbor"}) found linked to the selected
#'     entities. It has \code{measured = TRUE},
#'     \code{included_in_query = FALSE}, and its own statistics.}
#' }
#'
#' @seealso \code{\link{get_network}()}, \code{\link{backend_capabilities}()}
#' @name network_queries
#' @aliases network_queries
NULL

#' How are my selected entities connected to each other?
#'
#' Asks which edges connect the selected entities directly, with no other
#' nodes added. Only entities passed to \code{get_network()} as
#' \code{include_entities} are added.
#'
#' Uses the rows of \code{entities} with \code{included_in_query = TRUE}.
#' Each node the backend returns is matched against all rows, so that it
#' carries its statistics. Edges get \code{query_type = "subnetwork"}.
#' For INDRA, the query goes to CoGEx \code{indra_subnetwork_relations}, and
#' takes fewer than 400 groundings
#' (\code{backend_capabilities(indra_backend())$max_nodes}).
#'
#' @return a \code{SubnetworkQuery} object, to pass to
#' \code{\link{get_network}()}
#' @seealso \code{\link{network_queries}} for the other questions
#' @importFrom methods new
#' @export
#' @examples
#' subnetwork_query()
subnetwork_query <- function() {
    new("SubnetworkQuery")
}

#' Which entities are directly linked to each selected entity?
#'
#' Asks INDRA for every statement about each selected entity, and returns
#' the entities those statements link it to. Use it to recover entities that
#' were measured but missed the cutoffs and are linked to the hits, such as
#' a member of a complex whose change was not significant.
#'
#' To ask for the neighbors of proteins you did not measure, pass them to
#' \code{get_network()} as \code{include_entities} (HGNC groundings such as
#' \code{"HGNC:1925"}, for now). They are queried along with the selected
#' rows; deselect every row to query them alone. With
#' \code{measured_only = TRUE}, the network then holds their neighbors in
#' your data, with their statistics. An added entity that is not in the
#' input is a latent node (\code{measured = FALSE}) with
#' \code{node_role = "user_added"}, named by INDRA; one that is a row of
#' \code{entities} is selected, as with
#' \code{\link{select_entities}(force_include = )}.
#'
#' For INDRA, each selected entity is one request to CoGEx
#' \code{get_statements}, which asks for all of its statements: a few
#' seconds each for a well-studied protein. The number of selected entities
#' is not limited. The entity
#' is sent by its INDRA name (\code{entity_name} from
#' \code{\link{convert_ids}()}), so \code{get_network()} stops when a
#' selected row has none. Statements are kept only when one of their
#' entities carries the selected row's grounding, so a statement about
#' another entity with the same name is dropped. A statement returned for
#' several selected entities is counted once.
#'
#' Nodes that are rows of \code{entities} but were not selected get
#' \code{measured = TRUE}, \code{included_in_query = FALSE}, their own
#' statistics, and \code{node_role = "neighbor"}. Edges get
#' \code{query_type = "neighborhood"}.
#'
#' Every statement keeps its own edge (a Complex gives one per member pair):
#' unlike the other queries, statements with the same entities, type, and
#' site are not merged into one edge, so statements that differ only in
#' entity state (e.g. a mutated enzyme) each show. A statement with only a
#' residue or only a position has that as its \code{site} (e.g. \code{"S"}
#' or \code{"345"}).
#'
#' @param measured_only \code{TRUE} (default) returns only measured nodes:
#' it keeps only the statements whose entities all match a row of
#' \code{entities} (all rows, not only the selected ones) or an
#' \code{include_entities} grounding, by namespace and identifier, so a
#' biological process such as cell cycle is dropped.
#' \code{FALSE} keeps the others too, as latent nodes
#' (\code{measured = FALSE}). A message counts the dropped statements.
#' @return a \code{NeighborhoodQuery} object, to pass to
#' \code{\link{get_network}()}
#' @seealso \code{\link{network_queries}} for the other questions,
#' \code{\link{literature_expanded_subnetwork_query}()}
#' @importFrom methods new
#' @export
#' @examples
#' neighborhood_query()
#' \donttest{
#' input <- data.frame(Protein = c("CHEK1", "RPA1", "RPA2", "RPA3"),
#'                     log2FC = c(2, 1.5, 1.8, 0.4),
#'                     adj.pvalue = c(0.001, 0.01, 0.02, 0.6))
#' indra <- indra_backend()
#' entities <- prepare_entities(input, entity_type = "protein",
#'                              id_type = "hgnc_symbol")
#' entities <- convert_ids(indra, entities)
#' entities <- select_entities(entities, pvalue_cutoff = 0.05)
#' network <- get_network(indra, entities, neighborhood_query())
#' network$nodes[, c("id", "included_in_query", "node_role")]
#' # The neighbors in the data of ATR, which was not measured
#' entities$included_in_query <- FALSE
#' atr <- get_network(indra, entities, neighborhood_query(),
#'                    include_entities = "HGNC:882")
#' atr$nodes[, c("id", "measured", "node_role")]
#' }
neighborhood_query <- function(measured_only = TRUE) {
    new("NeighborhoodQuery", measured_only = measured_only)
}

#' How are my selected entities connected, and what else do the papers
#' behind those connections link?
#'
#' Gets the subnetwork of the selected entities, as
#' \code{\link{subnetwork_query}()} does, then fetches every statement from
#' the papers (PubMed IDs) behind its edges and adds them. Use it to recover
#' entities that were measured but missed the cutoffs and were studied with
#' the hits, such as the other members of a complex.
#'
#' Meant for small lists: for now \code{get_network()} stops when more than
#' 15 rows of \code{entities} have \code{included_in_query = TRUE}
#' (\code{passed_cutoffs} and \code{user_added} rows both count), before it
#' sends any request. Tighten the cutoffs of
#' \code{\link{select_entities}()} to select fewer. The number of papers is
#' not capped, and a high-throughput paper can hold many thousands of
#' statements, so the query can take minutes.
#'
#' The expansion is one round: the papers come from the subnetwork edges
#' (after the \code{get_network()} filters) only, not from the added edges.
#' For INDRA, the PubMed IDs come from CoGEx \code{get_pmids_for_stmt_hashes},
#' the statements from \code{get_stmts_for_pmids} (one request per paper; a
#' paper whose request fails is skipped with a warning), and the evidence
#' counts of the added statements from \code{get_stmts_meta_for_stmt_hashes}.
#' A message gives the number of papers and of added edges.
#'
#' \code{max_statements_per_pmid} leaves out papers with many statements,
#' such as high-throughput screens, whose statements are seldom about the
#' hits in particular. A paper is left out when CoGEx has more statements
#' from it than the limit. The count includes statements that
#' \code{measured_only} would drop for being outside the input. The paper
#' is still fetched (the count comes with its
#' statements), and a message lists the papers left out. Edges of the
#' subnetwork itself are kept, whatever their papers. A limit can also lose
#' entities that only high-throughput papers link to the hits: for the
#' UTP-B complex, WDR3 was recovered only with no limit.
#'
#' Nodes that are rows of \code{entities} but were not selected get
#' \code{measured = TRUE}, \code{included_in_query = FALSE}, their own
#' statistics, and \code{node_role = "literature_neighbor"}. All edges get
#' \code{query_type = "literature_expanded_subnetwork"}, so they join to
#' the network's \code{provenance} row, and the logical edge column
#' \code{literature_expansion} is \code{FALSE} for the subnetwork edges and
#' \code{TRUE} for the added ones.
#'
#' \code{include_entities} is added to the subnetwork, as in
#' \code{subnetwork_query()}. An added entity that is a row of
#' \code{entities} is selected, as with
#' \code{select_entities(force_include = )}: it gets
#' \code{node_role = "user_added"} and counts toward the limit of 15. One
#' that is not in the input is a latent node (\code{measured = FALSE}) with
#' \code{included_in_query = TRUE} and \code{node_role = "user_added"},
#' and \code{measured_only = TRUE} keeps the papers' statements about it.
#'
#' @inheritParams neighborhood_query
#' @param max_statements_per_pmid \code{NULL} (the default) for no limit,
#' or the most statements a paper can have for its statements to be added,
#' e.g. \code{20}: a paper with 25 statements is left out.
#' @return a \code{LiteratureExpandedSubnetworkQuery} object, to pass to
#' \code{\link{get_network}()}
#' @seealso \code{\link{network_queries}} for the other questions,
#' \code{\link{neighborhood_query}()}
#' @importFrom methods new
#' @export
#' @examples
#' literature_expanded_subnetwork_query()
#' literature_expanded_subnetwork_query(max_statements_per_pmid = 20)
#' \donttest{
#' input <- data.frame(Protein = c("CHEK1", "RPA1", "RPA2", "RPA3"),
#'                     log2FC = c(2, 1.5, 1.8, 0.4),
#'                     adj.pvalue = c(0.001, 0.01, 0.02, 0.6))
#' indra <- indra_backend()
#' entities <- prepare_entities(input, entity_type = "protein",
#'                              id_type = "hgnc_symbol")
#' entities <- convert_ids(indra, entities)
#' entities <- select_entities(entities, pvalue_cutoff = 0.05)
#' network <- get_network(indra, entities,
#'                        literature_expanded_subnetwork_query())
#' table(network$edges$literature_expansion)
#' # Leave out papers with more than 20 statements
#' network <- get_network(indra, entities,
#'                        literature_expanded_subnetwork_query(
#'                            max_statements_per_pmid = 20))
#' }
literature_expanded_subnetwork_query <- function(measured_only = TRUE,
                                                 max_statements_per_pmid = NULL) {
    if (is.null(max_statements_per_pmid)) {
        max_statements_per_pmid <- Inf
    }
    if (!is.numeric(max_statements_per_pmid)) {
        stop("max_statements_per_pmid must be NULL or a whole number of ",
             "at least 1", call. = FALSE)
    }
    new("LiteratureExpandedSubnetworkQuery",
        measured_only = measured_only,
        max_statements_per_pmid = as.numeric(max_statements_per_pmid))
}
