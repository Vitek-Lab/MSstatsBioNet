#' Network backend classes
#'
#' A backend is a source of prior-knowledge networks, such as INDRA.
#' \code{\link{get_network}()} dispatches on the backend and the query, so
#' each (backend, query) pair has its own method. \code{NetworkBackend} is
#' virtual: create a backend with a constructor such as
#' \code{\link{indra_backend}()}. Other packages can add a backend by
#' extending \code{NetworkBackend} and writing methods for the generics.
#'
#' \code{IndraBackend} queries INDRA CoGEx for networks and grounds names
#' with Gilda, INDRA's grounding service. Curations come from the INDRA
#' database.
#'
#' @slot cogex_url base URL of INDRA CoGEx
#' @slot grounding_url base URL of Gilda
#' @slot curation_url base URL of the INDRA database, which holds the
#'   curations
#'
#' @seealso \code{\link{indra_backend}()}, \code{\link{backend_capabilities}()}
#' @name NetworkBackend-class
#' @aliases NetworkBackend-class IndraBackend-class
#' @importFrom methods setClass setValidity
#' @exportClass NetworkBackend IndraBackend
NULL

setClass("NetworkBackend", representation("VIRTUAL"))

setClass("IndraBackend", contains = "NetworkBackend",
         representation(cogex_url = "character",
                        grounding_url = "character",
                        curation_url = "character"))

setValidity("IndraBackend", function(object) {
    for (slot_name in c("cogex_url", "grounding_url", "curation_url")) {
        url <- methods::slot(object, slot_name)
        if (length(url) != 1 || is.na(url) || !nzchar(url)) {
            return(paste(slot_name, "must be a single non-empty string"))
        }
    }
    TRUE
})

#' Network query classes
#'
#' A query says which question \code{\link{get_network}()} asks of the
#' backend. \code{NetworkQuery} is virtual: create a query with a
#' constructor such as \code{\link{subnetwork_query}()}. See
#' \code{\link{network_queries}} for the questions each query answers.
#'
#' \code{NeighborhoodQuery} and \code{LiteratureExpandedSubnetworkQuery}
#' have the slot \code{measured_only};
#' \code{LiteratureExpandedSubnetworkQuery} also has
#' \code{max_statements_per_pmid}:
#'
#' @slot measured_only \code{TRUE} returns only measured nodes, by keeping
#'   only the statements whose entities are all rows of the entity table;
#'   \code{FALSE} adds the others as latent nodes
#' @slot max_statements_per_pmid papers with more statements than this are
#'   left out of the expansion; \code{Inf} for no limit
#'
#' @seealso \code{\link{network_queries}}
#' @name NetworkQuery-class
#' @aliases NetworkQuery-class SubnetworkQuery-class
#' @aliases NeighborhoodQuery-class LiteratureExpandedSubnetworkQuery-class
#' @exportClass NetworkQuery SubnetworkQuery
#' @exportClass NeighborhoodQuery LiteratureExpandedSubnetworkQuery
NULL

setClass("NetworkQuery", representation("VIRTUAL"))

setClass("SubnetworkQuery", contains = "NetworkQuery")

setClass("NeighborhoodQuery", contains = "NetworkQuery",
         representation(measured_only = "logical"))

setClass("LiteratureExpandedSubnetworkQuery", contains = "NetworkQuery",
         representation(measured_only = "logical",
                        max_statements_per_pmid = "numeric"),
         prototype(max_statements_per_pmid = Inf))

#' Check the measured_only slot of a query
#' @param object a query with a \code{measured_only} slot
#' @return \code{TRUE}, or the problem as a string
#' @keywords internal
#' @noRd
.validate_measured_only <- function(object) {
    value <- object@measured_only
    if (length(value) != 1 || is.na(value)) {
        return("measured_only must be TRUE or FALSE")
    }
    TRUE
}

setValidity("NeighborhoodQuery", .validate_measured_only)

setValidity("LiteratureExpandedSubnetworkQuery", function(object) {
    valid <- .validate_measured_only(object)
    if (!isTRUE(valid)) {
        return(valid)
    }
    limit <- object@max_statements_per_pmid
    if (length(limit) != 1 || is.na(limit) || limit < 1 ||
        (is.finite(limit) && limit != round(limit))) {
        return("max_statements_per_pmid must be NULL or a whole number of at least 1")
    }
    TRUE
})
