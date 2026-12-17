# General-purpose internal helpers, not tied to a backend or query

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
