#' Render a Cytoscape network visualisation
#'
#' Creates an interactive network diagram powered by Cytoscape.js and the dagre
#' layout algorithm.  Nodes can carry log fold-change (logFC) values which are
#' mapped to a blue-grey-red colour gradient.  PTM (post-translational
#' modification) site information is shown as small satellite nodes and edge
#' overlaps are surfaced as hover tooltips.
#'
#' @param nodes       Data frame with at minimum an \code{id} column.  Optional
#'                    columns: \code{logFC} (numeric), \code{entity_name}
#'                    (character; may be semicolon-joined for multi-grounded
#'                    rows), \code{entity_id} (character), \code{site}
#'                    (character, underscore-separated PTM site list), and
#'                    the node status columns of \code{\link{validate_network}()}:
#'                    \code{entity_type} sets the node shape (e.g. a hexagon
#'                    for \code{"metabolite"}); \code{measured = FALSE} draws a
#'                    node with no fill and a grey border ("not in input
#'                    data"). A node
#'                    with an \code{NA} \code{logFC} has no fill. A protein
#'                    with \code{site} rows takes its colour from its row
#'                    with no \code{site}; without one, only its sites are
#'                    coloured. Missing status columns count as \code{TRUE}.
#'                    \code{node_role} sets the border: solid when
#'                    \code{"passed_cutoffs"} is one of the node's
#'                    \code{";"}-joined roles, dashed otherwise (e.g.
#'                    \code{"one_condition_missing"} or
#'                    \code{"user_added"}). PTM site nodes take the
#'                    border from their own row's role. A protein with
#'                    only \code{site} rows has no role of its own and
#'                    draws dashed. A missing column draws every border
#'                    solid, and an \code{NA} role draws a solid border.
#' @param edges       Data frame with columns \code{source}, \code{target},
#'                    \code{interaction}.  Optional: \code{directed} (an
#'                    edge with \code{FALSE} has no arrow and is drawn once
#'                    for both directions; without the column, \code{Complex}
#'                    and \code{Association} edges are undirected),
#'                    \code{site}, \code{evidence_url}, opened when an edge is
#'                    clicked.
#' @param displayLabelType \code{"id"} (default) or \code{"entity_name"}:
#'                    which column is used as the visible node label.
#'                    \code{"entityName"} is deprecated and is treated as
#'                    \code{"entity_name"} with a warning.
#' @param nodeFontSize Font size (px) for node labels.  Default \code{12}.
#' @param layoutOptions Named list of dagre layout options to override the
#'                    defaults (e.g. \code{list(rankDir = "LR")}).
#' @param width,height Widget dimensions passed to
#'                    \code{\link[htmlwidgets]{createWidget}}.
#' @param elementId   Optional explicit HTML element id.
#'
#' @return An \code{htmlwidget} object that renders in R Markdown, Shiny, or
#'   the RStudio Viewer pane. Its \emph{Export PNG} button saves the
#'   network and, outside R Markdown, the legend. In R Markdown documents the
#'   widget leaves out the library that draws the legend image (html2canvas,
#'   about 200 KB) to keep the rendered HTML small, so the button saves only
#'   the network there.
#'
#' @examples
#' \dontrun{
#' nodes <- data.frame(
#'   id    = c("TP53", "MDM2", "CDKN1A"),
#'   logFC  = c(1.5, -0.8, 2.1),
#'   stringsAsFactors = FALSE
#' )
#' edges <- data.frame(
#'   source      = c("TP53",  "MDM2"),
#'   target      = c("MDM2",  "TP53"),
#'   interaction = c("Activation", "Inhibition"),
#'   stringsAsFactors = FALSE
#' )
#' cytoscapeNetwork(nodes, edges)
#' }
#'
#' @importFrom htmlwidgets createWidget
#' @importFrom htmltools htmlDependency
#' @importFrom grDevices colorRamp rgb
#' @export
cytoscapeNetwork <- function(nodes,
                             edges         = data.frame(),
                             displayLabelType = "id",
                             nodeFontSize  = 12,
                             layoutOptions = NULL,
                             width         = NULL,
                             height        = NULL,
                             elementId     = NULL) {
    
    # Validate inputs
    if (!is.data.frame(nodes) || !("id" %in% names(nodes))) {
        stop("`nodes` must be a data frame with at least an `id` column.")
    }
    if (!is.data.frame(edges)) {
        stop("`edges` must be a data frame.")
    }
    required_edge_cols <- c("source", "target", "interaction")
    if (nrow(edges) > 0 && !all(required_edge_cols %in% names(edges))) {
        stop("`edges` must contain columns: source, target, interaction.")
    }
    
    # Build layout config
    default_layout <- list(
        name          = "dagre",
        rankDir       = "TB",
        animate       = TRUE,
        fit           = TRUE,
        padding       = 30,
        spacingFactor = 1.5,
        nodeSep       = 50,
        edgeSep       = 20,
        rankSep       = 80
    )
    layout <- default_layout
    if (!is.null(layoutOptions)) {
        for (nm in names(layoutOptions)) layout[[nm]] <- layoutOptions[[nm]]
    }
    
    displayLabelType <- .resolve_display_label_type(displayLabelType)

    # Build element list
    elements <- .buildElements(nodes, edges, displayLabelType)
    
    # Package everything for the JS side
    x <- list(
        elements       = elements,
        layout         = layout,
        node_font_size = nodeFontSize
    )
    
    htmlwidgets::createWidget(
        name      = "cytoscapeNetwork",
        x         = x,
        width     = width,
        height    = height,
        package   = "MSstatsBioNet",
        elementId = elementId,
        dependencies = .html2canvas_dependency()
    )
}


# ── Shiny helpers ───────────────────────────────────────────────────────────

#' Shiny output binding for cytoscapeNetwork
#'
#' Creates a Shiny output binding for a Cytoscape network visualization, allowing
#' the network to be rendered within Shiny applications.
#'
#' @return A Shiny output binding for a Cytoscape network visualization.
#'
#' @examples
#' \dontrun{
#' library(shiny)
#' 
#' ui <- fluidPage(
#'   cytoscapeNetworkOutput("cytoNetwork")
#' )
#' 
#' server <- function(input, output, session) {
#'   output$cytoNetwork <- renderCytoscapeNetwork({
#'     nodes <- data.frame(
#'       id = c("TP53", "MDM2", "CDKN1A"),
#'       logFC  = c(1.5, -0.8, 2.1),
#'       stringsAsFactors = FALSE
#'     )
#'     edges <- data.frame(
#'       source = c("TP53", "MDM2"),
#'       target = c("MDM2", "TP53"),
#'       interaction = c("Activation", "Inhibition"),
#'       stringsAsFactors = FALSE
#'     )
#'     cytoscapeNetwork(nodes, edges)
#'   })
#' }
#' 
#' shinyApp(ui, server)
#' }
#'
#' @importFrom htmlwidgets shinyWidgetOutput
#' @inheritParams htmlwidgets::shinyWidgetOutput
#' @export
cytoscapeNetworkOutput <- function(outputId,
                                   width  = "100%",
                                   height = "500px") {
    htmlwidgets::shinyWidgetOutput(
        outputId = outputId,
        name     = "cytoscapeNetwork",
        width    = width,
        height   = height,
        package  = "MSstatsBioNet"
    )
}

#' Render a Cytoscape network in a Shiny application.
#' This function is used to render a Cytoscape network visualization within a Shiny application.
#' 
#' @importFrom htmlwidgets shinyRenderWidget createWidget
#' @inheritParams htmlwidgets::shinyRenderWidget
#'
#' @return A rendered Cytoscape network widget for use in Shiny applications.
#'
#' @examples
#' \dontrun{
#' library(shiny)
#' library(MSstatsBioNet)
#'
#' ui <- fluidPage(
#'   cytoscapeNetworkOutput("cytoNetwork")
#' )
#'
#' server <- function(input, output, session) {
#'   output$cytoNetwork <- renderCytoscapeNetwork({
#'     nodes <- data.frame(
#'       id    = c("TP53", "MDM2", "CDKN1A"),
#'       logFC  = c(1.5, -0.8, 2.1),
#'       stringsAsFactors = FALSE
#'     )
#'     edges <- data.frame(
#'       source      = c("TP53",  "MDM2"),
#'       target      = c("MDM2",  "TP53"),
#'       interaction = c("Activation", "Inhibition"),
#'       stringsAsFactors = FALSE
#'     )
#'     cytoscapeNetwork(nodes, edges)
#'   })
#' }
#'
#' shinyApp(ui, server)
#' }
#' @export
renderCytoscapeNetwork <- function(expr, env = parent.frame()) {
    expr <- substitute(expr)
    htmlwidgets::shinyRenderWidget(
        expr    = expr,
        outputFunction = cytoscapeNetworkOutput,
        env     = env,
        quoted  = TRUE
    )
}