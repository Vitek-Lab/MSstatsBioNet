# =============================================================================
# MOCK DATA
# =============================================================================

create_mock_nodes <- function() {
    data.frame(
        id          = c("P53_HUMAN", "MDM2_HUMAN", "ATM_HUMAN", "BRCA1_HUMAN"),
        logFC       = c(2.5, -1.8, 1.2, -2.1),
        pvalue      = c(0.001, 0.02, 0.03, 0.005),
        entity_name = c("TP53", "MDM2", "ATM", "BRCA1"),
        stringsAsFactors = FALSE
    )
}

create_mock_nodes_ptm <- function() {
    data.frame(
        id          = c("P53_HUMAN", "MDM2_HUMAN"),
        logFC       = c(2.5, -1.8),
        entity_name = c("TP53", "MDM2"),
        site        = c(NA, "S15_S20"),
        stringsAsFactors = FALSE
    )
}

create_mock_edges <- function() {
    data.frame(
        source      = c("P53_HUMAN", "MDM2_HUMAN", "ATM_HUMAN", "P53_HUMAN", "BRCA1_HUMAN"),
        target      = c("MDM2_HUMAN", "P53_HUMAN",  "P53_HUMAN", "BRCA1_HUMAN", "P53_HUMAN"),
        interaction = c("Inhibition", "Inhibition", "Phosphorylation", "Complex", "Complex"),
        evidence_url = c("link1", "link2", "link3", "link4", "link5"),
        stringsAsFactors = FALSE
    )
}

create_mock_edges_ptm <- function() {
    data.frame(
        source      = c("P53_HUMAN"),
        target      = c("MDM2_HUMAN"),
        interaction = c("Phosphorylation"),
        site        = c("S15"),
        stringsAsFactors = FALSE
    )
}

# =============================================================================
# .mapLogFCToColor
# =============================================================================

test_that(".mapLogFCToColor returns valid hex colours", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(c(-2, -1, 0, 1, 2))
    expect_length(colors, 5)
    expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", colors)))
})

test_that(".mapLogFCToColor returns the no-data colour for all-NA input", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(c(NA, NA, NA))
    expect_length(colors, 3)
    expect_true(all(colors == MSstatsBioNet:::NO_DATA_NODE_COLOR))
})

test_that(".mapLogFCToColor gives NA a colour distinct from a zero fold change", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(c(-2, 0, NA, 2))
    expect_equal(colors[3], MSstatsBioNet:::NO_DATA_NODE_COLOR)
    expect_equal(colors[2], MSstatsBioNet:::NEUTRAL_NODE_COLOR)
    expect_false(MSstatsBioNet:::NO_DATA_NODE_COLOR ==
                     MSstatsBioNet:::NEUTRAL_NODE_COLOR)
    # NA does not shift the colours of the other values
    expect_equal(colors[-3], MSstatsBioNet:::.mapLogFCToColor(c(-2, 0, 2)))
})

test_that(".mapLogFCToColor keeps NA distinct when one value is non-NA", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(c(1, NA))
    expect_equal(colors, c(MSstatsBioNet:::NEUTRAL_NODE_COLOR,
                           MSstatsBioNet:::NO_DATA_NODE_COLOR))
})

test_that(".mapLogFCToColor returns grey for all-identical values", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(c(1, 1, 1))
    expect_length(colors, 3)
    expect_true(all(colors == "#D3D3D3"))
})

test_that(".mapLogFCToColor handles empty input", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(numeric(0))
    expect_length(colors, 0)
})

test_that(".mapLogFCToColor handles Inf and -Inf values", {
    colors <- MSstatsBioNet:::.mapLogFCToColor(c(-Inf, 0, Inf))
    expect_length(colors, 3)
    expect_true(all(grepl("^#[0-9A-Fa-f]{6}$", colors)))
})

# =============================================================================
# .relProps
# =============================================================================

test_that(".relProps returns correct structure", {
    props <- MSstatsBioNet:::.relProps()
    
    expect_type(props, "list")
    expect_true(all(c("complex", "regulatory", "phosphorylation",
                      "modification", "other") %in% names(props)))
    
    expect_true("Inhibition" %in% names(props$regulatory$colors))
    expect_true("Activation" %in% names(props$regulatory$colors))
})

test_that(".relProps puts every contract statement type in exactly one category", {
    props <- MSstatsBioNet:::.relProps()
    listed <- unlist(lapply(props, `[[`, "types"), use.names = FALSE)
    expect_setequal(listed, MSstatsBioNet:::INTERACTION_TYPES)
    expect_false(anyDuplicated(listed) > 0)
})

# =============================================================================
# .classify
# =============================================================================

test_that(".classify maps interaction types to correct categories", {
    expect_equal(MSstatsBioNet:::.classify("Inhibition"),      "regulatory")
    expect_equal(MSstatsBioNet:::.classify("Activation"),      "regulatory")
    expect_equal(MSstatsBioNet:::.classify("Phosphorylation"), "phosphorylation")
    expect_equal(MSstatsBioNet:::.classify("Complex"),         "complex")
    expect_equal(MSstatsBioNet:::.classify("Association"),     "complex")
    expect_equal(MSstatsBioNet:::.classify("Dephosphorylation"), "phosphorylation")
    expect_equal(MSstatsBioNet:::.classify("Ubiquitination"),  "modification")
    expect_equal(MSstatsBioNet:::.classify("Translocation"),   "other")
    expect_equal(MSstatsBioNet:::.classify("Unknown"),         "other")
})

# =============================================================================
# .edgeStyle
# =============================================================================

test_that(".edgeStyle returns correct colour for regulatory interactions", {
    style <- MSstatsBioNet:::.edgeStyle("Inhibition", "regulatory", "directed")
    expect_type(style, "list")
    expect_equal(style$color, "#FF4444")
    
    style_act <- MSstatsBioNet:::.edgeStyle("Activation", "regulatory", "directed")
    expect_equal(style_act$color, "#44AA44")
})

test_that(".edgeStyle returns no arrow for undirected complex edges", {
    style <- MSstatsBioNet:::.edgeStyle("Complex", "complex", "undirected")
    expect_equal(style$arrow, "none")
    expect_equal(style$color, "#8B4513")
})

test_that(".edgeStyle falls back to grey for unknown category", {
    style <- MSstatsBioNet:::.edgeStyle("Unknown", "other", "directed")
    expect_equal(style$color, "#666666")
})

# =============================================================================
# .consolidateEdges
# =============================================================================

test_that(".consolidateEdges keeps opposite regulatory edges as separate directed edges", {
    edges <- create_mock_edges()
    result <- MSstatsBioNet:::.consolidateEdges(edges)

    expect_s3_class(result, "data.frame")
    expect_true(all(c("edge_type", "category", "ptm_overlap") %in% names(result)))

    # Two Inhibition edges in opposite directions → both kept as directed
    inhibition <- result[grepl("Inhibition", result$interaction), ]
    expect_equal(nrow(inhibition), 2)
    expect_true(all(inhibition$edge_type == "directed"))
})

test_that(".consolidateEdges marks phosphorylation as directed", {
    edges <- create_mock_edges()
    result <- MSstatsBioNet:::.consolidateEdges(edges)
    
    phospho <- result[result$interaction == "Phosphorylation", ]
    expect_equal(nrow(phospho), 1)
    expect_equal(phospho$edge_type, "directed")
    expect_equal(phospho$category, "phosphorylation")
})

test_that(".consolidateEdges marks complex as undirected", {
    edges <- create_mock_edges()
    result <- MSstatsBioNet:::.consolidateEdges(edges)
    
    complex <- result[result$interaction == "Complex", ]
    expect_equal(nrow(complex), 1)
    expect_equal(complex$edge_type, "undirected")
})

test_that(".consolidateEdges reads the directed column", {
    edges <- data.frame(source      = c("A", "B", "C"),
                        target      = c("B", "A", "D"),
                        interaction = c("Activation", "Activation", "Complex"),
                        directed    = c(FALSE, FALSE, TRUE),
                        stringsAsFactors = FALSE)
    result <- MSstatsBioNet:::.consolidateEdges(edges)
    # Undirected A-B pair is drawn once; a directed Complex keeps its arrow
    expect_equal(nrow(result), 2)
    expect_equal(result$edge_type[result$interaction == "Activation"],
                 "undirected")
    expect_equal(result$edge_type[result$interaction == "Complex"], "directed")
})

test_that(".consolidateEdges falls back to the statement type without directed", {
    edges <- data.frame(source      = c("A", "C", "E"),
                        target      = c("B", "D", "F"),
                        interaction = c("Complex", "Association", "Activation"),
                        stringsAsFactors = FALSE)
    result <- MSstatsBioNet:::.consolidateEdges(edges)
    # A Complex edge with no reverse edge is still undirected
    expect_equal(result$edge_type, c("undirected", "undirected", "directed"))

    edges$directed <- c(NA, FALSE, NA)
    expect_equal(MSstatsBioNet:::.consolidateEdges(edges)$edge_type,
                 c("undirected", "undirected", "directed"))
})

test_that(".consolidateEdges keeps undirected edges of different types", {
    edges <- data.frame(source      = c("A", "B"),
                        target      = c("B", "A"),
                        interaction = c("Complex", "Association"),
                        stringsAsFactors = FALSE)
    result <- MSstatsBioNet:::.consolidateEdges(edges)
    expect_equal(nrow(result), 2)
})

test_that(".consolidateEdges handles empty input", {
    empty <- data.frame(source = character(0), target = character(0),
                        interaction = character(0), stringsAsFactors = FALSE)
    result <- MSstatsBioNet:::.consolidateEdges(empty)
    expect_equal(nrow(result), 0)
})

# =============================================================================
# .ptmOverlap
# =============================================================================

test_that(".ptmOverlap detects overlapping PTM sites", {
    nodes <- create_mock_nodes_ptm()
    edges <- create_mock_edges_ptm()
    
    result <- MSstatsBioNet:::.ptmOverlap(edges, nodes)
    expect_type(result, "character")
    expect_length(result, 1)
    expect_true(grepl("S15", result[[1]]))
})

test_that(".ptmOverlap returns empty string when no overlap", {
    nodes <- create_mock_nodes_ptm()
    edges <- data.frame(source = "P53_HUMAN", target = "MDM2_HUMAN",
                        interaction = "Phosphorylation", site = "T999",
                        stringsAsFactors = FALSE)
    result <- MSstatsBioNet:::.ptmOverlap(edges, nodes)
    expect_equal(result[[1]], "")
})

test_that(".ptmOverlap handles empty edges gracefully", {
    nodes  <- create_mock_nodes_ptm()
    empty  <- data.frame(source = character(0), target = character(0),
                         interaction = character(0), stringsAsFactors = FALSE)
    result <- MSstatsBioNet:::.ptmOverlap(empty, nodes)
    expect_length(result, 0)
})

# =============================================================================
# .buildElements
# =============================================================================

test_that(".buildElements returns a list of elements", {
    nodes  <- create_mock_nodes()
    edges  <- create_mock_edges()
    result <- MSstatsBioNet:::.buildElements(nodes, edges)
    
    expect_type(result, "list")
    expect_gt(length(result), nrow(nodes))  # nodes + edges
})

test_that(".buildElements assigns correct node_type to proteins", {
    nodes  <- create_mock_nodes()
    result <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    
    node_types <- sapply(result, function(el) el$data$node_type)
    expect_true(all(node_types == "protein"))
})

test_that(".buildElements creates PTM child nodes and attachment edges", {
    nodes  <- create_mock_nodes_ptm()
    result <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    
    node_types <- sapply(result, function(el) el$data$node_type)
    expect_true("ptm" %in% node_types)
    expect_true("compound" %in% node_types)
    
    edge_types <- sapply(result, function(el) el$data$edge_type)
    expect_true("ptm_attachment" %in% edge_types)
})

test_that(".buildElements uses entity_name label when requested", {
    nodes  <- create_mock_nodes()
    result <- MSstatsBioNet:::.buildElements(nodes, data.frame(), "entity_name")
    
    protein_nodes <- Filter(function(el) !is.null(el$data$node_type) &&
                                el$data$node_type == "protein", result)
    labels <- sapply(protein_nodes, function(el) el$data$label)
    expect_true(all(labels %in% c("TP53", "MDM2", "ATM", "BRCA1")))
})

test_that(".buildElements falls back to id when entity_name is NA", {
    nodes <- create_mock_nodes()
    nodes$entity_name <- NA
    result <- MSstatsBioNet:::.buildElements(nodes, data.frame(), "entity_name")
    
    protein_nodes <- Filter(function(el) !is.null(el$data$node_type) &&
                                el$data$node_type == "protein", result)
    labels <- sapply(protein_nodes, function(el) el$data$label)
    expect_true(all(labels %in% nodes$id))
})

test_that(".buildElements computes width and height from label length", {
    nodes  <- create_mock_nodes()
    result <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    
    protein_nodes <- Filter(function(el) !is.null(el$data$node_type) &&
                                el$data$node_type == "protein", result)
    widths  <- sapply(protein_nodes, function(el) el$data$width)
    heights <- sapply(protein_nodes, function(el) el$data$height)
    
    expect_true(all(widths  >= 60  & widths  <= 150))
    expect_true(all(heights >= 40  & heights <= 60))
})

test_that(".buildElements uses grey when logFC column is absent", {
    nodes <- create_mock_nodes()[, !names(create_mock_nodes()) %in% "logFC"]
    result <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    
    protein_nodes <- Filter(function(el) !is.null(el$data$node_type) &&
                                el$data$node_type == "protein", result)
    colors <- sapply(protein_nodes, function(el) el$data$color)
    expect_true(all(colors == "#D3D3D3"))
})

# Node data of the main (non-PTM, non-compound) nodes, keyed by id
.ptm_node_data <- function(elements) {
    ptm <- Filter(function(el) identical(el$data$node_type, "ptm"),
                  elements)
    stats::setNames(lapply(ptm, `[[`, "data"),
                    vapply(ptm, function(el) el$data$label, character(1)))
}

.main_node_data <- function(elements) {
    main <- Filter(function(el) identical(el$data$node_type, "protein"),
                   elements)
    stats::setNames(lapply(main, `[[`, "data"),
                    vapply(main, function(el) el$data$id, character(1)))
}

# A network with (a) a significant protein, (b) a protein in the input with
# logFC near 0 that was not queried, and (c) a protein not in the input
.node_status_fixture <- function() {
    data.frame(
        id                = c("SIG", "FLAT", "LATENT"),
        entity_type       = "protein",
        measured          = c(TRUE, TRUE, FALSE),
        included_in_query = c(TRUE, FALSE, TRUE),
        logFC             = c(2.5, 0.01, NA),
        adj.pvalue        = c(0.001, 0.9, NA),
        stringsAsFactors  = FALSE
    )
}

test_that(".node_display_status distinguishes measured and latent, whatever the query", {
    status <- MSstatsBioNet:::.node_display_status(.node_status_fixture())
    expect_equal(status, c("measured", "measured", "latent"))
})

test_that(".node_display_status treats missing status columns as measured", {
    nodes <- create_mock_nodes()
    expect_true(all(MSstatsBioNet:::.node_display_status(nodes) == "measured"))
    nodes$logFC[2] <- NA
    expect_equal(MSstatsBioNet:::.node_display_status(nodes)[2], "no_logfc")
    nodes$logFC <- NULL
    expect_true(all(MSstatsBioNet:::.node_display_status(nodes) == "measured"))
})

test_that(".buildElements styles the node-status fixture by measured and logFC", {
    nodes <- .main_node_data(MSstatsBioNet:::.buildElements(
        .node_status_fixture(), data.frame()))
    expect_equal(nodes$SIG$status, "measured")
    expect_equal(nodes$FLAT$status, "measured")
    expect_equal(nodes$LATENT$status, "latent")
    expect_equal(nodes$LATENT$color, MSstatsBioNet:::NO_DATA_NODE_COLOR)
    expect_false(nodes$FLAT$color == nodes$LATENT$color)
})

test_that(".node_passed_cutoffs reads passed_cutoffs among the node roles", {
    nodes <- data.frame(
        id = letters[1:7],
        node_role = c("passed_cutoffs", "user_added",
                      "passed_cutoffs;user_added", "mediator; passed_cutoffs",
                      "mediator;user_added", NA, "not_passed_cutoffs"),
        stringsAsFactors = FALSE
    )
    expect_equal(MSstatsBioNet:::.node_passed_cutoffs(nodes),
                 c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE))
})

test_that(".node_passed_cutoffs treats a missing node_role column as passed", {
    nodes <- create_mock_nodes()
    expect_true(all(MSstatsBioNet:::.node_passed_cutoffs(nodes)))
    expect_length(MSstatsBioNet:::.node_passed_cutoffs(nodes), nrow(nodes))
    expect_identical(MSstatsBioNet:::.node_passed_cutoffs(nodes[0, ]),
                     logical(0))
})

test_that("the widget draws measured neighbors like other measured, non-significant nodes", {
    nodes <- data.frame(
        id = c("RPA1", "RPA3", "X"), logFC = c(1, 0.2, 0.1),
        measured = TRUE, included_in_query = c(TRUE, FALSE, FALSE),
        node_role = c("passed_cutoffs", "literature_neighbor", "user_added"))
    expect_equal(MSstatsBioNet:::.node_display_status(nodes),
                 c("measured", "measured", "measured"))
    expect_equal(MSstatsBioNet:::.node_passed_cutoffs(nodes),
                 c(TRUE, FALSE, FALSE))
})

test_that("a measured neighbor's widget node is filled, dashed, and has no status of its own", {
    nodes <- data.frame(
        id = c("RPA1", "RPA3", "RPA4", "GO1"),
        logFC = c(1.5, 0.4, -0.3, NA),
        measured = c(TRUE, TRUE, TRUE, FALSE),
        included_in_query = c(TRUE, FALSE, TRUE, FALSE),
        node_role = c("passed_cutoffs", "neighbor", "user_added", "neighbor"))
    edges <- data.frame(source = c("RPA1", "RPA1", "RPA1"),
                        target = c("RPA3", "RPA4", "GO1"),
                        interaction = "Complex", directed = FALSE)
    node_data <- .main_node_data(MSstatsBioNet:::.buildElements(nodes, edges))
    # Drawn exactly like the user_added node: logFC fill, dashed border
    expect_equal(node_data$RPA3$status, "measured")
    expect_equal(node_data$RPA3$status, node_data$RPA4$status)
    expect_false(node_data$RPA3$passed_cutoffs)
    expect_equal(node_data$RPA3$color,
                 MSstatsBioNet:::.mapLogFCToColor(nodes$logFC)[2])
    expect_true(node_data$RPA1$passed_cutoffs)
    # A neighbor not in the input stays white ("Not in input data")
    expect_equal(node_data$GO1$status, "latent")
})

test_that(".buildElements sets passed_cutoffs from node_role", {
    fixture <- .node_status_fixture()
    fixture$node_role <- c("passed_cutoffs", "user_added", "user_added")
    nodes <- .main_node_data(MSstatsBioNet:::.buildElements(fixture,
                                                            data.frame()))
    expect_true(nodes$SIG$passed_cutoffs)
    # measured but force-included: keeps its fill, dashed border
    expect_false(nodes$FLAT$passed_cutoffs)
    expect_equal(nodes$FLAT$status, "measured")
    # latent and user_added: no fill and dashed border
    expect_false(nodes$LATENT$passed_cutoffs)
    expect_equal(nodes$LATENT$status, "latent")
})

test_that(".buildElements dashes one_condition_missing nodes", {
    nodes <- data.frame(
        id        = c("SIG", "INF", "NEGINF", "NOROLE"),
        logFC     = c(1.5, Inf, -Inf, 0.5),
        node_role = c("passed_cutoffs", "one_condition_missing",
                      "one_condition_missing;mediator", NA),
        stringsAsFactors = FALSE
    )
    main <- .main_node_data(MSstatsBioNet:::.buildElements(nodes,
                                                           data.frame()))
    expect_equal(unname(vapply(main, `[[`, logical(1), "passed_cutoffs")),
                 c(TRUE, FALSE, FALSE, TRUE))
})

test_that(".buildElements draws every node as passed without node_role", {
    nodes <- .main_node_data(MSstatsBioNet:::.buildElements(
        .node_status_fixture(), data.frame()))
    expect_true(all(vapply(nodes, `[[`, logical(1), "passed_cutoffs")))
})

test_that(".buildElements sets passed_cutoffs on nodes of every entity_type", {
    nodes <- data.frame(
        id          = c("GLUCOSE", "LACTATE", "IMATINIB", "AKT"),
        entity_type = c("metabolite", "metabolite", "drug", "family"),
        node_role   = c("passed_cutoffs", "user_added", "user_added",
                        "passed_cutoffs;mediator"),
        logFC       = c(1.2, -0.3, NA, 0.8),
        stringsAsFactors = FALSE
    )
    main <- .main_node_data(MSstatsBioNet:::.buildElements(nodes,
                                                           data.frame()))
    expect_equal(names(main), nodes$id)
    expect_equal(vapply(main, `[[`, character(1), "shape"),
                 MSstatsBioNet:::.node_shape(nodes$entity_type),
                 ignore_attr = TRUE)
    expect_equal(unname(vapply(main, `[[`, logical(1), "passed_cutoffs")),
                 c(TRUE, FALSE, FALSE, TRUE))
})

test_that(".buildElements takes passed_cutoffs from the protein-level row", {
    nodes <- data.frame(id        = c("P1", "P1"),
                        site      = c("S5", NA),
                        logFC     = c(-2, 1.5),
                        node_role = c("passed_cutoffs", "user_added"),
                        stringsAsFactors = FALSE)
    elements <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    expect_false(.main_node_data(elements)$P1$passed_cutoffs)
    # the site keeps its own role
    expect_true(.ptm_node_data(elements)$S5$passed_cutoffs)
})

test_that(".buildElements sets passed_cutoffs on each PTM site from its own role", {
    nodes <- data.frame(
        id        = c("P1", "P1", "P1"),
        site      = c(NA, "S5", "T9"),
        logFC     = c(1.5, -2, Inf),
        node_role = c("passed_cutoffs", "passed_cutoffs",
                      "one_condition_missing"),
        stringsAsFactors = FALSE
    )
    elements <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    expect_true(.main_node_data(elements)$P1$passed_cutoffs)
    sites <- .ptm_node_data(elements)
    expect_true(sites$S5$passed_cutoffs)
    expect_false(sites$T9$passed_cutoffs)
})

test_that(".buildElements dashes a protein with only site rows, whatever its sites' roles", {
    nodes <- data.frame(
        id        = c("P1", "P1"),
        site      = c("S5", "T9"),
        logFC     = c(1.5, -2),
        node_role = c("passed_cutoffs", "passed_cutoffs"),
        stringsAsFactors = FALSE
    )
    elements <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    protein <- .main_node_data(elements)$P1
    expect_equal(protein$status, "sites_only")
    expect_false(protein$passed_cutoffs)
    sites <- .ptm_node_data(elements)
    expect_true(sites$S5$passed_cutoffs)
    expect_true(sites$T9$passed_cutoffs)
})

test_that(".buildElements draws every border solid without node_role, PTM sites included", {
    nodes <- data.frame(
        id    = c("P1", "P1", "P2", "P2"),
        site  = c(NA, "S5", "S7", "T9"),
        logFC = c(1.5, Inf, -2, 0.3),
        stringsAsFactors = FALSE
    )
    elements <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    expect_true(all(vapply(.main_node_data(elements), `[[`, logical(1),
                           "passed_cutoffs")))
    expect_true(all(vapply(.ptm_node_data(elements), `[[`, logical(1),
                           "passed_cutoffs")))
})

test_that(".buildElements colours a PTM protein from its protein-level row", {
    nodes <- data.frame(id    = c("P1", "P1", "P1"),
                        site  = c("S5", NA, "T9"),
                        logFC = c(-2, 1.5, 2),
                        stringsAsFactors = FALSE)
    elements <- MSstatsBioNet:::.buildElements(nodes, data.frame())
    protein <- .main_node_data(elements)$P1
    expected <- MSstatsBioNet:::.mapLogFCToColor(nodes$logFC)
    expect_equal(protein$color, expected[2])
    expect_equal(protein$status, "measured")
    ptm <- Filter(function(el) identical(el$data$node_type, "ptm"), elements)
    ptm_colors <- vapply(ptm, function(el) el$data$color, character(1))
    names(ptm_colors) <- vapply(ptm, function(el) el$data$label, character(1))
    expect_equal(unname(ptm_colors[c("S5", "T9")]), expected[c(1, 3)])
})

test_that(".buildElements draws a PTM protein without a protein-level row as a container", {
    elements <- MSstatsBioNet:::.buildElements(create_mock_nodes_ptm(),
                                               data.frame())
    mdm2 <- .main_node_data(elements)$MDM2_HUMAN
    expect_equal(mdm2$status, "sites_only")
    expect_equal(mdm2$color, MSstatsBioNet:::NO_DATA_NODE_COLOR)
    # The site nodes keep the colour of their row
    ptm <- Filter(function(el) identical(el$data$node_type, "ptm"), elements)
    site_color <- MSstatsBioNet:::.mapLogFCToColor(
        create_mock_nodes_ptm()$logFC)[2]
    expect_true(all(vapply(ptm, function(el) el$data$color, character(1)) ==
                        site_color))
    expect_true(all(vapply(ptm, function(el) el$data$status, character(1)) ==
                        "measured"))
})

test_that(".buildElements gives nodes a shape by entity_type", {
    nodes <- data.frame(id          = c("P", "M", "D", "F", "X", "S"),
                        entity_type = c("protein", "metabolite", "drug",
                                        "family", NA, "ptm_site"),
                        stringsAsFactors = FALSE)
    data <- .main_node_data(MSstatsBioNet:::.buildElements(nodes, data.frame()))
    shapes <- vapply(data, `[[`, character(1), "shape")
    expect_equal(unname(shapes[c("P", "M", "D", "F", "X", "S")]),
                 c("round-rectangle", "hexagon", "diamond", "barrel",
                   "round-rectangle", "round-rectangle"))
    expect_equal(data$X$entity_type, "")
    expect_equal(data$M$entity_type, "metabolite")
})

test_that(".buildElements gives every node the protein shape without entity_type", {
    data <- .main_node_data(MSstatsBioNet:::.buildElements(create_mock_nodes(),
                                                           data.frame()))
    expect_true(all(vapply(data, `[[`, character(1), "shape") ==
                        "round-rectangle"))
})

test_that("every ENTITY_TYPES value has a node shape", {
    expect_setequal(names(MSstatsBioNet:::NODE_SHAPES),
                    MSstatsBioNet:::ENTITY_TYPES)
})

test_that(".buildElements draws undirected edges without an arrow", {
    edges <- data.frame(source = c("P53_HUMAN", "MDM2_HUMAN"),
                        target = c("MDM2_HUMAN", "ATM_HUMAN"),
                        interaction = c("Association", "Activation"),
                        directed = c(FALSE, TRUE),
                        stringsAsFactors = FALSE)
    elements <- MSstatsBioNet:::.buildElements(create_mock_nodes(), edges)
    edge_data <- lapply(Filter(function(el) !is.null(el$data$source) &&
                                   !identical(el$data$edge_type,
                                              "ptm_attachment"),
                               elements), `[[`, "data")
    arrows <- vapply(edge_data, `[[`, character(1), "arrow_shape")
    names(arrows) <- vapply(edge_data, `[[`, character(1), "interaction")
    expect_equal(unname(arrows[c("Association", "Activation")]),
                 c("none", "triangle"))
})

# =============================================================================
# cytoscapeNetwork() — public API
# =============================================================================

test_that("cytoscapeNetwork() returns an htmlwidget", {
    w <- cytoscapeNetwork(create_mock_nodes(), create_mock_edges())
    expect_s3_class(w, "htmlwidget")
    expect_s3_class(w, "cytoscapeNetwork")
})

test_that("cytoscapeNetwork() x list contains elements and layout", {
    w <- cytoscapeNetwork(create_mock_nodes(), create_mock_edges())
    expect_true("elements" %in% names(w$x))
    expect_true("layout"   %in% names(w$x))
    expect_gt(length(w$x$elements), 0)
})

test_that("cytoscapeNetwork() passes custom layout options through", {
    w <- cytoscapeNetwork(create_mock_nodes(), create_mock_edges(),
                          layoutOptions = list(rankDir = "LR", rankSep = 120))
    expect_equal(w$x$layout$rankDir, "LR")
    expect_equal(w$x$layout$rankSep, 120)
})

test_that("cytoscapeNetwork() passes nodeFontSize through", {
    w <- cytoscapeNetwork(create_mock_nodes(), create_mock_edges(), nodeFontSize = 18)
    expect_equal(w$x$node_font_size, 18)
})

test_that("cytoscapeNetwork() accepts empty edges", {
    empty_edges <- data.frame(source = character(0), target = character(0),
                              interaction = character(0), stringsAsFactors = FALSE)
    expect_no_error(cytoscapeNetwork(create_mock_nodes(), empty_edges))
})

test_that("cytoscapeNetwork() errors when nodes has no id column", {
    bad_nodes <- data.frame(name = c("A", "B"), stringsAsFactors = FALSE)
    expect_error(cytoscapeNetwork(bad_nodes), "`id` column")
})

test_that("cytoscapeNetwork() errors when nodes is not a data frame", {
    expect_error(cytoscapeNetwork(list(id = "A")), "id column|data frame")
})

# ----- displayLabelType = "entityName" deprecation -----

test_that("cytoscapeNetwork accepts the deprecated displayLabelType = 'entityName'", {
    nodes <- create_mock_nodes()
    expect_warning(
        widget <- cytoscapeNetwork(nodes, data.frame(), displayLabelType = "entityName"),
        "\"entityName\" is deprecated"
    )
    labels <- vapply(widget$x$elements, function(el) el$data$label, "")
    expect_equal(labels, nodes$entity_name)
})

test_that("cytoscapeNetwork labels nodes by entity_name without a warning", {
    nodes <- create_mock_nodes()
    expect_silent(
        widget <- cytoscapeNetwork(nodes, data.frame(), displayLabelType = "entity_name")
    )
    labels <- vapply(widget$x$elements, function(el) el$data$label, "")
    expect_equal(labels, nodes$entity_name)
})

test_that("cytoscapeNetwork rejects an unknown displayLabelType", {
    expect_error(
        cytoscapeNetwork(create_mock_nodes(), data.frame(), displayLabelType = "name"),
        "displayLabelType must be \"id\" or \"entity_name\""
    )
})

# ----- Edge contract columns (Phase 1b of the API refactor) -----

test_that(".buildElements passes evidence_url through to the widget edges", {
    nodes <- data.frame(id = c("A", "B"), stringsAsFactors = FALSE)
    edges <- data.frame(source = "A", target = "B", interaction = "Activation",
                        evidence_url = "https://db.indra.bio/statements/from_hash/1?format=html",
                        stringsAsFactors = FALSE)
    elements <- MSstatsBioNet:::.buildElements(nodes, edges)
    edge_data <- Filter(function(el) !is.null(el$data$source), elements)[[1]]$data
    expect_equal(edge_data$evidence_url,
                 "https://db.indra.bio/statements/from_hash/1?format=html")
    expect_null(edge_data$evidenceLink)
})

# -- Widget JavaScript dependencies ------------------------------------------
# The widget's JavaScript is vendored in inst/htmlwidgets/lib/ and trimmed so
# that vignettes build offline (Bioconductor builders) and stay small: every
# page with a widget inlines these libraries once.

test_that("widget libraries load from local files, so vignettes render without network access", {
    # pandoc inlines each dependency into self-contained HTML. A CDN URL makes
    # every vignette build download it, which fails on offline builders.
    deps <- htmlwidgets::getDependency("cytoscapeNetwork", "MSstatsBioNet")
    for (dep in deps) {
        expect_null(dep$src$href, label = paste0(dep$name, " src$href"))
        expect_false(is.null(dep$src$file), label = paste0(dep$name, " has a local src"))
        for (script in dep$script) {
            expect_true(nzchar(system.file(dep$src$file, script,
                                           package = dep$package)),
                        label = paste0(dep$name, "/", script, " exists"))
        }
    }
})

test_that("widget loads dagre (with bundled graphlib) before cytoscape-dagre and no separate graphlib", {
    # graphlib was dropped (~170 KB per page) because dagre.min.js 0.8.5 is the
    # browser bundle that already contains it. If dagre is upgraded to a build
    # without graphlib (e.g. @dagrejs/dagre 1.x), the layout fails at runtime,
    # so check the bundle still defines graphlib's Graph.
    deps <- htmlwidgets::getDependency("cytoscapeNetwork", "MSstatsBioNet")
    dep_names <- vapply(deps, `[[`, character(1), "name")
    expect_false("graphlib" %in% dep_names)
    expect_lt(match("dagre", dep_names), match("cytoscape-dagre", dep_names))
    expect_lt(match("cytoscape", dep_names), match("cytoscape-dagre", dep_names))

    dagre <- deps[[match("dagre", dep_names)]]
    bundle <- readLines(system.file(dagre$src$file, dagre$script,
                                    package = "MSstatsBioNet"), warn = FALSE)
    expect_true(any(grepl("Graph.prototype.setNode", bundle, fixed = TRUE)))
})

test_that("every bundled library ships its license notice, as the MIT License requires", {
    # The MIT License requires the copyright notice in every copy.
    # saveWidget(selfcontained = FALSE) copies only each dependency's src
    # folder, so lib/LICENSES.md does not travel with it: each folder needs its
    # own LICENSE. Self-contained pages inline only the script, so the script
    # itself must carry a notice too (cytoscape-dagre.js has a banner added).
    deps <- c(htmlwidgets::getDependency("cytoscapeNetwork", "MSstatsBioNet"),
              list(MSstatsBioNet:::.html2canvas_dependency()))
    deps <- Filter(function(dep) identical(dep$package, "MSstatsBioNet") &&
                       startsWith(dep$src$file, "htmlwidgets/lib/"), deps)
    expect_setequal(vapply(deps, `[[`, character(1), "name"),
                    c("dagre", "cytoscape", "cytoscape-dagre", "html2canvas"))
    for (dep in deps) {
        dir <- system.file(dep$src$file, package = "MSstatsBioNet")
        expect_true(file.exists(file.path(dir, "LICENSE")),
                    label = paste0(dep$name, "/LICENSE exists"))
        script <- readLines(file.path(dir, dep$script), n = 5, warn = FALSE)
        expect_true(any(grepl("Copyright|\\(c\\) [0-9]{4}", script)),
                    label = paste0(dep$name, " script carries a copyright notice"))
    }

    # The dagre bundle contains graphlib and lodash, whose notices must ship
    # with it as well.
    dagre_dir <- system.file("htmlwidgets/lib/dagre-0.8.5",
                             package = "MSstatsBioNet")
    expect_true(file.exists(file.path(dagre_dir, "LICENSE-graphlib")))
    expect_true(file.exists(file.path(dagre_dir, "LICENSE-lodash")))
})

test_that("html2canvas is not a yaml dependency, so knitted pages can leave it out", {
    # Dependencies in cytoscapeNetwork.yaml are always included. html2canvas
    # (~200 KB) must be added per widget by .html2canvas_dependency() instead,
    # or the knitr check below has no effect.
    deps <- htmlwidgets::getDependency("cytoscapeNetwork", "MSstatsBioNet")
    dep_names <- vapply(deps, `[[`, character(1), "name")
    expect_false("html2canvas" %in% dep_names)
})

test_that("cytoscapeNetwork adds html2canvas outside knitr, so Export PNG also saves the legend", {
    # In the RStudio Viewer, Shiny, and exportNetworkToHTML() the legend PNG
    # export (drawn by html2canvas) must keep working.
    old <- options(knitr.in.progress = NULL)
    on.exit(options(old))
    widget <- cytoscapeNetwork(create_mock_nodes(), data.frame())
    dep_names <- vapply(widget$dependencies, `[[`, character(1), "name")
    expect_equal(dep_names, "html2canvas")
    dep <- widget$dependencies[[1]]
    expect_true(file.exists(system.file(dep$src$file, dep$script,
                                        package = "MSstatsBioNet")))
})

test_that("cytoscapeNetwork leaves out html2canvas while knitting, to keep vignette HTML small", {
    # Self-contained R Markdown output inlines html2canvas (~200 KB) in every
    # page with a widget; there the button exports the network only.
    old <- options(knitr.in.progress = TRUE)
    on.exit(options(old))
    widget <- cytoscapeNetwork(create_mock_nodes(), data.frame())
    expect_length(widget$dependencies, 0)
})
