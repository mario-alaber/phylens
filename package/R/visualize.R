#' Visualize a focal tree within its global context
#'
#' Plot the global tree and highlight all branches whose descendant tips
#' belong exclusively to the focal tree, including its stem when present.
#' Tips are matched by OTT identifier, or by exact label if no OTT ID is
#' available. A non-monophyletic focal set is shown as separate subclades.
#'
#' @param focal A focal phylo object or focal() result.
#' @param global A global phylo object or global() result.
#' @param focal_col Colour for focal branches and tips.
#' @param global_col Colour for other branches and tips.
#' @param type Plot style: "phylogram", "cladogram" or "fan".
#' @param show_tip_label Whether to display tip labels.
#' @param use_edge_length Whether to use branch lengths, if available.
#' @param edge_width Branch line width.
#' @param plot If FALSE, return highlighting information without drawing.
#' @param ... Additional arguments passed to ape's plot.phylo method.
#' @return Invisibly, a list with the reordered global tree, focal tip and
#'   edge indices in that tree, matching clade nodes, monophyly status,
#'   and edge and tip colours. Stops if any focal tip is missing.
#' @export
#' @examples
#' f <- ape::read.tree(text = "(a_ott1,b_ott2);")
#' g <- ape::read.tree(text = "((a_ott1,b_ott2),c_ott3);")
#' visualize(f, g)
visualize <- function(focal, global, focal_col = "#D55E00",
                      global_col = "#BDBDBD", type = "phylogram",
                      show_tip_label = FALSE, use_edge_length = FALSE,
                      edge_width = 1, plot = TRUE, ...) {
    type <- match.arg(type, c("phylogram", "cladogram", "fan"))
    focal <- .as_tree(focal)
    global <- ape::reorder.phylo(.as_tree(global), order = "postorder")
    focal_keys <- .tip_keys(focal)
    global_keys <- .tip_keys(global)
    if (!length(focal_keys)) stop("Focal tree has no tips.")
    if (length(global_keys) < 2L) stop("Global tree must contain at least two tips.")
    positions <- match(focal_keys, global_keys)
    if (anyNA(positions)) {
        stop(sum(is.na(positions)), " focal tip(s) are missing from the global tree.")
    }

    # Postorder traversal counts descendant tips once, in linear time.
    n <- length(global_keys)
    total <- integer(n + global$Nnode)
    inside <- integer(n + global$Nnode)
    total[seq_len(n)] <- 1L
    inside[positions] <- 1L

    for (i in seq_len(nrow(global$edge))) {
        parent <- global$edge[i, 1L]
        child <- global$edge[i, 2L]
        total[parent] <- total[parent] + total[child]
        inside[parent] <- inside[parent] + inside[child]
    }

    pure <- total > 0L & total == inside
    focal_edges <- which(pure[global$edge[, 2L]])
    clade_nodes <- which(pure & total == length(focal_keys))
    monophyletic <- length(clade_nodes) > 0L
    if (!monophyletic) {
        warning("Focal tips do not form one clade; highlighting separate subclades.")
    }

    edge_col <- rep(global_col, nrow(global$edge))
    edge_col[focal_edges] <- focal_col
    tip_col <- rep(global_col, n)
    tip_col[positions] <- focal_col

    if (plot) {
        ape::plot.phylo(global, type = type, edge.color = edge_col,
                        tip.color = tip_col, edge.width = edge_width,
                        show.tip.label = show_tip_label,
                        use.edge.length = use_edge_length, ...)
    }

    invisible(list(tree = global, focal_tips = positions,
                   focal_edges = focal_edges, clade_nodes = clade_nodes,
                   monophyletic = monophyletic,
                   edge_col = edge_col, tip_col = tip_col))
}
