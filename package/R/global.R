#' Retrieve the broader context of a focal tree
#'
#' Select the smallest ancestral subtree satisfying the minimum external
#' ratio and maximum size. The external ratio is the number of additional
#' tips divided by the number of focal tips.
#'
#' @param focal A result returned by focal(), or a phylo object.
#' @param min_external_ratio Minimum ratio of external to focal tips.
#' @param max_global_size Maximum number of global tips (at most 25000).
#' @param node_id Focal synthetic node identifier; inferred from a focal()
#'   result if omitted. Required when passing a bare phylo object.
#' @return A list with tree, node_id, ott_id (NA for a non-OTT node), and
#'   external_ratio, or NULL if no ancestor satisfies the constraints.
#' @export
#' @examples
#' \dontrun{
#' f <- focal(81461)
#' if (!is.null(f)) g <- global(f, min_external_ratio = 0.25)
#' }
global <- function(focal, min_external_ratio = 0.25,
                   max_global_size = 25000, node_id = NULL) {
    if (is.null(focal)) return(NULL)
    tree_focal <- .as_tree(focal)
    if (is.null(node_id) && !inherits(focal, "phylo")) node_id <- focal$node_id
    if (!is.character(node_id) || length(node_id) != 1L ||
        is.na(node_id) || !nzchar(node_id)) stop("A focal node_id is required.")
    .validate_size(max_global_size, "max_global_size")
    if (!is.numeric(min_external_ratio) || length(min_external_ratio) != 1L ||
        !is.finite(min_external_ratio) || min_external_ratio < 0) {
        stop("min_external_ratio must be a finite non-negative number.")
    }

    n_focal <- length(tree_focal$tip.label)
    if (!n_focal) stop("Focal tree has no tips.")
    ancestors <- rotl::tol_lineage(rotl::tol_node_info(
        node_id = node_id, include_lineage = TRUE
    ))
    sizes <- as.numeric(ancestors$num_tips)
    ratios <- (sizes - n_focal) / n_focal
    candidates <- which(ratios >= min_external_ratio & sizes <= max_global_size)
    if (!length(candidates)) return(NULL)

    i <- candidates[which.min(sizes[candidates])]
    global_id <- as.character(ancestors$node_id[i])
    if (length(global_id) != 1L || is.na(global_id) || !nzchar(global_id)) {
        stop("Missing ancestor node_id from OpenTree.")
    }
    ott_id <- if (grepl("^ott[0-9]+$", global_id)) {
        as.numeric(sub("^ott", "", global_id))
    } else {
        NA_real_
    }
    tree <- .clean_tree(rotl::tol_subtree(node_id = global_id,
                                         label_format = "name_and_id"))
    n_global <- length(tree$tip.label)
    if (n_global != sizes[i]) stop("Global tip count changed between API requests.")
    if (!all(.tip_keys(tree_focal) %in% .tip_keys(tree))) {
        stop("The global tree does not contain every focal tip.")
    }

    list(tree = tree, node_id = global_id, ott_id = ott_id,
         external_ratio = (n_global - n_focal) / n_focal)
}
