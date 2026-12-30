#' Retrieve a focal phylogenetic tree
#'
#' Retrieve a subtree of the Open Tree of Life synthetic tree, subject to
#' inclusive minimum and maximum tip counts.
#'
#' @param ott_id Open Tree Taxonomy identifier of the focal group.
#' @param min_focal_size Minimum number of tips.
#' @param max_focal_size Maximum number of tips (at most 25000).
#' @return A list containing tree (a phylo object), ott_id and node_id, or
#'   NULL if the taxon is unavailable in the synthesis or outside the size
#'   limits. Other API errors propagate to the caller.
#' @export
#' @examples
#' \dontrun{
#' f <- focal(ott_id = 81461, min_focal_size = 100)
#' }
focal <- function(ott_id, min_focal_size = 100, max_focal_size = 10000) {
    ott_id <- .validate_ott_id(ott_id)
    .validate_size(min_focal_size, "min_focal_size")
    .validate_size(max_focal_size, "max_focal_size")
    if (min_focal_size > max_focal_size) stop("Invalid focal size range.")

    info <- tryCatch(
        rotl::tol_node_info(ott_id = ott_id),
        error = function(e) {
            if (grepl("pruned_ott_id|invalid_ott_id", conditionMessage(e))) {
                return(NULL)
            }
            stop(e)
        }
    )
    if (is.null(info)) return(NULL)

    n <- as.numeric(info$num_tips)
    if (length(n) != 1L || !is.finite(n)) stop("Missing focal tip count from OpenTree.")
    if (n < min_focal_size || n > max_focal_size) return(NULL)

    node_id <- info$node_id
    if (length(node_id) != 1L || is.na(node_id) || !nzchar(node_id)) {
        stop("Missing focal node_id from OpenTree.")
    }
    tree <- .clean_tree(rotl::tol_subtree(node_id = node_id,
                                         label_format = "name_and_id"))
    if (length(tree$tip.label) != n) stop("Focal tip count changed between API requests.")

    list(tree = tree, ott_id = ott_id, node_id = node_id)
}

# Internal helpers shared by the package (not exported).
.validate_ott_id <- function(x) {
    if (length(x) != 1L || !(is.numeric(x) || is.character(x))) {
        stop("ott_id must be one positive integer.")
    }
    value <- suppressWarnings(as.numeric(x))
    if (!is.finite(value) || value <= 0 || value != floor(value)) {
        stop("ott_id must be one positive integer.")
    }
    value
}

.validate_size <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < 1 || x > 25000 || x != floor(x)) {
        stop(name, " must be an integer between 1 and 25000.")
    }
    invisible(x)
}

.as_tree <- function(x) {
    if (!inherits(x, "phylo") && is.list(x)) x <- x$tree
    if (!inherits(x, "phylo")) stop("Expected a phylo tree or a PhyLens result.")
    x
}

.clean_tree <- function(tree) {
    tree <- .as_tree(tree)
    tree$tip.label <- gsub("[^[:alnum:]_.-]", "_", tree$tip.label)
    if (!is.null(tree$node.label)) {
        tree$node.label <- gsub("[^[:alnum:]_.-]", "_", tree$node.label)
    }
    if (anyNA(tree$tip.label) || anyDuplicated(tree$tip.label)) {
        stop("Missing or duplicated tip labels after sanitization.")
    }
    tree
}

# Extract terminal OTT IDs without treating synthetic node IDs as taxa.
.ott_ids <- function(labels, allow_numeric = FALSE) {
    labels <- if (is.numeric(labels)) {
        format(labels, scientific = FALSE, trim = TRUE)
    } else {
        as.character(labels)
    }
    ids <- rep(NA_character_, length(labels))
    has_ott <- !is.na(labels) & grepl("(^|[ _])ott[0-9]+$", labels)
    ids[has_ott] <- sub("^.*ott([0-9]+)$", "\\1", labels[has_ott])
    if (allow_numeric) {
        numeric_id <- !is.na(labels) & grepl("^[0-9]+$", labels)
        ids[numeric_id] <- labels[numeric_id]
    }
    ids
}

.tip_keys <- function(tree) {
    labels <- tree$tip.label
    ids <- .ott_ids(labels)
    keys <- ifelse(is.na(ids), paste0("label:", labels), paste0("ott:", ids))
    if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(keys)) {
        stop("Tree has missing or ambiguous tip identifiers.")
    }
    keys
}
