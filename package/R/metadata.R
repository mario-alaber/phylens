#' Calculate tree quality metadata
#'
#' Calculate tip count, taxonomic coverage, taxonomic purity and topological
#' resolution using the PhyLens definitions. Resolution is the number of
#' branching internal nodes minus one, divided by the tip count minus two.
#'
#' @param tree A phylo object or a result from focal() or global().
#' @param ott_id OTT identifier of the reference taxon. Inferred from a
#'   PhyLens result when omitted. If unavailable, coverage and purity are NA.
#' @param reference_ids Optional vector of terminal reference OTT identifiers
#'   (numeric IDs or OTT labels), replacing the taxonomy API request.
#' @return A one-row data frame with n_tips, taxonomic_coverage,
#'   taxonomic_purity and resolution_ratio. Resolution is NA for <=2 tips.
#' @export
#' @examples
#' tree <- ape::read.tree(text = "((a_ott1,b_ott2),c_ott3);")
#' metadata(tree, reference_ids = 1:4)
metadata <- function(tree, ott_id = NULL, reference_ids = NULL) {
    if (is.null(ott_id) && !inherits(tree, "phylo") && is.list(tree)) {
        ott_id <- tree$ott_id
    }
    tree <- .as_tree(tree)
    n_tips <- length(tree$tip.label)
    n_branching <- sum(table(tree$edge[, 1L]) >= 2L)
    resolution_ratio <- if (n_tips > 2L) {
        (n_branching - 1) / (n_tips - 2)
    } else {
        NA_real_
    }

    taxonomic_coverage <- NA_real_
    taxonomic_purity <- NA_real_

    if (is.null(reference_ids) && !is.null(ott_id) &&
        !(length(ott_id) == 1L && is.na(ott_id))) {
        reference_ids <- rotl::taxonomy_subtree(
            ott_id = .validate_ott_id(ott_id), output_format = "taxa",
            label_format = "id"
        )$tip_label
        if (is.null(reference_ids)) stop("Missing terminal taxonomy labels from OpenTree.")
    }

    if (!is.null(reference_ids)) {
        taxonomic_ids <- .ott_ids(reference_ids, allow_numeric = TRUE)
        if (anyNA(taxonomic_ids)) stop("Reference contains invalid OTT identifiers.")
        taxonomic_ids <- unique(taxonomic_ids)
        synthetic_ids <- .ott_ids(tree$tip.label)
        n_shared <- length(intersect(synthetic_ids[!is.na(synthetic_ids)], taxonomic_ids))

        if (length(taxonomic_ids)) taxonomic_coverage <- n_shared / length(taxonomic_ids)
        if (n_tips > 0L) taxonomic_purity <- n_shared / n_tips
    }

    data.frame(n_tips, taxonomic_coverage, taxonomic_purity, resolution_ratio)
}
