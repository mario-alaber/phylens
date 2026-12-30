#' Find taxa of a given rank below a root taxon
#'
#' Traverse a local Open Tree Taxonomy (OTT) and return the taxa at the
#' requested rank. A taxon name is resolved through Open Tree of Life;
#' a numeric OTT identifier can be used without an API request.
#'
#' @param taxonomy Path to the OTT taxonomy.tsv file, or a data frame with
#'   columns ott_id, parent_id, name and rank.
#' @param taxon Root taxon name or numeric OTT identifier.
#' @param rank Taxonomic rank, for example "family".
#' @return A data frame with columns id and ott_id, sorted by id. The id
#'   column contains file-safe names; duplicated names are disambiguated.
#' @export
#' @examples
#' tax <- data.frame(ott_id = 1:3, parent_id = c(NA, 1, 2),
#'                   name = c("Root", "Family A", "Species A"),
#'                   rank = c("order", "family", "species"))
#' ranks(tax, 1, "family")
#' \dontrun{
#' ranks("taxonomy.tsv", "Galliformes", "family")
#' }
ranks <- function(taxonomy, taxon, rank) {
    if (is.character(taxonomy) && length(taxonomy) == 1L) {
        header <- readLines(taxonomy, n = 1L, warn = FALSE)
        if (!length(header)) stop("Empty taxonomy file.")
        n_cols <- length(strsplit(paste0(header, " "), "|", fixed = TRUE)[[1]])
        if (n_cols < 4L) stop("Invalid OTT taxonomy header.")

        tax <- utils::read.table(
            taxonomy, sep = "|", skip = 1L, header = FALSE,
            col.names = paste0("V", seq_len(n_cols)),
            colClasses = c("numeric", "numeric", "character", "character",
                           rep("NULL", n_cols - 4L)),
            quote = "", comment.char = "", fill = TRUE, strip.white = TRUE,
            na.strings = c("", "NA"), row.names = NULL
        )
        names(tax) <- c("ott_id", "parent_id", "name", "rank")
    } else if (is.data.frame(taxonomy)) {
        required <- c("ott_id", "parent_id", "name", "rank")
        if (!all(required %in% names(taxonomy))) {
            stop("taxonomy must contain: ", paste(required, collapse = ", "))
        }
        tax <- taxonomy[required]
    } else {
        stop("taxonomy must be a file path or a data frame.")
    }

    tax$name <- trimws(tax$name)
    tax$rank <- trimws(tax$rank)
    if (length(rank) != 1L || is.na(rank) || !is.character(rank) || !nzchar(rank)) {
        stop("rank must be a non-empty character string.")
    }

    if (is.numeric(taxon)) {
        ott_id <- .validate_ott_id(taxon)
    } else {
        if (!is.character(taxon) || length(taxon) != 1L ||
            is.na(taxon) || !nzchar(taxon)) stop("Invalid root taxon.")
        ott_id <- rotl::tnrs_match_names(
            taxon, do_approximate_matching = FALSE
        )$ott_id
        if (length(ott_id) != 1L || is.na(ott_id)) {
            stop("Root taxon unresolved: ", taxon)
        }
    }

    root <- match(ott_id, tax$ott_id)
    if (is.na(root)) stop("Root taxon not found in local OTT: ", taxon)

    selected <- seq_len(nrow(tax)) == root
    frontier <- tax$ott_id[root]
    while (length(frontier)) {
        children <- !selected & tax$parent_id %in% frontier
        selected <- selected | children
        frontier <- tax$ott_id[children]
    }

    result <- tax[selected & !is.na(tax$rank) & tax$rank == rank,
                  c("name", "ott_id"), drop = FALSE]
    names(result)[1L] <- "id"
    result$id <- gsub("[^[:alnum:]_.-]", "_", result$id)
    duplicate <- duplicated(result$id) | duplicated(result$id, fromLast = TRUE)
    result$id[duplicate] <- paste0(result$id[duplicate], "_ott", result$ott_id[duplicate])
    # Also handle rare collisions with an already suffixed taxon name.
    result$id <- make.unique(result$id, sep = "_")
    result <- result[order(result$id), , drop = FALSE]
    rownames(result) <- NULL
    result
}
