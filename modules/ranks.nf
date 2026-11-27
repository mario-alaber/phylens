process RANKS {
    tag "${taxon}"
    conda "${projectDir}/env.yml"

    input:
    path taxonomy
    val taxon
    val rank

    output:
    path 'ranks.tsv'

    script:
    """
    Rscript - "${taxonomy}" "${taxon}" <<'RSCRIPT'
    library(rotl)
    args <- commandArgs(trailingOnly = TRUE)
    n_cols <- length(strsplit(readLines(args[1], n = 1), "|", fixed = TRUE)[[1]])

    tax <- read.table(args[1], sep = "|", skip = 1, header = FALSE,
        colClasses = c("integer", "integer", "character", "character", rep("NULL", n_cols - 4)),
        quote = "", comment.char = "", fill = TRUE, strip.white = TRUE)
    names(tax) <- c("ott_id", "parent_id", "name", "rank")
    tax[["name"]] <- trimws(tax[["name"]])
    tax[["rank"]] <- trimws(tax[["rank"]])

    ott_id <- tnrs_match_names(args[2], do_approximate_matching = FALSE)[["ott_id"]]
    if (length(ott_id) != 1 || is.na(ott_id)) stop("Root taxon unresolved: ", args[2])
    root <- match(ott_id, tax[["ott_id"]])
    if (is.na(root)) stop("Root taxon not found in local OTT: ", args[2])

    selected <- seq_len(nrow(tax)) == root
    frontier <- tax[["ott_id"]][root]
    while (length(frontier)) {
        children <- !selected & tax[["parent_id"]] %in% frontier
        selected <- selected | children
        frontier <- tax[["ott_id"]][children]
    }

    ranks <- tax[selected & tax[["rank"]] == "${rank}", c("name", "ott_id")]
    names(ranks)[1] <- "id"
    ranks[["id"]] <- gsub("[^[:alnum:]_.-]", "_", ranks[["id"]])
    duplicate <- duplicated(ranks[["id"]]) | duplicated(ranks[["id"]], fromLast = TRUE)
    ranks[["id"]][duplicate] <- paste0(ranks[["id"]][duplicate], "_ott", ranks[["ott_id"]][duplicate])
    write.table(ranks[order(ranks[["id"]]), ], "ranks.tsv", sep = "\\t", row.names = FALSE, quote = FALSE)
    RSCRIPT
    """
}
