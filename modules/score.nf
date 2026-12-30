process SCORE {
    conda "${projectDir}/env.yml"

    input:
    path summary
    val p
    path r_lib

    output:
    path 'scores.tsv'

    script:
    """
    R_LIBS="${r_lib}" Rscript --vanilla - <<'RSCRIPT'
    meta <- read.delim("${summary}", colClasses = c(id = "character", type = "character"),
                       check.names = FALSE, quote = "", comment.char = "")
    groups <- split(meta, meta\$id)
    rows <- lapply(groups, function(group) {
        fm <- group[group\$type == "focal", , drop = FALSE]
        gm <- group[group\$type == "global", , drop = FALSE]
        if (nrow(fm) != 1L || nrow(gm) > 1L) stop("Invalid metadata pair.")
        if (nrow(gm) == 0L) gm <- NULL
        data.frame(id = fm\$id, phylens::score(fm, gm, p = ${p}))
    })
    scores <- if (length(rows)) do.call(rbind, rows) else
        data.frame(id = character(), focal_score = numeric(), combined_score = numeric())
    scores <- scores[order(-scores\$focal_score, scores\$id, na.last = TRUE), , drop = FALSE]
    write.table(scores, "scores.tsv", sep = "\\t", row.names = FALSE,
                quote = FALSE, na = "NA")
    RSCRIPT
    """
}
