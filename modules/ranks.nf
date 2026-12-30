process RANKS {
    tag "${taxon}"
    conda "${projectDir}/env.yml"

    input:
    path taxonomy
    val taxon
    val rank
    path r_lib

    output:
    path 'ranks.tsv'

    script:
    """
    R_LIBS="${r_lib}" Rscript --vanilla - "${taxonomy}" "${taxon}" "${rank}" <<'RSCRIPT'
    args <- commandArgs(trailingOnly = TRUE)
    groups <- phylens::ranks(args[1], args[2], args[3])
    groups\$ott_id <- if (nrow(groups)) format(groups\$ott_id, scientific = FALSE, trim = TRUE) else character()
    write.table(groups, "ranks.tsv", sep = "\\t", row.names = FALSE, quote = FALSE)
    RSCRIPT
    """
}
