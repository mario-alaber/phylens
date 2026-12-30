process METADATA {
    tag "${group.id} (${group.type})"
    conda "${projectDir}/env.yml"

    input:
    tuple val(group), path(tree)
    path r_lib

    output:
    tuple val(group), path(tree), path("${group.id}.${group.type}.metadata.tsv")

    script:
    def ott = group.ott_id == null ? 'NA_real_' : group.ott_id
    """
    R_LIBS="${r_lib}" Rscript --vanilla - <<'RSCRIPT'
    tree <- ape::read.tree("${tree}")
    result <- phylens::metadata(tree, ott_id = ${ott})
    write.table(result, "${group.id}.${group.type}.metadata.tsv", sep = "\\t",
                row.names = FALSE, quote = FALSE, na = "NA")
    RSCRIPT
    """
}
