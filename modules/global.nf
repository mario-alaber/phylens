process GLOBAL {
    tag "${group.id}"
    conda "${projectDir}/env.yml"

    input:
    tuple val(group), path(focal_tree)
    val min_ratio
    val max
    path r_lib

    output:
    tuple val(group), path("${group.id}.global.nwk"), path('global_info.tsv'), optional: true

    script:
    """
    R_LIBS="${r_lib}" Rscript --vanilla - <<'RSCRIPT'
    tree <- ape::read.tree("${focal_tree}")
    result <- phylens::global(tree, ${min_ratio}, ${max}, node_id = "${group.node_id}")
    if (!is.null(result)) {
        ape::write.tree(result\$tree, "${group.id}.global.nwk")
        info <- data.frame(node_id = result\$node_id,
                           ott_id = format(result\$ott_id, scientific = FALSE, trim = TRUE),
                           external_ratio = result\$external_ratio)
        write.table(info, "global_info.tsv", sep = "\\t", row.names = FALSE,
                    col.names = FALSE, quote = FALSE, na = "NA")
    }
    RSCRIPT
    """
}
