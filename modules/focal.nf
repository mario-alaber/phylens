process FOCAL {
    tag "${group.id}"
    conda "${projectDir}/env.yml"

    input:
    val group
    val min
    val max
    path r_lib

    output:
    tuple val(group), path("${group.id}.focal.nwk"), path('node_id.txt'), optional: true

    script:
    """
    R_LIBS="${r_lib}" Rscript --vanilla - <<'RSCRIPT'
    result <- phylens::focal(${group.ott_id}, ${min}, ${max})
    if (!is.null(result)) {
        ape::write.tree(result\$tree, "${group.id}.focal.nwk")
        writeLines(result\$node_id, "node_id.txt")
    }
    RSCRIPT
    """
}
