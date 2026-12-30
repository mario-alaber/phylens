process VISUALIZE {
    tag "${id}"
    conda "${projectDir}/env.yml"

    input:
    tuple val(id), path(focal_tree), path(global_tree)
    val type
    path r_lib

    output:
    tuple val(id), path("${id}.svg")

    script:
    """
    R_LIBS="${r_lib}" Rscript --vanilla - <<'RSCRIPT'
    focal <- ape::read.tree("${focal_tree}")
    global <- ape::read.tree("${global_tree}")
    grDevices::svg("${id}.svg", width = 10, height = 10)
    tryCatch(phylens::visualize(focal, global, type = "${type}"),
             finally = grDevices::dev.off())
    RSCRIPT
    """
}
