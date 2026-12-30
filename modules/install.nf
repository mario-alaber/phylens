process INSTALL {
    conda "${projectDir}/env.yml"
    cache 'deep'
    stageInMode 'copy'

    input:
    path 'pkg'

    output:
    path 'phylens-lib'

    script:
    """
    mkdir -p phylens-lib
    R CMD INSTALL --library="\$PWD/phylens-lib" pkg
    R_LIBS="\$PWD/phylens-lib" Rscript --vanilla -e 'stopifnot(requireNamespace("phylens", quietly = TRUE))'
    """
}
