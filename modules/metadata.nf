process METADATA {
    tag "${group.id} (${group.type})"
    conda "${projectDir}/env.yml"

    input:
    tuple val(group), path(tree)

    output:
    tuple val(group), path(tree), path("*.metadata.tsv")

    script:
    """
    Rscript -e '
        library(rotl)
        library(ape)

        tree <- read.tree("${tree}")
        n_tips <- length(tree[["tip.label"]])
        n_branching <- sum(table(tree[["edge"]][, 1]) >= 2)
        resolution_ratio <- if (n_tips > 2) (n_branching - 1) / (n_tips - 2) else NA_real_

        taxonomic_coverage <- NA_real_
        taxonomic_purity <- NA_real_

        ott_id <- "${group.ott_id ?: ''}"

        if (nzchar(ott_id) && ott_id != "NA") {

            taxonomy <- taxonomy_subtree(
                ott_id = as.numeric(ott_id),
                output_format = "taxa",
                label_format = "id"
            )

            synthetic_ids <- sub(".*ott", "", tree[["tip.label"]])
            taxonomic_ids <- sub(".*ott", "", taxonomy[["tip_label"]])

            n_shared <- length(intersect(synthetic_ids, taxonomic_ids))

            if (length(taxonomic_ids) > 0)
                taxonomic_coverage <- n_shared / length(taxonomic_ids)

            if (n_tips > 0)
                taxonomic_purity <- n_shared / n_tips
        }

        write.table(
            data.frame(n_tips, taxonomic_coverage, taxonomic_purity, resolution_ratio),
            "${group.id}.${group.type}.metadata.tsv",
            sep = "\\t", row.names = FALSE, quote = FALSE, na = "NA"
        )
    '
    """
}