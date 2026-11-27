process GLOBAL {
    tag "${group.id}"
    conda "${projectDir}/env.yml"

    input:
    tuple val(group), path(focal_tree)
    val min_ratio
    val max

    output:
    tuple val(group), path("${group.id}.global.nwk"), stdout

    script:
    """
    Rscript -e '
        library(rotl)
        library(ape)

        n_focal <- length(read.tree("${focal_tree}")[["tip.label"]])

        ancestors <- tol_lineage(
            tol_node_info(node_id = "${group.node_id}", include_lineage = TRUE)
        )
        sizes <- as.numeric(ancestors[["num_tips"]])
        ratios <- (sizes - n_focal) / n_focal

        candidates <- which(
            ratios >= ${min_ratio} &
            sizes <= ${max}
        )

        if (length(candidates) == 0) {
            invisible(file.create("${group.id}.global.nwk"))
            cat("NA,NA,NA")
            quit(status = 0)
        }

        i <- candidates[which.min(sizes[candidates])]

        node_id <- ancestors[["node_id"]][i]
        external_ratio <- ratios[i]
        ott_id <- if (grepl("^ott[0-9]+\$", node_id))
            sub("^ott", "", node_id) else NA_character_

        tree <- tol_subtree(node_id = node_id, label_format = "name_and_id")

        tree[["tip.label"]] <- gsub("[^[:alnum:]_.-]", "_", tree[["tip.label"]])
        tree[["node.label"]] <- gsub("[^[:alnum:]_.-]", "_", tree[["node.label"]])

        write.tree(tree, "${group.id}.global.nwk")

        cat(node_id, ott_id, external_ratio, sep = ",")
    '
    """
}