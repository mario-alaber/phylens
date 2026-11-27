process FOCAL {
    tag "${group.id}"
    conda "${projectDir}/env.yml"

    input:
    val group
    val min
    val max

    output:
    tuple val(group), path("${group.id}.focal.nwk"), stdout

    script:
    """
    Rscript -e '
        library(rotl)
        library(ape)

        empty_result <- function() {
            invisible(file.create("${group.id}.focal.nwk"))
            cat("NA")
            quit(status = 0)
        }

        ott_id <- ${group.ott_id}

        info <- tryCatch(
            tol_node_info(ott_id = ott_id),
            error = function(e) {
                if (grepl("pruned_ott_id|invalid_ott_id", conditionMessage(e)))
                    empty_result()
                stop(e)
            }
        )

        if (info[["num_tips"]] < ${min} || info[["num_tips"]] > ${max})
            empty_result()

        node_id <- info[["node_id"]]

        tree <- tol_subtree(node_id = node_id, label_format = "name_and_id")

        tree[["tip.label"]] <- gsub("[^[:alnum:]_.-]", "_", tree[["tip.label"]])
        tree[["node.label"]] <- gsub("[^[:alnum:]_.-]", "_", tree[["node.label"]])

        write.tree(tree, "${group.id}.focal.nwk")

        cat(node_id)
    '
    """
}
