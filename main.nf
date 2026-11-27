include { REPORT_START; REPORT_FINISH } from './modules/report.nf'
include { RANKS    } from './modules/ranks.nf'
include { FOCAL    } from './modules/focal.nf'
include { GLOBAL   } from './modules/global.nf'
include { METADATA } from './modules/metadata.nf'
include { SCORE    } from './modules/score.nf'

workflow {
    main:

    taxonomy = file(params.input, checkIfExists: true)
    report = REPORT_START(taxonomy, params, workflow)
    workflow.onComplete = {
        REPORT_FINISH(report, workflow)
    }

    RANKS(taxonomy, params.taxon, params.rank)

    groups = RANKS.out
        .splitCsv(header: true, sep: '\t')
        .map { row -> [id: row.id, type: 'focal', ott_id: row.ott_id.toLong()] }
    FOCAL(groups, params.min_focal_size, params.max_focal_size)

    focal = FOCAL.out.map { group, tree, output ->
        if (tree.size() == 0) {return null}
        tuple(group + [node_id: output.trim()], tree)
    }

    if (params.run_global) {
        GLOBAL(focal, params.min_external_ratio, params.max_global_size)
        global = GLOBAL.out.map { group, tree, output ->
            if (tree.size() == 0) {return null}
            def (node_id, ott_id, ratio) = output.trim().split(',', -1)
            tuple(group + [
                type: 'global',
                node_id: node_id,
                ott_id: ott_id == 'NA' ? null : ott_id.toLong(),
                external_ratio: ratio.toDouble()
            ], tree)
        }
        trees = focal.mix(global)
    } else {
        trees = focal
    }

    METADATA(trees)
    metadata = METADATA.out
        .map { group, tree, file ->
            def lines = file.text.readLines()*.split('\t', -1)
            group + lines.transpose().collectEntries()
        }

    paired_metadata = metadata
        .map { group -> tuple(group.id, group) }
        .groupTuple()
    summary = metadata
        .collect()
        .map { rows ->
            rows.sort { a, b ->
                (a.id.toLowerCase() <=> b.id.toLowerCase()) ?: (a.type <=> b.type)
            }
            def columns = rows.collectMany { it.keySet().toList() }.unique()
            ([columns.join('\t')] + rows.collect { row ->
                columns.collect { key -> row[key] == null ? 'NA' : row[key].toString() }.join('\t')
            }).join('\n') + '\n'
        }
        .collectFile(name: 'summary.tsv', newLine: false)
    scores = paired_metadata
        .map { id, pair -> [id: id, focal_score: SCORE(pair, params.minkowski_p, false), combined_score: params.run_global ? SCORE(pair, params.minkowski_p, true) : null] }
        .toList()
        .map { rows ->
            rows.sort { a, b ->
                ((b.focal_score == null ? -1 : b.focal_score) <=> (a.focal_score == null ? -1 : a.focal_score)) ?: (a.id <=> b.id)
            }
            (['id\tfocal_score\tcombined_score'] + rows.collect { row ->
                "${row.id}\t${row.focal_score == null ? 'NA' : row.focal_score}\t${row.combined_score == null ? 'NA' : row.combined_score}"
            }).join('\n') + '\n'
        }
        .collectFile(name: 'scores.tsv', newLine: false)

    publish:
    ranks = RANKS.out
    individual = METADATA.out
    summary = summary
    scores = scores
}

output {
    ranks {
        path ''
    }
    individual {
        path { group, tree, metadata -> "${group.id}/" }
    }
    summary {
        path ''
    }
    scores {
        path ''
    }
}
