include { REPORT_START; REPORT_FINISH } from './modules/report.nf'
include { INSTALL   } from './modules/install.nf'
include { RANKS     } from './modules/ranks.nf'
include { FOCAL     } from './modules/focal.nf'
include { GLOBAL    } from './modules/global.nf'
include { METADATA  } from './modules/metadata.nf'
include { SCORE     } from './modules/score.nf'
include { VISUALIZE } from './modules/visualize.nf'

workflow {
    main:
    taxonomy = file(params.input, checkIfExists: true)
    report = REPORT_START(taxonomy, params, workflow)
    workflow.onComplete = {
        REPORT_FINISH(report, workflow)
    }

    package_files = ['DESCRIPTION', 'NAMESPACE'].collect {
        file("${projectDir}/${it}", checkIfExists: true)
    }
    ['man', 'LICENSE', 'LICENSE.md', 'inst'].each { name ->
        def item = file("${projectDir}/${name}")
        if (item.exists()) package_files.add(item)
    }
    package_r = files("${projectDir}/R/*.R", checkIfExists: true)
    INSTALL(package_files, package_r)
    r_lib = INSTALL.out

    RANKS(taxonomy, params.taxon, params.rank, r_lib)
    groups = RANKS.out
        .splitCsv(header: true, sep: '\t')
        .map { row -> [id: row.id, type: 'focal', ott_id: row.ott_id.toLong()] }

    FOCAL(groups, params.min_focal_size, params.max_focal_size, r_lib)
    focal = FOCAL.out.map { group, tree, info ->
        tuple(group + [node_id: info.text.trim()], tree)
    }

    plots = channel.empty()
    if (params.run_global) {
        GLOBAL(focal, params.min_external_ratio, params.max_global_size, r_lib)
        global = GLOBAL.out.map { group, tree, info ->
            def (node_id, ott_id, ratio) = info.text.trim().split('\t', -1)
            tuple(group + [
                type: 'global',
                node_id: node_id,
                ott_id: ott_id == 'NA' ? null : ott_id.toLong(),
                external_ratio: ratio.toDouble()
            ], tree)
        }
        trees = focal.mix(global)
        if (params.run_visualize) {
            pairs = focal.map { group, tree -> tuple(group.id, tree) }
                .join(global.map { group, tree -> tuple(group.id, tree) })
            VISUALIZE(pairs, params.visualize_type, r_lib)
            plots = VISUALIZE.out
        }
    } else {
        trees = focal
    }

    METADATA(trees, r_lib)
    metadata = METADATA.out.map { group, tree, meta ->
        def lines = meta.text.readLines()*.split('\t', -1)
        group + lines.transpose().collectEntries()
    }
    summary = metadata.toList()
        .map { rows ->
            rows.sort { a, b ->
                (a.id.toLowerCase() <=> b.id.toLowerCase()) ?: (a.type <=> b.type)
            }
            def columns = rows.collectMany { it.keySet().toList() }.unique()
            if (!columns) columns = ['id', 'type', 'ott_id', 'node_id', 'n_tips',
                                     'taxonomic_coverage', 'taxonomic_purity', 'resolution_ratio']
            ([columns.join('\t')] + rows.collect { row ->
                columns.collect { key -> row[key] == null ? 'NA' : row[key].toString() }.join('\t')
            }).join('\n') + '\n'
        }
        .collectFile(name: 'summary.tsv', newLine: false)
    SCORE(summary, params.minkowski_p, r_lib)

    publish:
    ranks = RANKS.out
    individual = METADATA.out
    summary = summary
    scores = SCORE.out
    plots = plots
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
    plots {
        path { id, svg -> "${id}/" }
    }
}
