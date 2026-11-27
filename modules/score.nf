def SCORE(groups, p, run_global) {

    def focal = groups.find { it.type == 'focal' }
    if (focal == null)
        return null

    def values = [
        focal?.taxonomic_coverage,
        focal?.taxonomic_purity,
        focal?.resolution_ratio
    ]

    if (run_global) {
        def global = groups.find { it.type == 'global' }
        if (global == null)
            return null
        values.add(global.resolution_ratio)
    }

    if (values.any { it == null || it == 'NA' })
        return null

    return 1 - Math.pow(
        values.collect { Math.pow(1 - it.toDouble(), p) }.sum() / values.size(),
        1.0 / p
    )
}
