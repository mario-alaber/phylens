// Query OpenTree directly from the Nextflow launcher, not from a task.
def REPORT_OPENTREE() {
    def result = [synthetic_tree: 'NA', synthetic_ott: 'NA', remote_ott: 'NA']
    def endpoints = ['tree_of_life/about', 'taxonomy/about']
    endpoints.each { endpoint ->
        def connection = null
        try {
            connection = new URL("https://api.opentreeoflife.org/v3/${endpoint}").openConnection()
            connection.requestMethod = 'POST'
            connection.connectTimeout = 10000
            connection.readTimeout = 15000
            connection.doOutput = true
            connection.setRequestProperty('Content-Type', 'application/json')
            connection.outputStream.withCloseable { stream -> stream.write('{}'.getBytes('UTF-8')) }
            def info = connection.inputStream.withCloseable { stream -> new groovy.json.JsonSlurper().parse(stream) }
            if (endpoint == 'tree_of_life/about') {
                result.synthetic_tree = info.synth_id ?: 'NA'
                result.synthetic_ott = info.taxonomy_version ?: 'NA'
            } else {
                result.remote_ott = info.version ?: 'NA'
            }
        } catch (Exception e) {
            System.err.println("WARNING: REPORT could not query ${endpoint}: ${e.message}")
        }
        connection?.disconnect()
    }
    return result
}

// Record the actual input file, even if its release label is unavailable.
def REPORT_START(taxonomy, parameters, wf) {
    def versionFile = taxonomy.parent.resolve('version.txt')
    def digest = java.security.MessageDigest.getInstance('SHA-256')
    new java.security.DigestInputStream(taxonomy.toFile().newInputStream(), digest).withCloseable { stream ->
        stream.transferTo(java.io.OutputStream.nullOutputStream())
    }
    def data = [
        phylens_revision: wf.revision ?: 'NA',
        phylens_commit: wf.commitId ?: 'NA',
        nextflow_version: wf.nextflow.version.toString(),
        run_name: wf.runName,
        execution_start: wf.start,
        resumed: wf.resume,
        local_ott_version: versionFile.toFile().isFile() ? versionFile.toFile().text.trim() : 'NA',
        local_ott_sha256: digest.digest().encodeHex().toString(),
        opentree_api: 'v3'
    ]
    REPORT_OPENTREE().each { key, value -> data["${key}_start".toString()] = value }
    parameters.each { key, value -> data["param.${key}".toString()] = value }
    return data
}

def REPORT_FINISH(data, wf) {
    def end = REPORT_OPENTREE()
    end.each { key, value -> data["${key}_end".toString()] = value }
    def keys = ['synthetic_tree', 'synthetic_ott', 'remote_ott']
    data.opentree_version_check = keys.any { key -> data["${key}_start".toString()] != 'NA' && end[key] != 'NA' && data["${key}_start".toString()] != end[key] } ? 'changed' :
        (keys.any { key -> data["${key}_start".toString()] == 'NA' || end[key] == 'NA' } ? 'unknown' : 'unchanged')
    data.execution_end = wf.complete
    data.execution_success = wf.success
    if (data.opentree_version_check != 'unchanged') {
        System.err.println("WARNING: REPORT OpenTree version check: ${data.opentree_version_check}")
    }
    if (wf.resume) {
        System.err.println('WARNING: REPORT remote versions describe this invocation, not necessarily cached trees.')
    }
    def directory = new File(wf.outputDir.toString())
    directory.mkdirs()
    def text = 'parameter\tvalue\n' + data.collect { key, value ->
        def cleanKey = key == null ? 'NA' : key.toString().replaceAll(/[\t\r\n]+/, ' ')
        def cleanValue = value == null ? 'NA' : value.toString().replaceAll(/[\t\r\n]+/, ' ')
        "${cleanKey}\t${cleanValue}"
    }.join('\n') + '\n'
    new File(directory, 'report.tsv').setText(text, 'UTF-8')
}
