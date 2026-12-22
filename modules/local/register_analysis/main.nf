/*
 * Record one published file as a Metamist analysis of `type`, in the SG's own project (meta.project), with its
 * secondary files and analysis meta. From nf-align, but registering with bin/register_analysis.py, which takes the
 * analysis meta as JSON, so its values keep their types (dragen_mode is a boolean, contamination a number), where
 * cpg_utils.metamist_registration's --meta k=v makes every value a string. Included as REGISTER_GVCF (the gVCF) and
 * REGISTER_GVCF_QC (its QC metrics). The URIs come from main.nf, built from the same meta fields publishDir
 * publishes with
 */
process REGISTER_ANALYSIS {
    tag "${meta.id}"

    input:
    // secondary: [key: uri]; analysis_meta: [key: value], each value a string, number or boolean. Both keep their
    // order on the command line
    tuple val(meta), val(output), val(secondary), val(analysis_meta)
    val type
    val wait_minutes // how long to wait for every file to be published

    output:
    val meta

    script:
    def attempts = wait_minutes * 6
    def files = ([output] + secondary.values()).join(' ')
    def args = registrationArgs(meta, output, type, secondary, analysis_meta)
    """
    # publishDir copies asynchronously, so the outputs may not be in GCS yet
    for i in \$(seq ${attempts}); do
        python3 -c "import sys; from cpg_utils.existence_checks import exists; sys.exit(not all(map(exists, sys.argv[1:])))" \\
            ${files} && break
        sleep 10
    done

    # fails (listing them) if any file is still missing
    register_analysis.py ${args}
    """

    stub:
    def args = registrationArgs(meta, output, type, secondary, analysis_meta)
    """
    echo register_analysis.py --dry ${args}
    """
}

// the analysis meta as one JSON object, single-quoted for the shell
def registrationArgs(meta, output, type, secondary, analysis_meta) {
    def json = groovy.json.JsonOutput.toJson(analysis_meta).replace("'", "'\\''")
    "--project ${meta.project} --output ${output} --type ${type} --secondary ${keyValues(secondary)} --sgs ${meta.id} --meta '${json}'"
}

def keyValues(map) {
    map.collect { key, value -> "${key}=${value}" }.join(' ')
}
