process RAW_QUERY_CHUNK_COLLECT {
    tag 'query-summary'
    label 'raw_query_control'

    input:
    path roster, stageAs: 'roster.json'
    val receipts  // completion barrier only; validated published receipts are authoritative
    path code, stageAs: 'query_code/bin/*'

    output:
    path 'collected', emit: summary
    path 'versions.yml', emit: versions

    script:
    def grid = params.jaccard_coverage_thresholds ? "--jaccard-coverage-thresholds ${params.jaccard_coverage_thresholds}" : ''
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_cram_query.py collect --roster "${roster}" --results-root "${task.ext.result_root}" --output collected --require-execution-marker --result-storage ${params.result_storage} \
        --jaccard-methods "${params.jaccard_methods}" \
        --jaccard-coverage-threshold ${params.jaccard_coverage_threshold} ${grid}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_cram_query.py: \$(raw_cram_query.py --version)
    VERSIONS
    """

    stub:
    def grid = params.jaccard_coverage_thresholds ? "--jaccard-coverage-thresholds ${params.jaccard_coverage_thresholds}" : ''
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_cram_query.py collect --roster "${roster}" --results-root "${task.ext.result_root}" --output collected --require-execution-marker --result-storage ${params.result_storage} --chunk-stub \
        --jaccard-methods "${params.jaccard_methods}" \
        --jaccard-coverage-threshold ${params.jaccard_coverage_threshold} ${grid}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_cram_query.py: "stub"
    VERSIONS
    """
}
