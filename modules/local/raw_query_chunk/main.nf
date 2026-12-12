process RAW_QUERY_CHUNK {
    tag "${meta.id} (${payloads.size()} queries)"
    label 'raw_query_chunk'

    input:
    tuple val(meta), val(payloads), path(dependencies, stageAs: 'tracked????/*')
    path code, stageAs: 'query_code/bin/*'

    output:
    path 'chunk_receipts.tsv', emit: receipts
    path 'versions.yml', emit: versions

    script:
    def callerMemory = params.nhb_cpu_only ? (params.query_memory ? params.query_memory as nextflow.util.MemoryUnit : null) : task.memory
    if (params.query_engine == 'rust' && (!callerMemory || callerMemory.toMega() < params.query_native_memory_mib.toInteger() + 1024))
        error 'query_memory must cover native workspace plus at least 1024 MiB caller/BLAS headroom; validate actual RSS/cgroup usage'
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    printf '%s\\n' '${payloads.join("' '")}' > payloads.txt
    raw_query_chunk.py --payloads payloads.txt --results-root "${task.ext.result_root}" \
        --failure-root "${task.ext.failure_audit_root}" --temp-root "${params.query_tmp_dir}" \
        --threads ${params.query_cpus} --receipts chunk_receipts.tsv --result-storage ${params.result_storage}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_query_chunk.py: \$(raw_query_chunk.py --version)
    VERSIONS
    """

    stub:
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    printf '%s\\n' '${payloads.join("' '")}' > payloads.txt
    raw_query_chunk.py --payloads payloads.txt --results-root "${task.ext.result_root}" \
        --failure-root "${task.ext.failure_audit_root}" --temp-root "${params.query_tmp_dir}" \
        --threads ${params.query_cpus} --receipts chunk_receipts.tsv --result-storage ${params.result_storage} --stub
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_query_chunk.py: "stub"
    VERSIONS
    """
}
