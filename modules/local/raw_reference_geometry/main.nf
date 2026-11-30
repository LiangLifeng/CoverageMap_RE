// Shared reference/update DAG; resource and recovery policy lives in conf/.
process RAW_REFERENCE_DISPATCH {
    tag 'sqlite-gcf-dispatch'
    label 'raw_reference_control'
    input:
    path index, stageAs: 'reference.sqlite'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'dispatch', emit: directory
    path 'versions.yml', emit: versions
    script:
    def root = launchDir.resolve(params.reference_geometry_dir).toString()
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_reference_update.py dispatch --index "${index}" --root "${root}" --output dispatch \
        --mode ${params.run_mode} --sampling-unit ${params.sampling_unit} --min-mapq ${params.min_mapq} \
        --coverage-alignment-policy ${params.coverage_alignment_policy} --m5-policy ${params.m5_policy} \
        --min-reference-depth ${params.min_reference_depth} \
        --batch-groups ${params.reference_inventory_batch_groups} --batch-records ${params.reference_inventory_batch_records}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
    stub:
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    mkdir dispatch
    printf 'batch\\tspec\\tcontext\\n' > dispatch/jobs.tsv
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
}

process RAW_REFERENCE_INVENTORY {
    tag "${batch_id}"
    label 'raw_reference_control'
    input:
    tuple val(batch_id), path(batch, stageAs: 'batch.json'), path(context, stageAs: 'context.json')
    path index, stageAs: 'reference.sqlite'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'inventory', emit: directory
    path 'versions.yml', emit: versions
    script:

    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_reference_update.py inventory --index "${index}" --batch "${batch}" \
        --context "${context}" --output inventory --workers ${params.reference_inventory_cpus} \
        --max-files ${params.reference_shard_files} --target-mib ${params.reference_shard_mib}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
    stub:
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    mkdir inventory
    printf 'gid\\tnshards\\tshard_id\\tgroup\\tshard\\tcontext\\n' > inventory/tasks.tsv
    printf '[]\\n' > inventory/ready.json
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
}

process RAW_REFERENCE_SOURCE_SHARD {
    tag "${key.getGroupTarget()}:${sid}"
    label 'raw_reference_bulk'
    input:
    tuple val(key), val(sid), val(group_origin), val(context_origin), path(group, stageAs: 'group.json'), path(shard, stageAs: 'shard.json'), path(context, stageAs: 'context.json')
    path code, stageAs: 'query_code/bin/*'
    output:
    tuple val(key), val(sid), val(group_origin), val(context_origin), path('shard_receipt.json'), emit: receipt
    path 'versions.yml', emit: versions
    script:

    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_reference_update.py build --group "${group}" --shard "${shard}" \
        --context "${context}" --output shard_receipt.json --workers ${params.reference_build_workers}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
    stub:
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    printf '{"status":"STUB"}\\n' > shard_receipt.json
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
}

process RAW_REFERENCE_GCF_GATHER {
    tag "${gid}"
    label 'raw_reference_control'
    input:
    tuple val(gid), path(group, stageAs: 'group.json'), path(context, stageAs: 'context.json'), path(receipts, stageAs: 'shard????/*')
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'group_receipt.json', emit: receipt
    path 'versions.yml', emit: versions
    script:

    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_reference_update.py gather --group "${group}" --context "${context}" \
        --receipts shard*/shard_receipt.json --output group_receipt.json --workers ${params.reference_gather_cpus}
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
    stub:
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    printf '{"status":"STUB"}\\n' > group_receipt.json
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
}

process RAW_REFERENCE_SEAL {
    tag 'reference-receipt-seal'
    label 'raw_reference_control'
    input:
    path dispatch
    path receipts, stageAs: 'receipt????/*'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'sealed.json', emit: sealed
    path 'versions.yml', emit: versions
    script:

    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    raw_reference_update.py seal --context "${dispatch}/context.json" \
        --roster "${dispatch}/roster.json" --receipts ${receipts.collect { "'${it}'" }.join(' ')} --output sealed.json
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
    stub:
    """
    export PATH="\$PWD/query_code/bin:\$PATH"
    printf '{"status":"STUB","not_scientific":true}\\n' > sealed.json
    cat <<-VERSIONS > versions.yml
    "${task.process}":
        raw_reference_update.py: \$(raw_reference_update.py --version)
    VERSIONS
    """
}
