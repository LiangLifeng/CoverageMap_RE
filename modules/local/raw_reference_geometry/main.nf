// Shared production DAG for independent reference and update modes.
process RAW_REFERENCE_DISPATCH {
    tag 'sqlite-gcf-dispatch'
    input:
    path index, stageAs: 'reference.sqlite'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'dispatch', emit: directory
    script:
    def root = launchDir.resolve(params.reference_geometry_dir).toString()
    """
    python query_code/bin/raw_reference_update.py dispatch --index "${index}" --root "${root}" --output dispatch \
        --mode ${params.run_mode} --sampling-unit ${params.sampling_unit} --min-mapq ${params.min_mapq} \
        --coverage-alignment-policy ${params.coverage_alignment_policy} --m5-policy ${params.m5_policy} \
        --min-reference-depth ${params.min_reference_depth} \
        --batch-groups ${params.reference_inventory_batch_groups} --batch-records ${params.reference_inventory_batch_records}
    """
}

process RAW_REFERENCE_INVENTORY {
    tag "${batch_id}"
    input:
    tuple val(batch_id), path(batch, stageAs: 'batch.json'), path(context, stageAs: 'context.json')
    path index, stageAs: 'reference.sqlite'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'inventory', emit: directory
    script:
    """
    python query_code/bin/raw_reference_update.py inventory --index "${index}" --batch "${batch}" \
        --context "${context}" --output inventory --workers ${task.cpus} \
        --max-files ${params.reference_shard_files} --target-mib ${params.reference_shard_mib}
    """
}

process RAW_REFERENCE_SOURCE_SHARD {
    tag "${key.getGroupTarget()}:${sid}"
    input:
    tuple val(key), val(sid), val(group_origin), val(context_origin), path(group, stageAs: 'group.json'), path(shard, stageAs: 'shard.json'), path(context, stageAs: 'context.json')
    path code, stageAs: 'query_code/bin/*'
    output:
    tuple val(key), val(sid), val(group_origin), val(context_origin), path('shard_receipt.json'), emit: receipt
    script:
    """
    python query_code/bin/raw_reference_update.py build --group "${group}" --shard "${shard}" \
        --context "${context}" --output shard_receipt.json --workers ${task.cpus}
    """
}

process RAW_REFERENCE_GCF_GATHER {
    tag "${gid}"
    input:
    tuple val(gid), path(group, stageAs: 'group.json'), path(context, stageAs: 'context.json'), path(receipts, stageAs: 'shard????/*')
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'group_receipt.json', emit: receipt
    script:
    """
    python query_code/bin/raw_reference_update.py gather --group "${group}" --context "${context}" \
        --receipts shard*/shard_receipt.json --output group_receipt.json --workers ${task.cpus}
    """
}

process RAW_REFERENCE_SEAL {
    tag 'reference-receipt-seal'
    input:
    path dispatch
    path receipts, stageAs: 'receipt????/*'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'sealed.json', emit: sealed
    script:
    """
    python query_code/bin/raw_reference_update.py seal --context "${dispatch}/context.json" \
        --roster "${dispatch}/roster.json" --receipts receipt*/*.json --output sealed.json
    """
}
