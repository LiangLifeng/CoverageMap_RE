include { RAW_REFERENCE_DISPATCH; RAW_REFERENCE_INVENTORY; RAW_REFERENCE_SOURCE_SHARD; RAW_REFERENCE_GCF_GATHER; RAW_REFERENCE_SEAL } from '../modules/local/raw_reference_geometry/main'

workflow RAW_REFERENCE_GEOMETRY {
    take:
    ch_index
    ch_code

    main:
    RAW_REFERENCE_DISPATCH(ch_index, ch_code)
    ch_inventory_jobs = RAW_REFERENCE_DISPATCH.out.directory
        .map { directory -> directory.resolve('jobs.tsv') }
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.batch, file(row.spec, checkIfExists: true), file(row.context, checkIfExists: true)) }
    RAW_REFERENCE_INVENTORY(ch_inventory_jobs, ch_index, ch_code)

    // Each inventory task releases its own missing GCF shards immediately.
    // No all-inventory collect, no controller-side per-source traversal.
    ch_build_jobs = RAW_REFERENCE_INVENTORY.out.directory
        .map { directory -> directory.resolve('tasks.tsv') }
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple(groupKey(row.gid, row.nshards.toInteger()), row.shard_id.toInteger(),
                  row.group, row.context, file(row.group, checkIfExists: true),
                  file(row.shard, checkIfExists: true), file(row.context, checkIfExists: true))
        }
    RAW_REFERENCE_SOURCE_SHARD(ch_build_jobs, ch_code)

    // A known-size per-GCF groupKey releases gather as soon as its shards finish.
    // It does not wait for unrelated GCFs or inventory tasks.
    ch_gather = RAW_REFERENCE_SOURCE_SHARD.out.receipt
        .groupTuple()
        .map { key, ids, groups, contexts, receipts ->
            if (ids.size() != ids.unique(false).size() || groups.unique(false).size() != 1 || contexts.unique(false).size() != 1)
                error 'Duplicate shard or mismatched group/context'
            tuple(key.getGroupTarget(), file(groups[0], checkIfExists: true),
                  file(contexts[0], checkIfExists: true), receipts)
        }
    RAW_REFERENCE_GCF_GATHER(ch_gather, ch_code)

    // Only the final exact roster completeness check is a global barrier.
    // One ready.json per inventory batch plus one receipt per newly built GCF.
    ch_ready = RAW_REFERENCE_INVENTORY.out.directory.map { directory -> directory.resolve('ready.json') }
    ch_receipts = ch_ready.mix(RAW_REFERENCE_GCF_GATHER.out.receipt).toList()
    RAW_REFERENCE_SEAL(RAW_REFERENCE_DISPATCH.out.directory, ch_receipts, ch_code)

    emit:
    sealed = RAW_REFERENCE_SEAL.out.sealed
    versions = RAW_REFERENCE_DISPATCH.out.versions.mix(RAW_REFERENCE_INVENTORY.out.versions,
        RAW_REFERENCE_SOURCE_SHARD.out.versions, RAW_REFERENCE_GCF_GATHER.out.versions, RAW_REFERENCE_SEAL.out.versions)
}
