#!/usr/bin/env nextflow
include { RAW_CRAM_QUERIES } from '../workflows/raw_cram_queries'
include { RAW_REFERENCE_GEOMETRY } from '../workflows/raw_reference_geometry'

workflow {
    if (!(params.run_mode in ['reference', 'update', 'query']))
        error '--run_mode must be reference, update or query'
    if (!(params.task_max_retries.toString() ==~ /[0-9]+/) || !(params.task_retry_cpu_cap.toString() ==~ /[1-9][0-9]*/))
        error 'task_max_retries must be nonnegative and task_retry_cpu_cap must be positive'
    if (!(params.nhb_retry_exclusive.toString().toLowerCase() in ['true', 'false']))
        error 'nhb_retry_exclusive must be true or false'
    if (params.run_mode in ['reference', 'update']) {
        if (!params.index || !params.reference_geometry_dir)
            error 'Reference/update mode requires --index and --reference_geometry_dir'
        def positive = [params.reference_inventory_batch_groups, params.reference_inventory_batch_records,
                        params.reference_inventory_cpus, params.reference_build_cpus, params.reference_build_workers, params.reference_gather_cpus,
                        params.reference_shard_files, params.reference_shard_mib]
        if (positive.any { value -> !(value.toString() ==~ /[1-9][0-9]*/) })
            error 'Reference/update batch, shard and CPU parameters must be positive integers'
        if (params.reference_build_workers.toInteger() > params.reference_build_cpus.toInteger())
            error 'reference_build_workers must not exceed reference_build_cpus'
        def optional = [params.reference_inventory_max_forks, params.reference_build_max_forks,
                        params.reference_gather_max_forks, params.reference_queue_size]
        if (optional.any { value -> value != null && !(value.toString() ==~ /[1-9][0-9]*/) })
            error 'Reference/update concurrency and queue limits must be positive integers'
        RAW_REFERENCE_GEOMETRY(
            channel.value(file(params.index, checkIfExists: true)),
            channel.value(files("${projectDir}/../bin/*.py", checkIfExists: true))
        )
    } else {
    if (!params.manifest || !params.index || params.alpha == null)
        error 'Specify --manifest, --index and --alpha'
    if (params.fai_map != null && params.fai_dir != null)
        error 'Specify at most one of --fai_map or --fai_dir; SQL FNA/FAI catalog needs neither'
    if ((params.bin_count == null) == (params.window_size == null))
        error 'Specify exactly one of --bin_count or --window_size'
    if (!(params.diagnostics.toString().toLowerCase() in ['true', 'false']))
        error '--diagnostics must be true or false'
    if (params.diagnostics_cpus.toInteger() < 1 || params.query_cpus.toInteger() < 1)
        error 'CPU parameters must be positive'
    if (!(params.query_chunk_size.toString() ==~ /[1-9][0-9]*/))
        error '--query_chunk_size must be a positive integer'
    if (!(params.result_storage.toString() in ['compact', 'lossless']))
        error '--result_storage must be compact or lossless'
    if (!(params.query_engine in ['rust', 'python']))
        error '--query_engine must be rust or python'
    if (!(params.high_depth_mode in ['full', 'matched']))
        error '--high_depth_mode must be full or matched'
    if (params.high_depth_mode == 'matched' && params.high_target_depth == null)
        error '--high_target_depth is required with --high_depth_mode matched'
    if (params.high_depth_mode == 'full' && params.high_target_depth != null)
        error '--high_target_depth is only allowed with --high_depth_mode matched'
    if (params.high_target_depth != null && (!params.high_target_depth.toString().isDouble() ||
        !Double.isFinite(params.high_target_depth.toString().toDouble()) || params.high_target_depth.toString().toDouble() <= 0))
        error '--high_target_depth must be positive and finite'
    if (params.query_max_forks != null && !(params.query_max_forks.toString() ==~ /[1-9][0-9]*/))
        error '--query_max_forks must be positive'
    if (params.query_engine == 'rust') {
        if (!params.reference_geometry_dir || !params.query_native_library || !params.query_blas_library)
            error 'Rust query requires sealed --reference_geometry_dir, --query_native_library and --query_blas_library'
        if (params.result_storage != 'compact' || params.diagnostics.toString().toBoolean())
            error 'Rust query supports compact scoring only; use explicit Python lossless baseline for diagnostics'
        if (params.query_native_memory_mib.toInteger() < 1 || params.query_native_scratch_mib.toInteger() < 1)
            error 'Native workspace and scratch budgets must be positive'
    }
    RAW_CRAM_QUERIES(
        channel.value(file(params.manifest, checkIfExists: true)),
        channel.value(file(params.index, checkIfExists: true)),
        channel.value(files("${projectDir}/../bin/*.py", checkIfExists: true)),
        channel.value(params.fai_map ? [file(params.fai_map, checkIfExists: true)] : []),
        channel.value([file("${projectDir}/../bin/diagnostics/query_similarity_plot.py", checkIfExists: true),
                       file("${projectDir}/../bin/result_storage.py", checkIfExists: true)])
    )
    }
}
