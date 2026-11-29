include { RAW_QUERY_PLAN } from '../modules/local/raw_query_plan/main'
include { RAW_QUERY_CHUNK } from '../modules/local/raw_query_chunk/main'
include { RAW_QUERY_CHUNK_COLLECT } from '../modules/local/raw_query_chunk_collect/main'
include { QUERY_DIAGNOSTICS as RAW_QUERY_DIAGNOSTICS } from '../modules/local/query_diagnostics/main'

workflow RAW_CRAM_QUERIES {
    take:
    ch_manifest  // value: original TSV
    ch_index     // value: raw-CRAM metadata SQLite
    ch_code      // value: tracked Python entry points and every local helper
    ch_fai_map   // value: optional FAI mapping file list
    ch_plotter   // value: legacy diagnostics renderer

    main:
    RAW_QUERY_PLAN(ch_manifest, ch_index, ch_code, ch_fai_map)
    ch_queries = RAW_QUERY_PLAN.out.tasks
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple([id: row.query_id], row.payload,
                  row.inputs ? row.inputs.split('\\|').collect { name -> file(name) } : [])
        }
    ch_chunks = ch_queries
        .buffer(size: params.query_chunk_size.toInteger(), remainder: true)
        .map { rows ->
            tuple([id: "chunk_${rows[0][0].id}"], rows.collect { row -> row[1] },
                  rows.collectMany { row -> row[2] }.unique().sort())
        }
    RAW_QUERY_CHUNK(ch_chunks, ch_code)
    ch_receipts = RAW_QUERY_CHUNK.out.receipts.toSortedList()
    RAW_QUERY_CHUNK_COLLECT(RAW_QUERY_PLAN.out.roster, ch_receipts, ch_code)
    if (params.diagnostics.toString().toBoolean() && params.result_storage != 'compact') {
        ch_nulls = ch_queries.map { meta, payload, dependencies -> meta.id }.toSortedList()
            .combine(RAW_QUERY_CHUNK_COLLECT.out.summary)
            .map { ids, summary ->
                def directories = ids.collect { id -> file("${params.outdir}/queries/${id}") }
                    .findAll { directory -> directory.resolve('null.tsv.gz').exists() }
                tuple(directories.collect { directory -> directory.name }, directories)
            }
        RAW_QUERY_DIAGNOSTICS(RAW_QUERY_CHUNK_COLLECT.out.summary, ch_nulls, ch_plotter)
    }

    emit:
    results = RAW_QUERY_CHUNK.out.receipts
    summary = RAW_QUERY_CHUNK_COLLECT.out.summary
    versions = RAW_QUERY_PLAN.out.versions.mix(RAW_QUERY_CHUNK.out.versions, RAW_QUERY_CHUNK_COLLECT.out.versions)
}

