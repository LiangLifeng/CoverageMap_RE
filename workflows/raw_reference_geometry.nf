include { RAW_REFERENCE_PLAN; RAW_REFERENCE_BUILD; RAW_REFERENCE_SEAL } from '../modules/local/raw_reference_geometry/main'

workflow RAW_REFERENCE_GEOMETRY {
    take:
    ch_index
    ch_code

    main:
    RAW_REFERENCE_PLAN(ch_index, ch_code)
    RAW_REFERENCE_BUILD(RAW_REFERENCE_PLAN.out.specs.flatten(), ch_code)
    RAW_REFERENCE_SEAL(RAW_REFERENCE_PLAN.out.manifest, RAW_REFERENCE_BUILD.out.receipt.toList(), ch_code)

    emit:
    sealed = RAW_REFERENCE_SEAL.out.sealed
}
