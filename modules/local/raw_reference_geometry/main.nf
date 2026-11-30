process RAW_REFERENCE_PLAN {
    tag 'reference-geometry-plan'
    input:
    path index, stageAs: 'reference.sqlite'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'reference_plan/group-*.json', emit: specs
    path 'reference_plan/manifest.json', emit: manifest
    script:
    def root = launchDir.resolve(params.reference_geometry_dir).toString()
    """
    python query_code/bin/raw_reference_geometry.py plan --index "${index}" --output reference_plan --root "${root}" \
        --sampling-unit ${params.sampling_unit} --min-mapq ${params.min_mapq} \
        --coverage-alignment-policy ${params.coverage_alignment_policy} --m5-policy ${params.m5_policy} \
        --min-reference-depth ${params.min_reference_depth}
    """
}

process RAW_REFERENCE_BUILD {
    tag "${spec.simpleName}"
    input:
    path spec
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'group_receipt.json', emit: receipt
    script:
    def root = launchDir.resolve(params.reference_geometry_dir).toString()
    """
    python query_code/bin/raw_reference_geometry.py build --spec "${spec}" --root "${root}" --receipt group_receipt.json
    """
}

process RAW_REFERENCE_SEAL {
    tag 'reference-geometry-seal'
    input:
    path manifest
    path receipts, stageAs: 'group????/*'
    path code, stageAs: 'query_code/bin/*'
    output:
    path 'sealed.json', emit: sealed
    script:
    def root = launchDir.resolve(params.reference_geometry_dir).toString()
    """
    python query_code/bin/raw_reference_geometry.py seal --manifest "${manifest}" --root "${root}" \
        --receipts group*/group_receipt.json --output sealed.json
    """
}
