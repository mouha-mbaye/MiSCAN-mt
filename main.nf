nextflow.enable.dsl=2

process CALL_VARIANTS {
    tag "prepared_inputs"
    container params.container
    publishDir params.outdir, mode: 'copy', overwrite: false

    input:
    path variant_config, stageAs: 'variant_calling.yml'
    path eligibility_config, stageAs: 'analytical_eligibility.yml'
    path trimmed_metrics, stageAs: 'metrics.tsv'
    path mt_paf, stageAs: 'mt.paf'
    path nuclear_paf, stageAs: 'nuclear.paf'
    path analytical_subjects, stageAs: 'eligibility.tsv'
    path reference, stageAs: 'reference.fasta'
    path targets, stageAs: 'targets.tsv'

    output:
    path 'variant_calling'

    script:
    """
    Rscript "${projectDir}/bin/call_variants.R" \
      "${variant_config}" "${eligibility_config}" "${trimmed_metrics}" \
      "${mt_paf}" "${nuclear_paf}" "${analytical_subjects}" \
      "${reference}" "${targets}" variant_calling
    """
}

workflow {
    if (!params.metrics) error "Missing required option --metrics"
    if (!params.mt_paf) error "Missing required option --mt_paf"
    if (!params.nuclear_paf) error "Missing required option --nuclear_paf"
    if (!params.eligibility) error "Missing required option --eligibility"
    if (!params.outdir) error "Missing required option --outdir"
    if (!params.container) error "Missing required option --container"
    CALL_VARIANTS(
        file(params.variant_config, checkIfExists: true),
        file(params.eligibility_config, checkIfExists: true),
        file(params.metrics, checkIfExists: true),
        file(params.mt_paf, checkIfExists: true),
        file(params.nuclear_paf, checkIfExists: true),
        file(params.eligibility, checkIfExists: true),
        file(params.reference, checkIfExists: true),
        file(params.targets, checkIfExists: true)
    )
}
