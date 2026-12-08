// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'mge_processing')
options.btype = "tools"

// GenSurv+ : plasmid half of PIPELINE_DESIGN.md Phase 3. Ported from
// ahlorej1/nf-plasmid-amr-analysis's modules/mge_processing.nf -- reshapes
// mefinder's per-plasmid CSV into the TSV integrate_amr_mge (below) expects.
// bin/mge_processing.py is plain stdlib (csv/argparse only), so a bare
// python image is enough -- no pandas/matplotlib needed here (those are
// only pulled in by the collaborator's cohort-level plotting scripts, out
// of scope for this per-sample half).
process MGE_PROCESSING {
    tag "$meta.id/$meta.plasmid_id"
    label 'process_single'

    // See modules/local/plasmid/amr_processing/main.nf's comment -- plain
    // python:3.12-slim lacks procps, which breaks Nextflow's own task
    // wrapper under singularity.
    container "${ workflow.containerEngine == 'singularity' && !params.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.2.1' :
        'quay.io/biocontainers/pandas:2.2.1' }"

    input:
    tuple val(meta), path(plasmid_mge)

    output:
    tuple val(meta), path("${meta.id}_${meta.plasmid_id}_mge_processed.tsv"), emit: processed_mge
    path ".command.*" , emit: nf_logs

    script:
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    """
    mge_processing.py \\
        --input ${plasmid_mge} \\
        --output ${meta.id}_${meta.plasmid_id}_mge_processed.tsv \\
        --sample ${meta.id} \\
        --plasmid ${meta.plasmid_id}
    """
}
