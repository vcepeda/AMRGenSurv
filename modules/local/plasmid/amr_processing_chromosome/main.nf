// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'amr_processing_chromosome')
options.btype = "tools"

// GenSurv+ : plasmid half of PIPELINE_DESIGN.md Phase 3. Ported from
// ahlorej1/nf-plasmid-amr-analysis's modules/amr_chromosome.nf -- same
// bin/amr_processing.py as AMR_PROCESSING, run once per sample (not per
// plasmid) against mob_recon's chromosome.fasta, with no --subclasses
// filter (matches the collaborator's own module, which never passed one
// for the chromosome either).
process AMR_PROCESSING_CHROMOSOME {
    tag "$meta.id"
    label 'process_single'

    // See amr_processing/main.nf's comment -- plain python:3.12-slim lacks
    // procps, which breaks Nextflow's own task wrapper under singularity.
    container "${ workflow.containerEngine == 'singularity' && !params.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.2.1' :
        'quay.io/biocontainers/pandas:2.2.1' }"

    input:
    tuple val(meta), path(chromosome), path(amr)

    output:
    tuple val(meta), path("${meta.id}_amr_chromosome.tsv"), emit: processed_amr
    path ".command.*" , emit: nf_logs

    script:
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    // mob-suite's chromosome FASTA is gzipped (bactopia's own mobsuite
    // module); amr_processing.py reads the fasta with plain open().
    fasta_in = chromosome.name.endsWith('.gz') ? 'chromosome.fasta' : chromosome.name
    """
    if [[ "${chromosome}" == *.gz ]]; then
        gzip -cd ${chromosome} > ${fasta_in}
    fi

    amr_processing.py \\
        --fasta ${fasta_in} \\
        --amr ${amr} \\
        --output ${meta.id}_amr_chromosome.tsv \\
        --sample ${meta.id}
    """
}
