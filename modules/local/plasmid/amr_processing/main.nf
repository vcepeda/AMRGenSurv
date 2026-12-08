// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'amr_processing')
options.btype = "tools"

// GenSurv+ : plasmid half of PIPELINE_DESIGN.md Phase 3. Ported from
// ahlorej1/nf-plasmid-amr-analysis's modules/amr_processing.nf -- selects
// the AMR genes (from the sample's existing protein/gff-mode AMRFinderPlus
// report) that land on this one plasmid's contigs. bin/amr_processing.py is
// plain stdlib.
process AMR_PROCESSING {
    tag "$meta.id/$meta.plasmid_id"
    label 'process_single'

    // Plain "python:3.12-slim" (Docker Hub) has no procps -- Nextflow's own
    // task wrapper needs `ps` to collect metrics and aborts the whole task
    // before the real script even runs if it's missing ("Command 'ps'
    // required by nextflow to collect task metrics cannot be found"; found
    // live on this test run). biocontainers images (built on a fuller
    // conda/mamba base) have it -- reusing this pandas image across all four
    // plain-python plasmid modules even though none of them actually need
    // pandas itself, just a python+procps image with a verified real tag.
    container "${ workflow.containerEngine == 'singularity' && !params.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.2.1' :
        'quay.io/biocontainers/pandas:2.2.1' }"

    input:
    tuple val(meta), path(plasmid), path(amr)

    output:
    tuple val(meta), path("${meta.id}_${meta.plasmid_id}_amr_processed.tsv"), emit: processed_amr
    path ".command.*" , emit: nf_logs

    script:
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    subclass_arg = params.amr_subclasses ? "--subclasses '${params.amr_subclasses}'" : ''
    // mob-suite's plasmid FASTAs are gzipped (bactopia's own mobsuite
    // module); amr_processing.py reads the fasta with plain open().
    fasta_in = plasmid.name.endsWith('.gz') ? 'plasmid.fasta' : plasmid.name
    """
    if [[ "${plasmid}" == *.gz ]]; then
        gzip -cd ${plasmid} > ${fasta_in}
    fi

    amr_processing.py \\
        --fasta ${fasta_in} \\
        --amr ${amr} \\
        --output ${meta.id}_${meta.plasmid_id}_amr_processed.tsv \\
        --sample ${meta.id} \\
        --plasmid ${meta.plasmid_id} \\
        ${subclass_arg}
    """
}
