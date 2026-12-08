// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'integrate_amr_mge')
options.btype = "tools"

// GenSurv+ : plasmid half of PIPELINE_DESIGN.md Phase 3. Ported from
// ahlorej1/nf-plasmid-amr-analysis's modules/amr_mge_integration.nf --
// compares AMR-gene and MGE positions on one plasmid's contigs, then
// collapses to one primary MGE per AMR hit (bin/integrate_amr_mge.py,
// bin/amr_primary_mge.py; both plain stdlib). `species` here is the
// GTDB-Tk call (subworkflows/local/plasmid/main.nf), not the collaborator's
// own bactopia-gather-step species guess their pipeline used -- same
// species source as mlst_gtdb/amrfinderplus_point/chewbbaca. `batch` is a
// fixed label, not a real grouping key in this fork (no per-hospital batch
// concept in a bactopia-tools run) -- kept only because it's a column in
// the output table, same meaning as PIPELINE_DESIGN.md's note that "batch"
// in this code is historically a synonym for "hospital".
process INTEGRATE_AMR_MGE {
    tag "$meta.id/$meta.plasmid_id"
    label 'process_single'

    // See modules/local/plasmid/amr_processing/main.nf's comment -- plain
    // python:3.12-slim lacks procps, which breaks Nextflow's own task
    // wrapper under singularity.
    container "${ workflow.containerEngine == 'singularity' && !params.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.2.1' :
        'quay.io/biocontainers/pandas:2.2.1' }"

    input:
    tuple val(meta), path(amr), path(mge), path(mobility)

    output:
    tuple val(meta), path("${meta.id}_${meta.plasmid_id}_combined_results.tsv")  , emit: combined_results
    tuple val(meta), path("${meta.id}_${meta.plasmid_id}_amr_primary_mge.tsv")   , emit: amr_primary_mge
    path ".command.*" , emit: nf_logs

    script:
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    mge_types_arg = params.mge_types ? "--types '${params.mge_types}'" : ''
    combined = "${meta.id}_${meta.plasmid_id}_combined_results.tsv"
    """
    integrate_amr_mge.py \\
        --amr ${amr} \\
        --mge ${mge} \\
        --mobility ${mobility} \\
        --output ${combined} \\
        --batch '${meta.batch}' \\
        --sample ${meta.id} \\
        --plasmid ${meta.plasmid_id} \\
        --species '${meta.gtdb_species ?: "unknown"}' \\
        --runtype '${meta.runtype ?: "unknown"}' \\
        --max_distance ${params.max_distance}

    amr_primary_mge.py \\
        --input ${combined} \\
        --output ${meta.id}_${meta.plasmid_id}_amr_primary_mge.tsv \\
        ${mge_types_arg}
    """
}
