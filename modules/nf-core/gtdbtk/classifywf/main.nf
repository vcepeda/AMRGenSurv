// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'gtdb')
options.btype = "tools"
// GenSurv+ override (PIPELINE_DESIGN.md Phase 1 / section 16 open question 3):
// bumped from the bactopia-3.2.0-shipped 2.4.0 to 2.6.1 to match the cohort's
// existing gtdbtk_results_complete/ (produced by runs/run_gtdbtk_new.sh against
// GTDBTK_ENV=/home/ahcepev1/miniforge3/envs/gtdbtk-2.6.1). Tag confirmed against
// the quay.io/biocontainers API (2.6.1's build hash is pyh1f0d9b5, NOT the
// pyhdfd78af hash used by 2.4.x and earlier -- do not copy that hash forward).
conda_tools   = "bioconda::gtdbtk=2.6.1"
conda_name    = conda_tools.replace("=", "-").replace(":", "-").replace(" ", "-")
conda_env     = file("${params.condadir}/${conda_name}").exists() ? "${params.condadir}/${conda_name}" : conda_tools

process GTDBTK_CLASSIFYWF {
    tag "${meta.id}"
    label 'process_high'
    label 'process_high_memory'

    conda (params.enable_conda ? conda_env : null)
    container "${ workflow.containerEngine == 'singularity' && !params.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gtdbtk:2.6.1--pyh1f0d9b5_2' :
        'quay.io/biocontainers/gtdbtk:2.6.1--pyh1f0d9b5_2' }"

    input:
    tuple val(meta), path(fna, stageAs: 'fna-tmp/*')
    path db, stageAs: 'gtdb/*'

    output:
    path "results/*"                                        , emit: results
    tuple val(meta), path("results/${prefix}.*.summary.tsv"), emit: tsv
    path "*.{log,err}" , emit: logs, optional: true
    path ".command.*"  , emit: nf_logs
    path "versions.yml", emit: versions

    script:
    // GenSurv+ override: this module hard-coded --skip_ani_screen regardless of
    // caller intent. runs/run_gtdbtk_new.sh (the script that produced the
    // cohort's existing gtdbtk_results_complete/) called classify_wf with no
    // such flag, i.e. with ANI screening ON (that's classify_wf's own default --
    // confirmed via `gtdbtk classify_wf --help`). Left hard-coded, this module
    // would silently skip a step the reference results do not skip, and species
    // calls would not match gtdbtk_results_complete/ even with the right version
    // and database. params.gtdb_skip_ani_screen defaults to false in params.config
    // to match that; override per-run if you deliberately want the faster,
    // screening-skipped behavior for a non-reference run.
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    def is_tarball = db.getName().endsWith(".tar.gz") ? true : false
    """
    if [ "$is_tarball" == "true" ]; then
        mkdir database
        tar -xzf $db -C database
        export GTDBTK_DATA_PATH="\$(realpath \$(find database/ -path "*metadata*" -name "metadata.txt" | sed 's=/metadata/metadata.txt=='))"
    else
        export GTDBTK_DATA_PATH="\$(readlink $db)"
    fi
    mkdir fna
    cp -L fna-tmp/* fna/
    find fna/ -name "*.fna.gz" | xargs gunzip
    mkdir -p "${params.gtdb_tmp}"
    ${params.gtdb_skani_sketch_dir ? "mkdir -p \"${params.gtdb_skani_sketch_dir}\"" : ""}

    gtdbtk classify_wf \\
        $options.args \\
        --cpus $task.cpus \\
        --pplacer_cpus $task.cpus \\
        --genome_dir ./fna \\
        --out_dir results \\
        ${params.gtdb_skip_ani_screen ? '--skip_ani_screen' : ''} \\
        --prefix ${prefix}
    mv results/*.log ./

    # Cleanup
    if [ "$is_tarball" == "true" ]; then
        # Delete the untarred database
        rm -rf database
    fi
    if [ "${params.gtdb_keep_msa}" == "false" ]; then
        # Delete MSA of submitted and reference genomes.
        rm -rf results/align/*.msa.fasta.gz
    fi
    rm -rf fna/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gtdb-tk: \$(echo \$(gtdbtk --version -v 2>&1) | sed "s/gtdbtk: version //; s/ Copyright.*//")
    END_VERSIONS
    """
}
