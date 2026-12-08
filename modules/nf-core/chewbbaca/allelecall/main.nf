// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'chewbbaca')
options.btype = "tools"
conda_tools   = "bioconda::chewbbaca=3.5.3"
conda_name    = conda_tools.replace("=", "-").replace(":", "-").replace(" ", "-")
conda_env     = file("${params.condadir}/${conda_name}").exists() ? "${params.condadir}/${conda_name}" : conda_tools

// GenSurv+ : no nf-core/bactopia module for this tool existed (PIPELINE_DESIGN.md
// section 12 lists chewBBACA as a genuine gap, not something to wrap). Runs once
// per SPECIES GROUP, not once per sample like every other module here -- see
// subworkflows/local/chewbbaca/main.nf for why (chewBBACA's own AlleleCall is
// designed to type a batch of genomes together into one comparable allele
// matrix, matching runs/run_chewbbaca.sh's existing per-species invocation; a
// per-sample call would also hit a GTDB-Tk-sketch-style concurrency risk --
// the schema directory's pre_computed/ cache would be built by every
// concurrently-running sample at once).
process CHEWBBACA_ALLELECALL {
    tag "$meta.id"
    label 'process_high'

    conda (params.enable_conda ? conda_env : null)
    container "${ workflow.containerEngine == 'singularity' && !params.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/chewbbaca:3.5.3--pyh106432d_1' :
        'quay.io/biocontainers/chewbbaca:3.5.3--pyh106432d_1' }"

    input:
    tuple val(meta), path(fasta, stageAs: 'genomes-tmp/*'), path(schema)

    output:
    tuple val(meta), path("results/*")                     , emit: results
    tuple val(meta), path("results/results_alleles.tsv")   , emit: alleles, optional: true
    tuple val(meta), path("results/results_statistics.tsv"), emit: statistics, optional: true
    path "*.{log,err}" , emit: logs, optional: true
    path ".command.*"  , emit: nf_logs
    path "versions.yml", emit: versions

    script:
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    """
    # chewBBACA wants plain, uncompressed FASTA (run_chewbbaca.sh: "chewBBACA
    # wants plain fasta") -- bactopia's assemblies are .fna.gz.
    mkdir -p genomes
    for f in genomes-tmp/*; do
        name=\$(basename "\$f")
        name=\${name%.gz}
        if [[ "\$f" == *.gz ]]; then
            gzip -cd "\$f" > "genomes/\$name"
        else
            cp "\$f" "genomes/\$name"
        fi
    done

    # --pm single: these are assembled genomes, not raw metagenome contigs
    # (run_chewbbaca.sh). AlleleCall always nests its real output one level
    # under results/results_<TIMESTAMP>/ regardless of what -o is given.
    chewBBACA.py AlleleCall \\
        --input-files genomes \\
        --schema-directory $schema \\
        --output-directory results \\
        --cpu $task.cpus \\
        --pm single \\
        $options.args

    OUT_SUB=\$(find results -maxdepth 1 -name 'results_*' -type d | head -1)
    if [ -n "\$OUT_SUB" ]; then
        mv "\$OUT_SUB"/* results/
        rmdir "\$OUT_SUB"
    fi
    rm -rf genomes genomes-tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        chewbbaca: \$(chewBBACA.py --version 2>&1 | sed 's/chewBBACA version: //')
    END_VERSIONS
    """
}
