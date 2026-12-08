// Import generic module functions
include { initOptions; saveFiles } from '../../../../lib/nf/functions'
options       = initOptions(params.containsKey("options") ? params.options : [:], 'mobile_element_finder')
options.btype = "tools"

// GenSurv+ : plasmid half of PIPELINE_DESIGN.md Phase 3. Ported from
// ahlorej1/nf-plasmid-amr-analysis's modules/mobile_element_finder.nf.
//
// No container directive, deliberately -- there is no genuine biocontainers
// or bioconda package for this tool. A repository literally named "mefinder"
// does exist on quay.io/biocontainers and the galaxyproject depot (tags
// 1.0.1 through 1.18.0, "r40"/"r41"/.../"r44" build strings), but that
// version numbering and R-style build tag don't match MobileElementFinder's
// own pip versioning (pinned at 1.1.2 in envs/mefinder.yml) -- it is almost
// certainly an unrelated tool that happens to share the name, and using it
// would silently run the wrong software. The collaborator's own repo has a
// Dockerfile (docker/mefinder/Dockerfile, micromamba-based) that builds a
// correct image, but it has never been pushed anywhere pullable; this is
// the same gap already flagged in docs/plasmid-mge-pipeline-merge-request.md.
// Until that's built and hosted, this module runs via conda regardless of
// -profile -- conf/gensurv.config sets conda.enabled = true for exactly this
// reason, same as every nf-core module that ships conda-only with no
// container. Runs once per PLASMID, not once per sample (see
// subworkflows/local/plasmid/main.nf) -- mefinder itself only screens one
// contig set at a time, same as the collaborator's own pipeline; making it
// scan the whole genome at once (PIPELINE_DESIGN.md section 6's flagged
// improvement) would also change how AMR/MGE association is computed
// downstream and is left as a follow-up, not done here.
process MOBILE_ELEMENT_FINDER {
    tag "$meta.id/$meta.plasmid_id"
    label 'process_low'

    // conf/base.config sets a blanket default `container` for every process
    // (quay.io/bactopia/bactopia:${manifest.version}) -- without clearing it
    // here, -profile singularity tries to pull THAT default instead of ever
    // looking at the conda directive below, since a process is only routed
    // to conda when it has no resolved container value at all.
    container null
    conda "${moduleDir}/envs/mefinder.yml"

    input:
    tuple val(meta), path(plasmid)

    output:
    tuple val(meta), path("${meta.id}_${meta.plasmid_id}_mefinder.json"), emit: json
    tuple val(meta), path("${meta.id}_${meta.plasmid_id}_mefinder.csv") , emit: csv
    path ".command.*" , emit: nf_logs
    path "versions.yml", emit: versions

    script:
    // meta.id stays the SAMPLE id (not sample+plasmid) so the shared
    // publishDir default (base.config, keyed on this prefix) groups every
    // plasmid of a sample under that sample's own tools/mobile_element_finder/
    // -- the filename itself (not a per-plasmid subdir) is what keeps one
    // sample's several plasmids from colliding.
    prefix = options.suffix ? "${options.suffix}" : "${meta.id}"
    outname = "${meta.id}_${meta.plasmid_id}_mefinder"
    // mob-suite's plasmid FASTAs are gzipped (bactopia's own mobsuite
    // module); mefinder/BLAST wants plain FASTA.
    contig = plasmid.name.endsWith('.gz') ? 'plasmid.fasta' : plasmid.name
    """
    export TMPDIR=\$PWD/tmp
    mkdir -p \$TMPDIR

    if [[ "${plasmid}" == *.gz ]]; then
        gzip -cd ${plasmid} > ${contig}
    fi

    mefinder find \\
        --contig ${contig} \\
        --json \\
        $options.args \\
        ${outname}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mefinder: \$(mefinder --version 2>&1 | sed 's/^.*version //')
    END_VERSIONS
    """
}
