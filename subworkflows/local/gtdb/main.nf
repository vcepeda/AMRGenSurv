//
// gtdb - Identify marker genes and assign taxonomic classifications
//
include { initOptions } from '../../../lib/nf/functions'
options = initOptions(params.containsKey("options") ? params.options : [:], 'gtdb')
options.is_module = params.wf == 'gtdb' ? true : false

classify_args = [
    params.gtdb_use_scratch ? "--scratch_dir ${params.gtdb_tmp}" : "",
    params.gtdb_debug ? "--debug" : "",
    params.force_gtdb ? "--force" : "",
    "--tmpdir ${params.gtdb_tmp}",
    "--min_perc_aa ${params.min_perc_aa}",
    "--min_af ${params.min_af}",
    // GenSurv+ fix: without this, each sample's own task re-sketches the
    // entire GTDB reference set from scratch via skani (~30-40 min, observed
    // directly -- matches the one-time "Sketching reference genomes" cost in
    // gtdbtk_results2/gtdbtk.log, which took the same ~34 min whether
    // classifying 1 or 454 genomes in one call). Classify_wf runs per sample
    // here (classifywf/main.nf, tag "${meta.id}"), so without a shared,
    // persistent sketch dir that fixed cost would be paid once per sample
    // instead of once per run -- untenable at cohort scale. Safe to share:
    // this only caches the reference-side sketch, independent of which query
    // genomes are being classified.
    params.gtdb_skani_sketch_dir ? "--skani_sketch_dir ${params.gtdb_skani_sketch_dir}" : "",
].join(' ').replaceAll("\\s{2,}", " ").trim()
DATABASE = ! params.download_gtdb ? file(params.gtdb) : []
include { GTDBTK_SETUPDB as SETUPDB } from '../../../modules/nf-core/gtdbtk/setupdb/main' addParams( options: options + [publish_to_base: true] )
include { GTDBTK_CLASSIFYWF as CLASSIFY } from '../../../modules/nf-core/gtdbtk/classifywf/main' addParams( options: options + [args: "${classify_args}"] )
include { CSVTK_CONCAT } from '../../../modules/nf-core/csvtk/concat/main' addParams( options: [logs_subdir: 'gtdb-concat', process_name: params.merge_folder] )

workflow GTDB {
    take:
    fasta // channel: [ val(meta), [ assemblies ] ]

    main:
    ch_versions = Channel.empty()

    if (params.download_gtdb) {
        // Force CLASSIFY to wait
        SETUPDB()

        if (params.gtdb_save_as_tarball) {
            CLASSIFY(fasta, SETUPDB.out.db_tarball)
        } else {
            CLASSIFY(fasta, SETUPDB.out.db)
        }
    } else {
        CLASSIFY(fasta, DATABASE)
    }
    ch_versions = ch_versions.mix(CLASSIFY.out.versions.first())

    // Merge results
    CLASSIFY.out.tsv.collect{meta, tsv -> tsv}.map{ tsv -> [[id:'gtdb'], tsv]}.set{ ch_merge_gtdb }
    CSVTK_CONCAT(ch_merge_gtdb, 'tsv', 'tsv')
    ch_versions = ch_versions.mix(CSVTK_CONCAT.out.versions)

    emit:
    results = CLASSIFY.out.results
    tsv = CLASSIFY.out.tsv
    merged_tsv = CSVTK_CONCAT.out.csv
    versions = ch_versions // channel: [ versions.yml ]
}
