//
// amrfinderplus_point - Re-run AMRFinderPlus WITH --organism, to get the
// curated chromosomal point mutations (PIPELINE_DESIGN.md Phase 2) that the
// plain amrfinderplus tool (no --organism) leaves out entirely -- porins
// (ompK36, ompC/ompF), gyrA/parC, pmrB, the ampC promoter. Port of
// bin/amrfinder_point.py. Output lands in its own tools/amrfinderplus_point/
// directory, alongside (never over) the acquired-gene-only amrfinderplus run.
//
// AMRFINDERPLUS_RUN (modules/nf-core/amrfinderplus/run/main.nf) already
// supports this per sample via meta.organism -- it's just never been given
// one. This subworkflow's only job is building that meta.organism from the
// GTDB species call and skipping samples --organism has no entry for
// (exactly as bin/amrfinder_point.py does; it does not fall back to an
// acquired-only rerun for those, since that result already exists from the
// plain amrfinderplus tool).
//
include { initOptions } from '../../../lib/nf/functions'
include { load_gtdb_species; clean_gtdb_species } from '../../../lib/nf/gtdb_species'
options = initOptions(params.containsKey("options") ? params.options : [:], 'amrfinderplus_point')
options.args = [
    params.report_common ? "--report_common" : "",
    params.report_all_equal ? "--report_all_equal" : "",
    params.amrfinder_noplus ? "" : "--plus",
    "--ident_min ${params.ident_min}",
    "--coverage_min ${params.coverage_min}",
    "--translation_table ${params.translation_table}",
    "${params.amrfinder_opts}"
].join(' ').replaceAll("\\s{2,}", " ").trim()
// Deliberately no "--organism ${params.organism}" here (unlike the plain
// amrfinderplus subworkflow) -- organism comes from meta per sample below.

// GTDB species (already clean_gtdb_species()-ed) -> AMRFinderPlus --organism
// vocabulary (bin/amrfinder_point.py ORGANISM).
ORGANISM = [
    "Escherichia coli"          : "Escherichia",
    "Escherichia fergusonii"    : "Escherichia",
    "Klebsiella pneumoniae"     : "Klebsiella_pneumoniae",
    "Klebsiella variicola"      : "Klebsiella_pneumoniae",
    "Klebsiella quasipneumoniae": "Klebsiella_pneumoniae",
    "Klebsiella oxytoca"        : "Klebsiella_oxytoca",
    "Klebsiella michiganensis"  : "Klebsiella_oxytoca",
    "Klebsiella grimontii"      : "Klebsiella_oxytoca",
    "Citrobacter freundii"      : "Citrobacter_freundii",
    "Citrobacter braakii"       : "Citrobacter_freundii",
    "Enterobacter cloacae"      : "Enterobacter_cloacae",
    "Enterobacter hormaechei"   : "Enterobacter_cloacae",
    "Enterobacter roggenkampii" : "Enterobacter_cloacae",
    "Enterobacter asburiae"     : "Enterobacter_asburiae",
    "Pseudomonas aeruginosa"    : "Pseudomonas_aeruginosa",
    "Acinetobacter baumannii"   : "Acinetobacter_baumannii",
    "Serratia marcescens"       : "Serratia_marcescens",
    "Staphylococcus aureus"     : "Staphylococcus_aureus",
    "Enterococcus faecium"      : "Enterococcus_faecium",
    "Enterococcus faecalis"     : "Enterococcus_faecalis",
]

include { AMRFINDERPLUS_RUN } from '../../../modules/nf-core/amrfinderplus/run/main' addParams( options: options )
include { CSVTK_CONCAT } from '../../../modules/nf-core/csvtk/concat/main' addParams( options: [logs_subdir: 'amrfinderplus-point-concat', process_name: params.merge_folder] )

workflow AMRFINDERPLUS_POINT {
    take:
    fasta // channel: [ val(meta), path(genes), path(proteins), path(gff) ]
    db    // channel: [ amrfinderplus_db ]

    main:
    ch_versions = Channel.empty()

    gtdb_species = load_gtdb_species(params.gtdb_species_tsv)
    log.info "amrfinderplus_point: loaded ${gtdb_species.size()} species calls from ${params.gtdb_species_tsv}"

    ch_organism = fasta.map { meta, genes, proteins, gff ->
        species = clean_gtdb_species(gtdb_species[meta.id] ?: "")
        organism = ORGANISM[species]
        tuple(meta + [gtdb_species: species, organism: organism], genes, proteins, gff)
    }
    ch_supported   = ch_organism.filter { meta, genes, proteins, gff -> meta.organism }
    ch_unsupported = ch_organism.filter { meta, genes, proteins, gff -> !meta.organism }
    ch_unsupported.subscribe { meta, genes, proteins, gff ->
        log.info "amrfinderplus_point: ${meta.id} (${meta.gtdb_species ?: 'no species call'}) has no --organism entry -- skipped"
    }

    if (params.amrfinder_db) {
        AMRFINDERPLUS_RUN(ch_supported, file(params.amrfinder_db))
    } else {
        AMRFINDERPLUS_RUN(ch_supported, db)
    }
    ch_versions = ch_versions.mix(AMRFINDERPLUS_RUN.out.versions.first())

    // Merge results
    AMRFINDERPLUS_RUN.out.report.collect{meta, report -> report}.map{ report -> [[id:'amrfinderplus_point'], report]}.set{ ch_merge_report }
    CSVTK_CONCAT(ch_merge_report, 'tsv', 'tsv')
    ch_versions = ch_versions.mix(CSVTK_CONCAT.out.versions)

    emit:
    report = AMRFINDERPLUS_RUN.out.report
    mutation_report = AMRFINDERPLUS_RUN.out.mutation_report
    skipped = ch_unsupported
    merged_tsv = CSVTK_CONCAT.out.csv
    versions = ch_versions // channel: [ versions.yml ]
}
