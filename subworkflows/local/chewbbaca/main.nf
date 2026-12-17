//
// chewbbaca - cgMLST/wgMLST allele calling, scheme chosen per GTDB species
// (PIPELINE_DESIGN.md Phase 3). Port of runs/run_chewbbaca.sh.
//
// Runs once per SPECIES GROUP, not once per sample like every other tool in
// this fork. chewBBACA's own AlleleCall is designed to type a batch of
// genomes together into one comparable allele matrix -- that is the whole
// point of cgMLST (section 25: reaching samples a single ST-based grouping
// cannot, by comparing allele profiles directly). A strict per-sample call
// would also hit a GTDB-Tk-sketch-style concurrency risk: a schema
// directory's pre_computed/ cache is built the first time it's used, and
// many samples of the same species launching in parallel would all try to
// build it into the same directory at once.
//
include { initOptions } from '../../../lib/nf/functions'
include { load_gtdb_species } from '../../../lib/nf/gtdb_species'
options = initOptions(params.containsKey("options") ? params.options : [:], 'chewbbaca')
options.args = "${params.chewbbaca_opts}".trim()

// GTDB species -> schema directory. A plain relative value is resolved under
// params.chewbbaca_schemas (chewie-NS downloads, runs/run_chewbbaca.sh SCHEMA:
// E. coli, K. oxytoca/michiganensis, A. baumannii). An absolute value points
// into runs/cgmlst_schemas instead -- external (PrepExternalSchema) schemas
// that were prepared and AlleleCall'd once manually outside this pipeline
// (runs/run_cgmlst_allelecall.sh, 2026-08-27; see runs/cgmlst_results) but
// never wired in here until now. K. pneumoniae and K. variicola share the
// K. pneumoniae species complex scheme -- both logged 2358 loci in
// runs/cgmlst_results/*/logging_info.txt, confirming the same scheme was used
// for both.
CGMLST_SCHEMAS = "/mnt/storage/ahcepev1/Bactopia-runs/runs/cgmlst_schemas"
SCHEMA = [
    "Escherichia coli"        : "Escherichia_coli/Escherichia_coli_wgMLST",
    "Klebsiella oxytoca"      : "Klebsiella_oxytoca/Klebsiella_oxytoca_cgMLST",
    "Klebsiella michiganensis": "Klebsiella_oxytoca/Klebsiella_oxytoca_cgMLST",
    "Acinetobacter baumannii" : "Acinetobacter_baumannii/Acinetobacter_baumannii_cgMLST",
    "Klebsiella pneumoniae"   : "${CGMLST_SCHEMAS}/Klebsiella_pneumoniae",
    "Klebsiella variicola"    : "${CGMLST_SCHEMAS}/Klebsiella_pneumoniae",
    "Enterobacter hormaechei" : "${CGMLST_SCHEMAS}/Enterobacter_hormaechei",
    "Pseudomonas aeruginosa"  : "${CGMLST_SCHEMAS}/Pseudomonas_aeruginosa",
    "Citrobacter freundii"    : "${CGMLST_SCHEMAS}/Citrobacter_freundii",
    "Proteus mirabilis"       : "${CGMLST_SCHEMAS}/Proteus_mirabilis",
]

include { CHEWBBACA_ALLELECALL } from '../../../modules/nf-core/chewbbaca/allelecall/main' addParams( options: options )

workflow CHEWBBACA {
    take:
    fasta // channel: [ val(meta), [ assemblies ] ]

    main:
    ch_versions = Channel.empty()

    gtdb_species = load_gtdb_species(params.gtdb_species_tsv)
    log.info "chewbbaca: loaded ${gtdb_species.size()} species calls from ${params.gtdb_species_tsv}"

    ch_tagged = fasta.map { meta, fna ->
        species = gtdb_species[meta.id] ?: ""
        tuple(species, meta.id, fna)
    }
    ch_schemed   = ch_tagged.filter { species, id, fna -> SCHEMA.containsKey(species) }
    ch_unschemed = ch_tagged.filter { species, id, fna -> !SCHEMA.containsKey(species) }
    ch_unschemed.subscribe { species, id, fna ->
        log.info "chewbbaca: ${id} (${species ?: 'no species call'}) has no schema -- skipped"
    }

    ch_grouped = ch_schemed
        .map { species, id, fna -> tuple(species, fna) }
        .groupTuple()
        .map { species, fna_list ->
            tag = species.replaceAll(' ', '_')
            schema_path = SCHEMA[species]
            schema_dir  = schema_path.startsWith('/') ? file(schema_path) : file("${params.chewbbaca_schemas}/${schema_path}")
            tuple([id: tag, gtdb_species: species, n_genomes: fna_list.flatten().size()], fna_list.flatten(), schema_dir)
        }

    CHEWBBACA_ALLELECALL(ch_grouped)
    ch_versions = ch_versions.mix(CHEWBBACA_ALLELECALL.out.versions)

    emit:
    results    = CHEWBBACA_ALLELECALL.out.results
    alleles    = CHEWBBACA_ALLELECALL.out.alleles
    statistics = CHEWBBACA_ALLELECALL.out.statistics
    skipped    = ch_unschemed
    versions   = ch_versions // channel: [ versions.yml ]
}
