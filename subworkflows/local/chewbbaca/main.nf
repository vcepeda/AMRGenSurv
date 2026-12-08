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

// GTDB species -> schema directory, relative to params.chewbbaca_schemas
// (runs/run_chewbbaca.sh SCHEMA). Only 3 schemas actually exist on this
// machine today (see that script's header comment) -- most importantly,
// Klebsiella pneumoniae (233 samples, the largest group) has NO schema yet
// and is not listed here; it stays skipped, not silently run against the
// wrong one, until someone downloads it.
SCHEMA = [
    "Escherichia coli"        : "Escherichia_coli/Escherichia_coli_wgMLST",
    "Klebsiella oxytoca"      : "Klebsiella_oxytoca/Klebsiella_oxytoca_cgMLST",
    "Klebsiella michiganensis": "Klebsiella_oxytoca/Klebsiella_oxytoca_cgMLST",
    "Acinetobacter baumannii" : "Acinetobacter_baumannii/Acinetobacter_baumannii_cgMLST",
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
            schema_dir = file("${params.chewbbaca_schemas}/${SCHEMA[species]}")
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
