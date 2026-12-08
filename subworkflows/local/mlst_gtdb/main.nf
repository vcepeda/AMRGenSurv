//
// mlst_gtdb - MLST calling with the scheme forced per-sample from its GTDB-Tk
// species (PIPELINE_DESIGN.md Phase 2), instead of mlst's own auto-detection.
//
// Why this exists: bactopia's own mlst dataset (v3.2.0) has no `klebsiella`
// scheme, so every GTDB Klebsiella pneumoniae genome auto-typed as
// `escherichia` (the E. coli Achtman scheme) with meaningless STs; E. coli
// itself splits across `escherichia`/`escherichia_2`, so even its own STs are
// not mutually comparable run to run. Port of runs/retype_mlst.py.
//
include { initOptions } from '../../../lib/nf/functions'
include { load_gtdb_species } from '../../../lib/nf/gtdb_species'
options = initOptions(params.containsKey("options") ? params.options : [:], 'mlst_gtdb')
options.args = [
    params.nopath ? "--nopath" : "",
    "--minid ${params.minid}",
    "--mincov ${params.mincov}",
    "--minscore ${params.minscore}"
].join(' ').replaceAll("\\s{2,}", " ").trim()

// GTDB species -> forced mlst scheme (runs/retype_mlst.py SPECIES_SCHEME).
// Klebsiella pneumoniae species complex (pneumoniae/variicola/quasipneumoniae)
// all share the Institut Pasteur 7-gene `klebsiella` scheme.
SPECIES_SCHEME = [
    "Klebsiella pneumoniae"     : "klebsiella",
    "Klebsiella variicola"      : "klebsiella",
    "Klebsiella quasipneumoniae": "klebsiella",
    "Klebsiella oxytoca"        : "koxytoca",
    "Klebsiella michiganensis"  : "koxytoca",
    "Klebsiella grimontii"      : "koxytoca",
    "Klebsiella ornithinolytica": "koxytoca",
    "Klebsiella planticola"     : "koxytoca",
    "Klebsiella aerogenes"      : "kaerogenes",
    "Escherichia coli"          : "escherichia",   // Achtman, not Pasteur
    "Acinetobacter baumannii"   : "abaumannii_2",  // Pasteur
    "Pseudomonas aeruginosa"    : "paeruginosa",
    "Proteus mirabilis"         : "proteus",
    "Providencia stuartii"      : "providencia",
]
// genus-level fallback for the long tail of singletons (runs/retype_mlst.py GENUS_SCHEME)
GENUS_SCHEME = [
    "Enterobacter"  : "ecloacae",
    "Citrobacter"   : "cfreundii",
    "Citrobacter_A" : "cfreundii",
    "Serratia"      : "serratia",
]
// no usable pubMLST scheme -> never typed (runs/retype_mlst.py NO_SCHEME)
NO_SCHEME = ["Citrobacter_B koseri", "Pseudomonas_E asiatica", "Morganella morganii"] as Set

def scheme_for(species) {
    if (!species || NO_SCHEME.contains(species)) {
        return null
    }
    if (SPECIES_SCHEME.containsKey(species)) {
        return SPECIES_SCHEME[species]
    }
    return GENUS_SCHEME[species.tokenize(' ')[0]]
}

include { MLST as MLST_MODULE } from '../../../modules/nf-core/mlst/main' addParams( options: options )
include { CSVTK_CONCAT } from '../../../modules/nf-core/csvtk/concat/main' addParams( options: [args: '--no-header-row', logs_subdir: 'mlst-gtdb-concat', process_name: params.merge_folder] )

workflow MLST_GTDB {
    take:
    fasta // channel: [ val(meta), [ assemblies ] ]
    db    // channel: [ mlst_db ]

    main:
    ch_versions = Channel.empty()

    gtdb_species = load_gtdb_species(params.gtdb_species_tsv)
    log.info "mlst_gtdb: loaded ${gtdb_species.size()} species calls from ${params.gtdb_species_tsv}"

    ch_scheme = fasta.map { meta, fna ->
        species = gtdb_species[meta.id] ?: ""
        scheme = scheme_for(species)
        tuple(meta + [gtdb_species: species, scheme: scheme], fna)
    }
    // Keep the skipped ones visible (runs/retype_mlst.py status=no_scheme_for_species)
    // instead of letting them vanish silently from the merged output.
    ch_typeable = ch_scheme.filter { meta, fna -> meta.scheme }
    ch_skipped  = ch_scheme.filter { meta, fna -> !meta.scheme }
    ch_skipped.subscribe { meta, fna ->
        log.info "mlst_gtdb: ${meta.id} (${meta.gtdb_species ?: 'no species call'}) has no scheme -- skipped, not auto-detected"
    }

    if (params.mlst_db) {
        MLST_MODULE(ch_typeable, file(params.mlst_db))
    } else {
        MLST_MODULE(ch_typeable, db)
    }
    ch_versions = ch_versions.mix(MLST_MODULE.out.versions.first())

    // Merge results
    MLST_MODULE.out.tsv.collect{meta, tsv -> tsv}.map{ tsv -> [[id:'mlst_gtdb'], tsv]}.set{ ch_merge_mlst }
    CSVTK_CONCAT(ch_merge_mlst, 'tsv', 'tsv')
    ch_versions = ch_versions.mix(CSVTK_CONCAT.out.versions)

    emit:
    tsv = MLST_MODULE.out.tsv
    skipped = ch_skipped
    merged_tsv = CSVTK_CONCAT.out.csv
    versions = ch_versions // channel: [ versions.yml ]
}
