//
// plasmid - plasmid/chromosome reconstruction, MGE screening, and AMR/MGE
// location integration (PIPELINE_DESIGN.md Phase 3, plasmid half). Port of
// ahlorej1/nf-plasmid-amr-analysis's per-sample chain (workflows/batch_analysis.nf
// minus its batch-level SUMMARIZE_BATCH/PLOT_BATCH steps, which are a
// separate, not-yet-started cohort-level tool -- same split PIPELINE_DESIGN.md
// section 6 already called for). Runs once per sample like every other tool
// here, fanning out internally to one task per plasmid where the
// collaborator's own pipeline does (mob-suite can call several plasmids per
// sample).
//
// Two things deliberately differ from the collaborator's own INPUT_BACTOPIA:
//   - species comes from GTDB-Tk (lib/nf/gtdb_species.nf), not their own
//     bactopia-gather-step species guess -- same species source as
//     mlst_gtdb/amrfinderplus_point/chewbbaca. It's purely a descriptive
//     output column here (bin/integrate_amr_mge.py never branches on it),
//     so unlike those three tools nothing is skipped for a missing call --
//     it just prints as "unknown".
//   - the --include/--exclude sample filtering every other tool in this
//     fork gets automatically (collect_samples in
//     workflows/bactopia-tools.nf) is something their own batch-directory
//     walk (INPUT_BACTOPIA) never had.
//
// Not ported here, still open (PIPELINE_DESIGN.md section 6):
//   - mefinder runs per plasmid, same as the collaborator's own pipeline.
//     Making it scan the whole genome at once was flagged as the single
//     highest-value fix, but it also changes how AMR/MGE association needs
//     to be computed downstream -- a bigger change than wrapping the
//     existing per-plasmid logic, left for a follow-up.
//   - mob-suite's own contig_report.txt (bactopia's existing mobsuite
//     module already emits it) is not read directly by anything yet; it's
//     not needed here since mob-suite's own plasmid_*.fasta/chromosome.fasta
//     split is already unambiguous, unlike the old
//     plasmid_pipeline/scripts/single_sample_analysis's three-state
//     plasmid_location.py inference that prompted this note in section 6.
//
// Plasmid/chromosome reconstruction itself reuses bactopia's own existing
// `mobsuite` tool (modules/nf-core/mobsuite/recon, mob_suite 3.1.9) rather
// than porting the collaborator's own mob_suite.nf module -- same tool,
// one minor version ahead of what their pipeline pins (3.1.8), already
// wired up with a verified container. No need for a second copy of the
// same wrapper; this is exactly the kind of gap PIPELINE_DESIGN.md section
// 12 says to check for before writing a new module. Its outputs are
// gzipped (unlike the collaborator's own un-gzipped mob_recon.nf), and its
// mobility file is named "<sample>-mobtyper.txt", not "mobtyper_results.txt"
// -- both handled below/in the downstream modules. It also has no
// --database_directory passthrough, so params.mob_db is not offered here;
// every sample uses mob-suite's bundled default database.
include { initOptions } from '../../../lib/nf/functions'
include { load_gtdb_species; clean_gtdb_species } from '../../../lib/nf/gtdb_species'
options = initOptions(params.containsKey("options") ? params.options : [:], 'plasmid')

// Same mb_*/mobsuite_opts knobs subworkflows/local/mobsuite/main.nf already
// exposes for the standalone --wf mobsuite tool -- those params are loaded
// either way once "mobsuite" is in this workflow's modules list
// (conf/workflows.config), so --mb_max_contig_size etc. should behave the
// same here as there, not silently do nothing.
mobsuite_options = initOptions(params.containsKey("options") ? params.options : [:], 'mobsuite')
mobsuite_options.args = [
    "--max_contig_size ${params.mb_max_contig_size}",
    "--min_length ${params.mb_min_contig_size}",
    "--max_plasmid_size ${params.mb_max_plasmid_size}",
    "${params.mobsuite_opts}"
].join(' ').replaceAll("\\s{2,}", " ").trim()

include { MOBSUITE_RECON }            from '../../../modules/nf-core/mobsuite/recon/main'                  addParams( options: mobsuite_options )
include { MOBILE_ELEMENT_FINDER }     from '../../../modules/local/plasmid/mobile_element_finder/main'     addParams( options: options )
include { MGE_PROCESSING }            from '../../../modules/local/plasmid/mge_processing/main'            addParams( options: options )
include { AMR_PROCESSING }            from '../../../modules/local/plasmid/amr_processing/main'            addParams( options: options )
include { AMR_PROCESSING_CHROMOSOME } from '../../../modules/local/plasmid/amr_processing_chromosome/main' addParams( options: options )
include { INTEGRATE_AMR_MGE }         from '../../../modules/local/plasmid/integrate_amr_mge/main'         addParams( options: options )

// Read a single column's value out of a one-line (+ header) gather meta.tsv.
// Port of the collaborator's own INPUT_BACTOPIA.getColumn().
def _gather_column(tsv_path, column) {
    lines  = file(tsv_path).readLines()
    header = lines[0].split('\t') as List
    values = lines[1].split('\t', -1) as List
    idx    = header.indexOf(column)
    return idx >= 0 ? values[idx] : ''
}

workflow PLASMID {
    take:
    fasta_amr // channel: [ val(meta), path(fna), path(amr_tsv), path(gather_meta_tsv) ]

    main:
    ch_versions = Channel.empty()

    gtdb_species = load_gtdb_species(params.gtdb_species_tsv)
    log.info "plasmid: loaded ${gtdb_species.size()} species calls from ${params.gtdb_species_tsv}"

    ch_input = fasta_amr.map { meta, fna, amr, gather_meta ->
        // _collect_inputs() (lib/nf/bactopia_tools.nf) wraps each path in a
        // one-element list, same as every other multi-file ext case (e.g.
        // fna_faa_gff) -- only the path() process-input qualifier auto-
        // unwraps that; plain Groovy here does not, so unwrap by hand.
        gather_meta_path = (gather_meta instanceof List) ? gather_meta[0] : gather_meta
        species = clean_gtdb_species(gtdb_species[meta.id] ?: "")
        runtype = _gather_column(gather_meta_path, 'runtype')
        meta2 = meta + [batch: 'AMRGenSurv', gtdb_species: species, runtype: runtype]
        if (!species) {
            log.info "plasmid: ${meta.id} has no GTDB species call -- species column will read 'unknown'"
        }
        tuple(meta2, fna, amr)
    }
    ch_fasta     = ch_input.map { meta, fna, _amr -> tuple(meta, fna) }
    ch_amrfinder = ch_input.map { meta, _fna, amr -> tuple(meta, amr) }

    // ---- plasmid/chromosome reconstruction (mob-suite) ----
    MOBSUITE_RECON(ch_fasta)
    ch_versions = ch_versions.mix(MOBSUITE_RECON.out.versions.first())

    ch_plasmids = MOBSUITE_RECON.out.plasmids
        .flatMap { meta, files -> [files].flatten().collect { f ->
            plasmid_id = f.name.replaceFirst('plasmid_', '').replaceFirst('\\.fasta(\\.gz)?$', '')
            tuple(meta + [plasmid_id: plasmid_id], f)
            }
        }

    // ---- MGE screening, per plasmid ----
    MOBILE_ELEMENT_FINDER(ch_plasmids)
    ch_versions = ch_versions.mix(MOBILE_ELEMENT_FINDER.out.versions.first())
    MGE_PROCESSING(MOBILE_ELEMENT_FINDER.out.csv)

    // ---- AMR genes, per plasmid and for the chromosome ----
    // Same AMR tsv is used for every plasmid of a sample -- 1:n combine on
    // (id, batch), same as the collaborator's own AMR_ANNOTATION_PLASMID.
    ch_amr_plasmid_in = ch_plasmids
        .map { meta, fasta -> tuple(meta.batch, meta.id, meta, fasta) }
        .combine(ch_amrfinder.map { meta, amr -> tuple(meta.batch, meta.id, amr) }, by: [0, 1])
        .map { _batch, _id, meta, fasta, amr -> tuple(meta, fasta, amr) }
    AMR_PROCESSING(ch_amr_plasmid_in)

    ch_amr_chromosome_in = MOBSUITE_RECON.out.chromosome.join(ch_amrfinder)
    AMR_PROCESSING_CHROMOSOME(ch_amr_chromosome_in)

    // ---- integrate AMR + MGE + mobility, per plasmid ----
    ch_amr_mge = AMR_PROCESSING.out.processed_amr.join(MGE_PROCESSING.out.processed_mge)
    ch_integrate_in = ch_amr_mge
        .map { meta, amr, mge -> tuple(meta.batch, meta.id, meta, amr, mge) }
        .combine(MOBSUITE_RECON.out.mobtyper_results.map { meta, mobility -> tuple(meta.batch, meta.id, mobility) }, by: [0, 1])
        .map { _batch, _id, meta, amr, mge, mobility -> tuple(meta, amr, mge, mobility) }
    INTEGRATE_AMR_MGE(ch_integrate_in)

    emit:
    combined_results = INTEGRATE_AMR_MGE.out.combined_results // [meta(..., plasmid_id), combined_results.tsv] per plasmid
    amr_primary_mge   = INTEGRATE_AMR_MGE.out.amr_primary_mge  // [meta(..., plasmid_id), amr_primary_mge.tsv] per plasmid
    amr_chromosome    = AMR_PROCESSING_CHROMOSOME.out.processed_amr // [meta, amr_chromosome.tsv] per sample
    mobility          = MOBSUITE_RECON.out.mobtyper_results
    versions          = ch_versions // channel: [ versions.yml ]
}
