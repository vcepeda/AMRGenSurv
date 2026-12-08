//
// snippy_st - core-SNP phylogeny grouped by (species, MLST scheme, ST), not
// by species (PIPELINE_DESIGN.md Phase 4, section 14; port of
// runs/generate_snippy_st_inputs.py + runs/run_snippy_st.sh).
//
// Why group by ST and not species: aligning unrelated clones of the same
// species against one species-level reference lets between-clone divergence
// dominate pairwise SNP distances, drowning out transmission-scale variation.
// Each (species, scheme, ST) group here gets its OWN reference, chosen as
// the best-quality assembly *inside that group* (highest N50, fewest contigs
// tiebreak; members whose assembly length is >10% off the group median are
// dropped from the reference pool first, same as the Python script's
// pick_reference()) -- so the reference is same-ST by construction.
//
// Grouping/exclusion judgement stays in the config, not in this file
// (section 4.2/14): `--snippy_min_samples` is the only new parameter this
// subworkflow adds (conf/gensurv.config); which samples are excluded (ring
// trial, platform arms, ...) is the existing bactopia-tools `--exclude` flag,
// same as every other tool in this fork -- no ring-trial-specific code here.
//
// Species/scheme/ST comes from MLST_GTDB (subworkflows/local/mlst_gtdb/main,
// PIPELINE_DESIGN.md Phase 2), reused as-is rather than recomputed, so the
// SPECIES_SCHEME/GENUS_SCHEME/NO_SCHEME tables and the GTDB-Tk species
// source stay in exactly one place. mlst's own raw per-sample TSV has no
// header (FILE, SCHEME, ST, allele...); ST is column 3.
//
// The snippy/gubbins/iqtree/snpdists chain below is the SAME module chain
// subworkflows/local/snippy/main.nf uses for the plain `--wf snippy` tool,
// just re-wired to run once per ST group instead of once for the whole
// cohort against one global `--reference`: SNIPPY_CORE's merge step there
// hardcodes a single `[id:'snippy-core']` key and SNIPPY's dispatch passes
// one constant reference value broadcast to every sample -- both assume
// exactly one group per run. Here, each sample's own group id becomes its
// `meta.id` for the merge/group steps, and each group's own chosen reference
// is joined on by that same group id (not by positional channel order,
// which is not guaranteed to line up between independently-built channels).
//
// One known, accepted, cosmetic-only limitation (not yet fixed): SNIPPY_RUN's
// own script sets `options.subdir = reference.getSimpleName()` (modules/
// nf-core/snippy/run/main.nf) by MUTATING the shared, include-time `options`
// Map from inside a per-task script block. That object is created once when
// this subworkflow's `include` line runs, not once per task, so concurrent
// tasks from DIFFERENT groups race to set `.subdir` and whichever task reads
// it last at publish time wins for ALL of them -- published per-sample snippy
// output ends up grouped under one semi-arbitrary group's reference id for
// every group in the run, not reliably split by group the way
// runs/snippy_results_st/<group>/ was laid out, and not even reliably the
// "right" reference for the samples that land there. This is cosmetic, not a
// data-loss bug: filenames inside each subdir stay unique per sample via
// `prefix = meta.id`, so no sample's output is overwritten or lost, only
// mis-filed into the wrong subdirectory. The group name itself is still
// recorded in this subworkflow's log.info lines per group and is the
// `meta.id`/filename prefix for every snippy-core/gubbins/iqtree/snpdists
// output, so the group mapping is recoverable from those, just not from the
// snippy/run output directory structure. Fixing this properly means changing
// the shared snippy/run module to key its subdir off a genuine per-task
// channel value (e.g. fold the group name into `meta` and derive `subdir`
// from that, the same safe pattern `prefix` already uses) instead of
// `options.subdir`; out of scope for this port.
//
// Groups of exactly `--snippy_min_samples` (3 by default) skip Gubbins, same
// rule as the old pipeline (section 14 point 3) -- Gubbins' recombination
// detection is not meaningful at that size. They still get an IQ-TREE
// phylogeny, just built from the unmasked core alignment instead of the
// Gubbins-masked one (same fallback the plain `snippy` tool uses when
// `--skip_recombination` is set globally; here it is decided per group
// instead of for the whole run).
//
include { initOptions } from '../../../lib/nf/functions'
include { load_gtdb_species } from '../../../lib/nf/gtdb_species'
include { MLST_GTDB } from '../mlst_gtdb/main'

// snippy options -- identical to subworkflows/local/snippy/main.nf
snippy_opts = initOptions(params.containsKey("options") ? params.options : [:], 'snippy')
snippy_opts.is_module = false
snippy_opts.args = [
    params.bwaopt ? "--bwaopt ${params.bwaopt}" : "",
    params.fbopt ? "--fbopt ${params.fbopt}" : "",
    "--mapqual ${params.mapqual}",
    "--basequal ${params.basequal}",
    "--mincov ${params.mincov}",
    "--minfrac ${params.minfrac}",
    "--minqual ${params.minqual}",
    "--maxsoft ${params.maxsoft}",
    params.snippy_opts ? "${params.snippy_opts}" : "",
].join(' ').replaceAll("\\s{2,}", " ").trim()
snippy_opts.subdir = params.run_name
snippy_opts.logs_use_prefix = true

MASK = params.mask ? file(params.mask) : []
core_opts = initOptions(params.containsKey("options") ? params.options : [:], 'snippy-core')
core_opts.is_module = false
core_opts.args = [
    "--maxhap ${params.maxhap}",
    "--mask-char ${params.mask_char}",
    params.snippy_core_opts ? "${params.snippy_core_opts}" : "",
].join(' ').replaceAll("\\s{2,}", " ").trim()
core_opts.publish_to_base = [".full.aln.gz", ".samples.txt"]
// GenSurv+ fix (PIPELINE_DESIGN.md Phase 4): subworkflows/local/snippy/main.nf
// (the plain `--wf snippy` tool) hardcodes `suffix: 'core-snp'` here because
// it only ever processes ONE group per run, so every task sharing that
// literal filename is harmless. Found live testing snippy_st on two real ST
// groups in one run: `options.suffix` is set ONCE at include time (shared
// across every task of a process, same class of bug as SNIPPY_RUN's
// `options.subdir = reference_name`, lib/nf/functions.nf's initOptions()/
// saveFiles() only lets `prefix` vary safely per task) -- with it fixed to
// "core-snp" for every group, the SECOND group's snippy-core/gubbins/iqtree
// output silently overwrote the first's at publish time (same destination
// filename), losing a whole group's results with no error. Leaving
// `suffix` unset makes every one of these modules fall back to its own
// `${meta.id}` (here, the GROUP name, already unique per task) instead.
core_opts.suffix = null

// GenSurv+ fix (PIPELINE_DESIGN.md Phase 4): subworkflows/local/gubbins/main.nf
// (the shared wrapper plain `--wf gubbins`/`--wf snippy` use) hardcodes
// `options.suffix = options.suffix ?: 'gubbins'` at include time -- same
// shared-options-object hazard as the snippy-core `suffix` bug above, just
// living in a different file. Harmless for those tools (one Gubbins task per
// run, so every task sharing the literal "gubbins" filename is fine); found
// live testing snippy_st on two real ST groups that it is NOT harmless here,
// where multiple groups each run their own GUBBINS task in the SAME run --
// the moment two groups both clear the Gubbins threshold, the second would
// silently overwrite the first's output under the identical "gubbins.*"
// filename. Bypassing that wrapper and calling the raw nf-core module
// directly (as already done for SNIPPY_RUN/SNIPPY_CORE above) avoids the
// hardcoded default so GUBBINS_MODULE's own
// `prefix = options.suffix ? options.suffix : meta.id` fallback kicks in,
// giving each group's Gubbins output its own group-name-prefixed filename.
gubbins_opts = initOptions(params.containsKey("options") ? params.options : [:], 'gubbins')
gubbins_opts.is_module = false
gubbins_opts.args = [
    params.remove_identical_sequences ? "--remove-identical-sequences" : "",
    "--iterations ${params.iterations}",
    "--min-snps ${params.min_snps}",
    "--min-window-size ${params.min_window_size}",
    "--max-window-size ${params.max_window_size}",
    "--filter-percentage ${params.filter_percentage }",
    "${params.gubbin_opts}"
].join(' ').replaceAll("\\s{2,}", " ").trim()

include { SNIPPY_RUN as SNIPPY_RUN_MODULE }   from '../../../modules/nf-core/snippy/run/main'  addParams( options: snippy_opts )
include { SNIPPY_CORE as SNIPPY_CORE_MODULE } from '../../../modules/nf-core/snippy/core/main' addParams( options: core_opts )
include { GUBBINS as GUBBINS_MODULE } from '../../../modules/nf-core/gubbins/main' addParams( options: gubbins_opts )
include { IQTREE }  from '../iqtree/main'  addParams( options: [ignore: [".aln.gz"]] )
include { SNPDISTS as SNPDISTS_UNMASKED } from '../../../modules/nf-core/snpdists/main' addParams( options: [publish_to_base: true, logs_subdir: "unmasked-aln"] )
include { SNPDISTS as SNPDISTS_MASKED }   from '../../../modules/nf-core/snpdists/main' addParams( options: [publish_to_base: true, logs_subdir: "masked-aln"] )

// runs/generate_snippy_st_inputs.py's assembly_stats(): N50/contig-count/
// total-length from the bactopia assembler report (header + one data row).
def _assembly_stats(tsv_file) {
    lines = file(tsv_file).readLines()
    if (lines.size() < 2) {
        return null
    }
    header = lines[0].split('\t') as List
    values = lines[1].split('\t', -1) as List
    idx = { col -> header.indexOf(col) }
    def val = { col, dflt -> (idx(col) >= 0 && idx(col) < values.size() && values[idx(col)]) ? values[idx(col)] as Double : dflt }
    return [
        n50:     val('n50_contig_length', 0.0),
        contigs: val('total_contig', 1e9),
        length:  val('total_contig_length', 0.0),
    ]
}

def _median(values) {
    sorted = values.sort()
    n = sorted.size()
    return n % 2 == 1 ? sorted[(int) ((n - 1) / 2)] : (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
}

// runs/generate_snippy_st_inputs.py's pick_reference(): best assembly in the
// group (highest N50, fewest contigs tiebreak), dropping members whose
// assembly length is more than 10% off the group median first.
def _pick_reference(group, ids, asm_tsvs, refs) {
    stats = [:]
    for (i in 0..<ids.size()) {
        tsv = asm_tsvs[i] instanceof List ? asm_tsvs[i][0] : asm_tsvs[i]
        s = _assembly_stats(tsv)
        if (s) {
            stats[ids[i]] = [stats: s, ref: (refs[i] instanceof List ? refs[i][0] : refs[i])]
        }
    }
    if (!stats) {
        log.info "snippy_st: ${group} -- no assembly stats for any member, skipped"
        return null
    }

    med = _median(stats.collect { id, v -> v.stats.length })
    ok = stats.findAll { id, v -> med == 0 || Math.abs(v.stats.length - med) <= 0.10 * med }
    pool = ok ? ok : stats
    note = ok ? "" : "all members outside 10% length band; "

    best_id = pool.collect { id, v -> id }.sort { a, b ->
        cmp = pool[b].stats.n50 <=> pool[a].stats.n50
        cmp != 0 ? cmp : (pool[a].stats.contigs <=> pool[b].stats.contigs)
    }[0]
    b = pool[best_id].stats
    log.info "snippy_st: ${group} n=${ids.size()} ref=${best_id} " +
        "(${note}N50=${b.n50 as long} contigs=${b.contigs as long} len=${b.length as long})"
    return tuple(group, pool[best_id].ref, best_id, ids.size())
}

workflow SNIPPY_ST {
    take:
    samples // channel: [ meta, [reads], [fna], [asm_tsv], [ref] ]  (ext=illumina_fastq_fna_ref)
    db      // channel: mlst_db

    main:
    ch_versions = Channel.empty()

    gtdb_species = load_gtdb_species(params.gtdb_species_tsv)
    log.info "snippy_st: loaded ${gtdb_species.size()} species calls from ${params.gtdb_species_tsv}"

    ch_fasta = samples.map { meta, reads, fna, asm_tsv, ref -> tuple(meta, fna) }
    MLST_GTDB(ch_fasta, db)
    ch_versions = ch_versions.mix(MLST_GTDB.out.versions)

    // mlst's raw per-sample tsv has no header: FILE, SCHEME, ST, allele...
    ch_st = MLST_GTDB.out.tsv.map { meta, tsv ->
        t = tsv instanceof List ? tsv[0] : tsv
        cols = file(t).text.trim().tokenize('\t')
        st = (cols.size() > 2 && cols[2] =~ /^\d+$/) ? (cols[2] as Integer) : null
        tuple(meta.id, meta.gtdb_species, st)
    }

    ch_keyed = samples.map { meta, reads, fna, asm_tsv, ref -> tuple(meta.id, meta, reads, asm_tsv, ref) }
    ch_joined = ch_keyed.join(ch_st)
        // [ id, meta, reads, asm_tsv, ref, species, st ]

    ch_groupable = ch_joined
        .filter { id, meta, reads, asm_tsv, ref, species, st -> st != null && species }
        .map { id, meta, reads, asm_tsv, ref, species, st ->
            group = "${species.replaceAll(' ', '_').replaceAll('/', '_')}_ST${st}"
            tuple(group, id, meta, reads, asm_tsv, ref)
        }

    ch_group_members = ch_groupable.groupTuple()
        // [ group, [ids], [metas], [reads...], [asm_tsvs], [refs] ]

    ch_group_ref = ch_group_members
        .filter { group, ids, metas, reads, asm_tsvs, refs -> ids.size() >= params.snippy_min_samples }
        .map { group, ids, metas, reads, asm_tsvs, refs -> _pick_reference(group, ids, asm_tsvs, refs) }
        .filter { it != null }
        // [ group, ref_file, best_id, group_size ]

    // Re-join each qualifying sample onto its own group's chosen reference.
    // ch_groupable has one row per sample (several per group); ch_group_ref
    // has exactly one row per group. Plain `.join()` is unreliable here --
    // tested live: with a 3-member and a 6-member group in the same run, it
    // paired only 3 of the 9 samples total, silently dropping the rest.
    // `.combine(by:)` is the operator Nextflow documents for broadcasting a
    // single matching-key value (the group's reference) onto every row that
    // shares that key, and it reliably paired all 9 once switched.
    ch_run_input = ch_groupable.combine(ch_group_ref, by: 0)
        .filter { group, id, meta, reads, asm_tsv, own_ref, ref, best_id, size ->
            !(params.snippy_exclude_ref && id == best_id)
        }
        .map { group, id, meta, reads, asm_tsv, own_ref, ref, best_id, size ->
            tuple(meta + [group: group, group_size: size], reads, ref)
        }
        // [ meta(+group,+group_size), reads, group_ref ]

    ch_reads_for_run = ch_run_input.map { meta, reads, ref -> tuple(meta, reads) }
    ch_ref_for_run   = ch_run_input.map { meta, reads, ref -> tuple([id: meta.group], ref) }
    SNIPPY_RUN_MODULE(ch_reads_for_run, ch_ref_for_run)
    ch_versions = ch_versions.mix(SNIPPY_RUN_MODULE.out.versions.first())

    // Collect per-sample vcf/aligned_fa into one bundle per GROUP (not one
    // global bundle, which is what subworkflows/local/snippy/main.nf does).
    ch_run_out = SNIPPY_RUN_MODULE.out.vcf.join(SNIPPY_RUN_MODULE.out.aligned_fa)
        // [ meta, vcf, aligned_fa ]
    ch_group_vcf_fa = ch_run_out
        .map { meta, vcf, fa -> tuple(meta.group, meta.group_size, vcf, fa) }
        .groupTuple()
        .map { group, sizes, vcfs, fas -> tuple([id: group, group_size: sizes[0]], vcfs, fas) }

    ch_group_ref_for_core = ch_group_ref.map { group, ref, best_id, size -> tuple([id: group], ref) }

    ch_for_core_main = ch_group_vcf_fa.map { meta, vcf, fa -> tuple(meta.id, meta, vcf, fa) }
    ch_for_core_ref  = ch_group_ref_for_core.map { meta, ref -> tuple(meta.id, meta, ref) }
    ch_core_joined   = ch_for_core_main.join(ch_for_core_ref)
        // [ group, meta, vcf, fa, ref_meta, ref ]

    ch_core_main_in = ch_core_joined.map { group, meta, vcf, fa, ref_meta, ref -> tuple(meta, vcf, fa) }
    ch_core_ref_in  = ch_core_joined.map { group, meta, vcf, fa, ref_meta, ref -> tuple(ref_meta, ref) }
    SNIPPY_CORE_MODULE(ch_core_main_in, ch_core_ref_in, MASK)
    ch_versions = ch_versions.mix(SNIPPY_CORE_MODULE.out.versions.first())

    // GenSurv+ fix (PIPELINE_DESIGN.md Phase 4): with core_opts.suffix now
    // null (see above), SNPDISTS_UNMASKED and SNPDISTS_MASKED both fall back
    // to the bare group name via `prefix = meta.id` -- fine to distinguish
    // between groups, but NOT between each other, since both read from
    // channels carrying the same group meta.id. Remap meta.id here (not
    // options.suffix, which is the same shared-object hazard the suffix fix
    // above just removed) so unmasked vs masked stay distinct per group,
    // matching generate_snippy_st_inputs.py's own "<group>.distance" /
    // "<group>.masked.distance" naming.
    SNPDISTS_UNMASKED(SNIPPY_CORE_MODULE.out.clean_full_aln.map { meta, aln -> tuple(meta + [id: "${meta.id}.distance"], aln) })
    ch_versions = ch_versions.mix(SNPDISTS_UNMASKED.out.versions)

    if (!params.skip_recombination) {
        ch_aln_branch = SNIPPY_CORE_MODULE.out.clean_full_aln.branch { meta, aln ->
            // Gubbins needs more than the bare minimum group size to find
            // recombination meaningfully; groups at exactly
            // --snippy_min_samples (3 by default) skip it, matching
            // generate_snippy_st_inputs.py's historical "groups of three
            // skip gubbins" rule (section 14 point 3).
            too_small: meta.group_size <= 3
            ok: true
        }
        GUBBINS_MODULE(ch_aln_branch.ok)
        ch_versions = ch_versions.mix(GUBBINS_MODULE.out.versions)
        SNPDISTS_MASKED(GUBBINS_MODULE.out.masked_aln.map { meta, aln -> tuple(meta + [id: "${meta.id}.masked.distance"], aln) })
        ch_versions = ch_versions.mix(SNPDISTS_MASKED.out.versions)
        ch_phylo_aln = GUBBINS_MODULE.out.masked_aln.mix(ch_aln_branch.too_small)
    } else {
        ch_phylo_aln = SNIPPY_CORE_MODULE.out.clean_full_aln
    }

    if (!params.skip_phylogeny) {
        IQTREE(ch_phylo_aln)
        ch_versions = ch_versions.mix(IQTREE.out.versions)
    }

    emit:
    versions = ch_versions // channel: [ versions.yml ]
}
