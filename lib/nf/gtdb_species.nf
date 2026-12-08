/*
========================================================================================
    GenSurv+ : shared GTDB-Tk species lookup (PIPELINE_DESIGN.md Phase 2:
    mlst_gtdb, amrfinderplus_point)

    Both tools need "which species did GTDB-Tk call this sample", read the
    same way runs/retype_mlst.py and bin/amrfinder_point.py already do it: a
    single merged gtdbtk.bac120.summary.tsv, not a per-sample file. Factored
    here so the parsing/cleanup logic isn't duplicated between the two
    subworkflows.
========================================================================================
*/

/*
    Public: load_gtdb_species(tsv_path)

    tsv_path -> a gtdbtk *.summary.tsv (bac120 or ar53), with "user_genome"
                and "classification" columns.

    Returns a Map [sample_id: species_string], species_string with just the
    "s__" prefix stripped -- the RAW GTDB call, subclade suffix (e.g.
    "Enterobacter hormaechei_C") included. runs/retype_mlst.py matches
    against this raw form directly; bin/amrfinder_point.py cleans it first
    with clean_gtdb_species() below. Do not clean here, or mlst_gtdb's
    GENUS_SCHEME fallback (which keys on suffixed genera like "Citrobacter_A")
    would stop matching.
*/
def load_gtdb_species(tsv_path) {
    species = [:]
    f = file(tsv_path)
    if (!f.exists()) {
        return species
    }
    header = null
    f.eachLine { line ->
        fields = line.split('\t')
        if (header == null) {
            header = fields
            return
        }
        row = [:]
        header.eachWithIndex { h, i -> row[h] = i < fields.size() ? fields[i] : "" }
        sample = row['user_genome'] ?: row['sample']
        cls = row['classification'] ?: ""
        m = (cls =~ /s__([^;]*)/)
        if (sample && m.find()) {
            species[sample] = m.group(1).trim()
        }
    }
    return species
}

/*
    Public: clean_gtdb_species(s)

    Strips GTDB's split-clade suffix wherever it appears (genus or species
    half), e.g. "Enterobacter hormaechei_C" -> "Enterobacter hormaechei",
    "Citrobacter_B koseri" -> "Citrobacter koseri". Matches
    bin/amrfinder_point.py's `re.sub(r"_[A-Z]\b", "", s)` exactly.
*/
def clean_gtdb_species(s) {
    return (s ?: "").replaceAll(/_[A-Z]\b/, "")
}
