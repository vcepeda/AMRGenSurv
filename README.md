# AMRGenSurv

An integrated pipeline for genomic AMR surveillance, built on a pinned
[Bactopia](https://bactopia.github.io/) 3.2.0 installation for the GenSurv+
cohort. Bactopia itself is unmodified in shape — this is still a real
Bactopia installation, runnable with `--wf <any stock tool>` — but six tools
are added or overridden so that species typing, MLST, cgMLST, plasmid/MGE
analysis, and ST-grouped core-SNP phylogeny all run inside one Nextflow
invocation (`-profile singularity`), instead of as separate manual stages
combined by hand afterwards.

For the full design rationale, phase-by-phase build history, and every bug
found along the way, see [`../runs/PIPELINE_DESIGN.md`](../runs/PIPELINE_DESIGN.md).
For environment setup and the exact command to regenerate any result in the
study, see [`../runs/TOOLS_TUTORIAL.md`](../runs/TOOLS_TUTORIAL.md).

## Running it

Always launch through the wrapper script, not `nextflow run main.nf`
directly or the conda-installed `bactopia` command — it points at this
pipeline's own pinned Nextflow version, fixes `PATH` for the plasmid tool's
conda-based process, and runs the preflight checks below:

```bash
../bin/AMRGenSurv --wf <tool> --bactopia <results_dir> \
    --include <sample_list.txt> --outdir <outdir> -profile singularity
```

Config specific to this fork lives in one place, [`conf/gensurv.config`](conf/gensurv.config)
(loaded last, so it wins over module/workflow defaults) — database paths,
`max_time`/`max_cpus` floors, and the new tools' own parameters.

## New or overridden tools

| `--wf` | What it does | Built in |
|---|---|---|
| `gtdb` | Species classification, pinned to GTDB-Tk 2.6.1 + the cohort's existing reference database, instead of bactopia's bundled 2.4.0 | Phase 1 |
| `mlst_gtdb` | MLST with the scheme forced per sample from its GTDB-Tk species call, instead of `mlst`'s own auto-detection (fixes *K. pneumoniae* silently typing with the wrong scheme) | Phase 2 |
| `amrfinderplus_point` | AMRFinderPlus re-run with `--organism` forced per sample from GTDB-Tk species, for the curated point-mutation/porin screen the plain `amrfinderplus` tool leaves out | Phase 2 |
| `chewbbaca` | cgMLST/wgMLST allele calling, scheme chosen per GTDB species, grouped per species (not per sample) | Phase 3a |
| `plasmid` | Plasmid/chromosome reconstruction, MGE screening, and AMR–MGE location integration per sample, ported from the collaborator's `nf-plasmid-amr-analysis` | Phase 3b |
| `snippy_st` | Core-SNP phylogeny grouped by (species, MLST scheme, ST) rather than species alone, one snippy/Gubbins/IQ-TREE/snp-dists run per group with its own per-group reference | Phase 4 |

Every other stock Bactopia tool and workflow (`mlst`, `amrfinderplus`,
`snippy`, the main assembly workflow, etc.) is present and unmodified.

## Known traps

- A bare `-resume` always targets the single most-recent entry in the
  launch directory's run history, not "this tool's own last run" — pass an
  explicit session id (`-resume <uuid>`, from `../runs/.nextflow/history`)
  when chaining different `--wf` tools through the same directory.
- Long-read/hybrid runs must pass a real `--coverage` value explicitly;
  there is no config default for it on purpose (see `conf/gensurv.config`).

Full list, with the incidents each one came from: `../runs/PIPELINE_DESIGN.md`
section 5.

## Open gaps

Tracked in `../runs/PIPELINE_DESIGN.md` section 16 — e.g. MobileElementFinder
still screens per-plasmid rather than genome-wide, and the stock Bactopia
main assembly workflow (reads → assembly → Prokka → QC) has not itself been
exercised by this pipeline's testing, only the bactopia-tools layer on top of
already-assembled samples.
