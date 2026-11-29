# atavide_lite `pawsey_shortread` — agent runbook (Setonix / Pawsey)

Operational guidance for running the **short-read (Illumina) paired-end** atavide_lite pipeline
on Setonix. This file is deliberately generic: it records durable, reusable knowledge —
decisions, constraints and traps — not the log of any one project. Keep per-project state in
that project's own `.agent/CONTINUITY.md`, not here.

If you learn something durable while running this pipeline, add it here. If it is only true
for one dataset, it belongs in that project's continuity file. The long-read counterpart is
`pawsey_minion/AGENTS.md`; knowledge that applies to both belongs in both.

---

## 1. Pick the right pipeline

| Your data | Use |
|---|---|
| Illumina, paired `_R1`/`_R2` | **`pawsey_shortread/`** ← this directory |
| ONT / PacBio, single-end | `pawsey_minion/` |

Every array script here reads `R1_reads.txt` and derives the mate's name from it, so this
pipeline **requires paired files**. Do not feed it single-end long reads, and never manufacture
`_R1`/`_R2` filenames to satisfy it. Single-end short reads are not supported by these scripts
either.

The source checkout is at **`$HOME/GitHubs/atavide_lite`** — not `$HOME/atavide_lite`. Several
scripts reference the checkout path; if you see the shorter form anywhere, it is a bug.

## 2. Preflight

```bash
cd <analysis directory>                       # must contain fastq/ and DEFINITIONS.sh
export PAWSEY_SRC=$HOME/GitHubs/atavide_lite/pawsey_shortread
source DEFINITIONS.sh

find fastq -maxdepth 1 -type f -name "*$FILEEND" -printf '%f\n' | sort > R1_reads.txt
export NUM_R1_READS=$(wc -l < R1_reads.txt)

mkdir -p slurm_output/{host_slurm,megahit_slurm,mmseqs_slurm,vamb_slurm,sixteen_s}

pushd "$HOME/GitHubs/atavide_lite/bin" && make all && popd   # builds fastq2fasta, fastg2gfa, fasta_split
```

- `R1_reads.txt` holds **one R1 filename per line** (basename only, no directory). Each array
  task processes one *pair*, so the array size is the number of R1 files, not of FASTQ files.
- **Create the `slurm_output/` directories before `sbatch`.** Slurm opens the job's stdout and
  stderr *before* the script runs, so a missing log directory fails the job with no useful
  message.
- `DEFINITIONS.sh` must set `SAMPLENAME`, `FILEEND`, `SOURCE`, `HOSTFILE`, `HOST`,
  `HOSTREMOVED`. Start from `DEFINITIONS_human.sh`, `DEFINITIONS_mouse.sh` or
  `DEFINITIONS_nohost.sh`. There is no spike-in support in this pipeline (see §5).
- Conda prefixes: `/scratch/$PAWSEY_PROJECT/$USER/software/miniconda3/atavide_lite` and
  `…/vamb` (the ROCm VAMB environment built by `vamb_install.slurm`; `atavide_lite_vamb` is no
  longer used). `pawsey_lib/check_atavide_lite_env.sh` validates the former.

### File naming — the paired-end contract

Every script finds the mate with the bash substitution `R2=${R1/_R1/_R2}` and strips the sample
name with `${R1/$FILEEND/}`. That imposes rules the scripts do not check for you:

- **Files must be named `_R1`/`_R2`.** SRA-style `_1.fastq.gz`/`_2.fastq.gz` must be renamed
  first (`for F in *_1.fastq.gz; do mv "$F" "${F/_1.fastq/_R1.fastq}"; done`, and the same for
  `_2`).
- **`FILEEND` is the R1 suffix and must contain `R1`**, e.g. `_R1.fastq.gz` or
  `_L001_R1_001.fastq.gz`. `megahit_allreads.slurm` makes the R2 suffix with
  `${FILEEND/R1/R2}`.
- **`FILEEND` must contain `fastq`, not `fq`.** `fastq2fasta.slurm` and
  `mmseqs_easy_taxonomy.slurm` locate the FASTA files by replacing `fastq` with `fasta` in the
  name, so `*.fq.gz` inputs fail at the mmseqs step. Rename them to `.fastq.gz`.
- **`_R1` must appear exactly once in each name.** `${R1/_R1/_R2}` replaces the *first*
  occurrence, so a sample called `Site_R12_S1_L001_R1_001.fastq.gz` is paired with
  `Site_R22_…_R1_001.fastq.gz`, which does not exist. Check before submitting:

```bash
awk -F'_R1' 'NF != 2' R1_reads.txt                       # names that break the mate substitution
while read -r R1; do [ -s "fastq/${R1/_R1/_R2}" ] || echo "NO MATE: $R1"; done < R1_reads.txt
```

  Both commands must print nothing.

### Verify databases exist before submitting anything

`/scratch` is subject to Pawsey's purge policy, so **databases silently disappear.** Check,
don't assume — a missing database is much cheaper to find now than three stages in:

```bash
for d in UniRef50/UniRef50 UniRef100/UniRef100 NCBI/taxonomy/current/nodes.dmp uniref/uniref.sqlite \
         partie/16SMicrobial.fasta.gz phrog/phrog_annot_v4.tsv.gz; do
  [ -s /scratch/$PAWSEY_PROJECT/$USER/Databases/$d ] && echo "OK      $d" || echo "MISSING $d"
done
[ -s "$HOSTFILE" ] && echo "OK      HOSTFILE" || echo "MISSING HOSTFILE $HOSTFILE"
```

The human host genome (GRCh38 no-alt + hs38d1) and the CheckM data are used in place from
`/scratch/references`; don't download copies. Re-fetch the others with
`download_uniref50.slurm`, `download_uniref100.slurm` and `download_taxon_db.slurm`.
`uniref.sqlite`, the PARTIE 16S database and the PHROG tables are copied from Acacia
(`A18:dbs`) by the scripts that use them.

## 3. Slurm resources on Setonix — read this before changing any `--mem`

Setonix enforces **`MaxMemPerCPU`: 1840 MB on `work`, 7900 MB on `highmem`.**

A bare `--mem` larger than `cpus-per-task × MaxMemPerCPU` does **not** fail. Slurm silently
raises the allocated CPU count until it can satisfy the memory request. `--cpus-per-task=1
--mem=128G` therefore queues for **72 CPUs** — potentially hours of extra wait for a job that
uses one core for a couple of minutes.

**The rule: request memory with `--mem-per-cpu`, never a bare `--mem`.** That way the memory
and CPU figures cannot disagree and Slurm cannot inflate the allocation behind your back. If you
change a memory request, change `--cpus-per-task` with it, and confirm what you were actually
given rather than what you asked for:

```bash
scontrol show job <jobid> | grep -E 'NumCPUs|ReqTRES'
```

Every `pawsey_shortread/*.slurm` script, including `vamb_hierarchical/`, now uses
`--cpus-per-task` with `--mem-per-cpu`. Before that, most asked for one CPU and a large bare
`--mem`, and several hardcoded their own thread count and relied on the inflation to supply the
cores: in a November 2026 test, host removal was allocated 72 cores for `minimap2 -t 16`, mmseqs
123 cores for `--threads 64`, and `vamb_concat.slurm` a whole node that queued for 2.5 hours.
(`sacct`'s `AllocCPUS` shows twice the core count, because it counts hardware threads.) Worse,
`mmseqs_easy_taxonomy100.slurm` passed `--threads $SLURM_CPUS_PER_TASK`, which was 1.

Keep it that way when you edit or add a script, and check:

```bash
grep -rn '^#SBATCH --mem=' "$HOME/GitHubs/atavide_lite/pawsey_shortread/"
# should print nothing; anything listed is at risk of CPU inflation
```

To give a job more resources, override at submission time with
`sbatch --cpus-per-task=N --mem-per-cpu=1800M ...`, which takes precedence over the script's
own directives. Tool thread counts follow `$SLURM_CPUS_PER_TASK`, so they scale with it.

Where the scripts sit now:

- **Right-sized from measurements:** `fastp`, `fastq2fasta`, `host_removal` and `16S_detection*`
  run on 16 CPUs × 1800M (host removal peaked at 13–14 GB against GRCh38 + hs38d1).
  `vamb_concat` and `vamb_minimap` have 32 × 1800M (57.6 GB), leaving room for the minimap2
  index of a large multi-sample contig set. `checkm` (72 × 1800M on `work`), the
  `download_*` scripts, `mmseqs_summarise_taxonomy` and `mmseqs_add_subsystems_taxonomy_fast`
  use the values of the identical `pawsey_minion` scripts.
- **`mmseqs_easy_taxonomy.slurm`:** 64 CPUs × 1800M (115 GB) on `work`, with
  `--split-memory-limit` at 80% of that, so UniRef100 is searched in chunks. On the three
  rock art samples (78k–2.3M reads) this took 1.0–2.5 h. MaxRSS sat at the allocation
  (109–112 GiB) because the memory-mapped database pages count towards it; all three jobs
  completed. The 123-core run before the conversion took 1.0–1.9 h.
- **Memory kept, CPUs made explicit:** the single-threaded Python steps (`count_subsystems`,
  `count_phrog_functions`, the `vamb_concat_*`/`vamb_mags*`/`vamb_split` helpers, and the
  `vamb_hierarchical` CPU steps) still get the memory they asked for, so their CPU counts are
  what Slurm was already allocating. Shrink them only after measuring peak RSS
  (`sacct -j <id> --format=JobID,MaxRSS,Elapsed`) on a real dataset.
- **`highmem`:** `megahit.slurm` (32 × 7200M, 230 GB), `megahit_allreads.slurm` (128 × 7500M,
  960 GB, a whole node), `mmseqs_easy_taxonomy100.slurm` (64 × 7500M) and
  `download_uniref100.slurm`. Both MEGAHIT scripts pass `-m` as 90% of the allocation: MEGAHIT's
  default `-m 0.9` is a fraction of the whole node's memory, so on a 1 TB `highmem` node it could
  outgrow a 230 GB allocation and be OOM-killed.

Derive tool thread counts from the allocation, never hardcode them:

```bash
THREADS=${SLURM_CPUS_PER_TASK:-8}
```

Hardcoded thread counts drift out of sync with `--cpus-per-task` and silently over-subscribe.
Watch for tools that auto-detect CPUs and see all 128 cores on the node rather than your
allocation — pass the thread count explicitly.

### GPU jobs

`vamb.slurm`, `vamb_crass.slurm` and `vamb_group.slurm` run on the `gpu` partition and need
the `${PAWSEY_PROJECT}-gpu` account, passed with `sbatch --account=${PAWSEY_PROJECT}-gpu`.
Setonix's submission filter rejects `--cpus-per-task` on GPU jobs: each GPU comes with its 8-core
chiplet, and `--ntasks` should equal the number of GPUs requested. `vamb.slurm` requests one GPU
(`--gres=gpu:1 --ntasks=1`), as do `vamb_crass.slurm` and `vamb_group.slurm`; VAMB trains on
a single GPU, and `-p` follows the CPUs that come with it.

### Array throttling

Submit the whole array (`--array=1-$NUM_R1_READS`) and let the scheduler decide concurrency.
Add a `%N` cap **only** for a concrete reason, and write the reason down. Legitimate reasons:
an external rate limit, contention for a resource Slurm doesn't manage, or a stage whose
per-task footprint is so large that unbounded concurrency would exhaust a shared filesystem.
"Being conservative" is not a reason.

## 4. Quality control — `fastp` in paired mode

`fastp.slurm` runs fastp on each pair together (`-i/-I`, `-o/-O`) with the Illumina adapter
file `adapters/IlluminaAdapters.fa`, writing trimmed reads to **`fastq_fastp/`** and the JSON
and HTML reports to `fastp_output/`. This is the right tool here; it is the long-read pipeline
that must avoid it.

- **Pairs stay in sync.** When either mate fails a filter, fastp drops both, so the R1 and R2
  files always hold the same reads in the same order. Downstream steps rely on that.
- **`-l 100` discards any pair with a mate shorter than 100 bp after trimming.** That is sensible
  for 2×150 bp runs, but it removes almost everything from 2×75 or 2×100 bp runs and a large
  share of degraded or ancient DNA, whose inserts are short and get adapter-trimmed. Check the
  fastp JSON (`filtering_result.too_short_reads`) on the first samples and lower `-l` for such
  libraries rather than accepting a large loss.
- **`-n 1` is an absolute count:** a read with more than one `N` is discarded. (fastplong's
  `-n` means something else; see `pawsey_minion/AGENTS.md`.)
- fastp detects NovaSeq/NextSeq two-colour data from the read headers and trims poly-G tails
  automatically.

`host_removal.slurm` reads `fastq_fastp/` (hardcoded `QC=fastq_fastp`; there is no `QC_DIR`
option here). With `DEFINITIONS_nohost.sh`, skip host removal: `HOSTREMOVED=fastq_fastp`, so
everything downstream reads the fastp output directly.

**If you cancel a partially-completed stage, delete its derived outputs before re-running.**
`fastp.slurm` skips a sample when both trimmed files and both reports are non-empty, and
`megahit.slurm` and `vamb_minimap.slurm` likewise skip on existing output; a truncated file
from a killed job can pass those checks. Uniform provenance is non-negotiable for any analysis
someone will interpret.

## 5. Host removal

`host_removal.slurm` maps each pair with `minimap2 -x sr` against `$HOSTFILE`, keeps the
sorted BAM in `host_bamfiles/`, and splits the reads with `samtools fastq` flag filters:

| output | filter | meaning |
|---|---|---|
| `$HOSTREMOVED/<R1>`, `<R2>` | `-f 77` / `-f 141` | **both** mates unmapped |
| `$HOST/<R1>`, `<R2>` | `-F 3588 -f 65` / `-f 129` | this mate mapped (primary) |

Consequences worth knowing when you count reads:

- **A pair is kept only when neither mate maps to the host.** If one mate maps, the mapped
  mate goes to `$HOST/` and the unmapped mate is written nowhere. Singletons are not saved.
- The `$HOSTREMOVED/` R1 and R2 files are always in sync. The `$HOST/` files are **not**: each
  holds every mapped mate of its read number, so their counts differ, and
  `fastp − (host + host-removed)` does not balance exactly.

There is **no spike-in removal step** in this pipeline, unlike `pawsey_minion`. Illumina runs
often carry a PhiX control; demultiplexing removes most of it, but some PhiX reads can remain
and will appear in the tables as a phage. If a run used a spike-in or control, check how much
of it is left, and record it rather than letting it pass for biology.

## 6. Workflow

```bash
JOB=$(sbatch --parsable --array=1-$NUM_R1_READS "$PAWSEY_SRC/fastp.slurm")
HOSTJOB=$(sbatch --parsable --array=1-$NUM_R1_READS --dependency=afterok:$JOB \
    "$PAWSEY_SRC/host_removal.slurm")

FAJOB=$(sbatch --parsable --dependency=afterok:$HOSTJOB "$PAWSEY_SRC/fastq2fasta.slurm")
MMSEQSJOB=$(sbatch --parsable --array=1-$NUM_R1_READS --dependency=afterok:$FAJOB \
    "$PAWSEY_SRC/mmseqs_easy_taxonomy.slurm")

MMTAXJOB=$(sbatch --parsable --dependency=afterok:$MMSEQSJOB "$PAWSEY_SRC/mmseqs_summarise_taxonomy.slurm")
SSJOB=$(sbatch --parsable --array=1-$NUM_R1_READS --dependency=afterok:$MMSEQSJOB \
    "$PAWSEY_SRC/mmseqs_add_subsystems_taxonomy_fast.slurm")
COUNTSSJOB=$(sbatch --parsable --dependency=afterok:$SSJOB "$PAWSEY_SRC/count_subsystems.slurm")
SANKEYJOB=$(sbatch --parsable --dependency=afterok:$COUNTSSJOB "$PAWSEY_SRC/sankey_plot.slurm")

# Optional, short-read only: PHROG functions, a read-count table, and a 16S-amplicon screen
PHROGJOB=$(sbatch --parsable --array=1-$NUM_R1_READS --dependency=afterok:$MMSEQSJOB \
    "$PAWSEY_SRC/mmseqs_add_phrog_function.slurm")
sbatch --dependency=afterok:$PHROGJOB "$PAWSEY_SRC/count_phrog_functions.slurm"
sbatch --dependency=afterok:$HOSTJOB "$PAWSEY_SRC/sample_read_summary.slurm"
sbatch --array=1-$NUM_R1_READS "$PAWSEY_SRC/16S_detection.slurm"

# Optional assembly / binning branch — independent of the read-based annotation above
MEGAHITJOB=$(sbatch --parsable --array=1-$NUM_R1_READS --dependency=afterok:$HOSTJOB "$PAWSEY_SRC/megahit.slurm")
VCJOB=$(sbatch --parsable --dependency=afterok:$MEGAHITJOB "$PAWSEY_SRC/vamb_concat.slurm")
VMJOB=$(sbatch --parsable --array=1-$NUM_R1_READS --dependency=afterok:$VCJOB "$PAWSEY_SRC/vamb_minimap.slurm")
VAMBJOB=$(sbatch --parsable --dependency=afterok:$VMJOB --account=${PAWSEY_PROJECT}-gpu "$PAWSEY_SRC/vamb.slurm")
CHECKMJOB=$(sbatch --parsable --dependency=afterok:$VAMBJOB "$PAWSEY_SRC/checkm.slurm" vamb/bins/ vamb/checkm)
```

Use `afterok` for the VAMB chain. The README's `afterany` lets `vamb.slurm` run after a failed
`vamb_minimap` task, and unlike the long-read version, `pawsey_shortread/vamb.slurm` does not
map missing samples itself: it only warns ("Bam file … not found") and bins without them.

### Paired reads through the annotation steps

- `fastq2fasta.slurm` converts all samples in one job, and appends `/1` or `/2` to every read
  ID (`fastq2fasta -n 1` / `-n 2`). mmseqs needs those suffixes to keep the two mates apart.
- `mmseqs_easy_taxonomy.slurm` gives mmseqs both FASTA files as one query set, so **each mate is
  classified independently.** Counts in the taxonomy and subsystem tables are reads, not pairs
  (fragments): roughly twice the pair count, and the two mates of a pair can get different
  assignments.
- `sankey_plot.slurm` passes `--paired`, which uses `FILEEND` to find both mates.

### Choosing the MMseqs database

`mmseqs_easy_taxonomy.slurm` defaults to **UniRef100**; set `MMSEQS_DB` to override, and pass the
same value to `mmseqs_summarise_taxonomy.slurm`. It caps `--split-memory-limit` at 80% of the
allocation (64 CPUs × 1800M on `work`, so a 92 GB cap).

| | size | when |
|---|---|---|
| `UniRef50` | ~20 GB | first-pass and time-critical work — loads faster, more samples run concurrently |
| `UniRef100` | ~92 GB | final/deep analysis; more hits |

`mmseqs_easy_taxonomy100.slurm` is legacy: it predates `MMSEQS_DB`, writes to
`mmseqs_uniref100/mmseqs`, and lacks the completeness check and database label described in §7.
Use it only to keep a UniRef50 and a UniRef100 run side by side.

### Assembly: per-sample or co-assembly

- **Per-sample** (`megahit.slurm`, an array): MEGAHIT with `-1/-2` on each host-removed pair.
  Interrupted assemblies are resumed with `--continue`. This is what `vamb_concat.slurm` reads
  (`megahit/*/final.contigs.fa`, contigs ≥ 2000 bp), and what lets VAMB split bins by sample.
- **Co-assembly** (`megahit_allreads.slurm`): one MEGAHIT run over every sample's R1 and R2
  (plus any unpaired files in `$HOSTREMOVED`, passed with `-r`). It takes a whole `highmem`
  node (128 CPUs, 960 GB) and up to 4 days, and resumes with `--continue`. It writes to `megahit_all_reads/`, which
  `vamb_concat.slurm` does not look at; for binning, use the cross-assembly scripts
  (`vamb_concat_all.slurm`, `vamb_minimap_crass.slurm`, `vamb_crass.slurm`), described in the
  README.

`vamb_minimap.slurm` maps each pair with `minimap2 -ax sr --secondary=no` and keeps alignments
with `samtools view -F 3596`. Flag 8 is in that mask, so **a read is kept only when its mate also
mapped**; pairs that straddle a contig end or have one mate off-assembly contribute no coverage.

`vamb_hierarchical/` is a separate refinement workflow on top of a finished VAMB run; read its
own `README.md` before using it.

### `--wait` versus dependencies

```
Does the agent need to inspect a result before deciding the next step?
    YES -> sbatch --wait
    NO  -> sbatch --parsable + afterok dependencies
```

Chain deterministic stages with dependencies rather than polling. Record job IDs.

## 7. Known traps

- **Completed arrays age out of the dependency table.** `--dependency=afterok:<jobid>` against an
  array that finished a while ago fails with `Batch job submission failed: Job dependency
  problem`. Bypass this only after explicitly verifying every task's exit code *and* the expected
  outputs, then submit a fresh chain with its own internal dependencies.
- **`16S_detection.slurm` reads the raw `fastq/` directory,** not the QC'd or host-removed
  reads, because it is screening for amplicon libraries (common in SRA downloads) rather than
  measuring the community. Array task 1 copies the PARTIE database from Acacia and the other
  tasks wait for it.
- **Never run compute on a login node.** Databases here are tens to hundreds of GB; loading one
  on a shared login node degrades it for every other user and will likely be OOM-killed anyway.
- **Don't re-run into populated output directories.** Use a fresh analysis directory (or a new
  output namespace) so a comparison run cannot clobber or half-overwrite prior results.
- **`mmseqs_easy_taxonomy.slurm` skips a sample only when it is complete.** Earlier versions
  skipped any sample whose output directory existed, so a cancelled run left an empty directory
  and the rerun reported success with that sample missing. The script now requires all four
  `.gz` outputs (and no uncompressed leftovers), and records the database in
  `mmseqs/<sample>/.mmseqs_db`, refusing to mix databases. Directories without that label are
  assumed to be UniRef50, the old default. Still check that each task produced output:

  ```bash
  for d in mmseqs/*/; do s=$(basename "$d"); [ -s "$d/${s}_tophit_report.gz" ] || echo "MISSING $s"; done
  ```

  More generally on this pipeline: **exit code 0 is not proof a stage did the work.** Always
  confirm the expected outputs exist and are non-empty.

## 8. Validation before submitting

```bash
bash -n <script>.slurm                 # syntax
python3 -c "import ast,sys; ast.parse(open(sys.argv[1]).read())" <script>.py
git diff --check                       # whitespace, if you edited the repo
```

Then confirm the allocation matches intent with `scontrol show job <jobid>`.

## 9. Reporting

Report materially: job IDs and arrays submitted, whether they completed, meaningful failures and
what was changed in response, resource observations, and output locations. Distinguish a
verified success from an assumed one — never report a stage as complete without checking exit
codes *and* that the expected outputs exist. State whether read counts are reads or pairs.

## 10. MANDATORY: notifiable-disease organism screen before any clinical report

**Do not issue a clinical or clinically-adjacent report from this pipeline without running
`bin/notifiable_check.py` and acting on its output.**

This exists because a real report named *Treponema* in a patient without stating whether
*T. pallidum* — the notifiable species — was present. It was not; the organisms were oral
treponemes entirely expected in a periodontal infection. The genus name implied a notifiable
disease the data did not support.

The trap is structural. The notifiable lists (AU/UK/US) contain 31 bacterial genera, and
several are dominated by **commensals** in respiratory samples: *Streptococcus*, *Neisseria*,
*Haemophilus*, *Campylobacter*, *Clostridium*, *Escherichia*, *Klebsiella*, *Staphylococcus*,
*Treponema*. Flagging on genus fires on nearly every specimen; ignoring genus is what caused
the original error. So three cases must be kept separate and never collapsed:

| category | action |
|---|---|
| `SPECIES_NOTIFIABLE` | validate before reporting; never report on a classifier call alone |
| `GENUS_UNRESOLVED` (e.g. `Treponema sp.`) | **must** resolve to species first - the dangerous state |
| `GENUS_CONGENER` | report the **species**; never the bare genus |

```bash
python3 "$HOME/GitHubs/atavide_lite/bin/notifiable_check.py" \
    -n "$HOME/GitHubs/atavide_lite/pawsey_lib/notifiable_organisms.tsv" \
    -p <per-sample species tables> \
    -k <krakenuniq report>  -m <mapping-breadth tsv> \
    --negative-control <NEG species table> \
    -o notifiable_screen.tsv
```

Four reporting requirements, all non-negotiable:

1. **Never report a bare genus from a notifiable genus.** Name the species.
2. **State absences explicitly** - "*T. pallidum* not detected (0 reads)". An unstated absence
   is what let the original error happen; silence gets filled by the reader. The tool emits
   these as `*.explicit_negatives.tsv`.
3. **`UNVALIDATED` is not a negative.** It means no evidence was gathered, and must never be
   reported as absence.
4. **Say what a negative does not mean.** A metagenomic screen cannot exclude a paucibacillary
   infection; culture/PCR/serology remains necessary under clinical suspicion.

**The decisive test is congener discrimination.** Map the reads to the notifiable species *and
its close relatives* (for this pipeline, the host-removed pairs with `minimap2 -ax sr`). A genuine population maps markedly better to its own reference; reads
drawn in by conserved sequence map about equally to all of them. That single test settled
*S. pneumoniae*, *T. pallidum* and *N. meningitidis* on the Alice Springs cohort. Supporting
signals: KrakenUniq duplication >5 indicates smearing (*N. gonorrhoeae* scored **103** there);
unique-k-mer genome coverage <0.01% refutes a taxon even at duplication ~1; and presence in the
negative control is a contamination flag.

> **The confidence thresholds are NOT calibrated. Treat the verdicts as triage, not
> determination.**
>
> Every cutoff in `notifiable_check.py` (duplication > 5, breadth 10%/50%, identity
> 85%/92%, mapped-fraction 50%, coverage 0.01%, the 1.2x/1.5x discrimination ratios, and the
> score-to-tier boundaries) was set by eye from **one cohort** - 7 ONT sputum metagenomes
> screened against Kraken2/PlusPF, KrakenUniq and UniRef50. They are not derived from a
> labelled truth set, there is no sensitivity or specificity estimate behind them, and no
> confidence interval is implied by the tier names.
>
> Three specific limits to keep in mind:
>
> * **The `SUPPORTED` branch has never fired on real data.** Every notifiable match in the
>   only cohort run so far was refuted or left unresolved, so the code path that would
>   escalate a genuine notifiable positive is **untested**. Do not assume a true positive
>   will be scored correctly - check it by hand.
> * **They have never been checked on short reads.** Every threshold came from ONT reads.
>   Different sample type, sequencing platform, read length or reference database will shift
>   every one of these numbers, and 150 bp Illumina reads behave differently on identity and
>   breadth. Treat any verdict from this pipeline as provisional until the thresholds have been
>   re-derived for short reads.
> * **The tool is deliberately biased toward refusing to clear things**, so its errors should
>   mostly be over-caution. That is the safe direction, but it also means a `REFUTED` verdict
>   is evidence against reporting, not proof of absence.
>
> Re-derive the thresholds against a labelled set before relying on the tiers quantitatively,
> and revisit them the first time a genuine notifiable organism is confirmed in a real sample.
