# Hifimizer 2.0.2 — how it works

How hifimizer scores assemblies, searches parameters, decides when to stop and resumes. For installation
and everyday use, see the [README](https://github.com/fka21/hifimizer#readme).

- [Scoring](#scoring)
- [What gets evaluated](#what-gets-evaluated)
- [The search](#the-search)
- [Pruning and stopping](#pruning-and-stopping)
- [Reruns and resuming](#reruns-and-resuming)
- [Walltimes](#walltimes)
- [Output directory layout](#output-directory-layout)
- [Changes in 2.0.2](#changes-in-201)

---

## Scoring

### Bits against the default assembly

Trial 0 is hifiasm with its own defaults, and every other trial is measured against it. Each metric is
turned into **bits** — a log2 fold change against trial 0, signed so that **positive is always better**:

| bits | meaning |
| --- | --- |
| +1 | twice as good as the default assembly |
| 0 | no change |
| −1 | twice as bad |

Bits mean the same thing for every metric, whatever its unit, so no metric needs to be rescaled before it
can be compared with another, and every trial is scored the moment it finishes. Trial 0 scores exactly 0,
so the sign of a trial's score says whether it beat plain hifiasm.

The **score** is the importance-weighted mean of the metrics' bits:

```
score = Σ wᵢ · capped_bitsᵢ / Σ wᵢ
```

A mean rather than a sum, so the score means the same in every mode: `+0.10` is a tenth of a doubling on
average, whether the run scores eight metrics or twelve, and the convergence thresholds are the same
everywhere.

### What each metric is compared on

Most metrics are compared on the number they report, with `+1` added to counts (several are legitimately
zero on a good assembly). Three are compared on what they encode, because a ratio of the reported number
would mislead:

| Metric | Compared on | Why |
| --- | --- | --- |
| `qv` | the error rate, `10^(−qv/10)`, + 1e-6 | Phred is already a logarithm: 3 dB is one halving of the errors. The 1e-6 (QV 60) is about yak's resolution, so gains past QV ~60 pay out little. A QV of `inf` (no error k-mers found) counts as QV 100. |
| `kmer_completeness` | the deficit, `100 − %`, + 0.5 points | 99.0 → 99.5% is one halving of what is missing. The 0.5-point pseudocount keeps the last tenths of a percent below 100 from dominating: reaching 100% from 99% is worth at most 1.6 bits. |
| `trans_hap_rate` | the rate, + 0.1 points | Legitimately near zero on a well-phased assembly. |

### The cap

Bits are scale-free but not bounded: a collapsed assembly can be −9 bits on contig count. Each metric's
bits are soft-capped as `cap · tanh(bits / cap)` (`--bits-cap`, default 4 = 16×): nearly unchanged up to
about 2 bits, saturating beyond, and still order-preserving. `--bits-cap 0` disables it. The gfastats gate
(below) compares uncapped bits.

### Weights and groups

`weights.json` holds one positive **importance** per metric — what a doubling of that metric is worth
relative to the others. The file used is `--weights PATH` if given, else a `weights.json` in the directory
the command is started from, else one in `--output-dir`, else the bundled defaults. It is read once per
run and logged at the start. Metrics move in groups, though (contig count and N50 nearly always move together),
so what a property really carries is its group's total:

| Group | Default weights | Total |
| --- | --- | --- |
| Contiguity | `num_contigs` 1.0, `n50` 1.0, `length_diff` 0.5 | 2.5 |
| Gene space | `missing` 1.0, `fragmented` 0.7, `multi_copy` 0.7 | 2.4 |
| Accuracy | `qv` 1.0, `kmer_completeness` 1.0 | 2.0 |
| Phasing (Hi-C) | `trans_hap_rate` 1.0 | 1.0 |

Every run logs this table for its own mode, and every trial report splits its score by group. To shift the
balance between properties, scale a whole group in `weights.json`. A metric missing from the file uses its
default; keys that are no longer scored (`single_copy`, `kmer_completeness_hap1/2`) are ignored with a note.

### Multi-objective mode

`--multi-objective` optimises a Pareto front instead of one score: `n50`, `missing`, `qv`, `length_diff`,
plus `trans_hap_rate` for Hi-C runs, on their raw values. Weights do not apply.

---

## What gets evaluated

| Stage | Metrics | Notes |
| --- | --- | --- |
| gfastats | `num_contigs`, `n50`, `length_diff` | Seconds per trial; feeds the pruning gate. |
| yak | `qv`, `kmer_completeness` | The read k-mer hash is built once and reused. `--no-kmer-eval` disables it. |
| compleasm → BUSCO | `missing`, `fragmented`, `multi_copy` (`single_copy` reported only) | compleasm first; BUSCO with metaeuk, then augustus, as fallbacks. `--no-busco` disables it. |
| Hi-C phasing | `trans_hap_rate` (`hic_pairs_informative` reported) | Hi-C runs only; `--no-hic-phasing` disables it. |

**Pick the right lineage** (`--busco-lineage`, default `metazoa_odb12`). With an unrelated lineage nearly
every gene comes back missing in every trial, and the gene-space group carries no signal.

### Phased runs

Hi-C and ultra-long runs produce two haplotypes. Contiguity is scored **per haplotype**
(`num_contigs_hap1`/`_hap2` …, each at half weight), so a good hap1 cannot hide a shattered hap2. QV is the
mean of both haplotypes. k-mer completeness is measured **once, over both haplotypes together** — the only
form that penalises a collapsed assembly that packed both alleles into one haplotype. Gene-space
completeness runs on hap1 only: each haplotype should carry the full gene set, and it is the most expensive
stage.

### Hi-C phasing

The haplotypes are concatenated with contigs renamed `h1_*`/`h2_*`, a subset of Hi-C pairs
(`--num-hic-reads`, default 1,000,000) is aligned, and pairs whose mates land on different contigs are
counted by whether both contigs belong to the same haplotype:
`trans_hap_rate = 100 × trans / (cis + trans)`. It is the only metric that responds to `--s-base`,
`--f-perturb` and `--l-msjoin`. The MAPQ filter (`--hic-min-mapq`, default 20) discards most pairs by design —
only reads over distinguishing variants carry phasing information — so be generous with `--num-hic-reads`.

### What is not measured

Evaluation is alignment-free apart from Hi-C. That keeps trials cheap, but nothing here sees a **chimeric
join**: a misjoin has all the right k-mers. Since N50 is being maximised, keep an eye on `fragmented` and
`multi_copy`, and do not weight contiguity far above everything else.

### Failures

A tool that fails on **trial 0** is retired for the whole study, and the study is scored without its
metrics. A tool that fails **later** discards just that trial (it would not be comparable), and the study
stops after `--max-metric-skips` (default 5) such trials. A trial that loses a metric for its own assembly
only is not compared for the best trial.

---

## The search

| Mode | Tuned parameters |
| --- | --- |
| always | `-x` 0.59–0.99, `-y` 0.01–0.41, `-s` 0.55–1, `-n` 0–10, `-m` 0.5–20 M, `-p` 1–10,000, `-u` 0/1 |
| Hi-C | `--s-base` 0–1, `--f-perturb` 0–1, `--l-msjoin` 1–10 M |
| Hi-C or ultra-long, not `--primary` | `--dual-scaf` on/off |
| ultra-long | `--path-max` 0–1, `--path-min` 0–1 |
| `--sensitive` | `-D` 3–20, `-N` 50–400, `--max-kocc` 1,000–5,000, `-k` {21, 31, 51, 61}, `-w` {21, 31, 51, 61, 71}, `--max-od-ec` {0.04, 0.06, 0.08} (ONT {0.07, 0.09, 0.11}), `--max-od-final` {0.03, 0.05, 0.07} |

Notes:

- `--dual-scaf` only acts on the hap1/hap2 output, so it is not tuned where the scored assembly is the
  primary contig set (plain HiFi runs, `--primary`).
- `--max-od-final` is capped at `--max-od-ec`, which hifiasm requires.
- **`--sensitive` redoes error correction in every trial.** Its parameters act on the k-mer filtering,
  overlap and error-correction stages, which hifiasm skips whenever it finds cached `.bin` files, so the
  cache is deleted before every run. Expect each trial to take several times longer.
- Pin any parameter with `--hifiasm-extra` (e.g. `"-s 0.5 -k 41"`): it is used in every run — trial 0
  included, so the baseline is the same experiment — and leaves the search, in any mode. Unrecognised
  arguments are passed through unchanged. A pinned `--dual-scaf` where it cannot apply is reported and
  ignored.
- What a trial records as its parameters is exactly what hifiasm ran: pins included, `--max-od-final`
  after its cap, values rounded. That is what `--rerun-*`, the best-trial report, the checkpoint and
  `final_assembly.json` use.

**Samplers** (`--sampler`):

| | |
| --- | --- |
| `tpe` (default) | Multivariate TPE: models the parameters jointly, since hifiasm's graph-cleaning parameters interact. Works in both single- and multi-objective mode. |
| `gp` | Gaussian-process Bayesian optimisation. Can need fewer trials on small budgets; single-objective only, and it ignores pruned trials. |
| `random` | No model. A baseline for judging the other two — the best set it finds is not a tuned result. |

---

## Pruning and stopping

**The gfastats gate.** gfastats costs seconds; yak and gene-space completeness cost hours. A trial is
pruned straight after gfastats when at least `--prune-min-metrics` (default 2) of contig count, N50 and
length difference are worse than the default assembly by more than `--prune-bits` (default 1 bit, i.e.
twice as bad). The bar is always trial 0, never the best trial so far, so it does not tighten as the study
improves. `--prune-bits 0` disables it.

**Stopping early.** The study stops on the first of:

- **convergence** — 2 of 4 detectors (plateau, stagnation, relative improvement, statistical) agree, after
  `--convergence-warmup` (default 5) trials. Status is logged after every trial;
- `--max-consecutive-pruned` (default 10) trials in a row without a score. The message says whether they were
  pruned by the gate or failed (e.g. hifiasm exiting with an error) and quotes the latest failure;
- `--max-metric-skips` discarded trials (see [Failures](#failures));
- `--num-trials` (default 100) trials in this run.

---

## Reruns and resuming

Re-running the same command resumes the study in the output directory:

| Situation | What happens |
| --- | --- |
| study converged or was halted | no new trials; best trial reported. `--continue-stopped` clears the stop and continues. |
| study ran out of `--num-trials` | up to `--num-trials` more trials |
| final assembly already built from the best trial | reused, not rebuilt (`final_assembly/final_assembly.json` records which trial, parameters and hifiasm flags built it) |
| different `--sampler` than the study started with | refused before anything runs; use the original sampler, or `--force-rerun` |
| different hifiasm flags (`--primary`, Hi-C, UL, `--ont`, `--sensitive`, `--hifiasm-extra`) | refused: the cached `.bin` files would not match. Use `--force-rerun`. |
| another hifimizer run already using the directory | refused, naming the run that holds it |
| study from hifimizer before 2.0.1 | refused (different scoring); use `--force-rerun` |

Other modes:

- `--force-rerun` — delete the study, its checkpoint and intermediates and start over (earlier runs' log
  folders are kept).
- `--rerun-best` / `--rerun-trial N` — rebuild and evaluate one parameter set into `final_assembly/`, without
  optimising.
- `--default-hifiasm` — a single hifiasm run with default parameters.
- `--dry-run` — check inputs and tools, print the trial-0 command, assemble nothing.

---

## Walltimes

Each external step is bounded; a step that overruns has its whole process tree killed.

| Option | Default | Bounds |
| --- | --- | --- |
| `--trial-walltime` | 24 h | each hifiasm run, including the final assembly |
| `--gfastats-walltime` | 0.5 h | gfastats |
| `--yak-walltime` | 2 h | the one-off `yak count` and each `yak qv` |
| `--busco-walltime` | 6 h | each gene-space backend attempt |
| `--hic-phasing-walltime` | 4 h | Hi-C subsetting and alignment |

A step that times out on trial 0 is retired like any other failing tool; raise its walltime and re-run with
`--force-rerun` to get it back.

---

## Output directory layout

```
output/
├── final_assembly/            best assembly; final_assembly.json says which trial built it
├── default_assembly/          trial 0: hifiasm defaults
├── logs/                      run_<time>_<pid>/ per run (main.log + one log per command and trial); latest → newest
├── optuna_output/             optimisation history, parameter importances, per-metric histories
├── optuna_study.db            the study: every trial's parameters, metrics and score
├── best_params_checkpoint.json   best parameters so far (updated during the run)
├── .hifimizer.lock            held while a run uses this directory
└── work/                      intermediates — safe to delete, at the cost of a full recompute
    ├── hifiasm/               shared hifiasm prefix (.bin cache + flag fingerprint)
    ├── kmers/                 yak read k-mer hash
    ├── reads/                 Hi-C read subset
    ├── compleasm_downloads/   compleasm lineage library
    ├── busco_downloads/       BUSCO lineage datasets
    ├── cache/                 baseline metrics, stage state, backend cache
    └── trials/                per-trial scratch, removed after each trial
```

If trial 0 wins, no final assembly is built: `default_assembly/` is the result.

---

## Changes in 2.0.2

**Fixes**
- After `--force-rerun`, contiguity metrics were read from the previous study's logs.
- A trial that lost one metric for its own assembly could make a worse trial the final pick.
- `--compleasm-download-path` and `--busco-download-path` were ignored during trials, so lineages were
  downloaded again; `--no-compleasm` and `--compleasm-bin` were ignored there too. compleasm now also gets
  the lineage's OrthoDB version (`--odb`), and BUSCO runs offline when the dataset is present.
- `--genome-size` was rounded to whole megabases (4.64m became 5 Mb; under 500 kb was rejected).
- A QV of `inf` dropped QV from the score.
- Repeated hifiasm failures were reported as contiguity collapse at the gfastats gate.
- Parameters pinned with `--hifiasm-extra` were missing from trial 0, and `-k`/`-w`/`-D`/`-N`/`--max-kocc`/
  `--max-od-*` pinned without `--sensitive` were silently dropped; `--dry-run` showed the trial-0 command
  without them.
- Recorded trial parameters could differ from what hifiasm ran (capped `--max-od-final`, missing pins,
  unrounded floats).
- Logs were appended across runs, so a log file could start with an older run's commands; each run now
  logs into its own folder.
- `best_params_checkpoint.json` survived `--force-rerun`.
- A `weights.json` next to the command was ignored, and weights were re-read every trial; `--weights PATH`
  added.


## Changes in 2.0.1

**Scoring**
- Metrics are scored in bits against trial 0 from the first trial on. The burn-in and the per-metric
  scales it measured are gone (`--burn-in-trials` is accepted and ignored).
- Per-metric soft cap (`--bits-cap`); the score is a weighted **mean**; pseudocounts for k-mer
  completeness, QV and the trans-haplotype rate.
- `single_copy` and the per-haplotype k-mer completeness are no longer scored; the Pareto front uses
  `missing` instead of `single_copy`.
- Weight groups are reported per run and per trial.

**Search**
- `--sampler tpe|gp|random`; TPE is now multivariate, and also drives `--multi-objective` (replacing
  MOEA/D / NSGA-III).
- `--sensitive` deletes the `.bin` cache before every hifiasm run, so its parameters actually take effect,
  and also tunes `-k`, `-w`, `--max-od-ec` and `--max-od-final`.
- `--dual-scaf` is tuned in ultra-long runs too, and never with `--primary`.
- `--prune-bits` replaces `--prune-fc` (still accepted).

**Resuming**
- A converged or halted study runs no new trials unless `--continue-stopped` is given.
- A study is tied to its sampler; an existing final assembly is reused when it matches the best trial.
- An output directory can only be used by one run at a time.
