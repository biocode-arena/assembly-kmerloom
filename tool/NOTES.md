# KmerLoom 0.1.0

Abundance-aware, multi-k de Bruijn graph metagenome assembler written from
scratch in C++17 (standard library + pthreads only, CPU only, no GPU code).

Supported read technologies: `illumina` (paired or single short reads),
`ont` and `hifi` (long reads; treated as accurate long reads and assembled
with the same k-mer graph engine). Both tracks use the same binary; the
technology only changes a few parameters.

Entry point: `run.sh <manifest.tsv> <out.fa> <threads>`; `build.sh` compiles
`src/main.cpp` into `bin/kmerloom` (`g++ -O3 -std=c++17 -pthread`).
Intermediate files go to `./.kmerloom_tmp.<pid>` under the current working
directory (removed on exit). gzip input is decompressed through a pipe
(`pigz -dc`, else `gzip -dc`, else a python3 `gzip` one-liner).

## Algorithm

1. **Load reads** into a 2-bit packed in-memory store (one parser thread per
   input file, reads are split at non-ACGT characters). For long reads the mean
   error probability of every read is kept (from the quality string).
2. **Abundance sketch.** One pass counts a hash-sampled subset (1/4 short,
   1/8 long) of canonical k1-mers (k1 = 25 short / 21 long) in an array of
   16-bit saturating counters (no keys, ~2-4 GB).
3. **Abundance-aware read filtering ("trusted segments").** For every read
   the sampled k1-mer counts are looked up; the read (or, for long reads,
   every 2 kb window of it) gets its own solidity threshold
   `max(2, r x median count)` (r = 0.1 short / 0.2 long reads), i.e. the cut-off follows the local coverage
   of the genome the read comes from instead of one global cut-off. Reads are
   cut at weak k1-mers (sequencing errors, chimeric joins) and only the
   stretches certified by strong k1-mers are kept. For paired reads a k1-mer
   that also occurs in the mate counts one less (the two mates of a fragment
   are one observation, not two — removes chimeric fragments seen by both
   mates). Long reads whose median depth exceeds 150x are subsampled to
   ~150x, keeping the highest-quality reads first.
4. **Iterative multi-k de Bruijn graph** (k = 31, 51, 71, 91, 111, 127 for
   short reads; 31, 61, 91, 127 for long reads; a k is only used while at
   least 25 % of the trusted bases still yield k-mers, so the largest k
   adapts to read length / error rate). For each k:
   - k-mers of the trusted segments are split into super-k-mers by minimizer
     (m = 13), written to 64-2048 partition files, each partition is sorted
     and counted in memory in parallel; k-mers seen >= 2 times are solid.
     Contigs of the previous k are added as always-solid sequence
     (MEGAHIT/IDBA-style carry-over).
   - solid k-mers go into one open-addressing hash table (multi-word k-mers,
     up to k = 255, lock-free CAS insertion); an 8-bit adjacency mask per
     k-mer (node-centric graph).
   - unitigs are extracted in parallel; the graph is cleaned in up to 6
     rounds: **tips** (< 2k bases) are removed only when their coverage is
     < 0.5 x the coverage of the rest of the junction and never all branches
     of a junction; **bubbles** (same start/end node, similar length) keep
     the best-covered branch (for short reads at non-final k only when the
     weaker branch has <= 0.5 x the coverage); **low-coverage links**
     (<= 2k k-mers, coverage < 0.1 x both neighbours, alternatives on both
     sides) are removed.
5. **Long reads only - read bridging (repeat resolution).** Unitigs of the
   last k that are >= 500 bp are anchors. Every raw long read is threaded over
   the anchors with exact, hash-sampled (1/8) 25-mers that are unique in the
   whole unitig set (k-mers shared by two unitigs are discarded), giving the
   ordered, oriented list of anchors a read traverses (colinear hit runs,
   >= 3 hits, the read must leave an anchor through its end and enter the next
   one at its start). Pass 1 looks at consecutive anchors: an anchor end with
   two or more well supported partners (second partner >= max(3 reads, 20 % of
   the best), self-links of tandem copies included) marks a collapsed repeat.
   Pass 2 links consecutive *non-repeat* anchors of each read (jumping over
   repeat anchors and short unitigs). Two anchor ends are joined only if they
   are mutually best partners, supported by >= 3 reads, and every competing
   partner at either end has <= 20 % of that support. Overlapping anchors are
   merged on their exact suffix/prefix overlap; otherwise the gap (repeat
   copy, short unitigs) is filled with a multi-read consensus: the
   highest-quality supporting read (gap length = median) is the backbone, up
   to 8 further supporting reads are aligned to it (banded edit-distance DP)
   and every column / insertion is decided by majority vote (falls back to
   the single best read when fewer than 3 reads align). Chains of joined
   anchors become contigs (cycles are cut once); repeat anchors that were
   bridged over are not emitted again (avoids duplication). Everything
   ambiguous stays unjoined.
   The unitig-level contigs are written to the output file *before* this
   stage and atomically replaced afterwards, so a failure in bridging cannot
   lose the assembly (`run.sh` keeps the contigs on disk in that case).
6. **Output**: contigs >= 500 bp: bridged chains (long reads) or the unitigs
   of the last k (short reads; no scaffolding, no path extension through
   branching nodes - every ambiguous junction ends the contig). Contig ends
   that touch a junction are trimmed by (k-1)/2 bases so that neighbouring
   contigs abut instead of overlapping (keeps the duplication ratio at ~1.0).

Error handling: sequencing errors are removed (a) before the graph by the
per-read abundance threshold, (b) by the solid k-mer threshold, (c) by tip /
bubble / low-coverage cleaning relative to *local* coverage. The consensus is
the majority k-mer path, so no separate polishing step is run.
Repeat resolution: growing k (both technologies) plus long-read bridging of
unitigs (long reads). GPU: not used.

Implemented, measured and left switched off (they did not improve the
correctness product on the development data):
- short-unitig "adoption" (`ASM_ADOPT`): +0.1 % genome fraction, 2-3x more
  misassemblies;
- paired-end bridging of short-read unitigs through unique graph paths
  (`ASM_PEBRIDGE=1`, `src/pebridge.h`): 2.6x NGA50, +0.15 % genome fraction,
  but it stitches through bubble-popped inter-species variants (mosaic
  blocks);
- graph-guided gap filling for long-read joins (`ASM_GRAPHFILL=1`): picks
  wrong branches in homologous regions; replaced by the read consensus.

## Tunables (environment variables, defaults in brackets)

`ASM_K` (explicit comma list of k), `ASM_KFRAC` [0.25], `ASM_K1` [25/21],
`ASM_RATIO` [0.1 short / 0.2 long], `ASM_CTARGET` [150 long], `ASM_MINC` [2],
`ASM_TIPRATIO` [0.5], `ASM_BUBRATIO` [0.5 short / 1 long], `ASM_LOWRATIO`
[0.1], `ASM_BREL` [0.03], `ASM_CONSENSUS` [1],
`ASM_MINLEN` [500], `ASM_BRIDGE` [1 for long reads], `ASM_BSUPPORT` [3],
`ASM_BDOM` [0.2]. Debug only: `ASM_DUMP_UNITIGS`, `ASM_LOAD_UNITIGS`,
`ASM_BDEBUG`.

## Development checks (commands that were run)

```
bash assemble/build.sh
assemble/run.sh ../dev/mini/manifest.tsv out/mini.fa 8          # real MiSeq subsample, ~6x coverage
# helper tools (outside the submission, in devtools/): k-mer anchor based
# evaluator approximating MetaQUAST metrics, and a read simulator
g++ -O3 -march=native -fopenmp -o devtools/evalasm devtools/evalasm.cpp
g++ -O3 -o devtools/simreads devtools/simreads.cpp
bash devtools/gen_sim.sh            # simulated 1.8 Gbp 2x151 Illumina and 2.8 Gbp ONT (uneven 10-300x) from the dev references
assemble/run.sh sim/ilmn/manifest.tsv out/ilmn.fa 8
assemble/run.sh sim/ont/manifest.tsv out/ont.fa 8
devtools/evalasm -v out/<x>.fa ../dev/mini/refs/*.fna
```

Self-measured (own k-mer-anchor evaluator `devtools/evalasm`, not MetaQUAST;
8 threads; simulated reads come from the dev references):

| set | genome fraction | misassemblies | dup ratio | mm+indel /100 kb | NGA50 | wall | peak RSS |
|---|---|---|---|---|---|---|---|
| sim Illumina 1.8 Gbp (20-150x) | 96.9 % | 3 | 1.000 | 0.1 | 39 kb | 1.7 min | 2.3 GB |
| dev mini (real MiSeq, ~6x; coverage-limited) | 30.2 % | 4 | 1.003 | 0.1 | - | 1.0 min | 1.3 GB |
| sim ONT 2.8 Gbp (10-300x, ~1 % error) | 98.8 % | 0 | 1.000 | 3.8 | 0.8 Mb | ~4 min | 3.5 GB |
| sim ONT 15.4 Gbp (280-1000x, ~1 % error) | 99.1 % | 0 | 1.000 | 1.3 | 0.86 Mb | 9.9 min | 9.6 GB |
| sim ONT 4.4 Gbp, noisy (3.5 % error, 3 % chimeras) | 98.2 % | 2 | 1.000 | 30 | 0.27 Mb | 3-5 min | 6 GB |

(All rows are from the final defaults. The per-read threshold ratio for long
reads, 0.2 instead of 0.1, costs about 0.2 % genome fraction on clean reads
but recovers ~5 % on the noisy set. Without bridging the same long-read sets
give ~96-97 % genome fraction and NGA50 of 25-40 kb.)

Known limits: no real nanopore data was available for development (long-read
behaviour was only checked on simulated reads); very low coverage (< ~10x)
short-read genomes stay fragmented (solid k-mers need two observations);
repeats longer than the reads / inserts remain collapsed or unresolved.

The dev references were only used to evaluate outputs; nothing derived from
them is embedded in the tool.

## References consulted (ideas only, no code copied)

- Li et al. 2015, MEGAHIT (iterative multi-k succinct DBG, carry-over of contigs, tip/bubble/low-local-coverage removal).
- Peng et al. 2012, IDBA-UD (iterating k with uneven depth, relative-depth thresholds).
- Nurk et al. 2017, metaSPAdes (coverage-ratio based graph simplification, conservative strain handling).
- Deorowicz et al. 2015, KMC 2 (minimizer super-k-mer partitioning, sort-based counting).
- Chikhi et al. 2016, BCALM 2 (node-centric compacted DBG / unitig definition).
- Brown et al. 2012, digital normalization (median k-mer abundance of a read for depth-capped subsampling).
- Benoit et al. 2024, metaMDBG; Kolmogorov et al. 2020, metaFlye (background on long-read metagenome assembly; not reimplemented).
