# MATAM modernisation plan
# Repo: xvazquezc/matam  Branch: master

---

## Current repository state

- Upstream base: `v1.6.2` (`e7cd9b2`)
- Fork remote: `git@github.com:xvazquezc/matam.git`
- All the work below is on `origin/master` (last checked 2026-11-24,
  `9fc3aa4`). Changes not listed here (paired-end rework, index records,
  `--stop_after`, `--version`, input validation) are tracked in
  `TESTING_PLAN.md`.

## Completed work (8 commits on top of v1.6.2)

| Commit | Message |
|--------|---------|
| e7b1799 | fix(#124): move module-level binary assertions to point of use |
| 821999e | feat: add gzip support for fastq input files |
| 9f5732f | feat: add paired-end reads support via --forward/--reverse |
| d5c230f | feat: migrate to SortMeRNA v4+ API |
| d24feae | perf: replace custom Python fastx utilities with seqkit and cd-hit-est |
| f619e65 | feat: migrate to SortMeRNA v5+ API and Python >=3.14 (environment.yml only) |
| c5f5a06 | improve db prep |
| d371b1d | perf(ovgraphbuild): dynamically schedule pair-processing chunks |

All of these commits are on the fork.

---

## SortMeRNA v5+ migration — completed

### Phase A — environment update (`f619e65`)

| Was | Now |
|-----|-----|
| `python >=3` | `python >=3.14` |
| `sortmerna>=4.0` | `sortmerna>=5.0` |
| `quast==5.0.2` | *(removed — no Python 3.14 build; optional test dep only)* |

### Phases B and C — CLI and work-directory update (`c5f5a06`)

- Replaced deprecated `-a` with `--threads` in both assembly mappings and
  abundance mapping.
- Replaced `--index 1` with explicit index-only `--task 5` in
  `index_ref_db.py`, `matam_db_preprocessing.py`, and `compute_abundance.py`.
- Added `matam_assembly.py --workdir`; it defaults to the output directory.
- Kept immutable reference indexes under `<database-prefix>.smr/idx` while
  putting SortMeRNA run state under the selected working directory.
- Confirmed both complete and clustered FASTA references are indexed during
  database preparation.

### Phase D — index compatibility documentation

The README warns about the SortMeRNA 6 BBHash index-format break. Users upgrading from SortMeRNA 4/5
must rebuild both `.smr` indexes.

---

## `ovgraphbuild` parallelisation and sharding — completed (`d371b1d`)

- Added `--threads`, `--pair-shard-index`, and `--pair-shard-count`.
- MATAM passes `--cpu` to `ovgraphbuild --threads`.
- Split the triangular read-pair space into pair-count-balanced contiguous
  ranges.
- Dynamically schedules eight deterministic microchunks per worker to reduce
  imbalance caused by concentrated shared-reference comparisons.
- Caps graph workers at 24 while accepting and reporting larger requested CPU
  counts.
- Uses thread-local statistics and output fragments, then merges fragments in
  range order to preserve byte-identical node and edge output.
- Emits shard range, pair-count, requested/effective thread, thread-limit, and
  chunk-count metadata.
- Cleans temporary fragments and reports output/worker failures as normal
  non-zero exits.

### Validation

- Test suite: `25 passed, 6 skipped`.
- CSV output is byte-identical to the previous serial implementation for every
  tested thread count.
- ASQG output is byte-identical at 1 and 24 threads.
- Eight external shards cover all pairs once and reconstruct the serial edge
  order exactly.
- Larger test: 11,650 reads, 88,105 SAM records, and 67,855,425 candidate
  read pairs.

| Threads | Wall time | Speedup |
|--------:|----------:|--------:|
| 1 | 15.00 s | 1.00x |
| 2 | 7.89 s | 1.90x |
| 4 | 4.53 s | 3.31x |
| 8 | 2.95 s | 5.08x |
| 16 | 1.80 s | 8.33x |
| 24 | 1.65 s | 9.09x |

Peak memory remained approximately 130 MB. Scaling flattens between 16 and 24
workers, so the 24-worker cap is retained.

---

## Production-size benchmark (synthetic, 2026-11-11)

The slow production SAM wasn't available, so two production-size filtered SAMs
were made with real MATAM steps (`--stop_after alignments_filtering`):
simulated ART 2x150 reads, mapped against a 51,483-reference SILVA 144 subset
(10 families, 95% clustering).

- *mixed*: a 34-taxon community (controls, strain pairs, novel pairs);
- *skewed*: the same plus 5 Enterobacteriaceae (E. coli/Shigella,
  Salmonella, Klebsiella, Enterobacter, Citrobacter) at 2500x. That is a
  dense, conserved part of SILVA, so most of those reads share references.

AMD Ryzen AI 9 HX 370 (12 cores, 24 threads). Serial = 1 thread on shards
0 and 40 of 64, averaged and scaled by 64.

| | mixed | skewed |
|---|---:|---:|
| Mapped reads (mates) | 169,624 | 180,320 |
| SAM records | 929,301 | 1,014,978 |
| Candidate read pairs | 14.39 G | 16.26 G |
| Compatible (edges) | 77.6 M (0.54%) | 149.1 M (0.92%) |
| Neither compatible nor incompatible | 13.61 G (94.6%) | 14.72 G (90.5%) |
| Wall, 24 threads, all pairs | 613 s | 1,034 s |
| Serial estimate | ~5,450 s (1.5 h) | ~9,700 s (2.7 h) |
| Speedup at 24 threads | ~8.9x | ~9.4x |
| Serial throughput | ~2.6 M pairs/s | ~1.7 M pairs/s |
| Peak memory | 0.99 GB | 1.08 GB |

Shard costs vary with the taxa they hold, because ART read names are grouped
by taxon after the QNAME sort: shards 0 and 40 of *mixed* took 118 s and 53 s.

**What this settles, and what it doesn't**

- At the production read count (170k), a 24-thread job builds the graph in
  10-17 min on these data. Time grows with the square of the read count.
- The production run (~100 h serial for 170k reads, i.e. ~40 k pairs/s) is
  40-65x slower per pair. These data don't reproduce that. Likely causes, not
  verified: up to 10 alignments per read against full SILVA (5.5 here), and
  far more pairs sharing references and overlapping. Only the production SAM
  can confirm.
- With the ~9x thread speed-up, a 100 h serial graph is ~11 h in one 24-thread
  job, within a 48 h walltime. Splitting the graph into separate jobs is
  therefore not needed for that case. It would be needed only for graphs that
  stay above the walltime at 24 threads (e.g. 2x the reads: ~44 h).
- 90-95% of the candidate pairs end as "neither compatible nor incompatible":
  the two reads have no reference in common (pairs that share a reference
  but don't overlap on it are counted as incompatible). They never give an
  edge. The all-pairs loop still tests every pair (up to
  10x10 alignment comparisons each).

## Remaining work

1. **Done (2026-11-12, `02c8310`): candidate-pair pruning in
   `ovgraphbuild`.**
   - **What it does:** by default each read is compared only with later reads
     that share a reference, found through a reference → reads index built
     once. They are compared in ascending order.
   - **Statistics:** the skipped pairs are added in bulk to the "neither" and
     "incompatible" counts. Edges, nodes and statistics are byte-identical to
     the all-pairs loop, which `--all-pairs` keeps.
   - **Threads and shards:** both work as before. The new
     `compared_pair_count` is written to stdout and to the shard metadata.
   - **Tests:** `tests/test_ovgraphbuild_pair_pruning.py` (12). The ASan and
     UBSan build is clean.
   - **Benchmark** (SILVA 144 subset sets above; 24 threads, plus 1 thread on
     shards 0 and 40 of 64; outputs identical to the baseline):

     | Set | Pairs compared | 24 threads, wall | CPU | 1 thread, shards 0 / 40 |
     |---|---:|---:|---:|---:|
     | mixed, 161,680 mates | 455 M of 13.07 G (3.5%) | 544 → 388 s (1.40×) | 9,811 → 6,188 s (1.59×) | 46.6 → 26.3 s / 47.5 → 22.6 s |
     | skewed, 161,846 mates | 729 M of 13.10 G (5.6%) | 697 → 543 s (1.28×) | 14,273 → 10,590 s (1.35×) | 40.4 → 18.8 s / 85.7 → 61.6 s |

     The index adds about 35 MB to peak memory.
   - **Why the gain is modest:** about 95% of the pairs are skipped, but they
     were only 25-40% of the CPU time. The rest is spent on the pairs that
     share a reference:
     - the 52 M (mixed) or 83 M (skewed) compatible pairs, each re-aligned
       de novo with dynamic programming (`align2ReadSequences`);
     - the overlap walk.

     gprof (`-O2 -pg -fno-inline`, skewed shard 40) puts about a third of the
     samples in the seqan DP code and about a third in seqan string iterators.
     Its attribution of anonymous-namespace symbols is unreliable, and
     `-fno-inline` inflates the iterator cost.
   - **Done (2026-11-20): shards and thread chunks balanced by expected
     work, not pair count.**
     - Work of read i: 1, plus one per (later read, shared reference),
       computed from the reference index with binary searches.
     - `--all-pairs` still balances by pair count. Shard metadata gains
       `assigned_work` and `total_work`. Outputs are unchanged.
     - Benchmark (same sets; 16 shards run at once at 1 thread each):

       | Set | 24 threads, wall | Busy threads | Slowest shard (CPU) | Shard max/mean |
       |---|---:|---:|---:|---:|
       | mixed | 402 → 304 s (1.32×) | 15.7 → 21.7 | 867 → 457 s | 3.04 → 1.45 |
       | skewed | 531 → 481 s (1.10×) | 19.9 → 22.1 | 996 → 711 s | 2.24 → 1.44 |

       Compared pairs per shard went from 13.6-75.0 M to 20.9-34.0 M
       (mixed) and from 11.9-78.0 M to 42.8-50.7 M (skewed).
     - **What is left of the imbalance:** shard CPU now follows the number
       of compatible pairs (edges), not the comparisons. A least-squares
       fit over the 16 shards (no intercept, R² 0.96-0.97) gives 2.6-2.9 s
       per M comparisons and about 72 s per M compatible pairs (the de novo
       DP): the compatible pairs are 74-76% of the CPU.
     - Tests: `test_ovgraphbuild_pair_pruning.py` (lopsided input: by pair
       count, 4 shards compare `[0, 0, 0, 19900]` pairs; now each about a
       quarter), and `--all-pairs` keeps pair-count shards.
   - **Possible follow-ups:**
     - weight the balancing by an estimate of compatible pairs: count the
       later reads that overlap by >= `minOverlap` on a shared reference
       (interval counting on sorted starts). The same count could prune the
       pairs that share a reference but can't overlap;
     - ~~make the de novo check cheaper~~: done exactly, see below.
   - **Done (2026-11-20, `52ed46c`): perfect overlaps skip the full
     de novo alignment.**
     - **Profile first** (cycle counters on 4 single-thread shards): the
       SeqAn DP of `align2ReadSequences` was 84-88% of the pair-comparison
       time; `computeAlignmentStats` and the output were about 1% each (the
       gprof split above was wrong). 94-97% of re-aligned pairs became edges.
     - **Why it is exact:** the de novo alignment scores +1/-1/-1 with free
       end gaps. Every alignment ending at a last-row/column cell E scores at
       most L, the length of the diagonal from E back to the first
       row/column, and only the ungapped all-match diagonal reaches L. So when
       the best score is reached at one end cell only and equals L there,
       SeqAn has a single optimal alignment to return, with no tie-breaking.
     - **How:** `perfectOverlap.cpp` computes the score only, 16 cells of an
       anti-diagonal at a time (GCC vector extensions; plain SSE2 on the
       conda build). When the condition holds it fills the statistics and
       overlap exactly as `computeAlignmentStats` would; otherwise (ties,
       mismatches, indels) SeqAn runs as before. `--full-realignment` keeps
       SeqAn for every pair; `--check-perfect-overlaps` (testing) runs both
       and stops on a difference. Re-aligned and shortcut counts are in the
       `-v` output and the shard metadata.
     - **Checks:** 2.3 M random pairs (repeats, homopolymers, IUPAC,
       substitutions, indels; 0 differences, also under ASan/UBSan); every
       shortcut pair of both benchmark sets compared with SeqAn (0
       differences); a deliberately broken tie test is caught by the unit
       harness and by `test_tied_overlaps_take_the_seqan_route`.
     - **Benchmark** (same sets; edges, nodes, merged shards and statistics
       identical):

       | Set | Shortcut pairs | 24 threads, wall | CPU | 16 shards, max CPU |
       |---|---:|---:|---:|---:|
       | mixed | 52.20 M of 52.94 M (98.6%) | 304 → 36 s (8.4×) | 6,637 → 744 s (8.9×) | 484 → 57 s |
       | skewed | 82.94 M of 85.41 M (97.1%) | 480 → 69 s (6.9×) | 10,657 → 1,504 s (7.1×) | 736 → 113 s |

       The SeqAn alignments left (0.7 M and 2.5 M pairs) are about 4% and 12%
       of the CPU; the rest is the alignment-pair comparison loop.
     - Tests: `tests/test_ovgraphbuild_perfect_overlap.py` (32).
2. **Done (2026-11-23): production benchmark.**
   - **Data:** the MarkerMAG-nf run on Gadi (`ferrari/dnasip`, MATAM 1.6.0,
     8 CPUs, 24 h walltime) whose 50-100% subsamples timed out. Filtered SAMs
     and the clustered SILVA 138.2 NR99 reference (422,709 sequences) copied
     here. Reads are MarkerMAG's `.1`/`.2`-suffixed reads, so no mates are
     detected (`Mate` column all 0).
   - **The earlier premise was wrong.** The slow graphs were not 170k reads at
     40-65× the synthetic cost per pair. They had 0.68-1.97 M reads, and the
     serial rate was about 2.9 M pairs/s on Gadi, like the synthetic sets.
   - **Results** (this machine, 16 threads, `nice`; Gadi = 1.6.0 serial):

     | Set | Reads (records) | Pairs | Compared (shared ref) | Edges | Gadi 1.6.0 | Here, 16 threads | Peak RSS |
     |---|---:|---:|---:|---:|---:|---:|---:|
     | Heavy 100% | 679,088 (2.88 M) | 230.6 G | 11.1 G (4.8%) | 294.4 M | 79,956 s (22.2 h) | 951 s | 4.1 GB |
     | Bulk 50% | 984,506 (4.88 M) | 484.6 G | 14.0 G (2.9%) | 353.8 M | 134,380 s (37.3 h) | 1,390 s | 6.2 GB |
     | Bulk 100% | 1,969,143 (9.75 M) | 1.94 T | 55.8 G (2.9%) | 1.417 G | timed out | 5,878 s (1 h 38 min) | 11.4 GB |

     Heavy and Bulk 50% edges are byte-identical to the 1.6.0 outputs (md5),
     and so are the nodes once the new `Mate` column is removed.
   - **Serial rate** (Heavy, 1 thread, 4 shards of 64, mean × 64):

     | Mode | Serial (here) |
     |---|---:|
     | `--all-pairs --full-realignment` (≈ 1.6.0) | 47,870 s |
     | `--full-realignment` (pruning only) | 27,800 s |
     | default (pruning + shortcut) | 10,370 s (4.6× less than ≈ 1.6.0) |

     The ≈ 1.6.0 mode against the Gadi time gives Gadi `normalbw` ≈ 1.67×
     slower per core than this machine. The shortcut covers 86.7% of the
     re-aligned pairs (97-99% on the synthetic sets) and gives 2.7× on real
     data. What is left: about 25% SeqAn on the other 13%, 75% the comparison
     loop over the 4.8% of pairs that share a reference.
   - **Gadi estimates for the graph step** (×1.67, from the serial rates):
     Heavy 100% 4.8 h serial, Bulk 50% 7.1 h, Bulk 100% about 30 h; with 8
     CPUs roughly 0.7 h, 1 h and 4-5 h.
   - **New bottlenecks.**
     - `componentsearch` (graph compaction, single-threaded): Heavy 100%
       took 703 s here (20 min on Gadi) and **14.6 GB peak, about 50 bytes
       per edge**. Bulk 100% (1.417 G edges) would need about 70 GB and over
       1 h on Gadi. Fixed by the rewrite in item 5.
     - SortMeRNA mapping: 2.3 h (Heavy) and 7.5 h (Bulk 100%) per subsample
       on Gadi at 8 CPUs. "Map once" (item 4) does this once per sample.
3. ~~Add MarkerMAG-nf scatter/merge orchestration only if a graph is still
   over the walltime at 24 threads after 1 and 2.~~ Not needed: the largest
   production graph (Bulk 100%) is an estimated 4-5 h on 8 Gadi CPUs. The
   limit was `componentsearch` memory (see items 2 and 5).
4. **Done (2026-11-20, `e4260a8`): map once, subsample afterwards.**
   - `--read_alignments SAM` takes the read mapping from SortMeRNA alignments
     made earlier. It writes the same files the mapping would
     (`scripts/read_alignments.py`), plus a completion record so that resuming
     works.
     - The SAM's `@PG` line must show the same database, `--best` and `-e`.
     - The clustered index is not needed.
   - Every run publishes `marker_alignments.sam.gz`.
   - MarkerMAG-nf uses this for all its subsamples (see its
     `docs/matam-performance-plan.md`).
   - **Not exact.** SortMeRNA's minimum score grows with the total read length
     mapped together, and `--num_alignments` keeps the first alignments that
     reach it. Minimum scores were 65, 68 and 72 for 1%, 10% and 100% of the
     mixed set, and 84 at an emulated raw-read size.
     - After filtering, 1–3% of a subsample's reads had different alignments.
     - On the same reads, the filtered SAM and the scaffolds are
       byte-identical.
     - On 1–50% subsamples, the assemblies differed less from the
       per-subsample ones than two MATAM seeds differ from each other.
       Recovery of the true sequences was unchanged within the seed range.
   - Tests: `tests/test_read_alignments.py` (14) and a SortMeRNA contract test
     for the threshold effect. The docstring of the older subsetting test was
     corrected: its property holds only away from the threshold.

---

5. **Done (2026-11-24, `9fc3aa4`; fork `4c782dd`): `componentsearch` rewrite, same
   output.**
   - `componentsearch` is the upstream submodule
     (`bonsai-team/ComponentSearch2`, f705924). It held the read graph as
     `std::map` adjacency sets and copied it into the meta graph, about 50
     bytes per edge.
   - The rewrite keeps the read graph once, as a compressed adjacency array
     (8 bytes per edge, filled in two passes over the edges file). Meta nodes
     hold read indices only, and every step changes the meta graph in place.
     A Fenwick tree picks the k-th remaining read for each BFS start, so the
     `rand()` sequence and every tie are as upstream.
   - **Same output for the same seed, quirks included.** Upstream passes `-N`,
     not `-E`, to the edge filter, and that filter counts links by read index,
     not by meta node. Both were kept in the rewrite and fixed afterwards
     (item 6).
   - One behaviour change: an edge to a read missing from the nodes file is an
     error (exit 1) instead of undefined behaviour.
   - **Validation:**
     - 600 random graphs (sparse, trees, stars, interval, dense, duplicates
       and self-loops; random seeds, `-N`, `-E`, `-o`) against the upstream
       binary: stdout and the three outputs byte-identical, also with
       ASan/UBSan.
     - Production graphs, `-r 42 -N 1 -E 1`: components, meta nodes, meta
       edges, stdout and stderr byte-identical.

       | Graph | Edges | Upstream | Rewrite |
       |---|---:|---:|---:|
       | Heavy 100% | 294.4 M | 9 min 11 s, 14.8 GB | 2 min 4 s, 2.3 GB |
       | Bulk 50% | 353.8 M | 18 min 8 s, 17.8 GB | 3 min 26 s, 2.8 GB |
       | Bulk 100% | 1.417 G | not run (~70 GB) | 5 min 26 s, 11.1 GB |

       Bulk 100% gives 1,969,143 reads, 21,041 meta nodes and 13,041 meta
       edges after filtering.
   - Tests: `tests/test_componentsearch.py` (15; expected outputs from the
     upstream binary). Suite 365 passed.
   - The submodule now points to the fork `xvazquezc/ComponentSearch2`
     (`.gitmodules`), where the rewrite goes on top of upstream f705924 and
     the fork's CI workflow (`make`).

6. **Done (2026-11-24, fork `c0a73f3`): the `componentsearch` edge filter.**
   - **The two bugs.**
     - `-E` is ignored: the edge filter gets `-N`. At MATAM's defaults
       (`-N 1 -E 1`) this changes nothing.
     - The filter counts, for meta node A, how many of A's reads overlap
       each outside *read*, then removes the meta neighbour whose *meta node
       number* equals that read number, on A's side only. Removals happen
       only when the two numberings coincide.
   - **Measured on the production graphs (2026-11-24)**, Heavy 100% and
     Bulk 50%, `-N 1 -E 1`, seeds 42 and 1-4, with a scratch build that
     reports the true weights (read links between two meta nodes) and can
     run a corrected filter (weights per meta node pair, both sides removed,
     weight <= threshold). Checked first on 150 random graphs: weights equal
     to an independent Python count, upstream mode identical to upstream.
     - **The upstream filter does next to nothing.** Of the 218-424 weak
       (weight 1) edges per run it removed none. It cut 0-2 strong edges on
       one side only. At seed 42 the output of both graphs is byte-identical
       to running with no edge filter.
     - Weak edges are 3.2-3.6% of the meta edges (Heavy seed 42: 6,875
       edges; weights 1: 218, 2: 333, 3-5: 723, 6-10: 802, 11-100: 2,429,
       over 100: 2,370).
     - **Corrected filter vs upstream, same seed:** 70-135 more components
       (about +1%). 0.55-0.9% of the reads change component at seed 42
       (3.5% for Bulk 50% at seed 4), mostly pieces split off large
       components. Some components merge instead: fewer edges means fewer
       hubs (about -6%), so splicing cuts less. Adjusted Rand index 0.86-0.999.
       Run time unchanged (1-1.5 min with 4 runs in parallel).
     - **The seed matters far more:** between seeds 42 and 1, 11-20% of the
       reads change component (adjusted Rand index 0.54-0.74 across seeds,
       with either filter).
   - **What this means.** Published MATAM results effectively had no edge
     filter. Fixing the counting is not a return to tested behaviour but a
     new filter, so the assembly comparison has to show it helps, with
     several seeds because the seed effect is larger.
   - **Fix, keeping today's results by default.**
     - `componentsearch`: the weight of a meta edge is the number of read
       links between the two meta nodes; edges of weight <= `-E` are removed
       from both meta nodes (`-E 0`: no edge filter). `-E` is passed to the
       filter, `-N` only filters meta nodes. Fork README now documents the
       options and the differences from upstream.
     - MATAM: `--min_overlap_edge` (`-E`) defaults to 0 instead of 1
       (superseded 2026-11-25: back to 1, see below). Help text of `-N` and
       `-E` corrected: they remove nodes or edges *at or below* the value;
       they are not a "minimum to keep".
     - The componentsearch outputs were named `..._N1_E0` instead of
       `..._N1_E1`. With the default back to 1 they are `..._N1_E1` again,
       the same name as 1.6.x: a run resumed at `contigs_assembly` or later
       in a 1.6.x work directory uses the old components (resuming at
       `graph_compaction` recomputes them).
     - MarkerMAG-nf uses MATAM's defaults, so it got `-E 0` (now `-E 1`).
   - **Validation:**
     - 400 random graphs against the scratch build that was checked against
       upstream and a Python count: `-E 0` equal to upstream with its edge
       filter off, `-E T` (T = 1-3) equal to the corrected filter (also 200
       with ASan/UBSan).
     - Production graphs, seed 42: `-E 0` byte-identical to the original
       upstream run (`-N 1 -E 1`) for Heavy 100% and Bulk 50%, `-E 1`
       byte-identical to the corrected filter measured above.
   - **Tests:** `tests/test_componentsearch.py` now 20:
     - digests per (graph, seed, `-N`, `-E`), with `-N 0 -E 0` from the
       upstream binary;
     - 6 cases checking `-E` against weights counted in the test from the
       read → meta node column: the filtered edge count is the number of
       meta edges of weight > T (a one-sided removal would change it), and
       every output meta edge has weight > T; `-N` alone removes no edge.
       All 6 fail on the previous build.
     - `test_functional_pe.py`: MATAM passes `-N 1 -E 0` by default.
     - Suite 370 passed.
   - **Assemblies, 16sp example (2026-11-24):** all 5,825 pairs, the
     16-reference mini database of the tests, defaults otherwise, `-E` 0, 1
     and 2 × seeds 1-20 (60 runs, 10 s each); scored against the 16 true
     sequences with `evaluate_assembly.py` (final scaffolds and SGA contigs).
     - The final assembly is byte-identical for `-E` 0, 1 and 2 in all 20
       seeds: 16 scaffolds, 98.25% reference coverage, 16/16 references
       >= 95% covered, error rate ~0%.
     - `-E 1` removes under 1 meta edge per run on average (325 meta edges);
       it gives 1.5 fewer components and 2.2 fewer contigs on average (fewer
       hubs, so splicing cuts less); contig coverage and error unchanged.
     - Not informative: 16 well-separated species and their own sequences as
       the database leave almost no weak edges (production graphs: 3-4%) and
       no room to improve.
   - **Assemblies, synthetic community and Heavy reads (2026-11-25):**
     database built from SILVA 144 SSURef NR99 (905,628 sequences) with
     `matam_db_preprocessing.py` (2 h 24 min, 16 GB). Base run once per
     dataset up to the overlap graph, then `-E` 0 and 1 × seeds 1-5 from
     graph compaction. `-E` acts after the BFS, so runs with the same seed
     share their contraction and are compared seed by seed (E1 − E0).
     - Synthetic: 47 SILVA 144 sequences: 5 Enterobacteriaceae at
       1000-3000×, 8 strain pairs at 97-99% identity, 20 others, and 6
       "novel" ones removed from the database. ART HiSeq 2500 2×150,
       73,824 pairs; 147,648 reads mapped, 77 M overlap edges. Scored
       against the 47 true sequences (exonerate via `evaluate_assembly.py`,
       vsearch best hit, `uchime_ref`).
     - Heavy: all 478,809 pairs with a mate in the production Heavy 16S
       reads (extracted on Gadi from the raw Heavy reads); 567,068 reads
       mapped, 155 M edges. No truth: scored against the clustered SILVA 144
       (vsearch best hit, `uchime_ref`).
     - Synthetic, mean of 5 seeds, E0 → E1:
       - chimeras (`uchime_ref` against the truth): 7.2 → 5.4, fewer in 5/5
         seeds. A cross-genus chimera (a "known" sequence joined to
         strain_pair1, ~845 bp) is in every `-E 0` run and in no `-E 1` run,
         and an Enterobacteriaceae chimera in 3/5.
       - Scaffold N50 1,189 → 1,039 (4/5 seeds lower). Scaffolds 101 → 103,
         components 573 → 581.
       - Unchanged: reference coverage 91.5 → 91.6%, true sequences that
         are the best ≥99% hit of a scaffold 43.6 → 43.6, references
         ≥90% covered per group (Enterobacteriaceae 2.4 → 2.6, strain pairs
         12.8 → 12.8, others 18.8 → 18.6, novel 5 → 5 of 6). `-E 1` does not
         separate the strain pairs better.
     - Heavy, mean of 5 seeds, E0 → E1:
       - chimeras 45.6 → 42.6, fewer in 5/5 seeds.
       - scaffolds ≥99% identical to SILVA 94.4 → 90.8 (4/5 seeds lower),
         ≥1,200 bp 74.8 → 72.8.
       - Unchanged: scaffolds 492 → 492, N50 851 → 849, median best-hit
         identity 97.6%, components +44 (~0.5%).
       - For reference, the 1.6.0 production scaffolds: 473, N50 803,
         52 chimeras, median identity 97.9%. Different input reads and
         database, so not a like-for-like comparison.
     - **Conclusion:** `-E 1` removes a few chimeras consistently: 10 of 10
       seed pairs, about 2 per 100 scaffolds on the synthetic set and 3 per
       490 on Heavy. Recovery, coverage and strain separation are unchanged.
       Contiguity drops on the synthetic set, and Heavy has slightly fewer
       ≥99% hits. A small effect, inside the seed-to-seed spread on most
       measures.
   - **Default back to `-E 1` (2026-11-25).** `-E 1` is what the authors
     chose: v0.9.3 (Nov 2016, commit 0953586) lowered the defaults from
     `-N 2 -E 10` to `-N 1 -E 1`, run by the Java ComponentSearch
     (ppericard/ComponentSearch e675ad8), whose `filterEdges` removed meta
     edges of at most `-E` read links from both sides, as the fix does now.
     ComponentSearch2 replaced it in v1.0.0 (Apr 2017) with the bug from its
     first filtering commit (97c054b), so v1.0-1.6 ran without an edge filter.
     With the comparison above favouring `-E 1` slightly, MATAM's default is
     `-E 1` again.
     - Results change from 1.6.x: a few chimeric scaffolds fewer, slightly
       shorter scaffolds on some data. `-E 0` reproduces 1.0-1.6 for the
       same seed; README (3.3) and the `-E` help say so.
     - componentsearch outputs are named `..._N1_E1` again.
     - MarkerMAG-nf passes `-E` from `--matam_min_overlap_edge` (default 1,
       MATAM's default; added 2026-11-27).
     - `test_functional_pe.py` checks the default `-N 1 -E 1`.
     - Side observation: most SGA contigs are single unmerged reads (median
       150 bp; 27-31 k contigs for 47 sequences, ~63 k for Heavy). The
       final assembly keeps only ≥500 bp, so `-E` is not affected.
     - **Checked (2026-11-25), synthetic and Heavy `E0.r1` work directories:**
       not a bug; it is how MATAM's SGA step behaves on 16S.
       - The short contigs come from the large components. Synthetic: one
         component holds 54% of the reads (98,886) and gives 22,595 contigs,
         96% ≤160 bp, longest 369 bp. Its reads are all 5
         Enterobacteriaceae (16S 97-99% identical) plus a few others. Other
         large components mix many phyla through the conserved 16S regions.
         Heavy: the two largest (170 k and 117 k reads) give 24 k contigs,
         longest 846 bp.
       - SGA runs without bubble popping (`assemble -b 0`; presumably to
         keep close sequences apart rather than merge them), so the
         string graph breaks wherever the sequences of a component differ.
         On the giant component, `sga filter` drops 67,488 exact duplicates
         and fm-merge merges 25,308 reads into 23,433 sequences.
       - Read correction is not the fix. `--read_correction auto` corrects a
         component only if reads bp / contigs bp > 20, which a component
         that fails to assemble never reaches: the largest ones estimate
         4-15× at true coverages of hundreds to thousands, so the 88
         corrected synthetic components (285 Heavy) are small ones that
         already assembled. Forcing correction on the 8 largest synthetic
         components: fewer contigs (giant 22,595 → 17,232) but still none
         ≥500 bp and no more truth covered.
       - Coverage is not the fix either: subsampling the giant component to
         1-30% (about 20-600× per organism), with or without correction,
         gives at most a 421 bp contig.
       - The scaffolding step (contigs ordered on their best SILVA hit) is
         what builds the final sequences from these pieces. The cost is the
         contig-mapping time (68 s for 27 k contigs on the synthetic set).
         Bubble popping would give longer contigs but merge close
         organisms; not pursued.
     - Scaffolding maps the contigs against the complete SILVA 144 index
       (9.5 GB) and peaks at 15.5 GB: an `--max_memory` / memory request
       below that fails with `std::bad_alloc` at the last step.
   - Scripts and outputs: scratchpad `efilter/` (`one.sh`, `analyse.py`,
     `moved.py`), `cs/exp/` (the scratch build), `cs/diff_efilter.py`;
     2026-11-25: `scripts/` (`silva_dna.py`, `design.py`, `simulate.py`),
     `synth/`, `db144/`, `heavy_reads/`, `eval/` (`base.sh`, `asm.sh`,
     `scaff.sh`, `queue.sh`, `score.sh`, `summary.py`).
7. **Done (2026-11-26): SortMeRNA read mapping, thread scaling on Gadi.**
   - **Setup:** MATAM c013bf5 and MarkerMAG-nf 176f4fb, installed on Gadi
     as the README describes, in a new `markermag-nf-fork` env (SortMeRNA
     7.1.0, as `testmatam`). The SILVA 138.2 NR99 DB was re-indexed for
     SortMeRNA 7 with `--clustered_ref` set to the production 1.6.0
     clustered set, so only the index format changed
     (`/g/data/u71/xabi/db/markermag_db/SILVA_138.2_SSURef_NR99_fork`).
     The build took 1 h 54 min and peaked at 8.6 GB. It ran on one core
     throughout, so 1-2 CPUs are enough. Both READMEs now say this: MATAM
     §3.2.1, and the MarkerMAG-nf database paragraph with the Gadi figures.
   - **Run:** MATAM_MAP_16S as MarkerMAG-nf runs it
     (`markermag_matam_filter.py --alignments_only`). Input: the Heavy 16S
     pairs, 478,809 pairs (957,618 reads). `normal` queue (Cascade Lake
     8274), 2 runs per thread count on jobfs, plus one each at 8 and 48
     threads with the run directory on /scratch:

     | Threads | Mapping wall | Speedup vs 8 | CPU efficiency |
     |---:|---:|---:|---:|
     | 8 | 365-378 s | 1.0× | 92-94% |
     | 16 | 200-215 s | 1.8× | 83-86% |
     | 24 | 143-146 s | 2.6× | 81-83% |
     | 48 | 83 s | 4.5× | 73% |

     - CPU efficiency = (user + sys) / (wall × threads). CPU time is about
       2,750-2,900 s at every thread count.
     - /scratch and jobfs give the same times.
   - **SortMeRNA 7 makes the mapping time a non-issue.** MATAM 1.6.0
     (SortMeRNA 2.1) took 2.3-3.5 h to map the same reads at 8 CPUs on
     `normalbw`. That is about 20× slower even after allowing for the
     slower Broadwell cores. With map once, each sample is mapped once, in
     about 6 min at 8 CPUs, so more CPUs for MATAM_MAP_16S / MATAM_FILTER
     would save minutes, not hours. The raw-read mapping (MATAM_FILTER of
     whole metagenomes) was not measured.
   - **The thread count does not change the result.** At 8, 48 and 48
     threads again (same node), the SAM body is byte-identical: same
     records in the same order. Only the `@PG` line differs, because it
     records `--threads` and the run paths. The completion record leaves
     `--threads` out, and that is safe.
   - Scripts: scratchpad `bench/` (`install_env.pbs`, `build_db.pbs`,
     `bench_map.pbs`, `compare_threads.pbs`); results in
     `/scratch/u71/$USER/matam_eval/bench/results/`.

8. **Done (2026-11-27): the first shared reference decides a read pair
   (`ovgraphbuild`); evaluated, kept.**
   - `computeReadsPairCompatibility` walks the two reads' alignments
     (I-major, J-minor) and stops at the first alignment pair on a shared
     reference: compatible gives an edge, anything else (no overlap on the
     reference, overlap < `--min_overlap`, identity below the threshold)
     marks the pair incompatible. Later shared references are never looked
     at.
   - Consequences: edges can only be missed, never made wrongly (a
     compatible verdict means the reads agree with each other over the
     overlap). A pair that overlaps well on one reference loses its edge when
     an earlier shared reference is partial, soft-clips one read, or places
     the indels differently. Edges also depend on the alignment order, so
     the database, `--best` or map once can move edges with no real change
     in overlap.
   - Plan: (1) an option to accept a pair when any shared reference is
     compatible (the current rule stays the default), so its edges are a
     superset of today's; (2) count the edges it adds on a production SAM;
     (3) if not negligible, compare assemblies seed by seed as for `-E`
     (chimeras, contiguity, recovery). Changes results relative to 1.6, so
     the default only changes on evidence.
   - **(1) done (2026-11-26):** `ovgraphbuild --any-shared-ref` keeps looking
     through the shared references until one is compatible; MATAM passes it
     with `--any_shared_ref` (off by default) and names the graph `..._any`
     so a resume never mixes the two rules. Every edge still passes the de
     novo read-to-read alignment. The default path is unchanged (the 72
     existing ovgraphbuild tests pass). Shard metadata records
     `any_shared_ref`. Tests: `tests/test_ovgraphbuild_any_shared_ref.py`
     (12: a pair that only overlaps on its second shared reference, the
     order dependence, no compatible reference, random inputs with
     misplaced first alignments where the option only adds edges and keeps
     the shared edges' lines and order, threads and shards), plus a CLI and a
     functional test. Suite 512 passed.
   - **(2) done (2026-11-27):** Gadi, fork 0e97224, Heavy 16S pairs
     (478,809 pairs) mapped against SILVA 144 NR99 clustered at 99%; both
     rules on the same filtered SAM (563,283 reads), 16 CPUs:

     | | Default | `--any_shared_ref` |
     |---|---:|---:|
     | Edges | 148,687,745 | 149,977,670 (+0.87%) |
     | Contracted nodes / edges | 59,901 / 39,249 | 58,665 / 38,505 |
     | After `-N 1 -E 1`, nodes / edges | 10,995 / 6,444 | 10,821 / 6,326 |
     | Components | 8,239 | 8,069 (-2.1%) |
     | Graph building | 571 s | 703 s (+23%) |

     - No default edge lost (sorted edge files compared); 73,522 reads gain
       an edge.
     - 9.57 M pairs rejected at their first shared reference are compatible
       on a later one; 1.29 M of them (13%) pass the de novo read-to-read
       alignment and become edges.
     - About the size of the `-E 1` change: a slightly more connected graph,
       2% fewer components.
   - **(3) done (2026-11-27):** Gadi, fork 3bea8fc, Heavy pairs mapped once
     (`--read_alignments`), both rules x seeds 1-5 to scaffolding; scaffolds
     scored against the complete SILVA 144 set (`vsearch --uchime_ref`,
     `--usearch_global`). Means of the 5 seeds, default -> `--any_shared_ref`
     (any higher in how many seeds):
     - components 8,190 -> 8,094 (0/5);
     - scaffolds 504.6 -> 504.8 (2/5), total bp 414,117 -> 415,618 (2/5),
       N50 857 -> 859 (2/5), >=1,200 bp 79.0 -> 80.4 (4/5);
     - **chimeras 16.2 -> 18.8 (4/5)**; scaffolds with a >=99% hit
       294.8 -> 290.6 (1/5); median best-hit identity 99.2% in both.
     - **Conclusion:** no gain in contiguity, slightly more chimeras and
       fewer near-exact scaffolds. The default stays the first shared
       reference (as in 1.0-1.6): order-dependent, but in practice a little
       extra stringency against chimeric joins, the counterpart of the
       `-E 1` result. `--any_shared_ref` stays as an option, off by default.
     - The first attempt stopped at contig assembly in all 10 runs on the
       Heavy reads' `.1`/`.2` mate names, a bug in the component read split
       (fixed, see TESTING_PLAN.md) that would also have stopped production
       MarkerMAG-nf runs on the fork.
     - Scripts: scratchpad `bench/step3/` (`step3_prep.pbs`, `step3_asm.pbs`,
       `step3_score.pbs`, `step3_summary.py`); results in
       `/scratch/u71/$USER/matam_eval/bench/step3/` (`summary.txt`).
   - Overlap-position pruning (a speedup of the same loop, see item 1's
     follow-ups): evaluated in item 9, not worth doing.

9. **Evaluated (2026-11-27): overlap-position pruning in `ovgraphbuild`,
   not worth doing.**
   - The idea (item 1's follow-ups): skip the read pairs that share a
     reference but cannot overlap on it.
   - Prototype (exact, not kept): per-read alignment spans built once; a
     pair whose first shared reference shows no overlap is counted as
     incompatible without the full comparison, with the same counters.
     Tests: identical graph and statistics (`--debug` counters included)
     with threads, shards and misplaced alignments.
   - Gadi, Heavy filtered SAM (SILVA 144, 99%, 563,283 reads), 16 threads,
     same node: graph and statistics byte-identical; 1.45 G of the 3.46 G
     compared pairs (42%) rejected the cheap way, but the graph took
     9:25 -> 9:20 wall and 8,602 -> 8,506 CPU s (-1%). Those pairs were
     already cheap: the full function stops at the first overlap test.
   - Where the time goes instead (`--debug` counters): 2.01 G pairs overlap
     on the reference and are walked base by base
     (`computeOverlapOnSameRef`); 1.62 G of them overlap by >= 50 bases, but
     only 202 M are identical and get re-aligned (157 M by the perfect-overlap
     shortcut), and 148.7 M become edges. So about 1.4 G overlapping pairs
     differ somewhere, mostly reads of different organisms in a conserved
     region. Position pruning cannot skip them (they do overlap), and
     enumerating the candidates is not the cost either.
   - **The remaining lever, if the graph step ever matters again:** with the
     default `--min_identity 1.0`, the base walk could stop at the first
     mismatch once the overlap length is known (exact; the statistics only
     need the length and whether it is identical). Not measured; the graph
     step is 9.5 min on 16 CPUs for Heavy, so not pursued now.
   - Prototype patch and tests: scratchpad `bench/fast_reject.patch`,
     `bench/test_ovgraphbuild_fast_reject.py`; job `bench/fast_reject.pbs`;
     results in `/scratch/u71/$USER/matam_eval/bench/results/fast_reject/`.

10. **Raw-read 16S filtering (MATAM_FILTER) time on Gadi (2026-11-27).**
   - Raw samples are large: Heavy R1/R2 236 GB each (~752 M pairs, ~1.5 G
     reads), Bulk 213 GB each (~670 M pairs), uncompressed FASTQ.
   - Benchmark: the first 10 M pairs of raw Heavy, MATAM_FILTER as
     MarkerMAG-nf runs it, fork 3570286, SILVA 144 NR99 at 99%, `normal`:

     | | 16 CPUs | 48 CPUs |
     |---|---:|---:|
     | Read mapping | 822.6 s | 335.4 s (2.46x) |
     | CPU per raw read | 0.62 ms | 0.69 ms |
     | CPU efficiency | 92% | 80% |
     | Peak RSS | 15.2 GB | 15.3 GB |
     | 16S reads recruited | 13,176 (0.07%) | 13,176 |

     The input check took 23-24 s for the 20 M reads.
   - Projected per sample (linear; plus ~30 min to read and check 472 GB):
     Heavy ~34 h at 8 CPUs (over the 24 h `process_matam` walltime), ~18 h
     at 16, ~7.5 h at 48; Bulk ~30 / 16 / 6.7 h. One job per sample is
     enough at 16-48 CPUs (no read splitting); 48 CPUs cost ~25% more SU
     than 16 but finish 2.4x sooner.
   - Second run (48 CPUs, after the MarkerMAG-nf naming fixes): mapping
     333 s (335 s before). The work directory peaked at ~20 MB (sampled every
     30 s) and the whole jobfs at 6.0 GB, essentially the copied input:
     SortMeRNA 7 keeps little on disk, so no special scratch space is needed.
   - Recruitment against the 1.6.0 production run (SortMeRNA 2.1, SILVA
     138.2 at 99%, all reads mapped at once), same 10 M pairs: fork 6,588
     pairs, 1.6.0 6,589; 4,752 in both (72%), 1,836 fork only, 1,837 1.6.0
     only.
   - **Recruitment check (2026-11-27):** both mates of every pair aligned to
     the complete SILVA 144 set (`vsearch --usearch_global --id 0.70`), each
     pair scored by its better mate:

     | Set | Pairs | No hit | >=97% id, >=90% cov | Median id | Bacteria hits |
     |---|---:|---:|---:|---:|---:|
     | both | 4,752 | 17.5% | 26.2% | 88.5% | 79.9% |
     | fork only | 1,836 | 69.4% | 0.2% | 77.6% | 26.6% |
     | 1.6.0 only | 1,837 | 92.1% | 0.0% | 77.2% | 7.0% |

     The pairs only one version recruits are mostly borderline reads, not
     clear 16S, and the fork's are more 16S-like than 1.6.0's (31% with a
     hit vs 8%). The absolute numbers are pessimistic (a novel soil
     community, and a fast search with `--maxrejects 64`), but every set
     was scored the same way. Not a concern for switching to the fork.
     Job `bench/recruit_check.pbs` + `bench/recruit_summary.py`; results in
     `/scratch/u71/$USER/matam_raw/recruit_check/`.
   - **MarkerMAG-nf (2026-11-27):** MATAM_FILTER has its own label,
     `process_matam_filter`: `--matam_filter_threads` CPUs (default 16) and a
     48 h walltime (Gadi's normal-queue maximum; ~18 h expected for Heavy,
     with room for the 1.4-1.7x node variation seen in production). Memory
     as the other MATAM jobs. MATAM_MAP_16S and the assemblies keep
     `process_matam`.
   - Found on the way: MarkerMAG-nf's filter wrapper, and MarkerMAG's
     linking and copy-number steps, did not recognise `.1`/`.2` mate names
     (MarkerMAG's own naming): the wrapper stopped, and linking would have
     parsed the two mates of every pair as separate reads, losing the
     paired-read links silently. Fixed in MarkerMAG-nf: each sample's mate
     naming is detected from its reads, read IDs are never changed.
   - Script: scratchpad `bench/raw_filter.pbs`; results in
     `/scratch/u71/$USER/matam_raw/results/`.

11. **Done (2026-11-30): MarkerMAG-nf slice run on Gadi; the pipeline
    completes.**
   - Result: both samples ran end to end (head job 185576592, exit 0).
     LINK_16S Heavy 1 h 20 min, peak 11.7 GB, 4 links; Bulk 1 h 40 min,
     14.6 GB, 16 links (16 CPUs, normalbw). GET_CP_NUM 32 / 37 min, ~17 GB.
     Bulk LINK_16S steps (50 M pairs): FASTQ to FASTA ~8 min, reads to 16S
     2.6 min, read extraction 3.5 min, extracted reads to MAGs 22 min,
     reads to unlinked contig ends 14 min, SPAdes 8 min, copy number
     27 min (16 of it mapping the 25% subsample to the MAGs).
   - Copy number runs twice: inside LINK_16S (as `MarkerMAG link` does)
     and again as GET_CP_NUM, whose results the workflow emits.
     GET_CP_NUM is given the 66/277 polished 16S instead of link's 18/56
     length-filtered ones, and `-aln_len` 50 (its default) instead of 45.
     14 of 20 linked 16S agree within ~5%; Heavy MAG 164 differs 1.96 vs
     9.11 copies, Bulk 626 1.11 vs 1.67, 164 1.24 vs 0.81, 269 2.74 vs
     2.00. Fixed (option A): LINK_16S always runs with `-skip_cn`;
     GET_CP_NUM (unless `--skip_cp_num`) gets link's length-filtered 16S,
     link's reads-to-16S SAM, `--mismatch`, `--aln_len`, `--subsample_pct`
     and new `--ignore_lowest_pct` / `--ignore_highest_pct` (25/25). A
     copy-number failure no longer costs the linking.
   - MarkerMAG's real option defaults are in `bin/MarkerMAG` (link and
     get_cp_num differ only in `-aln_len`, 45 vs 50); the `__main__`
     parsers at the bottom of `link_16s.py`/`get_cp_num.py` are unused and
     show other values (link `-ignore_lowest_pct 45 -ignore_highest_pct
     5`). Checked by running GET_CP_NUM as wired on Heavy's slice: with
     45/5 the 16S coverages came out 10-20% higher than link's own run.
   - get_cp_num gives each read that maps to several 16S to one of them at
     random (unseeded), so copy numbers vary somewhat from run to run.
   - Check of the fixed wiring (GET_CP_NUM exactly as MarkerMAG-nf
     4b30bf7 runs it, on the slice, against link's own copy numbers):
     Heavy 1.87/8.14/52.8/103 vs 1.96/8.30/58.6/100 (16S coverages
     identical but one; the 52.8 vs 58.6 is MAG 273 at 0.5x depth). Bulk:
     15 of 16 within 4%, MAG 270 6.31 vs 5.84. The rest comes from the
     random 16S choice and from mapping the FASTQ (with qualities) instead
     of link's FASTA copies. Old wiring vs link for comparison: Bulk 626
     1.67 vs 1.11, 164 0.81 vs 1.24, 269 2.00 vs 2.74. Jobs: scratchpad
     `prod/cp_check.pbs`, `prod/cp_check_bulk.pbs`.
   - High copy numbers (Heavy 457: 100, 273: 59; Bulk 643: 58) come with
     MAG depths < 3x in the slice and 99%-clustered 16S.
   - Before the full run: get_cp_num subsampled the reads with `seqtk
     sample <reads> <count>`, which keeps every sampled read in memory
     (reservoir): 25% of Heavy is ~190 M reads per mate, two at once, far
     over 64 GB. Now a fraction (`seqtk sample -s100 <reads> 0.25`,
     streaming; same seed for both mates keeps the pairs), and no `wc -l`
     over the 236 GB files. LINK_16S's reads-to-16S SAM (input of
     GET_CP_NUM, ~10 GB per full sample) is not published.
   - Streaming MAG depth tested (2026-12-01, Heavy slice, 4 linked MAGs;
     prototype `stream_filter.py` in the scratchpad `stream/`): `bowtie2 |
     mismatch + pair filter (one pair held) | keep linked-MAG alignments |
     samtools sort -u | samtools depth -a`. Same depths as get_cp_num's file
     path, byte for byte (11.06 M positions, 25% subset). Per step, all 50 M
     pairs (bowtie2 alone 608 s, 1.5 GB; 1.1 Gbp index build ~13 min):

     | Step | File path | Stream |
     |---|---|---|
     | mismatch filter | 142 s, 0.08 GB | 183 s, 0.08 GB (runs while bowtie2 maps) |
     | pair filter | 136 s, 4.65 GB (dict of read names) | in the filter |
     | samtools sort | 21 s, 9.5 GB (all alignments) | 0.34 GB (831 k linked) |
     | samtools depth -a | 126 s, 35 GB file | 0.01 GB, 357 MB file |
     | read the depths | 267 s, 0.9 GB | 12 s, 0.9 GB |
     | disk | SAM 12 GB + filtered 11 + both 9.9 + sorted 9.9 + depth 35 | none |

     All reads streamed straight from bowtie2: 10 min 22 s wall. Mean depth
     25%x4 vs 100%: MAG 164 40.68/40.64, 821 5.42/5.41, 457 0.611/0.621,
     273 0.529/0.499. bowtie2 `--no-unal` writes no unaligned mate (0 pairs
     kept with one), so the "both mapped" filter does what it says.
   - Done (2026-12-01): get_cp_num streams the reads-to-MAG alignments
     (`stream_mag_depth`: bowtie2 | `filter_mag_alignments` | samtools sort
     -u --threads <-t> | samtools depth -a; no thread count or memory
     hard-coded, as the other samtools sorts); the mismatch test is one function
     (`passes_mismatch`) shared with `remove_high_mismatch`. MarkerMAG-nf's
     `--subsample_pct` default is now 100 (all reads for MAG coverage and GC
     bias; MarkerMAG's own default stays 25). Tests: the filter against the
     file path on a SAM with every case, and stream_mag_depth against
     samtools depth of the file path.
   - Seeded 16S assignment (2026-12-01): reads mapping to several 16S
     were given to one of them with `random.sample` over a set: unseeded,
     and a set's order changes between Python processes. MAG 164 (Heavy)
     sits where MarkerMAG's hard-coded 0.85-1.15 rule on the
     variable/conserved coverage ratio picks between its linked-16S (158x)
     and all-16S (~48x) coverage, so its copy number came out 1.96, 1.87,
     2.0 or 8.9 in different runs (MAG depth the same). Now `pick_one_ref`
     chooses from the sorted refs with `random.Random(seed, read ID)`: the
     same choice per read in every run, whatever the order or process.
     `-seed` (link, get_cp_num; default 42), MarkerMAG-nf `--cp_num_seed`
     (42). The read subsampling (`seqtk sample -s100`, hard-coded in the
     original) takes the same `-seed`. No other random call in MarkerMAG.
   - **Full run, first attempt (2026-12-01/02):** MATAM_FILTER Bulk 15 h 40
     min (16 CPUs, 19.9 GB); Bulk assemblies 1-50% 4 min to 1 h 14 min,
     ~15-16 GB. Bulk 75% and 100% failed on u71's scratch inode limit
     (727,650): one full-size assembly writes ~25 files per graph
     component (Bulk 75%: 18,594 components, 447,781 files at the
     failure: SGA's "Disk quota exceeded", then ovgraphbuild's "could not
     open CSV chunk fragment" in the 100% task).
   - Fix (2026-12-02): one folder for large working files, shared by every
     tool, default `tmp` in each tool's working directory: MATAM
     `--tmp_dir` (overlap graph, component assemblies, sort's files),
     MarkerMAG link/get_cp_num `-tmp_dir` (link's FASTA copies of the
     reads, samtools sort's files, read subsets), MarkerMAG-nf `--tmp_dir`
     to MATAM_ASSEMBLE, LINK_16S and GET_CP_NUM. On Gadi, `$PBS_JOBFS`
     with `-l jobfs` per task (200 / 400 / 100 GB). First resume failed
     in seconds (exit 127, 0 SU): a `-l` in `clusterOptions` makes
     Nextflow's PBS Pro executor drop its own `-l ncpus,mem,storage` line,
     so jobs got 1 CPU, 500 MB and no /g/data (conda env not found). The
     config now gives the whole line (`ncpus=${task.cpus},mem=...,jobfs=...,
     storage=...`); resubmitted as head job 185750777. MATAM_FILTER and
     MATAM_MAP_16S left unchanged: no large working files (~20 MB), and a
     changed command would make Nextflow rerun the finished filters.
   - Full run: `submit_full.sh` queues the head job and two follow-ups
     (`afterany`); a follow-up resumes only when the head job before it
     was stopped by the 48 h walltime (expected total ~45-50 h: filter
     ~18 h, assemblies ~5 h, LINK_16S ~14-16 h, GET_CP_NUM ~8 h).
   - **Full run, finished (2026-12-03 08:05):** 24 tasks succeeded, 0
     failed (2 filters cached); the head job finished in 17 h 37 min, the
     follow-ups exited at once.
     - MATAM_ASSEMBLE with tmp on jobfs: Heavy 1-100% 2-34 min, Bulk
       1-100% 2.5 min to 3 h 45 min (75%: 2 h 12 min); peak RSS 15-17 GB
       (PBS showed 24 GiB, the limit, for the large Bulk tasks: page cache
       of the jobfs writes); jobfs 30-43 GB of 200 GB.
     - COMBINE, UCLUST, POLISH: under a minute each. Polished 16S: Heavy
       490, Bulk 1291; >= 1200 bp: Heavy 113, Bulk 262.
     - LINK_16S: Heavy 8 h 37 min (19.5 GB), Bulk 10 h 21 min (31.3 GB);
       read mapping ~1 h 45 min, round 2 (27,862 / 36,950 mini-to-contig
       linkages) most of the rest. Links: Heavy 31 MAGs (26 Rd1, 5 Rd2),
       Bulk 58 (47 Rd1, 11 Rd2), one 16S per MAG.
     - GET_CP_NUM (all reads, streamed): Heavy 2 h 57 min (19.5 GB), Bulk
       3 h 21 min (35.5 GB). Copies: Heavy median ~1.5 (0.41-81.6), Bulk
       median ~5 (0.01-95). Outliers: MAG 457 81.6 / 95 copies (16S at
       748x / 3050x against MAG depth ~9x / ~32x), 236 34 / 51, 1534 13 /
       48, 463 1.4 / 35.5; Bulk 1609 at 0.01 (variable/conserved ratio
       0.2).
     - `<prefix>_unpolished_all.fasta` is written but not published: not
       a declared output of LINK_16S.
     - Scratch after the run: 677,706 inodes of the 693,000 soft limit
       (work dir 398k, slice work dir 256k); slice work dir deleted
       (421,309 after).
   - **Copy-number outliers (2026-12-03),** from link's candidate tables,
     barrnap on the MAGs, and the get_cp_num tables (scripts and tables in
     Gadi `/scratch/u71/xc3587/outliers/`). Four causes, often together:
     - MAGs not dereplicated: 222 of the 289 MAGs fall in 92 groups of 2-3 at
       >= 99% ANI (FracMinHash k=21), consecutive IDs with contigs from the
       S1/S2/S3 assemblies (e.g. 456/457/458, 36/37/38, 462/463). Reads split
       among the copies, so each MAG's depth is 1/2-1/3 of the genome's and
       its copies 2-3 times too high; linking reads split too (36 and 38: 679
       and 677 read pairs to the same 16S).
     - Wrong 16S: 457 (82 / 95 copies) is linked through its own 16S (a
       complete one, 1343-2910 of a 55 kb contig, after a partial 23S): the
       "linking" reads lie inside the 16S's conserved regions (781 / 797 bp
       matched on each side, no read at either end; link accepts >= 750 bp
       matched without the ends, `link_16s.py:3072`). The linked 16S is only
       90.7 / 92.3% identical to the MAG's own, and is the most abundant 16S
       (740x / 2600x against MAG depth 9x / 32x). Likewise Bulk 463
       (35.5 copies): its 16S is 91.4% identical to the MAG's own (another
       contig), linked through a contig end at 3735x. Of 37 MAGs with a 16S
       >= 1000 bp, the ones whose own 16S matches the linked one at >= 99%
       give 1.2-1.4 copies in Heavy (38, 41, 89, 249) and 2.6-3.2 in Bulk
       (36, 40, 89, 244, 249, 428): about twice as many in Bulk for the
       same MAG (89, 249), not explained yet.
     - Ambiguous links: one 16S has similar read counts to several MAGs of
       the same group (236, 422, 455, 462, 463, 1534, GC 67-71%; e.g. Bulk
       16S_6081: 236 and 422 both 19 read pairs; Heavy 16S_2965: 422 36, 236
       20, 1534 18), each through a contig end. The 16S's coverage is that of
       the group: 236 34 / 51, 1534 13 / 48, 455 9 / 25, 422 14 (Bulk).
     - Copy number from the "linked" 16S coverage: when the variable/conserved
       ratios of both coverages are in 0.85-1.15 the larger is used, else the
       one nearer 1 (`get_cp_num.py:1725-1745`). Bulk 643: linked 798x (0.94)
       vs all 68x (0.58): 19 copies, 1.75 with all; Bulk 164: 15.9, 1.3 with
       all (Heavy: 1.4 and 0.41).
     - Copies of the same MAG differ between Heavy and Bulk (often with a
       different linked 16S): 463 1.4 / 35.5, 643 1.4 / 19, 164 0.41 / 15.9,
       422 1.3 / 14.2, 709 4.5 / 0.78; consistent for e.g. 1122 (4.9 / 5.2),
       229, 626, 198.
     - Low end: Bulk 1609 (0.01: variable/conserved 0.02-0.2, the 16S's
       variable regions barely covered, likely a misassembled 16S), 427
       (0.07), 890 (0.19).
   - Outputs published (MarkerMAG-nf, 2026-12-03): MATAM 16S reads and logs,
     each subset's scaffolds, the combined assemblies, barrnap gff, link's
     plots and Tablet profiles, link's candidate tables, get_cp_num's
     tables, GC bias and log; new LINK_CANDIDATES: every candidate linkage
     and what became of it, every 16S's status, linked and near-miss 16S
     FASTA (Heavy: 31 linked, 23 near miss, 30 only failed-QC candidates, 29
     none, 377 under 1200 bp; Bulk: 58, 43, 59, 102, 1029). Adding outputs
     and publishDir keeps the cache (checked): a resume publishes them and
     runs only LINK_CANDIDATES.
   - The MAG collection is known to be unclean (not dereplicated, rogue
     contigs not removed, low-completeness MAGs kept); no rerun for now.
   - Linkage warnings (LINK_CANDIDATES, `<sample>_linkage_warnings.tsv`,
     and per 16S in `<sample>_16S_status.tsv`):
     - `multi_MAG(n)`: any 16S matching >= 2 MAGs (candidates past link's
       read checks, any round). Heavy 18 of 31 linkages, Bulk 36 of 58
       (29 and 54 counting candidates that failed the read checks).
     - `divergent_from_MAG_16S`: the MAG's own 16S (barrnap, >= 500 bp) on a
       contig >= `--own_16s_min_ctg_len` (10 kb: a full rRNA operon is ~5 kb,
       a shorter contig is mostly rRNA and easily misbinned) is < 99%
       (`--max_16s_div`) identical to the linked 16S (blastn -task blastn,
       longest alignment over >= half of the MAG's 16S); shorter contigs: a
       note. Heavy 6 (149, 457, 462, 463, 709, 88), Bulk 9 (adds 177, 427,
       890); notes for 361 and 329 (16S on 9.3 kb contigs). Of the 38 MAG
       16S >= 1000 bp, 27 are on contigs >= 20 kb. megablast missed full
       alignments (890: 99.0% over 1046 bp, 91.9% over the whole 1283 bp).
       2-3 s per sample.
   - GC-bias bug (original MarkerMAG, 9c5cbe3, 2022), fixed 2026-12-03: the
     MAG windows on rRNA genes (barrnap, from 100 bp before each gene to its
     end) were meant to be left out of MAG depth and GC bias, but the window
     loop looked up `str(position)` in a set of int positions, so none was
     (`get_cp_num.py`, now `read_regions_to_ignore` and an int comparison).
     Affects the MAG depth slightly and the normalised copy number more: it
     divides by the depth in the 16S's GC bin over the MAG's, and in a
     high-GC MAG the 16S's bin is sparse (Bulk 149, GC 70%: 3,963 windows at
     56% against 193,448 at 70%). Test: a 2 kb contig at 10x with an rRNA
     gene at 1000x gives MAG depth 10.0 (218.31 with the old comparison).
     GET_CP_NUM's script is unchanged, so Nextflow does not rerun it by
     itself: its two task directories have to be moved away first.
     - Rerun 2026-12-03 (old dirs kept as `*.old`): GET_CP_NUM Heavy 3 h 3 min
       (19 GB peak), Bulk 3 h 22 min (36 GB); LINK_CANDIDATES 2 min each.
       The effect is small: MAG depth within 3% (457: 9.17 to 8.90, Bulk
       31.5 to 30.8), median change in copies 0; normalised copies of
       high-GC MAGs up 3-18% (Bulk 329 8.1 to 9.5, 149 8.9 to 9.9, 463 35.5
       to 37.9, 249 2.6 to 3.0, 462 0.49 to 0.57; Heavy 462 3.35 to 3.45).
       rRNA genes are ~0.1% of a MAG (207 MAGs, 386 genes, 209 kb), so few
       windows are left out. The outliers stay (457 84 / 98, 236 34 / 51,
       1534 13 / 48): they come from linkage and the unclean MAGs, not this.
   - 16S scaffolds and MAGs with their 16S (2026-12-18, LINK_CANDIDATES,
     `bin/markermag_scaffold_16s.py`): each linked 16S (multi-MAG and
     divergent too) is joined to the contig(s) link found it on, at the end
     link's linking reads point to (the `_cbd.fa` headers in link's Tablet
     folders). Joins: an overlap (>= 25 bp, >= 95%), else the reads across
     the join (bowtie2 --local, consensus of the clipped parts, read names
     unchanged), else N sized from the read pairs (insert size from link's
     reads-to-16S SAM; 100 N if none: `join_not_confirmed`). A 16S part
     link removed from a contig end is put back if it overlaps the linked
     16S; ends alike but not overlapping (blastn) give
     `contig_end_16S_differs`. One contig at each 16S end: contig-16S-contig;
     contigs sharing an end each get a copy. Round 2 puts the mini-assembly
     between. Placements: `scaffolded`, `already_in_MAG` (reads inside the
     contig and the MAG's own 16S is the linked one: MAG unchanged),
     `conflict_with_MAG_16S`, `unplaced` (the last two: the 16S added as its
     own record). Trusted: no warning, scaffolded or already in the MAG.
     Outputs: `<sample>_16S_scaffolds.tsv`, `<sample>_MAGs_with_16S/{all,
     trusted}/`, `Placement`/`Trusted` in the status and warnings tables;
     and `16S/` (RECONSTRUCTED_16S: all reconstructed 16S, the >=
     `--min_16s_len` set and a length/barrnap table, also with
     `--reconstruct_only`). Heavy (local, from the Gadi outputs, 5 s):
     scaffolded 22, already_in_MAG 4 (38, 41, 89, 249),
     conflict_with_MAG_16S 5 (88, 149, 457, 462, 463); trusted 10. Most
     joins are exact overlaps of 36-882 bp; 1122 closed by reads; 361 is
     contig-16S-contig; `contig_end_16S_differs` 236, 1534, 165 (the
     contig ends hold another 16S start, 86-88% identical);
     `join_not_confirmed` 1534, 236, 458, 95. MarkerMAG-nf suite 87 passed.
     Gadi rerun on the test set stopped (2026-12-18): the real dataset
     comes next.
   - Real dataset (2026-12-18): `samplesheet_markermag.csv` (QC reads
     `reads/qc/<sample>-R1/R2.trim.fastq.gz`, original Illumina names;
     MAGs `refine1-bins/all_sel`, 309). The runs so far used the test set
     (`markermag/<sample>_R1/R2.fastq`, the same reads renamed
     `<sample>_<n>.1`; `selbins`, 289 MAGs). Run folder
     `/g/data/u71/xabi/ferrari/dnasip/markermag_nf_qc` (work on scratch).
     - Bug fixed first: link chose FASTQ-to-FASTA conversion by extension,
       so `.fastq.gz` reads went unconverted to `bowtie2 -f` and link's
       FASTA parsers. The format now comes from the content and gzipped
       reads get a plain FASTA copy. The copy keeps each read ID and leaves
       out the comment (`1:N:0:<index>`, unused): with the long Illumina
       names the copies would be ~340 GB for Heavy against LINK_16S's
       400 GB jobfs (the test set's took 244 GB); ~300 GB without.
     - First run (head job 187114531, 2026-12-18): both MATAM_FILTER
       tasks were killed at their 24 GB after ~2 h, while SortMeRNA was
       still reading the input (its kvdb still empty). On the test set the
       same step took 15-19 h and peaked at 20-22 GB. Test job 187258337:
       the first 5 M Heavy pairs gzipped vs plain, original vs short names,
       to tell whether gzip or the names cost the memory.
     - MATAM_FILTER memory doubled: 2 x (matam_mem_mb + 4 GB per attempt),
       48 / 56 / 64 GB (within 4 GB per CPU at 16 CPUs); then set to
       96 / 120 / 168 GB after the scaling test (job 187258852, first Heavy
       pairs, 16 threads, peak RSS): plain 5 M 15.2 GB, plain 20 M 15.2 GB,
       gzipped 5 M 15.7 GB, gzipped 20 M 16.3 GB; while aligning, plain 14.5 GB at 5 and 20 M,
       gzipped 14.9 and 15.6 GB. SortMeRNA 7.1.0 holds the SILVA index
       (~14.5 GB) and, for gzipped reads only, ~0.046 GB per million pairs,
       allocated when it loads them (flat while aligning): ~52 GB for Heavy
       (~790 M pairs), ~48 GB for Bulk. gzip costs ~5% in time. Decompressing
       the reads as a step is not an option (user decision): memory instead.
       Gadi's job memory also counts the page cache (test job: 51 GB used,
       SortMeRNA 16 GB). Rerun 2026-12-21: head job 187262143 (the memory
       also set in the run's `gadi_fork.config` until the clone is pulled).
     - With 96 GB, MATAM_FILTER (PBS: Heavy 63.6 GB, Bulk 62.5 GB), the assemblies,
       clustering and polishing finished; LINK_16S (both samples) then
       failed with "Disk quota exceeded": u71's scratch was at its inode
       limit (727,650). link drew a read folder (~6 files: reads, joined
       reference, SAM, Tablet file) for every round-2 candidate (mini-
       assembly to contig end, mini-assembly to 16S) and then copied the
       final linkages' ones to `<p>_linkage_visualization_rd2`; the others
       stayed in `<p>_rd2_wd/vis_folder_mini_to_*` (never published or read).
       At the failure Heavy had >= 64 k files, Bulk >= 82 k, both partway.
       The test-set run did the same (its work folder: 401,500 inodes,
       removed). Fixed in link: round 2 draws only the candidates behind
       the final linkages (link already has them; `-vis_all` draws all),
       and removes the drawing folders at the end (unless `-keep_tmp` or
       `-vis_all`). The published folders are unchanged (test: old and new
       drawing give identical trees). Published link output is small
       (test set: Heavy 330 files), so gdata is not at risk.
     - Completed 2026-12-24 (head job 187476456, exit 0; MATAM_FILTER and
       the assemblies from cache). LINK_16S 11 h 25 min (Heavy) / 11 h 35 min
       (Bulk), GET_CP_NUM ~4 h 25 min each, LINK_CANDIDATES ~3 min. u71
       scratch inodes 24 k -> 33 k (was over 727 k). MATAM_FILTER: Heavy
       19 h 9 min, Bulk 17 h 4 min, peak RSS 30.7 / 28 GiB (Nextflow; PBS
       counted 63.6 / 62.5 GB for the whole job with the page cache; 53 /
       41 GB, noted before, were mid-run readings). The tasks read 527 /
       483 GB (rchar). The 24 GB attempts were killed at 24.0 GB used.
       SU: normal charges max(ncpus, mem / 4 GB), so 96 GB with 16 CPUs
       bills as 24 CPUs (Bulk 816 SU, Heavy 916); 64 GB would bill as the
       16 CPUs (about 1/3 less). Set to 64 / 96 / 172 GB by attempt
       (2026-12-24, user decision; MarkerMAG-nf conf/base.config and the
       all_sel run's `gadi_fork.config`). Not tested yet: if the page cache
       counts towards the 64 GB limit, the first attempt dies partway and
       retries at 96 GB.
       - Heavy: 490 16S (113 >= 1200 bp; as the test set, same reads), 40
         linkages (37 Rd1, 3 Rd2) to 40 MAGs (test set with 289 MAGs: 31);
         16S status: linked 40, near_miss 30, failed_QC_only 28,
         no_candidate 15. Placements: scaffolded 37, already_in_MAG 3;
         trusted 15 (MAGs_with_16S: all 40, trusted 15). Warnings:
         multi_MAG 19, contig_end_16S_differs 7, divergent_from_MAG_16S 3,
         join_not_confirmed 3.
       - Bulk: 1,291 16S (262 >= 1200 bp), 76 linkages (62 Rd1, 14 Rd2) to
         75 MAGs; linked 76, near_miss 51, failed_QC_only 63, no_candidate
         72. Placements: scaffolded 67, already_in_MAG 5, unplaced 4;
         trusted 35 (MAGs_with_16S: all 75, trusted 34). Warnings:
         multi_MAG 33, contig_end_16S_differs 8, divergent_from_MAG_16S 4,
         join_not_confirmed 3.
       - Joins: mostly exact overlaps; closed by reads Bulk 17, Heavy 5;
         10 N joins Heavy 5, Bulk 12: a different 16S copy on the contig end
         (already contig_end_16S_differs: Heavy 2, Bulk 3), an expected
         overlap missing with no other explanation (Heavy bin_179 -789 bp,
         bin_368_1 -114; Bulk bin_1259 -113 and -58, bin_302_1 -122,
         bin_452 -616: the four Bulk ones were trusted), or a small gap the
         read extensions almost close (-27 to +105 bp).
       - New warning expected_overlap_not_found (LINK_CANDIDATES): the pairs
         across a join put the ends overlapping by >= 50 bp (gap estimate
         <= -50) but neither the sequences nor the reads overlap: the
         sequences contradict the pairs. Small negative estimates (pair
         noise) are left alone. Tests: 200 bp of junk at the contig end
         warns, 30 bp does not. MarkerMAG-nf suite 94 passed.
       - Rerun (2026-12-24, a17d9f8, resume; only LINK_CANDIDATES reran,
         ~4 min): expected_overlap_not_found on Heavy 4 linkages (bin_179,
         bin_368_1, bin_398_2, bin_599; all already untrusted, trusted
         linkages stay 15, MAGs trusted 15) and Bulk 6 (bin_1259,
         bin_302_1, bin_452 newly untrusted; bin_398_2, bin_63_1, bin_98
         already were): trusted linkages 35 -> 32, MAGs_with_16S/trusted
         34 -> 31 (all 75).
       - link's 750 bp rule (round 1: each side passes with reads at the
         end OR >= 750 bp matched): 3 Heavy / 5 Bulk final linkages pass
         only through it (bin_32, bin_146, bin_35; Bulk also bin_499_1,
         bin_127). All are reads inside a contig carrying a full barrnap
         16S that is >= 99.3% identical to the linked one (already_in_MAG,
         trusted): correct. The 457 test-run case (own 16S 91% identical)
         is now divergent_from_MAG_16S. Safety net added:
         internal_link_without_16S (round 1, no scaffold, Linked_to_ctg_end
         False in linkages_QC.txt for every contig, and none has a barrnap
         16S >= --own_16s_min_len): 0 linkages in all_sel. Based on the QC
         flag, not on link's Tablet cbd file: Bulk bin_13_1 and bin_25
         reach the contig ends in QC but link drew no joined file (median
         read position > 200 bp from the end), so the scaffolds table says
         "reads in the middle" and they stay unplaced. MarkerMAG-nf suite
         97 passed (now 101 with the barrnap change below).
       - barrnap runs with defaults (--kingdom bac) everywhere: POLISH_16S
         (keeps only its 16S calls, trimmed to them), link on the MAGs,
         get_cp_num. On the 144 archaeal 16S in MarkerMAG's
         SILVA_16S_order.fasta, bac and arc models both call all 144; call
         lengths are close (arc minus bac: median +18 bp) but either model
         cuts a few short by > 100 bp (bac 3, by 650-790 bp; arc 2, by 185
         and 703 bp). Calls covering >= 90% of the sequence: bac 119, arc
         123, longer of the two 124.
       - Changed (MarkerMAG/barrnap_utils.py, so POLISH_16S, link's MAG
         calls, get_cp_num and barrnap_16s all get it): barrnap runs with
         --kingdom bac and arc; of the calls of one rRNA (same Name) on one
         sequence that overlap, directly or through others, the longest is
         kept (tie: bac), so a whole gene wins over the other model's
         pieces. GFF gets kingdom=bac/arc; the -o FASTA is barrnap's own
         record from the kept call's model; the log has both runs. Tests:
         fake barrnap splitting the gene in either model, merge rules
         (pieces, separate genes, other rRNA, tie), and real barrnap on
         SILVA AB364919 (bac 849 bp -> kept arc call > 1500 bp). Suite 101
         passed. Needs the pip reinstall on Gadi; Nextflow does not see
         package changes, so resumed runs keep their cached POLISH_16S.
       - Checked on all_sel (PBS, old bac-only GFFs of the run vs the new
         merge; report in all_sel-markermag-nf/logs/
         barrnap_bac_vs_bac+arc_compare.txt). The first rule (single
         longest call) lost half of genes the bac model split in two
         adjacent pieces when arc covered only one (Heavy_subsample_25_342:
         2-664 + 665-1307 -> 2-666; 7 such). Rule changed: per overlapping
         group, keep all calls of the model covering the most bases (tie:
         fewer calls, then bac); arc's 5_8S_rRNA calls dropped (eukaryotic
         model; hit inside bin_499_1's 23S). With it: archaeal MAGs (user's
         list bin_1316_1, bin_2140_3, bin_499_1, bin_68_1, bin_68_2) unchanged
         but bin_499_1 16S 1463 -> 1467 bp and 23S 2677 -> 2686 (arc); the
         others have only 5S either way. Clustered 16S: Heavy 36 / Bulk 105
         calls change, mostly 1-3 bp at the ends (arc model); 14 new partial
         16S (402-678 bp) and 26 extended by > 20 bp, all < 1200 bp; no
         longest call crosses 1200 bp, so link's 16S set is the same but for
         a few bp at the ends (the archaeal 16S Bulk_subsample_100_8983 and
         _50_6777: 1442 -> 1449). No all_sel rerun.
       - Asgard test (Loki genome, 5.3 Mb, one contig; /g/data/u71/xabi/
         loki-genome.fasta, report loki-genome.barrnap_bac_arc.txt): two
         operons. 16S: bac 1489 bp, arc 1495 bp (both copies); 23S: bac
         2887 bp, arc 3102 bp (bac misses ~210 bp at one end); no 5S by
         either; no split genes. Merge keeps arc for all four.
         Gadi installed at 25c80cb (2026-12-24).
     - The tasks were not retried: Nextflow retries exit 137 (killed), but
       MATAM's `runner.logged_check_call` exited 1 for any failure. It now
       exits with the command's status (137 when killed; Popen's -N becomes
       128 + N); a failed component assembly in the pool raises
       `runner.CommandFailed` with that status, and `matam_assembly.py`
       exits with it. The MarkerMAG-nf MATAM wrappers map a killed MATAM
       (-9) to 137 too (it was `sys.exit(-9)`, status 247). MATAM suite
       537 passed; MarkerMAG-nf 89.
   - Setup: a full run from raw reads would take days, so the first 50 M
     pairs of Bulk and Heavy went through the whole pipeline (fork, SILVA
     144 NR99 at 99%, `/scratch/u71/$USER/markermag_slice/`). The question
     was whether the pipeline finishes at all; MarkerMAG 1.6.0 runs never
     did.
   - Per sample: MATAM_FILTER 1 h 10 min at 16 CPUs (94% CPU
     efficiency); 7 assemblies 1-11 min each, peak ~15 GB; combining,
     clustering and polishing take seconds. Polished 16S: Bulk 277, Heavy 66.
   - Bugs found and fixed:
     - SortMeRNA 7.1.0 (conda-forge) needs AVX-512: MATAM jobs go to
       `normal` (see the AVX-512 note below).
     - barrnap 0.9/nhmmer guessed "protein" from a telomere-repeat first
       contig and failed; MarkerMAG ignored it, so Bulk polishing kept no 16S.
       barrnap failures now stop the run, the alphabet error is worked
       around, and barrnap is pinned to 0.9 (1.x is a different tool).
     - The copy-number step got the original FASTQ reads (link passes them
       in `args`, though its logged command names the FASTA copies) and ran
       bowtie2 with `-f`; bowtie2 aborted, MarkerMAG ignored it, and the run
       ended in `KeyError: 60` (empty GC bias table) after 1 h 12 min of
       linking. Link now passes its FASTA copies, get_cp_num picks `-f`/`-q`
       from the reads' content, and a failed bowtie2 stops the run.
     - With that fixed, the copy-number step was killed at 64 GB (and
       would have been at 128 GB): `samtools depth -a` writes a line per
       base of all 289 MAGs (1.1 Gbp, a 35.6 GB file), and MarkerMAG loaded
       it all into nested dicts, though only the MAGs with a linked 16S are
       used (4 for Heavy). It now keeps only those; each GC-bias pool task
       gets only its MAG's contigs (it was sent all 1.1 GB of them); the
       depth file, the reads-to-MAGs SAM and link's FASTA copies of the
       reads (as large as the reads) are deleted when done, unless `-tmp`.
       They were only in the work directory (on scratch): Nextflow
       publishes only a task's declared outputs (5 files per sample).
   - Short 16S: link keeps 16S of at least `-min_16s_len` (1200) bp, 18 of
     Heavy's 66 polished 16S and 56 of Bulk's 277. Placed on barrnap's 16S
     model, about two thirds of the short ones (Heavy 32/48, Bulk 149/221)
     reach one end of the gene (within 150 bp) and could link from that
     side; none reach both; the rest are middle pieces, which cannot link.
     Every linked 16S is near full length. Link now saves all the 16S
     before the length filter (`<prefix>_polished_all.fasta` or
     `_unpolished_all.fasta`, next to the filtered file) and reports how
     many passed; when none pass it stops with an error (it exited 0).
   - Before the copy-number step failed, Heavy linking (1 h 12 min at 16
     CPUs) linked 4 of its 66 16S to 4 MAGs, all in round 1, with 10-84
     read pairs per link.

## Note on conda-forge vs bioconda AVX-512

Verified with `objdump -d | grep -c "zmm\|evex"` across environments:

| Build | zmm/evex count | Runs? |
|-------|---------------|-------|
| bioconda `4.3.7=hdbdd923_1` | 2771 | **SIGILL crash** |
| conda-forge `7.0.0=py314hd80a2e3_0` | 0 | OK |
| conda-forge `7.0.0=py312h8ced662_0` | 0 | OK |

The conda-forge 7.0.0 builds above contain no AVX-512 instructions.
bioconda `4.3.7=hdbdd923_1` does and crashes on AVX2-only hardware.

**Correction (2026-11-30):** conda-forge `7.1.0=py314hd80a2e3_0`, the build
in `environment.yml` today, does contain AVX-512 (2,195 `zmm` instructions)
and dies with "Illegal instruction" on Gadi's `normalbw` (Broadwell) nodes;
it runs on `normal` (Cascade Lake). No other tool of the MarkerMAG-nf env
(bowtie2, SPAdes, vsearch, samtools, SGA, barrnap, HMMER, BLAST,
ovgraphbuild, componentsearch) contains any. So every MATAM job (they all
run SortMeRNA) needs an AVX-512 node; MarkerMAG-nf's Gadi config sends the
`process_matam*` labels to `normal`. MATAM used to report the crash as
"the index was built with SortMeRNA 7.1.0, this is SortMeRNA None"; it now
says that `sortmerna --version` was killed by SIGILL and why.

---

## Test setup

Conda env `matam_test` uses Python 3.14 + sortmerna 7.0.0 (conda-forge).
MATAM C++ binaries compile with `python build.py`; the current `ovgraphbuild`
validation binary was also rebuilt directly with CMake.

Reference DB prepared end-to-end with the current MATAM code:
```
/db/markermag/SILVA_138.2_SSURef_NR99_tax_silva.10_matam/
```

`-d` prefix to pass to `matam_assembly.py`:
```
/db/markermag/SILVA_138.2_SSURef_NR99_tax_silva.10_matam/SILVA_138.2_SSURef_NR99_tax_silva.10_NR95
```

Both `.complete.smr/idx` and `.clustered.smr/idx` exist and were built
successfully with SortMeRNA 7.0.0. SortMeRNA run state should remain under
`/tmp` because `/home` has limited free space.

Example test command:
```bash
MATAMDIR=/home/xabi/Desktop/github/matam
conda activate matam_test && export PATH="$MATAMDIR/bin:$PATH"
python $MATAMDIR/scripts/matam_assembly.py \
  -d /db/markermag/SILVA_138.2_SSURef_NR99_tax_silva.10_matam/SILVA_138.2_SSURef_NR99_tax_silva.10_NR95 \
  -i $MATAMDIR/examples/16sp_simulated_dataset/16sp.art_HS25_pe_100bp_50x.fq \
  --cpu 24 --max_memory 10000 \
  -o /tmp/matam_test_out/output \
  --workdir /tmp/matam_test_out/run \
  --perform_taxonomic_assignment -v
```
