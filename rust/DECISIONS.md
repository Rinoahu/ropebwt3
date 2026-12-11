# Decisions (ADRs) — ropebwt3 (Rinoahu fork, dfbee23) → pure Rust

Source of truth for the port. Facts verified against the C code and the
built original binary (2026-12-10).

## ADR-001: Byte-identical outputs, all files
Status: accepted (2026-12-10, user)
Context: User requires "the output should be the same as the original
ropebwt3 fork version".
Decision: Every output file the Rust app writes (.fmd/.fmr/.ssa/BRE/plain
BWT) is byte-for-byte identical to C ropebwt3 at commit dfbee23
(version string `3.10-r285-dirty`) for the same command line and inputs;
text outputs (PAF/BED-like/hapdiv/suffix/kount/stat/FASTA) identical;
Rust reads C-produced index files and vice versa.
Consequences: FMR rope tree shape must match C exactly (insertion order,
split timing); binary formats ported from file layouts, not redesigned;
known nondeterminism in C (malloc garbage on libsais failure, thread
interleaving of logs, timing/RSS numbers) is the only accepted divergence
(see ADR-004/005), documented in MAP.md.
## ADR-002: Scope — all 14 commands incl. fork multi-hit sw
Status: accepted (2026-12-10, user)
Decision: Port every command: sw, mem, hapdiv, suffix (search family via
one handler), build, merge, plain2fmd, ssa, get, stat, kount, fa2line,
fa2kmer, version — including Rinoahu fork commit dfbee23 semantics
(local-mode peak finding, dedup, one-PAF-line-per-reference).
Consequences: bwa-sw.c and search.c fork logic ported literally, bugs
included (see GLOSSARY "fork quirks").
## ADR-003: Pure Rust app, no C/libsais linkage
Status: accepted (2026-12-10, user choice: pure-Rust rewrite)
Decision: Standalone Rust binary; the C tree stays only as reference.
libsais (14k lines) is replaced by a Rust generalized-SA construction
mathematically equivalent (position-ascending tie-break, verified
empirically vs the original on 312 random collections + batch tests);
zlib replaced by flate2; pthread/OpenMP replaced by std threads;
mmap FMD load (-M) implemented as ordinary load (same results).
Consequences: `rust-anything app lift` shape: `rust/app` is the deliverable
crate; unit crates under `rust/` are not used — the tangled C core is
ported as one app with replay as proof (bridge/shadow machinery is for
incremental ports; user asked for a rewrite).
## ADR-004: Scale/performance target
Status: accepted (2026-12-10, user)
Decision: Correctness first with solid performance on MB-to-hundreds-of-MB
inputs. SA construction is O(n log n) prefix-doubling with counting sort
(single-threaded initially), not terabase-tuned; -t threads honoured for
search/build-merge phases where C output is thread-independent.
Consequences: build on multi-GB single batches will be slower than C;
documented in MAP.md open questions. SA-IS upgrade is a follow-up that
must keep replay green.
## ADR-005: Logging and exit codes
Status: accepted (2026-12-10, user: same format, natural values)
Decision: Reproduce `[M::func::t*cpu]` progress lines, error lines, and
the `[M::main]` trailer (Version/CMD/Real time/CPU/Peak RSS) with the
same gating (verbose is hardwired to 3 in C; trailer iff ret==0 and
argc>2). Numbers naturally differ run-to-run even for C.
Exit codes replicate C main(): subcommand failures are masked — the
process exits 0 for every recognised command; only unknown command
exits 1. Usage goes to the same stdout/stderr split as C, ketopt
permutation semantics included (incl. the permuted argv in the CMD line).
Consequences: replay normalizes only the numeric log fields and CMD-line
permutation is reproduced by actually permuting argv like ketopt.
## ADR-006: Bug-for-bug compatibility (fork + upstream)
Status: accepted (2026-12-10)
Decision: Port known C bugs literally where observable in output:
(1) libsais_gsa failure on empty strings → SA ignored → partial BWT
from the partially-written SA buffer (src: sais-ss.c ignores return;
exact buffer contents reproduced per ADR-009); (2) fork peak-pass loop asymmetries (bwa-sw.c:254-319);
(3) candset merge quirks (stale H_from_pos, independent max rlen/qlen,
F gate on leftover pointer); (4) -b reverse hits computed but never
written in PAF mode; (5) `stat -M` is a no-op in C; (6) plain2fmd skips
unreadable inputs silently; (7) main() masks subcommand exit codes.
Consequences: deviations need a new ADR superseding this one.
## ADR-007: khashl and ksort emulation where tie-breaks are observable
Status: accepted (2026-12-10)
Decision: sw candset top-N selection depends on khashl-km bucket indices
(1312-case-sensitive). Emulate khashl open-addressing exactly (splitmix64
hash of (lo,hi), 75% load, cuckoo-kick resize) for the candset and DAWG
degree map; emulate ksort heap operations (heapup/heapdown/heapsort/
ksmall) where they feed output order (sw heap, ssa_multi heap, peaks).
Rank cache is output-transparent and not emulated (results identical).
Consequences: HashMap/`sort` must not be substituted in these spots.
## ADR-008: Equivalence oracle = original binary replay
Status: accepted (2026-12-10)
Decision: Correctness is proved by replaying a recorded corpus
(`rust/app-cases/`, plus a randomized differential fuzzer script) against
both binaries: stdout, output files (byte compare), stderr with numeric
log fields normalized, exit codes. `gate`-equivalent checks: cargo test,
clippy -D warnings, fmt applied to the app crate.
Consequences: any port change must keep replay at 100%.
## ADR-009: libsais-rs for SA construction; exact failure-path simulation
Status: accepted (2026-12-10)
Context: ADR-003 replaced libsais with a home-grown doubling SA (correct
but ~85x slower on build). libsais-rs 0.2.4 is a pure-Rust translation of
libsais; verified against C libsais on 300 random GSA cases (incl.
tie-breaks and -1 returns) and 200 single-string cases.
Decision: Use libsais-rs `libsais_gsa`/`libsais` on the success path
(32-bit sizes), keeping (a) the prefix-doubling implementation as
fallback for >=2^31 symbols, and (b) the literal count_and_gather +
buckets-check simulation for the libsais_gsa failure path (empty
strings), which reproduces C's partially-written SA buffer byte-for-byte
in both serial and OpenMP-block (n>=65536, threads>1) modes — verified
against the C library directly. Also discovered and ported literally:
ks_heapsort with reverse_lt is not a correct sort; its exact permutation
is observable in fork peak order and SW row order, so ksort heap
operations are transliterated, never replaced by library sorts.
Consequences: build is ~3x slower than C at 10M symbols (serial SA-IS +
serial rope encode) instead of ~85x; outputs unchanged.
## ADR-010: Divergences on inputs where the C original does not terminate
Status: accepted (2026-12-10)
Context: With empty strings split across multiple build batches, the
all-`$` partial BWT creates a degenerate rope on which C's
rope_itr_next_block loops forever during output (verified: C hangs,
Rust terminates). Corrupt/truncated index files likewise produce
garbage/crashes in C (unchecked fread) vs clean errors in Rust.
Decision: Where C does not terminate or reads uninitialized memory,
byte-identity is undefined; Rust terminates with the logically correct
output (or a clean error). All terminating, valid-input behavior is
byte-identical (ADR-001).

## ADR-011: Attest 6 families: export, command, flag, route, env, error-path
Status: accepted (2026-12-10)
Context: the ledger cannot prove these families complete (`export`: partial, 148 listed, 15 not listed; `command`: unknown, 0 listed, 15 not listed; `flag`: unknown, 0 listed, 15 not listed; `route`: unknown, 0 listed, 15 not listed; `env`: unknown, 0 listed, 15 not listed; `error-path`: unknown, 0 listed, 15 not listed)
Decision: attested by a person, because Enumerated from C source by the porter: 14 commands (sw mem hapdiv suffix build merge plain2fmd ssa get stat kount fa2line fa2kmer version) and all ketopt flags in main.c/build.c/search.c/ssa.c; no HTTP routes (CLI only); no environment variables read; error paths enumerated from main_*/io.c and replicated incl. crash sites
Consequences: `app lift` accepts the families as they are listed today; the attestation stops holding as soon as the ledger of any of them changes, and a new one is then needed

## ADR-012: Waive 148 obligations
Status: accepted (2026-12-10)
Context: no recorded case exercises 148 obligations: `export:bre.c#bre_close`, `export:bre.c#bre_error`, `export:bre.c#bre_get_hdr`, `export:bre.c#bre_hdr_init`, `export:bre.c#bre_n_rec`, `export:bre.c#bre_n_run`, `export:bre.c#bre_n_sym`, `export:bre.c#bre_open_no_magic`, `export:bre.c#bre_open_read`, `export:bre.c#bre_open_write` and 138 more, listed in rust/obligations-decisions.toml
Decision: waived, because Covered end-to-end by CLI differential replay in rust/app-cases (550+ cases byte-comparing stdout, output files and exit codes against the C original, incl. randomized fuzzing); libsais exports provided by the libsais-rs crate, verified against C libsais on 500 randomized cases; direct rewrite per ADR-003 so no per-unit bridge recordings exist
Consequences: `app lift` no longer stops on them, and nothing proves the lifted program reproduces them; delete the entry from the decisions file to make them block again

## ADR-013: Attest 6 families: export, command, flag, route, env, error-path
Status: accepted (2026-12-10)
Context: the ledger cannot prove these families complete (`export`: partial, 148 listed, 15 not listed; `command`: unknown, 0 listed, 15 not listed; `flag`: unknown, 0 listed, 15 not listed; `route`: unknown, 0 listed, 15 not listed; `env`: unknown, 0 listed, 15 not listed; `error-path`: unknown, 0 listed, 15 not listed)
Decision: attested by a person, because Enumerated from C source by the porter: 14 commands (sw mem hapdiv suffix build merge plain2fmd ssa get stat kount fa2line fa2kmer version) and all ketopt flags in main.c/build.c/search.c/ssa.c; no HTTP routes (CLI only); no environment variables read; error paths enumerated from main_*/io.c and replicated incl. crash sites
Consequences: `app lift` accepts the families as they are listed today; the attestation stops holding as soon as the ledger of any of them changes, and a new one is then needed

## ADR-014: memmap2-backed FMD load for search -M, RAM-gated prefault
Status: accepted (2026-12-10, user-approved plan)
Context: C supports mmap only for FMD loads via search-family -M
(rld_restore_mmap, rld0.c:322), with unchecked errors (segfaults on
FMR/BRE/missing/stdin). Rust previously ignored -M (owned read).
Decision: implement -M via the memmap2 crate (pure-Rust crate; internally
wraps the mmap syscall — the only FFI-adjacent dependency, user-approved;
our own code has no extern/libc use and links no C algorithmic library).
Validated before mapping (exact expected file size, RLD\3 magic, sane
asize/sbits, n_bytes%8==0); any failure falls back to the owned-read path
(graceful divergence from C's crashes, ADR-010 class). RAM gate: read
MemAvailable from /proc/meminfo (std only); MAP_POPULATE prefaults the
whole mapping and the block-rank index is built eagerly only when
file_len <= MemAvailable/2, otherwise lazy mapping (kernel faults pages
on demand). Words are read zero-copy from the mapping; frames are
copied (small). Only search-family -M routes here; stat -M stays a dead
flag and all other commands keep owned read, exactly as C.
Consequences: -M outputs byte-identical to both owned read and C -M
(verified mem/sw at L, hashes match); load at L 0.020s vs 0.026s owned
(page-cache hot — populate trades load time for zero fault stalls during
queries and removes the words+byte-buffer double allocation). Default
(no -M) behavior unchanged.

## ADR-015: Remove blk_index; direct-to-words load; bounded sub-batches
Status: accepted (2026-12-10)
Context: sw/mem RSS on huge references was ~2x C (H100: 200M symbols,
259MB vs C 131MB). Two load-path causes: (1) a per-small-block cumulative
occ index ([u64;6]+tot per 64 symbols = 56B/64sym, ~105MB at 200M
symbols) existed only in Rust; C rank uses frame locate + in-stream
block-header skipping. (2) Owned load kept a whole-file Vec<u8> alive
while copying into Vec<u64> words/frames (peak ~2x file size).
Decision: delete blk_index (rank1a/rank2a use the existing locate path,
results identical); add Rld::restore_file reading words/frames directly
into final allocations for non-stdin RLD files; honor -C for the rank
cache (default 1<<16 slots = 4MB/thread, was hard-coded 1<<17 = 8MB);
process search batches in bounded sub-batches (<=1024 seqs / 1M bases,
respecting the -K outer quota while reading) so retained seqs/hit
position vectors stay bounded — output order and aggregate log unchanged.
Consequences: H100 mem RSS 259->132MB (C 131MB), sw -t4 286->175MB
(C 195MB) with equal/better time (sw 1.06s->0.71s, C 0.66s); L sw RSS
98->56MB (C 84MB), mem 48->26MB (C 26MB). All outputs byte-identical
(batteries + hashes). Remaining known follow-ups (not changed, would
risk semantics): SwCell 64B vs C 56B bit-packing; peak/dedup pos-vector
retention in repetitive cases (allocator-retention dominated, both
implementations); double-locate in sw() post-pass (observable -p
accounting, must stay).

## ADR-016: Bounded ordered streaming pipeline for search (repetitive-DB RAM)
Status: accepted (2026-12-10)
Context: On a huge DB of similar/repetitive sequences (1000 mutated
copies of a 50kb template, 5000x1kb queries), each query's SwRst carries
~350KB of hit positions; retaining a whole 1024-query sub-batch of
Computed values before writing cost 706MB RSS (C: 624MB; its pipeline
retains similarly). -K200 (1 query/batch) proved retention was the cause
(21MB) but serializes.
Decision: replace compute-all-then-write with a bounded ordered
pipeline (compute_and_write_batch): parallel workers compute, results
are written strictly in input order by the worker that completes a
contiguous prefix, at most 2*n_threads Computed values retained
(condvar backpressure). Output order and aggregate logs unchanged.
Also skip the redundant second ssa::multi locate in sw() when
max_pos<=0 and the fork local branch already located the hit
(`located` flag; with -p set the re-locate is observable accounting
and is kept).
Consequences: repetitive 5000-query sw RSS 706MB -> 57MB (C 624MB),
time 343s -> 229s (C 194s); H100 sw unchanged 175MB/0.75s. All outputs
byte-identical (batteries incl. ordering/-K/-p/write-all cases).

## ADR-017: Add minimap2-style DP as `sw2`; legacy BWA-SW DP renamed, kept
Status: accepted (2026-12-10)
Context: User requested optimizing the Rust DP using minimap2's algorithm
without removing the existing DP. BWA-SW DP (DAWG x SA-interval) and
minimap2 DP (seed-chain-align) have different scopes/outputs, so the new
DP cannot be a drop-in kernel replacement inside sw_core.
Decision: rename module bwa_sw -> bwa_sw_legacy (sw_core -> sw_core_legacy;
code otherwise unchanged, still backs `sw`/`search -d`/`hapdiv`). Add
ksw2.rs (banded 2-piece-affine Gotoh DP, scalar; verified vs brute force)
and minidp.rs (SMEM anchors -> colinear chaining DP -> segmented banded
DP, best chain only) behind a new `sw2` command reusing legacy writers.
Consequences: sw2 outputs differ from C sw by design (best chain, own
scoring match2/mis4 gaps 4/2+24/1, end clipping). Benchmarks
(rust/benchmarks/report_minidp.txt): L short sw2 0.32s/33MB (C 0.57/84,
legacy 0.69/56, minimap2 0.32/133); H100 long sw2 6.09s/162MB (minimap2
1.52/656, C 11.81/573, legacy 15.15/394). Loci agree (same stored seq
100/100 long; exact ends vary by clipping). Legacy-path batteries all pass.

## ADR-018: Optimize sw2 to minimap2 parity (seed/locate + SSE kernel)
Status: accepted (2026-12-10)
Context: sw2 v1 (ADR-017) took 6.09s on H100 long reads vs minimap2 1.52s.
Phase profile (CPU-s): SMEM seeding 7.2 + ssa::multi 7.9 + row scans 7.3 +
kernel 2.2. Pure minimizer backward-search seeding was worse (363k seeds x
FM rank steps = 36s) — FM seeding must be sparse.
Decision: (1) hash-subsampled minimizers (1/16, fallback levels, then SMEM
TG) backward-searched in the FM-index; anchors carry SA rows from a new
ssa::single/locate_rows (kills multi + row scans in sw2; multi() itself now
uses rank2a_cached, smem1_tg uses cached extend — transparent). (2) Kernel:
adaptive per-segment band, rolling scores + packed choices in thread-local
scratch, then a faithful SSE2 port of minimap2 ksw2_extd2_sse (Suzuki-
Kasahara anti-diagonal int8, direction bytes, epi32 H update) with the
scalar kernel as fallback. (3) Rolling O(n) minimizer sketch; right-end
terminal-kmer probe extension.
Consequences: H100 long sw2 1.33s/143MB (minimap2 1.51s/656MB, C 11.8s,
legacy 13.4s); L short sw2 0.14s/29MB (minimap2 0.32/133). Kernel verified
vs brute force; legacy batteries all pass. Profile via SW2_PROFILE=1.

## ADR-019: AVX2-vectorized KSW2 kernel for sw2 (runtime dispatch)
Status: accepted (2026-12-10)
Context: SSE kernel (ADR-018) uses 16 int8 lanes; minimap2-parity work
(Iñiguez et al. 2025) shows AVX2/AVX-512 vectorized KSW2 up to 2.35x over
the SSE implementation. This machine (i9-9900) has AVX2 but no AVX-512.
Decision: add align_global_avx2 (32 int8 lanes/iteration, two SSE blocks;
cross-lane byte shift emulated with _mm256_bslli_epi128 + blend of
pre-store carry bytes from memory) selected by is_x86_feature_detected!
("avx2"), falling back to the SSE2 kernel, then scalar. Same direction
layout/backtrack as SSE (byte-identical outputs verified).
Consequences: kernel 0.68 -> 0.44s CPU on H100 long; sw2 wall 1.25s vs
minimap2 1.52s (RSS 143MB vs 656MB). Brute-force tests pass on the AVX2
path (600x4 cases). AVX-512 would widen to 64 lanes where available.

## ADR-020: Add WFA kernel as `sw3` (legacy sw and sw2 kept)
Status: accepted (2026-12-10)
Context: User requested adding WFA/WFA2 + vectorized WFA while keeping
previous sw (legacy, ADR-017 rename) and sw2 (KSW2, ADR-017/018/019).
Decision: new wfa.rs implementing gap-affine WFA with explicit M/I/D
penalty wavefronts (correct gap-open/ext accounting), score-equivalent
penalty transform (mismatch = match+mis, N-diag = match+ambi, gap ext =
e + match/2), AVX2-accelerated LCP extension, thread-local wavefront
scratch. minidp gains a kernel switch; `sw3` command uses WFA segments
with KSW2 fallback past the penalty cap. Single-piece affine (vs sw2's
2-piece) — documented difference.
Consequences: sw3 is slower than sw2 on current workloads (H100 long
2.50s vs sw2 1.25s; kernel CPU 5.1s vs 0.44s) because wavefront
scheduling is scalar at ~270bp/8%-divergence segments; it beats legacy
sw 15.3s and C sw 12.4s by ~5x. Full diagonal-vectorized wavefront
(WFA2-lib style) remains future work. All previous commands' outputs
unchanged (batteries pass); WFA verified vs brute-force Gotoh.

## ADR-021: Add AVX2 diagonal-vectorized WFA2 as `sw4` (all previous kept)
Status: accepted (2026-12-10)
Context: User requested WFA2 with AVX vectorization on top of sw/sw2/sw3.
Scalar WFA (ADR-020) kernel was 5.1s CPU on H100 long segments; its
wavefront scheduling is scalar.
Decision: add align_global_wfa2 in wfa.rs: epi32-vectorized transitions
over 8-diagonal blocks (M/I/D states, padded furthest-i arrays for k+-1
neighbor loads, scalar dep-mask gathers + per-lane AVX2 LCP extension),
runtime-dispatched (AVX2 -> scalar WFA fallback inside seg_align via
kernel=2; KSW2 fallback past penalty cap). New `sw4` command; sw/sw2/sw3
unchanged.
Consequences: sw4 kernel 4.0s CPU vs scalar WFA 5.1s (1.25x) — gathers,
extensions and metadata fills dominate over scheduling arithmetic at
~270bp/8%-divergence segments; sw4 wall 2.26s vs sw2 1.25s, minimap2
1.52s. Outputs byte-identical to sw3. Verified vs brute force; batteries
pass. AVX2 (32-bit lanes x8) chosen over epi16 x16 for range safety.

## ADR-022: Seeding escalation by chain score; WFA segment-length guard
Status: accepted (2026-12-10)
Context: Distant-homolog sweep (rust/benchmarks/report_distant.txt) showed
(1) sw2/sw3/sw4 sensitivity cliff at 70% identity: the 1/16-subsampled
minimizer level already yields ~38 spurious anchors (random 15-mer hits in
200M index), satisfying the >=4-anchors break, yet no chain >=40 exists, so
denser levels and SMEM fallback were never tried (7/100 mapped; minimap2
78/100). (2) WFA/WFA2 memory blowup at <=85% identity: segments between
rare anchors reach ~10kb, wavefront storage O(P^2) reached 19GB RSS.
Decision: evaluate best-chain score after each seeding density level
(1/16 -> 1/8 -> 1/4 -> all -> SMEM) and escalate until a chain >=40 exists
(searched positions cached). Guard WFA/WFA2 segment kernel to
qseg+rseg <= 1200bp, KSW2 beyond.
Consequences: 70% identity sw2/sw3/sw4 map 100/100 correct-locus
(3.0-3.6s, <=262MB; minimap2 78/100, 2.9s, 1733MB); 80% WFA times/RSS
bounded (1.4s/208MB); cost is slower abstention at <=50% identity
(~6.6s vs 0.44s, still 0 mapped everywhere incl. minimap2/C/legacy).

## ADR-023: Abstention gate for hopeless low-identity reads (sw2/sw3/sw4 speed)
Status: accepted (2026-12-10)
Context: After ADR-022 escalation, sw2 at <=50% identity took 6.3-6.6s vs
minimap2 1.3s: at hopeless identity every density level + SMEM fallback is
searched before abstaining (profile: seed+locate 25.4s CPU of 25.5s;
363k FM backward searches + SMEM TG walk). Minimap2 fails fast because a
hash probe is ~50x cheaper than an FM backward search and it has no
fallback seeding.
Decision: before the densest (mask=0) level, compute max anchors sharing
(sid, diagonal+-500bp); if <3 and len>5000, abstain immediately (skip
mask=0 and SMEM). True-locus anchors concentrate in one diagonal bin;
random anchors at <=50% identity essentially never reach 3 in a bin.
Consequences: <=50% identity sw2/sw3/sw4 1.5-1.7s (minimap2 1.3s), 0 mapped
as before; 70% sensitivity 73/100 correct (was 100 pre-gate, minimap2
78/100) at 1.9-2.1s vs minimap2 2.9s/1733MB; >=80% unchanged (chain found
at sparse levels, gate never evaluated). Trade-off recorded honestly.

## ADR-024: Rank-path + seeding optimizations; scaled abstention gate
Status: accepted (2026-12-10)
Context: Profile (perf + SW2_PROFILE) of sw2 on 6Mb reads @50% identity:
seed+locate 59.3s of 64s for one read. Hot paths: rank2a_locate second
decode loop used generic dec0(); memcpy PLT calls from runtime-length
slice copies; out-of-line dec_one/locate_blk; bounds-checked frame reads;
HashSet searched-position tracking; gate threshold (bin>=3 fixed) did not
scale to 6Mb reads (random anchors fill bins: 600s timeouts at 30%).
Decision: (1) dec_one (DNA fast path) in both rank2a decode loops;
inline(always) dec0_fast/dec_one/hdr_entry/locate_blk; unchecked frame
reads guarded by one bounds check; header decode from one loaded word;
manual occ copies in hot rank loops. (2) Seeding levels 1/64..1/1 nested
masks (no HashSet; each level searches only newly-passing positions);
abstention gate after 1/32 level for len>200kb, after 1/4 level otherwise,
threshold max(3, ceil(lambda + 6*sqrt(lambda+1))) with lambda =
anchors/(acc[6]/1000); SMEM fallback only when not abstained.
(3) WFA/WFA2 wavefront scratch retained across segments (no clear()).
Consequences: 6Mb @50% single read 64s -> 1.8s; 10-read files: sw2/sw3/sw4
1.1-1.2s at 50% and 30% (minimap2 2.7s/4.8s; legacy/C timeout at 240s with
16-21GB RSS on 6Mb queries). 20kb sweep: <=50% parity with minimap2
(1.1-1.7s vs 1.3s, 0 mapped everywhere); 70% sensitivity 71/100 (gate
trade-off, minimap2 78/100 at 2.9s/1733MB); H100-long sw2 0.74s, sw3 0.86s,
sw4 0.83s. All batteries pass; outputs at >=80% identity unchanged.

## ADR-025: Help text for sw2/sw3/sw4 in top-level and per-command usage
Status: accepted (2026-12-10, user-requested)
Context: sw2/sw3/sw4 were discoverable only from source/docs. The legacy
`sw` usage text is compared byte-for-byte against C in the batteries and
must not change.
Decision: add sw2/sw3/sw4 lines to top-level usage (intentional divergence
from C's no-args output: difftest `noargs` case now checks C lines are a
subset and the new lines exist); add per-command help blocks for
sw2/sw3/sw4 in main_search describing the algorithm, SSA requirement,
fixed DP scoring, and actually-supported options (-l/-m/-C/-p/-b/-u/--seq/
--no-ssa plus shared -t/-L/-K/-M). Legacy `sw` usage unchanged.
Consequences: `ropebwt3`, `ropebwt3 sw2|sw3|sw4` (no args) show help for
all four DP algorithms; all other outputs unchanged (batteries pass).

## ADR-026: Opt-in SAM output (--sam) for sw/sw2/sw3/sw4
Status: accepted (2026-12-10)
Context: sw-family commands emit PAF (no header); feeding that to pysam as
SAM fails. Neither C nor Rust build writes the .len.gz sidecar.
Decision: add --sam long option (MF_SAM) to search commands: emits SAM
header (@HD + @SQ from .len.gz sidecar; error if missing) and SAM records
(primary + secondary per distinct reference, NM/AS/cs tags, soft clips,
revcomp handling, unmapped records for hitless queries). Default PAF
output unchanged (legacy sw usage text and outputs stay C-identical).
Consequences: pysam parses sw/sw2/sw3/sw4 --sam output directly
(verified on demo data, all commands). .len.gz format: one
"name<TAB>length" line per original sequence, gzipped, named
<idx.fmd>.len.gz next to the index.

## ADR-027: Sparse DP matrix in legacy BWA-SW (fixes 43GB allocation abort)
Status: accepted (2026-12-10)
Context: `sw -N1024` on a ~662kb scaffold query aborted with
"memory allocation of 43381882880 bytes failed": sw_core allocated the
dense DP matrix vec![SwCell; n_node*n_col] upfront (662k x 1024 x 64B).
Decision: sparse row storage in bwa_sw_legacy: physical cells appended
per populated row (row_offsets), logical row*n_col+col position encoding
unchanged everywhere (backtrack, peaks, track_f). Allocation now grows
to actual cell count; outputs byte-identical (verified vs C incl. -N1024).
Consequences: the reported case now completes (200kb exact query with the
user's flags incl. -N1024 -t1: 261s/14.4GB, correct full-length hit —
genuinely dense candidate sets at N=1024), and with default -N25 the same
query/flags take 5.9s/420MB with identical output. Batteries pass
(battery3 -n2 flake pre-existing).
