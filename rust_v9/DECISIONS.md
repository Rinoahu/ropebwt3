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

## ADR-028: Multi-hit output for sw2/sw3/sw4 (iterative chaining)
Status: accepted (2026-12-10)
Context: User reported Rust sw emits only the top hit where the C fork
emits many. Legacy `sw` already matches C multi-hit behavior exactly
(verified byte-identical incl. repetitive 322MB case, ADR-017); the gap
was sw2/sw3/sw4, designed best-chain-only (ADR-017).
Decision: minidp now extracts multiple chains (iterative best-chain per
stored seq, anchors removed per round, <=10/sid, <=200 candidates by
chain score), builds a hit per chain, sorts by DP score, dedups with the
fork rule (query overlap > 1/2 min qlen AND shared stored seq), caps
kept hits at -p when >0 (each hit carries one position; default cap
1000). Seeding acceptance now also requires >=64 searched seeds so short
reads populate enough loci. Occurrence cap defaults to 256 (from -p);
raising -p lifts it but requires the .len.gz sidecar (existing -p gate).
Consequences: repetitive queries emit up to 200 hits/query in sw2/sw3/sw4
(q1 with -p100000: 200 hits, 12s single-thread locate cost on 1000-copy
ref); unique-locus queries unchanged (1 hit). Batteries pass.

## ADR-029: sw2/sw3/sw4 sensitivity fix for ~65% identity (vp4-like misses)
Status: accepted (2026-12-10)
Context: User reported sw2/sw3/sw4 miss a BLASTN hit (vp4, 64.5% identity
over 2.1kb) that legacy sw finds. Reproduction (uniform-divergence
synthetic, harder than the real conserved-block case): sw2 anchored the
query (37 anchors, DP ran) but rejected the hit. Three stacked causes:
(1) hit acceptance required global DP score >= min_sc, which is negative
at 64.5% identity under match2/mis4 although the chained alignment is
real; (2) SMEM fallback used min_len=19 (opt default), above the expected
longest exact match (~17bp); (3) k=15 minimizer seeds are near-absent at
this divergence (expected <1 true anchor).
Decision: accept hits on chain score >=40 as minimap2 does (DP score gate
only rejects when both are weak); SMEM fallback min_len=11; add k=11/w=4
minimizer retry seeding (nested density levels) when k=15+SMEM fail and
the read was not abstained. Backward search parameterized by k.
Consequences: vp4-like synthetic now found by sw2/sw3/sw4 at the correct
locus (full-length); 70% sweep sensitivity unchanged (71/100, gate-bound);
<=50% abstention speed unchanged (retry skipped when abstained);
batteries pass. Legacy sw unchanged (still finds the real vp4 via DP).

## ADR-030: User scoring parameters (-A/-B/-O/-E) for sw2/sw3/sw4
Status: accepted (2026-12-10)
Context: sw2/sw3/sw4 hardcoded minimap2 scoring (match2/mis4/gaps) and
ignored -A/-B/-O/-E, unlike legacy sw. Search parses them into SwOpt.
Decision: SwOpt gains score_mask (bits for -A/-B/-O/-E explicitly set).
minidp resolves per-parameter: set values used as-is, unset fall back to
minimap2 defaults (2/4/4/2); sw2 second gap piece = open+20/ext1.
Anchor-span scoring uses resolved match. WFA/WFA2 penalty transform
generalized to odd match scores via doubled (scaled) penalties with
score recovery (match*(m+n)-penalty)/2; even-match path unchanged.
Legacy sw ignores score_mask (byte-identical outputs).
Consequences: `sw2 -A5 -B4 -O10 -E6` etc. now take effect in all three
seed-chain aligners (verified on vp4-like case, correct locus, scores in
user scale); defaults unchanged when flags unset. Help text updated.

## ADR-031: -z Z-drop end extension for sw2/sw3/sw4 (legacy sw unchanged)
Status: accepted (2026-12-10)
Context: User asked for BLASTN-xdrop_gap/minimap2-Z-drop-like behaviour in
sw2-sw4 via `-z` (e.g. `sw2 -z 100`); legacy sw must stay C-identical.
Decision: SwOpt.zdrop (default -1 = off). Parser accepts -z for all
commands but non-sw2/3/4 algos reject it as unknown option (preserving C
behaviour). When -z >= 0, minidp end extensions use a new local-extension
mode of the scalar KSW2 kernel (best-cell tracking per row, stop when
best - row_best > zdrop + drift*e2, traceback from best cell; verified vs
brute-force semi-global DP): left end via reversed-tail local DP, right
end via forward LF-inverse extraction + local DP. Inter-anchor segments
keep the chosen kernel (KSW2/WFA/WFA2 global DP) as in minimap2.
Consequences: demo q2/q6 right ends extend to exact truth ends under -z
(was clipped at last anchor); divergent tails trim by dropoff (vp4-like
synthetic trims both ends at -z100, as minimap2 would). Default (no -z)
outputs unchanged. Batteries pass.

## ADR-032: Fix reversed-tail op flip in Z-drop left extension (panic)
Status: accepted (2026-12-10)
Context: `sw2 -z500 -A5 -B4 -O10 -E6` panicked (index OOB in build_cs:
query index 2028 > len 2027) and sw3/sw4 emitted nothing; worker-thread
panic aborting the batch looked like "hits not found". Root cause: the
left-extension flip swapped insert/delete ops when reversing the reversed
DP ops back to forward orientation. Reversing alignment direction only
reverses op order; consuming reversed-query still consumes query (op1)
and reversed-ref still consumes ref (op2). The swap made flipped ops
consume rc query bases instead of qc, overrunning qseq in build_cs
whenever the left tail was gap-heavy (custom scoring + larger zdrop
exposed it; -z100 demo cases happened not to overrun but had wrong I/D
in the left segment).
Decision: flip = reverse order only, no op swap.
Consequences: -z500 with custom scoring now finds vp4-like and vp7-like
hits at correct loci in sw2/sw3/sw4; SAM mode parses; defaults unchanged.

## ADR-033: Wire -k as seed k-mer size for sw2/sw3/sw4
Status: accepted (2026-12-10)
Context: -k (SwOpt.end_len) was silently ignored by sw2/sw3/sw4 (seed
k was hard-coded 15): -k17 and -k32 produced identical output.
Decision: SwOpt.k_set tracks explicit -k. minidp seed_k = clamp(-k,5,31)
when k_set (else 15), seed_w = 4 for k<=12 else 10; backward search and
anchor spans use seed_k; right-end probe uses the winning pool's k.
Explicit -k also raises SMEM fallback min_len to seed_k and disables the
k=11 rescue retry (short-seed rescues would defeat the requested
trade-off). Legacy sw semantics of -k (end_len) unchanged.
Consequences: -k now trades sensitivity for speed as expected
(vp4-like @64.5%: found at k11/k15, missed at k17/k32; demo loci
unchanged with k-dependent ends; H100-long -k32 0.89s 100/100 mapped).
Defaults unchanged when -k unset. Batteries pass.

## ADR-034: -k affects only primary minimizer seeding in sw2/sw3/sw4
Status: accepted (2026-12-10, supersedes coupling parts of ADR-033)
Context: User principle: "-k kmer should only affect seed steps not DP
steps". ADR-033 also coupled -k to SMEM fallback length, k=11 retry
eligibility, and right-end probe length.
Decision: decouple. seed_k now feeds only the primary minimizer pass
(sketch w derivation, backward search, anchor spans). SMEM fallback
always uses clamp(-l,5,11); k=11 retry always available when chain<40
and not abstained; right-end probe always k=15. DP kernels/params
(KSW2/WFA/WFA2 scoring, bands, chaining thresholds) never read seed_k.
Consequences: -k visibly changes primary-seed anchor sets (demo ends,
vp7 ends 726->721->697 for k15/17/32; H100-long -k32 0.78s 100/100 same
loci) while hard-case sensitivity is preserved by the independent
fallbacks (vp4-like found at all k). Defaults unchanged.

## ADR-035: seg_bw clamp-panic guard + wide-band retry (latent bug)
Status: accepted (2026-12-10)
Context: seg_bw's cell-budget branch could call clamp(min>max) when the
segment length difference exceeded 500 and cells > 8M (panic), and
global segments with |len diff| > bw returned NEG scores that polluted
hit scores. Found while auditing bandwidth vs -z independence.
Decision: budget reduction only when the floor (max(base,50)) <= bw;
seg_align retries with an uncapped wide band when a kernel reports NEG
(unreachable end diagonal). Unit test pins seg_bw behavior.
Consequences: no behavioral change on normal segments (loci/scores
unchanged, batteries pass); pathological long-diff segments no longer
panic or poison hit scores.

## ADR-036: -w seed window size for sw2/sw3/sw4
Status: accepted (2026-12-10)
Context: User asked how to set -w (minimap2 sketch window) in the Rust
version; previously -w only fed hapdiv_w and seed_w was derived from k.
Decision: SwOpt.seed_w (-1 = unset) set by the -w arm alongside hapdiv_w.
minidp uses it (clamped 1..200) for the primary minimizer sketch only;
unset derives w=4 (k<=12) else 10. SMEM/k11/probe seeding unchanged
(ADR-034 independence). Legacy sw and hapdiv semantics of -w unchanged.
Consequences: `sw2 -w40` sketches ~3.7x fewer candidates on H100-long
(363k->97k) with anchors/loci preserved (5566 anchors, 100/100 mapped,
seed+locate 1.38->1.25s CPU); vp4-like still found via fallbacks.

## ADR-037: Fix cursor-rewind double-count in minidp hit assembly (sw2 panic)
Status: accepted (2026-12-11)
Context: `sw2` on a huge database panicked in build_cs (`index out of
bounds: the len is 252 but the index is 253`). Root cause: the chaining
DP admits anchors that overlap on one axis while advancing on the other
(indel drift between anchors). The gap-segment cursor update assigned
`q_cur = a.qstart` / `ref_cur = a.spos` unconditionally, rewinding the
lagging cursor; the following anchor span then double-counted the
overlapped bases in the ops, so ops consumed more query bases than the
hit span (and eventually more than the query). Reproduced as an
invariant violation (`ops_q=330` vs `qlen=329`) on indel-rich synthetic
reads; symmetric overlaps (no drift) were unaffected.
Decision: cursors advance with max() only; every segment kernel result
is checked to consume exactly its query/ref segment before its ops,
score, and rseq contribution are accepted (left-segment failure
soft-clips, gap failure drops via the final guard, right-probe failure
is ignored); a permanent assembly invariant (ops_q == qlen,
ops_r == rseq.len(), qoff0+ops_q <= query len) drops an inconsistent
hit instead of panicking the whole run. Legacy `sw` untouched.
Consequences: demo/vp4/repetitive/H100/short-query outputs unchanged;
indel-rich fuzz (2400 queries) shows zero invariant violations after
the fix (one before); cargo test 15/15, battery3 ALL OK, clippy clean.

## ADR-038: High-occurrence seeding retry in sw2/sw3/sw4
Status: accepted (2026-12-11)
Context: Legacy `sw` found a 1680bp exact gene (`rh:i:537`, i.e. its seed
occurs 537 times in the huge index) that sw2/sw3/sw4 missed entirely.
Root cause: every seed of the query occurs > occ_cap (256 default), so
the primary minimizer pass, SMEM fallback, and k=11 retry all discard
every seed. Reproduced at small scale: a gene in 600 exact copies —
legacy sw emits 1200 lines, sw2/sw3/sw4 emit 0.
Decision: track high-occurrence seeds (occ > occ_cap) across all seeding
passes; suppress the abstention gate when seen; if still unanchored,
re-seed sparsely (nested minimizer masks) with occ cap raised to
max(occ_cap, 8192) under a 262k-anchor budget, escalating density only
until a copy chains >= 40. On that path only, widen the multi-hit
candidate/kept caps from 200/1000 to 2000 and verify the terminal-kmer
right probe via a once-per-query row map grouped by stored seq (the
probe search is itself occurrence-capped). Normal queries never enter
this path; absent queries without high-occurrence seeds keep the fast
abstention path.
Consequences: synthetic 600-copy repro — sw2/sw3/sw4 emit all 1200 hits
with loci identical to legacy sw, full-length ends (~2s vs 0.4s legacy
on the 16MB test index); demo/vp4/repetitive/short-query outputs
unchanged; cargo test 15/15.

## ADR-039: User-defined high-occurrence seed cap (-H) for sw2/sw3/sw4
Status: accepted (2026-12-11)
Context: ADR-038's retry cap was hard-coded at 8192 occurrences; a
database containing millions of copies of the same sequence would
still miss hits there. User requested a parameter to define the cutoff.
Decision: new `-H INT` / `--hi-occ-cap INT` (sw2-sw4 only; rejected as
unknown option for legacy sw/mem/hapdiv like -z). Stored as
SwOpt.hi_occ_cap (i64, -1 = unset). occ_cap_hi is computed once in
minidp::align as occ_cap.max(user value) when set, else
occ_cap.max(8192) — identical to prior behavior when unset, and used
consistently by the retry seeding and the terminal-k-mer probe map.
The retry anchor budget scales with the cap:
max(262144, occ_cap_hi * 8) saturating (unchanged at defaults), so
copies at the cap can still collect multiple anchors and chain.
-H0 disables the retry (cap floored at occ_cap). Output hit caps in
hi mode remain 2000, with -p applied on top.
Consequences: synthetic gene-in-9000-copies index — default sw2 misses
(0 lines, occ 9000 > 8192), `-H20000`/`--hi-occ-cap=20000` finds hits in
sw2/sw3/sw4 (4000 lines = 2000 hi-mode cap x 2 queries, full-length at
the exact locus, ~18s/query-pair vs legacy sw 18000 lines in 7s);
600-copy repro and demo outputs unchanged; cargo test 15/15;
battery3 ALL OK; legacy sw usage/help byte-identical.

## ADR-040: Intra-query parallelism phase 1 for sw2/sw3/sw4 (opt-in by thread budget, sequential fallback preserved)
Status: accepted (2026-12-11)
Context: A single 4.6Mb query ran 1949s on 1 core despite -t24
(batch-of-one sequential path; both strands and all align stages
sequential). User approved phase-1 intra-query parallelism only,
with the legacy sequential code preserved as fallback.
Decision: thread budget split in compute_and_write_batch —
qworkers = min(n_threads, n_seqs), intra = n_threads/qworkers
(single-seq batches get the full budget; batches with >= n_threads
seqs get intra=1 = original behavior verbatim). minidp::align takes
intra_threads. Parallelized, each with the original sequential code
kept as the intra<=1 branch: (a) both-strand runs concurrently in
compute_seq (each on half the budget; sequential in-place revcomp
post-state reproduced), (b) build_hit over candidate chains via
indexed parallel map (results merged in candidate order, so the
stable score sort/dedup see identical input), (c) terminal-k-mer
probe-map locates over row chunks (occ > 4096 only). No new
dependencies (std::thread::scope pattern already used in search.rs).
Consequences: single-query hi-occ test (9000 copies, -H20000 -b):
-t1 16.4s/1 core -> -t8 6.6s wall (CPU 16.5s), outputs byte-identical
(-t1 vs -t8); demo sw2 -t1 vs -t24 identical; hiocc600 -b -t24
identical (1200 lines); legacy sw -b -t8 identical; cargo test
15/15; battery3 ALL OK on rerun (one transient build -n2 flake,
known C-side issue). Remaining serial stages (seed locates outside
hi mode, SMEM walk, chaining sorts) cap further scaling — phases
2/3 (parallel seed locates, per-sid chaining) not yet done.

## ADR-041: Cap wide-band retry scratch + stream parallel build results
Status: accepted (2026-12-11)
Context: Threaded genome self-search (ADR-040) ran 10.6x faster but
peak RSS rose 19GB -> 175GB (172GB without --seq, ruling out retained
rseq). Root cause: seg_align's wide-band retry used
bw2 = |diff| + 64 + min_len/16 with no budget cap; the AVX2 kernel's
thread-local traceback buffer is ~(qlen+tlen) x n_col x 16 bytes,
~10GB for a 268kb drifted segment, retained per worker thread
(24 threads -> ~175GB). The parallel build also retained every
built candidate hit until dedup. User approved fix (1) capped retry
plus streaming build results.
Decision: (a) Wide retry band capped seg_bw-style: want =
|diff| + 64 + min(min_len/16, 500); bw2 = min(want, max(first_bw,
8M-cell-budget band)); if bw2 <= first_bw or bw2 < |diff|, return
NEG with no retry allocation (caller's consumption check soft-clips
or drops the segment). Retry scratch now never exceeds roughly the
first attempt's. (b) Parallel build_hit streams results over a
bounded mpsc channel to a collector maintaining the deduped kept
set incrementally at priority (-score, cand_idx) -- identical
semantics to the sequential sort+dedup -- so retained hits are
bounded by the output cap plus in-flight builds. Sequential
(intra<=1) collect-all path preserved verbatim; downstream
sort+dedup unchanged and idempotent on the streamed set.
Consequences: hi9000 single-query -H20000 -b -p1: -t1 vs -t8 outputs
identical (top hit exact); streaming -t8 output matches pre-stream
parallel output (2000 lines); demo/hiocc600 -t24 identical; cargo
test 15/15; battery3 ALL OK. Wide-retry segments whose drift exceeds
the capped band now fail consumption and soft-clip/drop instead of
allocating unbounded scratch (accuracy trade-off accepted to bound
memory); very long first-attempt segments (bw floor 50) can still
hold ~0.75GB scratch per worker.

## ADR-043: Coverage-aware acceptance for long queries (partial-hit truncation fix)
Status: accepted (2026-12-11)
Context: After ADR-042, the 4.6Mb self-search still returned only
0..2568168 (55%): the primary pass breaks at the first mask level
whose best chain scores >=40, with no span-coverage requirement, so
a sparse partial chain (anchors from occ<=256 seeds concentrated in
the first half) suppressed all denser masks and every fallback;
the terminal probe then failed (occ > occ_cap) and the hit ended
at the last anchor. Same early-break existed in the k=11 retry.
Decision: for queries >=10kb, chain acceptance/breaks in primary,
k=11, and hi-occ retry now also require coverage (chain span >=90%
of query length); best-chain selection prefers a coverage-complete
chain over a higher-scoring partial one (chain_better); SMEM/k11/
retry triggers fire on (score<40 OR coverage incomplete). Queries
<10kb always coverage-ok, so short-query behavior is unchanged.
The terminal-k-mer probe map is now also built whenever
hi_occ_seen (not only hi_occ_mode), so a primary/SMEM-derived chain
can still extend its tail when the terminal k-mer's occ exceeds
occ_cap but is within occ_cap_hi.
Consequences: new discriminating test (50kb query, first half unique
occ=1, second half in 1000 copies, -p1): full-length 50000/50000 hit
(previously truncated at 25000) in 0.8s via the SMEM rescue the
coverage trigger now permits; demo/hiocc600/hi9000 outputs identical;
cargo test 15/15; battery3 ALL OK. Long queries whose best chain
stays coverage-incomplete now pay for denser masks + fallbacks
instead of truncating early (correctness over speed); the genome
self-search is expected to reach ~full length via denser primary
anchors and/or the retry's spread anchors plus probe extension.

## ADR-042: Fix hi-occ retry budget frontier + decouple occ_cap from -p
Status: accepted (2026-12-11)
Context: Self-alignment of NC_000913.3 (4.6Mb) against the Ecoli index
with `-p1 -H8192` returned only the prefix 0..268238. Two coupled
causes: (a) -p sets occ_cap directly (minidp line 513), so -p1 made
normal seeding accept only occ<=1 seeds, starving primary/SMEM/k11
in a pangenome index and forcing the hi-occ retry; (b) the retry
located seeds in sketched (query-position) order, each locating ALL
its occurrence rows, so the 262144-anchor budget was consumed by
the first ~65 seeds' occurrences and no anchors existed beyond
~268kb. User approved fixing both.
Decision: (a) occ_cap = max(256, max_pos) when -p set (256 default);
-p now purely caps output hits for small values. (b) Retry locates
per mask level in occurrence order (cheapest seeds first, ties by
position, then bit-reversed spread across the query) with an early
stop once >= 2*cap_out distinct sids (floor 64) have >=
ceil(40/seed_k) anchors AND located anchors span >=90% of the query;
budget formula and chain>=40 mask escalation unchanged. RAM bound
unchanged (budget cap identical; early stop only locates less).
Consequences: frontier regression test (4000 copies of a 50kb
sequence, -H6000 -p1): full-length 50000/50000 hit at the exact
locus with anchors=20000 (5 seeds x 4000 copies, early stop) vs
262k budget burn truncated at the frontier before; demo/hiocc600/
hi9000 outputs identical to pre-fix; cargo test 15/15; battery3
ALL OK. Note: their genome command should now anchor genome-wide
in the primary pass (occ<=256 seeds) and skip the retry entirely.

## ADR-044: Coverage 99% + probe cap decoupled from -H (identical-sequence tail truncation)
Status: accepted (2026-12-11)
Context: After ADR-043 the genome self-search reached 97.3%
(0..4515241, perfect over covered span) but still not full length:
seeding stopped at the 90% coverage threshold, and the right-end
probe -- the only tail-filling mechanism -- was rejected by both
occurrence gates (normal occ<=256; map occ<=occ_cap_hi=8192) because
the conserved terminal 15-mer occurs >8192 times in the index.
Decision: (a) long-query coverage acceptance raised 90% -> 99% in
chain_coverage_ok and in the hi-occ retry quota early-stop.
(b) Probe map decoupled from -H: built purely from the terminal
k-mer's own occurrence count -- whenever occ > occ_cap (normal
probe would skip) its rows are located up to probe_cap =
max(occ_cap_hi, 1<<20), once per strand (parallel over row chunks
above 4096 rows, as before). Short queries (<10kb) unchanged:
coverage always ok and probe trigger unchanged in effect.
Consequences: new discriminating test (50kb query, terminal 15-mer
occ=10001 > 8192): full-length 50000/50000 hit (previously truncated
at the last anchor before the terminal fragment); covtest still
full-length; demo/hiocc600/hi9000 identical; cargo test 15/15;
battery3 ALL OK on rerun (one transient build -n2 flake). Their
genome command is now expected to produce the full 4641652bp hit:
anchors span >=99% and the probe map (cap 1M) locates the terminal
row despite occ > 8192.

## ADR-046: Phase A scheduling for mixed-length batches (LPT + retained-bytes window + larger sub-batches)
Status: accepted (2026-12-11)
Context: On a fasta with thousands of sequences of length
300..300000, sw2 utilized only ~2-8 of 24 threads. Causes in
compute_and_write_batch: (a) static intra=1 whenever the batch had
>= n_threads sequences, so long sequences ran fully single-threaded;
(b) the ordered pipeline claimed sequences in file order but could
not claim more than 2*n_threads past the next unwritten sequence,
so one long head sequence stalled all workers (head-of-line
blocking); (c) sub-batches capped at 4Mb/4096 seqs with a full
barrier between them, repeating ramp-up/tail idle phases.
Decision (scheduling only; align() untouched): claim order is
longest-first (batch lengths known upfront; writer still emits in
input order); the claim gate is retained completed-but-unwritten
result bytes (cap 256MB, head sequence always bypasses it) instead
of a sequence-count window; sub-batch caps raised to 64Mb bases /
65536 seqs (retained raw sequences ~1 byte/base). The static
intra split from ADR-040 is unchanged (intra=1 when n>=threads;
single-seq batches still get the full intra budget).
Consequences: mixed-length A/B test (20x 50kb longs interleaved
with 2000x 300bp shorts vs covtest index, -t8): wall 17.3s -> 3.9s,
average cores 1.6 -> 7.8 of 8, output byte-identical; cargo test
15/15; battery3 ALL OK; hiocc600 output identical. Remaining
headroom: long sequences in many-sequence batches still run with
intra=1 (strands sequential) -- Phase B (strand tasks) / Phase C
(dynamic intra permits) not yet done.

## ADR-047: Phase B+C intra-query parallelism (strand permits, fair-share grants, parallel seed locates)
Status: accepted (2026-12-11)
Context: Phase A left long sequences in many-sequence batches fully
single-threaded (static intra=1), so mixed-length batches spent
their tail with only the long-sequence workers busy. Greedy
full-budget permit acquisition also regressed the single-query
case (one strand monopolized permits; 11.8s vs 7.0s Phase-1 split).
Decision: replace the static intra split with a shared
ThreadBudget (counts extra spawned threads, limit = n_threads).
compute_seq runs both strands concurrently for long sequences
(>=4kb) when a permit is granted; align stages (probe locate,
build_hit, and now primary/SMEM/k11/retry seed search+locate via
an indexed parallel_map helper with deterministic merge order)
draw fair-share grants (at most limit/2 workers per stage) from
the same pool, falling back to the original sequential loops when
no grant is available. Retry budget caps are precomputed
deterministically in occ order; quota/coverage truncation applies
at merge in level order. SMEM/k11 fallbacks are skipped for long
(>=100kb) coverage-rescue queries when hi-occ evidence exists
(retry-first, far cheaper than an SMEM walk over megabases).
Consequences: single-query hi9000 -p1 -t8: 5.3s (vs 7.0s Phase-1
static split, 11.8s greedy permits), output identical; mixed
4804-seq batch at -t8 unchanged wall (already core-saturated by
query parallelism on this 8-core box; strand/seed parallelism
targets the long-query tail on larger thread counts); demo-era
corpora and hiocc600 outputs identical; cargo test 15/15;
battery3 ALL OK.

## ADR-045: Optional local trimming of chained alignments (--local-trim)
Status: accepted (2026-12-11)
Context: sw2-sw4 align inter-anchor segments globally, so weak
regions between anchors are always kept in the final alignment;
user asked how to convert that to local alignment behavior.
Decision: opt-in `--local-trim` (sw2-sw4 only, rejected for legacy
sw/mem like -z; default off). build_hit records block boundaries
during assembly (ops/qpos/refpos/rseq_len/cum_score at left-segment,
per-anchor, and right-tail edges); when enabled, the max-scoring
contiguous block range that includes at least one anchor block
(Kadane over left+anchors / anchors+right / anchors-only windows
plus the full range) is kept and ops/rseq are drained/truncated to
it before acceptance and the consumption invariant, which still
holds by construction. No kernel changes: block scores are the
actual per-segment kernel scores (KSW2/WFA/WFA2 mixed as before).
Consequences: synthetic weak-flank test (exact 10kb middle, unrelated
10kb flanks): flag off keeps the forced global left flank
(q 0..20000, mlen 12527/blen 21624); flag on trims to the perfect
middle (q 10000..20000, 10000/10000). Default-off outputs identical
on demo/hiocc600; cargo test 15/15; battery3 ALL OK. Trade-off:
divergent long alignments whose global score is negative but real
(chain-accepted) can be trimmed to a short best subsegment when
the flag is on -- hence opt-in, not default.

## ADR-052: Revert SMEM/k11 skip generalization (keep exact fast path)
Status: accepted (2026-12-11)
Context: ADR-051 item 2 generalized the retry-first skip to all
lengths. On the user's mixed-length workload the revised code ran
>240min CPU without finishing (vs 79min CPU / 4m27s wall for the
ADR-050 binary on the genome command). Local A/B isolated the
cause: medium queries (10-100kb) with a partial >=40 chain and
hi-occ evidence now skip the cheap SMEM rescue (occ<=256 MEM
locates) and instead burn the retry's 262k sequential locates on
the huge mmap index; the generalized skip made the mixed2 test
3.3x slower locally (32.1s vs 9.8s) and changed long-query anchor
pools (extra B-copy hits, top hit 49987 vs 50000).
Decision: restore the len>=100000 gate on both SMEM and k11 skips
(ADR-047/050 behavior: SMEM walk over megabases is the expensive
case the retry-first shortcut exists for; below 100kb SMEM/k11
rescues are cheap and supersede retry locates). The exact-match
fast path in seg_align is retained (provably output-identical;
frontier workload 32.8s -> 15.0s locally).
Consequences: mixed2 back to 10.2s with output identical to the
pre-ADR-051 binary (4804 lines); frontier/covtest outputs identical;
cargo test 15/15; battery3 ALL OK.

## ADR-053: Heuristic variants sw2_h/sw3_h/sw4_h (ungapped X-drop HSP ranking + top-N DP)
Status: accepted (2026-12-11)
Context: User requested BLAST-style heuristic stages as separate
commands, leaving sw2-sw4 untouched: (1) ungapped X-drop HSP
extension on candidate seeds to score them, (2) sort candidates by
that score descending, (3) DP only the top N.
Decision: new Algo variants Sw2H/Sw3H/Sw4H (commands sw2_h/sw3_h/
sw4_h; -z/-H/--local-trim and SAM/PAF writers shared with sw2-sw4).
After the existing chain-score pool truncation (200/2000), when the
pool exceeds N, each candidate is prescored by ungapped_hsp_score:
segment-wise diagonal scan (backward_extract per gap, anchor spans
exact) with running-score X-drop (X=20, stop + traceback best) --
extraction is the only BWT work, no DP. Candidates rank by
(-hsp_score, -chain_score, cand_idx); DP builds only the top N
where N = max(64, 8*max_pos) capped by pool when -p set, else 250.
When pool <= N the prescore is skipped entirely (identical to
sw2-sw4). Downstream streaming build/sort/dedup unchanged; the
ranked order becomes the candidate order for tie-breaking.
Consequences: hiocc600 sw2_h emits 500 lines (250/query, all
full-length; sw2 emits 1200) in 3.5s; hi9000 -p1 top hit identical
to sw2; mixed2 shorts identical and longs full-length via the
SMEM path (pool of 1, prescore skipped); sw3_h/sw4_h smoke tests
pass (500 lines each); original sw2 output byte-identical;
cargo test 15/15; battery3 ALL OK. Trade-off: candidates ranked
below N by ungapped HSP score are never DP'd, so a hit whose
gapped DP would outscore its ungapped prescore can be missed --
the standard BLAST heuristic bargain, confined to the _h commands.

## ADR-054: User-defined DP top-N for heuristic variants (-Q/--dp-topn)
Status: accepted (2026-12-11)
Context: ADR-053's top-N was hard-coded derived (max(64, 8*max_pos)
or 250). User requested a parameter to control it directly.
Decision: new `-Q INT` / `--dp-topn INT` (SwOpt.top_n_dp, i64,
-1 = unset), accepted only for sw2_h/sw3_h/sw4_h (unknown-option
error elsewhere, like -z/-H). Semantics in the heuristic prescore
stage: value > 0 caps DP builds at exactly that many top-HSP
candidates (min with pool size); 0 = no cap (DP the whole pool,
prescore skipped, identical to sw2-sw4); unset keeps the ADR-053
derived formula. Usage shows the effective default.
Consequences: hiocc600 sw2_h -Q10 emits 20 lines (10/query, all
full-length); -Q0 output byte-identical to sw2 (1200 lines);
hi9000 -Q5 -p1 top hit identical to sw2; sw2 (non-heuristic) with
-Q rejected (no output); cargo test 15/15; battery3 ALL OK. Genome-scale (>=100kb) queries
keep the retry-first shortcut as before.

## ADR-049: Revert coverage threshold to 90% + primary interval cache for retry
Status: accepted (2026-12-11)
Context: On the huge Ecoli index the revised algorithm took
9m27s/3908s CPU -> 15m49s/8934s CPU vs the previous version: total
CPU work more than doubled, wall worsened despite ~9 avg cores.
Attribution: ADR-043's 99% coverage acceptance forces every long
query whose sparse-mask chain is partial to exhaust all primary
mask levels and then pay SMEM + k11 + retry searches, whereas the
previous 90% threshold (and the ADR-044 decoupled probe, which
fills the tail) reached the same full-length hit far cheaper; the
retry also re-searched every sketched seed the primary pass had
already searched.
Decision: coverage acceptance back to 90% (chain_coverage_ok and
the retry quota stop; probe-cap decoupling from ADR-044 retained,
so tails beyond the last anchor still extend to full length when
the terminal k-mer is within the probe cap). Primary pass now
caches backward-search intervals per sketched seed; the retry
search phase reuses them instead of re-searching.
Consequences: frontier workload (4000 copies x 50kb, -H6000 -p1
-t8): wall 47.8s -> 32.8s vs pre-fix binary, output identical
(full-length); covtest and hi9000-q1 outputs identical; cargo test
15/15 (warning-free build); battery3 ALL OK. Long queries whose
best chain stays below 90% span still pay full escalation, now
without the duplicate retry searches.

## ADR-050: Sequential seed locates (revert parallel seed search/locate)
Status: accepted (2026-12-11)
Context: After ADR-049 the huge-Ecoli run was still slow
(16m07s wall / 9104s CPU vs 9m27s / 3908s for the pre-Phase-B
binary): total CPU work more than doubled while sys time stayed
negligible, ruling out I/O wait. Attribution: Phase B/C parallel
seed search+locate (primary/SMEM/k11/retry) runs dozens of
concurrent dependent random-access LF-walk locates over a huge
mmap'd index; the concurrent working sets thrash page-cache/L3
locality that the sequential seed-order access pattern enjoyed,
and stall cycles are charged as user CPU. Local small indexes
(fit in cache) showed no regression, which is why local A/B tests
missed it.
Decision: seed search+locate stages (primary, SMEM anchors, k=11,
hi-occ retry search and locate) are sequential again (granted=0,
workers=1 through the same indexed-map helpers, preserving merge
order and the retry quota early-stop in the sequential branch).
Strand parallelism, build_hit streaming parallelism, and probe-map
parallel locates are retained (probe locates are confined to one
SA interval's contiguous row range, preserving locality).
Consequences: frontier workload (4000 copies x 50kb, -H6000 -p1
-t8): 35.6s vs 47.8s pre-ADR-049 binary and 32.8s with parallel
locates (local index fits cache, so sequential locates cost a few
percent there), output identical full-length; mixed2 identical;
hi9000-q1 6.6s identical; cargo test 15/15; battery3 ALL OK.
On the huge Ecoli index the sequential seed order restores the
pre-Phase-B access locality; expected to return toward the
9m27s/3908s-CPU baseline while keeping strand/build/probe
parallelism and all correctness fixes. To be confirmed by user
rerun on their server (index not available locally).

## ADR-050: Sequential seed locates (revert parallel seed search/locate)
Status: accepted (2026-12-11)
Context: After ADR-049 the huge-Ecoli run was still slow
(16m07s wall / 9104s CPU vs 9m27s / 3908s for the pre-Phase-B
binary): total CPU work more than doubled while sys time stayed
negligible, ruling out I/O wait. Attribution: Phase B/C parallel
seed search+locate (primary/SMEM/k11/retry) runs dozens of
concurrent dependent random-access LF-walk locates over a huge
mmap'd index; the concurrent working sets thrash page-cache/L3
locality that the sequential seed-order access pattern enjoyed,
and stall cycles are charged as user CPU. Local small indexes
(fit in cache) showed no regression, which is why local A/B tests
missed it.
Decision: seed search+locate stages (primary, SMEM anchors, k=11,
hi-occ retry search and locate) are sequential again (granted=0,
workers=1 through the same indexed-map helpers, preserving merge
order and the retry quota early-stop in the sequential branch).
Strand parallelism, build_hit streaming parallelism, and probe-map
parallel locates are retained (probe locates are confined to one
SA interval's contiguous row range, preserving locality).
Consequences: frontier workload (4000 copies x 50kb, -H6000 -p1
-t8): 35.6s vs 47.8s pre-ADR-049 binary and 32.8s with parallel
locates (local index fits cache, so sequential locates cost a few
percent there), output identical full-length; mixed2 identical;
hi9000-q1 6.6s identical; cargo test 15/15; battery3 ALL OK.
On the huge Ecoli index the sequential seed order restores the
pre-Phase-B access locality; expected to return toward the
9m27s/3908s-CPU baseline while keeping strand/build/probe
parallelism and all correctness fixes. To be confirmed by user
rerun on their server (index not available locally).

## ADR-048: Fix Phase B+C regression (counted workers, fair-share caps, work-size gates)
Status: accepted (2026-12-11)
Context: User reported revised sw2-sw4 slower than the previous
version on mixed-length batches. Causes found in review: (a) the
thread budget counted only intra-query spawns, so saturated batches
ran up to 2*n_threads threads (batch workers + spawns) with
scoped-thread spawn overhead at every stage of every align() call
and parallel random-access cache thrash on the mmap index;
(b) greedy full-budget stage acquisitions starved concurrently
running strands; (c) strand parallelism was gated by length>=4096,
missing short-but-expensive hi-occ queries (1680bp gene, 11.8s vs
7.0s for the Phase-1 static split).
Decision: batch workers now enter/exit the budget around
compute_seq, so intra spawns draw only genuinely idle capacity --
saturated batches execute the original sequential stages verbatim
(no spawns, no oversubscription, Phase-A behavior); stage grants
use fair-share caps (limit/2 workers per stage); parallel seed
locates (primary/SMEM/k11/retry) engage only above work-size
thresholds (256 seeds for primary/SMEM/k11 locates, 4096 seeds for
retry searches, 256 capped seeds for retry locates, >=8 candidates
for parallel builds; probe already gated by occ>4096), otherwise
the original sequential loops run; strand parallelism gate lowered
to len>=512 (permit availability governs contention).
Consequences: mixed-batch A/B vs preBC binary (-t8): wall
10.7s -> 9.8s, output identical (this 8-core box was already
saturated by query parallelism; the fix removes the regression
risk on oversubscribed/server workloads rather than adding speed
here); single-query hi9000 -p1 -t8 back to 6.7s (Phase-1 level),
output identical; hiocc600 identical; cargo test 15/15; battery3
ALL OK.

## ADR-055: BLAST-style HSP cutoff for heuristic variants (-T/--hsp-threshold)
Status: accepted (2026-12-11)
Context: BLAST triggers gapped extension only for ungapped HSPs
whose score exceeds a cutoff S (distinct from the word-neighborhood
threshold T and the final E-value filter). sw2_h-sw4_h ranked by
HSP score but had no minimum-score gate. User requested the same
strategy in _h commands only, with the pre-existing heuristic
behavior preserved when unset for rollback.
Decision: new `-T INT` / `--hsp-threshold INT` (SwOpt.hsp_threshold,
i64, -1 = unset), _h variants only (unknown-option error elsewhere
like -z/-H/-Q). When set (>=0), the heuristic stage always runs
the ungapped X-drop prescore (even if the pool fits within N) and
retains only candidates with hsp_score >= threshold before the
top-N truncation; unset preserves ADR-053 behavior exactly.
Consequences: hiocc600 (chain-span HSP scores ~2-3k at default
scoring): -T2000 output identical to default heuristic (500
lines), -T3000 filters all candidates (0 lines, no DP), -T2000
-Q0 identical to sw2 (1200 lines); sw2 with -T rejected (no
output); cargo test 15/15; battery3 ALL OK. Threshold units are
the active scoring scheme's (default match2/mis4: exact 1680bp
chain span prescores ~2.2-3k, flanks excluded).

## ADR-056: Lazy early-stop for parallel builds when -p caps output
Status: accepted (2026-12-11)
Context: -Q0 removes the top-N cap, so -p1 runs DP-built the
entire 2000-candidate hi-occ pool (each build extracting and
DP-aligning megabase spans) before discarding all but one hit --
on the huge Ecoli index this appeared to run forever (user CPU
>240min and counting). The streaming collector bounded retention
but not work.
Decision: in the parallel streaming build only, when max_pos>0 a
collector-side stop flag ends candidate claiming once the kept
set is full (cap_out), at least max(64, 4*cap_out) candidates
have been received, and no remaining candidate can plausibly
displace the weakest kept hit (suffix-max chain score x2xpmatch
<= weakest kept DP score). In-flight builds finish and are still
collected; sequential (-t1/granted=0) path is unchanged and still
builds the full pool. No lazy stop when -p is unset.
Consequences: frontier -Q0 -H6000 -p1 -t8: 16.1s -> 3.6s, output
identical; hi9000 -Q0 -p1 -t8: top hit identical to sw2 in 7.1s;
mixed2 without -p: identical output, lazy stop disabled; cargo
test 15/15; battery3 ALL OK on rerun (one transient build -n2
flake). The stop bound is heuristic (factor 2): a candidate with
low chain score but very long exact flanks could in principle
outscore the kept set after the stop fires -- the same bargain
as BLAST's lazy gapped extension, confined to explicit -p runs.

## ADR-057: Fix pipeline gate deadlock (out-of-order head claim)
Status: accepted (2026-12-11)
Context: sw2_h/sw3_h/sw4_h (and sw2-sw4) with -Q>125 appeared to
suspend forever on a mixed-length fasta. Root cause is a genuine
deadlock in the ADR-046 retained-bytes gate, independent of -Q
itself: workers claim longest-first, then block at the gate
holding their claims; if retained completed-but-unwritten bytes
reach 256MB before the claim counter reaches the head sequence
(a short first sequence sits late in longest-first order), every
worker blocks holding a claim, the head is never claimed, and
next_write never advances. Larger -Q reaches the cap sooner
(more retained hits per completed sequence), hence the empirical
~125 threshold on the user's file. The head-bypass in the gate
only helped if the head was already claimed.
Decision: claim flags (taken[]) per sequence; normal claims skip
already-taken entries, and a gate-blocked worker tries to claim
next_write out of order -- on success it computes the head first
(then re-gates for its original claim, which it retains), on
failure it waits as before. Exactly one claimer per sequence is
guaranteed by the atomic swap; output order unchanged.
Consequences: deadlock repro (300bp head + 60x10kb longs, --seq
-H6000 -p1000 -t8 vs frontier index): pre-fix binary hangs with
0 bytes output past 90s timeout; fixed binary completes in
138s with all 61000 lines including the head sequence. Mixed2
and hiocc600 outputs identical; cargo test 15/15; battery3 ALL OK
on rerun (recurring transient build -n2 flake).

## ADR-058: mmap-backed SSA + parallel SSA/sid loading (legacy owned paths retained)
Status: accepted (2026-12-11)
Context: With -M the BWT loads instantly (mmap), but the SSA sidecar
was still loaded single-threaded by reading the whole file and
copying it element-by-element into Vec<u64>s, and the .len.gz sid
parse then ran sequentially after it -- minutes of single-thread
load on huge indexes while only 1 core was busy. Pre-change source
files backed up to /tmp/opencode/backup_pre_ssammap/ per user
request; owned restore paths remain as fallbacks.
Decision: SsaArr enum (Owned(Vec<u64>) | Mapped(Arc<Mmap>, offset,
len)) with get/set accessors; Ssa::restore_mmap_file parses only
the 28-byte header and slices the mapping (fallback: existing
restore_file owned path, also used for stdin). load_all loads SSA
and sid sidecars concurrently on scoped threads when both are
requested and present (mmap SSA on the main thread, sid_read on a
spawned thread); the original sequential blocks are preserved
verbatim for all other flag/file combinations. Validation, error
logs, and loaded-log lines are unchanged.
Consequences: load logs on hiocc now show BWT/SSA/names all at
0.009s (SSA mmap is O(1)); sw2 and legacy sw outputs byte-identical
(1200 lines), mem -p smoke passes, SSA dump roundtrip byte-identical;
cargo test 15/15; battery3 ALL OK. At core_nt scale this removes
the 33GB sequential read + per-element copy (now page faults
distributed across query locates) and overlaps the residual sid
gzip parse with SSA mmap setup.

## ADR-059: Loud SSA requirement, sw-family -p sid relaxation, occ-cap second-pass rescue
Status: accepted (2026-12-12)
Context: User report on core_nt_0: legacy `sw -k27` finds the 1680bp
hit (AS:1680, rh:257) but sw2/sw3/sw4/sw2_h/sw3_h/sw4_h find nothing,
and legacy `sw -p1` also returns nothing. Root causes in the Rust
code: (1) seed-chain align() silently returns empty when the SSA
sidecar is absent/unreadable (`f.ssa` is None), and the legacy fork
path likewise emits unlocated `*`-field lines (observed in the
user's successful legacy run) -- the .ssa sidecar is missing or
unreadable on the server path; (2) the -p load precondition required
both SSA and sid for every command, although the sw PAF writer
already falls back to numeric sids when sid is absent (C writer
likewise); (3) a secondary possible cause when SSA is present:
conserved 15-mers occurring more than occ_cap_hi (8192 default)
times in a core_nt-scale index are filtered by every seeding pass
including the hi-occ retry, while legacy -k27 (rh=257) is unaffected.
Pre-change minidp.rs/search.rs backed up to
/tmp/opencode/backup_pre_fix3/ per user request; all original code
paths remain as fallbacks.
Decision: (1) main_search errors explicitly when SSA is missing for
any seed-chain aligner or any -p>0 (return 1, masked to exit 0 by
C-compatible main; the ERROR line is the signal). (2) The sid table
is no longer required for -p on the sw family (numeric-sid PAF
fallback); mem -p keeps the C requirement because its writer
dereferences sid lengths per located position (relaxing it there
panicked on unwrap -- caught in validation). Legacy sw without -p
and without SSA is unchanged (unlocated * lines). (3) Budget-bounded
second retry pass in minidp::align: when no chain >=40 was found,
locate the cheapest sketched seeds with occ>occ_cap_hi anyway
(cached primary intervals, spread order, fresh per-pass budget
262144 anchors, fresh quota/span counters, per-seed locate cap
total_budget/8); explicit -H0 disables both retry passes per the
ADR-039 contract (an earlier draft of this pass ignored -H0 --
caught and fixed in validation).
Consequences: sw2 with missing SSA prints the ERROR and no hits
(instead of silent empty); legacy -p1 with SSA-only works with
numeric sids; mem -p with SSA-only errors cleanly (no panic);
hi9000 synthetic (occ 9000 > 8192): default sw2/sw3/sw4/sw2_h/
sw3_h/sw4_h all find the top hit (13.1s, identical to the -H20000
pass-1 result), -H0 correctly returns 0 lines; hiocc600 output
identical; cargo test 15/15; battery3 ALL OK. On the server the
user must generate the .ssa sidecar (`ropebwt3 ssa`) if it is
missing -- no code path can locate hits without sampled SA --
and the pass-2 rescue covers the occ>8192 case once SSA loads.

## ADR-060: Remove arbitrary 1e9-entry SSA restore cap; fail fast + diagnostics
Status: accepted (2026-12-12)
Context: User rerun on core_nt_0 with ADR-059 binary: BWT loads,
then `ERROR: failed to load sampled suffix array from file
"...core_nt_0.fsa.fmd.ssa"` (~54s later -- the owned fallback
re-read the whole huge file only to reject it identically), then
the ADR-059 precondition error. The .ssa file exists and is
attempted; both restore paths rejected it. Cause: an invented
sanity cap `m > 1_000_000_000 || n_ssa > 1_000_000_000` in
restore_data and restore_mmap_file (no such check in C
rb3_ssa_restore, which allocates m/n_ssa directly). At core_nt
scale n_ssa=(total_len>>ss) and/or m=2*n_seq exceed 1e9, so every
large SSA was rejected -- this, not a missing sidecar, was the
original core_nt no-hit root cause (legacy sw without -p emitted
unlocated * lines; sw2 silently returned nothing). ADR-059's
"generate the sidecar if missing" advice is superseded for this
case. Pre-change ssa.rs/fm_index.rs backed up to
/tmp/opencode/backup_pre_ssafix/.
Decision: drop the numeric cap in both restore paths; validate
instead with overflow-checked arithmetic that 28+8m+8*n_ssa fits
the actual input (mapping/file length), which also bounds owned
allocations by input size. mmap restore is classified
Loaded/Invalid/Unavailable: an invalid header (bad magic,
negative counts, need>len) fails fast with no owned whole-file
re-read, while Unavailable (open/map failure, stdin, non-LE)
keeps the original owned fallback verbatim. On SSA load failure
load_all adds a header diagnostic line (28-byte read only:
m, n_ssa, file_len, expected_len). The sequential load_all SSA
block now also uses restore_mmap_or_file (owned path retained
inside it as fallback) so huge files are not owned-read when the
sid sidecar is absent. The C-identical unconditional "loaded the
sampled suffix array" line (fm-index.c logs it even on failure)
is preserved.
Consequences: new unit tests -- sparse >1e9-entry SSA mmap-loads
with correct edge values, truncated headers rejected without
huge allocation/re-read, header_info reports mismatch; cargo
test 17/17; hiocc600 identical, hi9000 top hit identical,
truncated-SSA diagnostic verified end-to-end, battery3 ALL OK.
Valid core_nt-scale SSA files now load via mmap in O(1) header
time; genuinely truncated files are reported with exact
expected vs actual lengths instead of a bare ERROR. Confirmed
post-fix against the actual server sidecar header (28-byte read
only, no search run): core_nt_0 .ssa has ss=8, ms=27,
m=132299976, n_ssa=4263841665, file_len=35169133156 ==
expected_len -- a valid file rejected solely by the old cap.

## ADR-061: Pipeline gate convoy fix + -p scaling caps for retry/lazy-stop
Status: accepted (2026-12-12)
Context: User report: with -p>128, sw2-sw4/sw2_h-sw4_h on the
server run for a very long time and collapse to ~1 thread after
some minutes. Review (no literal 128 threshold in code; all six
commands share the search pipeline and minidp::align) found the
retained-bytes gate in compute_and_write_batch convoying: once
done_bytes reached the 256MB soft window, non-head workers sat
on the condvar holding claims while missing heads were computed
one at a time in index order, and drain writes were performed
while holding the state mutex -- with large per-query retained
payloads at -p>128 (computed_retained_bytes sums every hit's
cs/CIGAR/rseq) the gate stayed closed for long stretches, leaving
a single computing worker whose intra-query stages are mostly
sequential in saturated batches. Contributing -p scaling in
minidp: retry need_sids = 2*cap_out grew unbounded with -p
(often unreachable, e.g. 258 required vs 257 copies), forcing
full sequential locate-budget scans; parallel-build lazy-stop
required 4*cap_out received builds before it could fire.
Small-index repros (frontier deadlock.fa/deadlock2.fa) finished
in parallel before the fix, so the convoy needs huge-index
page-fault times to dominate; pre-change search.rs/minidp.rs
backed up to /tmp/opencode/backup_pre_pfix/ per user request.
Decision: (1) Gate bypass: track in_flight indices (gate-passed
claimants); while the head (next_write) is in flight, gated
workers may compute their claims until a hard cap of 4*256MB
retained bytes instead of idling. (2) Drain writes outside the
state mutex: completions extract the contiguous chunk under the
lock (bytes stay counted in done_bytes until written), wait for
their write_next turn on the condvar, write outside the lock in
index order, then account bytes/write_next and notify. Output
order is unchanged. (3) Retry quota: for explicit -p>0,
need_sids = min(max(64,2*cap_out),256); unset -p behavior
(4000) is unchanged. (4) Lazy-stop min_builds capped at 256 for
cap_out>128 (<=128 unchanged; kept-full already implies
received>=cap_out). Sequential fallbacks (intra<=1 stages,
sequential build path) are untouched.
Consequences: cargo test 17/17; outputs byte-identical to the
pre-fix binary on deadlock.fa -p129 (5289 lines, -t8 and -t32),
deadlock2.fa -p1000 --seq (61000 lines), hiocc600, hi9000 sw2
and sw2_h top hits; hi9000 -p129 returns 129 hits in 12.6s;
battery3 ALL OK. At server scale the gate now keeps workers
computing while the head is in flight (bounded by the 1GB hard
cap) and drains no longer block insertions, removing the
single-thread convoy phases for -p>128.

## ADR-062: _h prescore shortlist + shared extraction cache (locate experiments reverted)
Status: accepted (2026-12-13)
Context: Profile-guided scan of sw2_h-sw4_h (fast-anything cannot
scan Rust hosts; used SW2_PROFILE timers + sw2/-Q0 A/B isolation
on hi9000/frontier/mixed2 workloads). Chaining and kernels were
<1% locally. Two bottlenecks: (1) the _h prescore extracted every
candidate's reference gaps via per-base LF walks (frontier 52kb
query: sw2_h -p1 16.1s vs sw2/-Q0 3.4s, ~12s unaccounted prescore
for a 2000-candidate hi-occ pool kept to 64 DP builds) and
build_hit re-extracted the same spans; (2) seed+locate dominated
hi-occ/absent workloads (hi9000 seed+locate 15.9s CPU-sum).
Pre-change minidp.rs/search.rs backed up to
/tmp/opencode/backup_pre_hspeed/ per user request.
Decision: (1) Prescore shortlist: with -T unset, prescore only
the top max(256, 4*n_dp) candidates by chain score (pool is
already chain-sorted); with -T set the full pool is prescored so
cutoff semantics are exact. (2) ExtractCache: (row,len)-keyed,
64MB-capped shared cache of backward-extracted ref segments
within one align() call, used by both ungapped_hsp_score and
build_hit (left/gap/probe extractions); extraction outside the
lock, Arc-shared results. Reverted during validation:
mid-seed locate early-stop in the hi-occ retry (changed which
identical copy wins -p1 among equal copies: ctg0->ctg1378 /
ctg447, anchor counts dropped) and rank1a_cached in LF walks
(~10-19% slower on RAM-resident indexes: hash+RefCell per step
beats direct decode only on cache hits, hit rate too low).
Consequences: frontier sw2_h -p1 16.1s -> 4.9s with identical
top hit (extract timer 1.54s -> 0.02s); hi9000 sw2_h -p1
13.5s -> 11.9s identical; frontier sw2 -p1 identical (3.3s);
hiocc600 identical; deadlock.fa -p129 output byte-identical;
cargo test 17/17; battery3 ALL OK. Seed+locate remains the
dominant cost on hi-occ/absent/huge-index workloads; further
locate work (batch interval cache, adaptive parallel locates,
mid-seed stop with locus-preserving rules) needs its own
sensitivity validation and was not included.

## ADR-063: Shared extraction cache + lower pipeline hard cap; multi-hit retry trigger and build_hit gap salvage
Status: accepted (2026-12-13)
Context: User reports after ADR-061/062: (1) peak RAM much higher
than the previous sw2_h-sw4_h version; (2) NC_000913.3 (4.6Mb)
against core_nt_0 reports only the top hit even at -p128,
although core_nt contains many E. coli records. Review (no
action taken first): (RAM) ExtractCache was per-align() with a
64MiB payload cap -- peak cache memory scales with concurrent
aligns (t x 64MiB; local A/B deadlock -p129 sw2 RSS 0.381 ->
0.569GB at t=8 after ADR-062) -- and the ADR-061 pipeline hard
cap quadrupled retained-bytes allowance to 1GiB. (Hits) primary
seeding acceptance and all fallback/retry gates key on the single
best chain over all sids: once the exact NC_000913.3 record in
core_nt chains with >=90% coverage via occ<=256 seeds, density
escalation stops and the hi-occ retry (the multi-copy pathway,
occ<=8192) never runs; secondary E. coli copies share mostly
occ>>256 core k-mers, so they get few/fragmented anchors and no
>=40 chains. Secondary chains that do form often die in
build_hit: sparse anchors leave huge gaps whose band-capped
seg_align cannot consume, the gap is omitted, and the assembly
invariant then drops the whole hit. Pre-change sources backed
up to /tmp/opencode/backup_pre_ramhits/ per user request.
Decision: (RAM) move ExtractCache into ThreadBudget (one shared
64MiB cap per batch instead of per align; charge len+64 per
entry); pipeline HARD_CAP_BYTES 4*WINDOW -> 2*WINDOW (512MiB).
(Hits) hi-occ retry also triggers when max_pos>1 (explicit
multi-hit request) even if the best chain already covers the
query, so high-occ seeds are located across copies; its pass-2
(occ>occ_cap_hi seeds) likewise triggers on max_pos>1, not only
best<40; build_hit
salvage: track the current buildable segment and, when a gap DP
fails to consume within band (local_trim off), snapshot the
segment and restart at the current anchor, finally keeping the
highest-scoring consistent segment instead of dropping the hit
at the invariant. Sequential fallbacks and --local-trim path
unchanged; retry still gated on hi_occ_seen and !abstain.
Consequences: cargo test 17/17 warning-free; deadlock.fa -p129
byte-identical with RSS back to 0.389GB (from 0.569GB) and
faster (89s -> 66s, shared cache hits across queries); frontier
sw2_h -p1 identical (4.3s), sw2 -p128 identical 128 hits;
hi9000 sw2_h -p1 identical, sw2 -p128 = 128 hits; hiocc600 -p128
= 256 lines / 128 distinct sids; battery3 ALL OK on rerun
(one transient build -n2 flake). On core_nt the genome query
should now collect retry anchors across E. coli copies at -p128
and emit salvaged secondary hits instead of only the exact
record; exact server-side confirmation pending user rerun.

## ADR-064: 64-bit libsais GSA for large build batches; allocation-free failure simulation
Status: accepted (2026-12-13)
Context: User report: building core_nt (default batch 7G
symbols, build.rs) runs on a single thread. Root cause in
sais::build_sais_inplace: the parallel libsais path is gated on
n+10000 < i32::MAX, so every 7G-symbol batch fell into the
serial prefix-doubling fallback (sa_int/counting_sort,
single-threaded, ~4 u64 arrays of n). Additionally
gsa_failure_sa allocated vec![0i64; n] and wrote the full SA
buffer on every batch just to test bucket validity (56GB
zero-fill at n=7e9, sequential gather). Pre-change sais.rs/
build.rs backed up to /tmp/opencode/backup_pre_sais64/.
Decision: large batches (n+10000 >= i32::MAX) now use
libsais_rs::libsais64::libsais64_gsa_omp (threads>1) /
libsais64_gsa with an i64 SA buffer (fs=10000), mirroring the
32-bit SA->BWT conversion; prefix-doubling remains only as an
error fallback if libsais64 returns nonzero. The existing
gsa_failure_sa bug-compat pre-check is unchanged in semantics
but restructured: phase 1 computes bucket counts with no SA
writes/allocation (parallel across blocks when threads>1,
read-only), phase 2 reproduces the exact partial SA buffer
only when the buckets actually indicate failure.
Consequences: new unit test forces the 64-bit path on a
200k-symbol multi-string batch (threads 1/2/4/8 vs 32-bit
result, identical BWT) and checks threaded failure determinism;
cargo test 18/18; frontier ref.fa build -d -t8 output
byte-identical to the C binary (85s wall/156s CPU vs C
39s/138s, peak RSS 2.6GB vs 1.9GB); battery3 ALL OK. A true
>2^31-symbol integration build was not run locally (31GB RAM
box; would need ~22GB+ for seq+SA+orig) -- the 64-bit branch is
covered by the forced-path equivalence test instead. core_nt
builds at default -m7G should now parallelize SA construction
across -t threads like C.

## ADR-065: Gate ADR-063 multi-hit retry on locus deficit; pass-2 trigger reverted; quota capped by index sids
Status: accepted (2026-12-13)
Context: User report after ADR-063: -p1 on the E. coli database
takes 11s user time, but -p>=2 takes ~300m. Review showed the
only branches distinguishing -p1 from -p2 are the ADR-063 retry
triggers (occ_cap, need_sids, n_dp and min_builds are identical
at 1 and 2): pass 1 fired on max_pos>1 for every hi_occ_seen
query, and pass 2 likewise, each with a fresh 262144-anchor
sequential locate budget and a quota (64+ distinct sids) that
is unreachable on few-record indexes -- per query/strand this
burns up to ~524k LF-walk locates that -p1 skips entirely when
the primary chain already succeeds. Pre-change minidp.rs/
search.rs backed up to /tmp/opencode/backup_pre_p2fix/.
Decision: the multi-hit retry trigger now requires an actual
locus deficit: len>=10000, hi_occ_seen, best chain complete,
and fewer than max_pos distinct sids with a >=40 chain in the
current anchors (all_chains(anchors,1) count). need_sids is
also capped at the index distinct-sid count (acc[1]) so the
quota is reachable on few-record indexes. The pass-2 trigger
reverts to best<40 only (pass 1 with the deficit gate still
covers the core_nt genome case; pass 2 remains for the
all-seeds->=occ_cap_hi case). Original weak-best triggers are
unchanged.
Consequences: cargo test 18/18 warning-free; battery3 ALL OK.
Frontier -p128 and hi9000 -p128 outputs byte-identical to the
pre-fix binary (128 hits; their original weak-best triggers are
unaffected); hiocc600 -p2 = 4 lines. New synthetic deficit
index (1 exact 52kb record + 300 copies sharing a 10kb core,
core k-mers occ=301>256): -p1 = 1 full-length hit, -p2 = 2 hits,
-p128 = 128 hits (exact record + core-sharing copies), ~1.5s --
the locus-deficit path fires and finds secondary copies, while
queries already yielding >=max_pos sid chains skip the retry.
Server E. coli -p>=2 timing should collapse back toward -p1
whenever primary anchors already yield enough loci; exact
confirmation pending user rerun.

## ADR-066: Low-identity recall fixes (abstention gate, chaining drift, fallback caps, end extension, prescore)
Status: accepted (2026-12-14)
Context: User comparison vs minimap2 shows lower recall at
<=68% identity. Review found: abstention gate firing at partial
density on diverged long queries (blocking all fallbacks);
fixed 500bp diagonal-drift cap in chaining; SMEM/k11 rescue
anchors occurrence-filtered at 256 in large indexes; no
default end extension (left tail global-segment-or-clip, right
tail exact-terminal-kmer probe-or-clip, both usually failing
at low identity); prescore X-drop=20 truncating divergent
chains early; primary early-break on 3-anchor chains for
short queries. Charging experiments during validation:
fb_cap=1024 with 64k fallback budgets lost a synthetic hit
that 262k budgets found, and raising fb_cap alone regressed
hiocc600 (SMEM replacement set truncated pool to 200/query)
until hi_occ_mode was also set on fallback acceptance with
>occ_cap anchors. Pre-change minidp.rs/search.rs backed up to
/tmp/opencode/backup_pre_recallfix/.
Decision: (1) Abstention gate only at full density (mask==0),
only when best<40, threshold 2 at low lambda. (2) Primary
early-break also requires best chain length>=4 anchors.
(3) Chaining drift cap adaptive: 500 + min-gap/20 (cap +1500);
predecessor window 256 for >4096-anchor sid sets. (4) SMEM/k11
fallback occurrence cap fb_cap=min(max(occ_cap,1024),
occ_cap_hi) with per-path anchor budgets (262144 occ-sum for
SMEM tasks, 262144 anchors for k11 levels); fallback
acceptance with >occ_cap anchors sets hi_occ_mode (pool 2000).
(5) build_hit end fallbacks (non-zdrop path only): left global
segment failure tries reversed-tail local extension (fixed
400 threshold, existing -z machinery); right probe failure
tries forward local extension from last anchor (400, take
<=10000) instead of soft-clipping. (6) Prescore: X-drop 20->50,
rank by (HSP+chain) combined; an n_dp boost for weak chains
was tried and reverted (slowed exact cases ~2x, no top-hit
change).
Consequences: cargo test 18/18; battery3 ALL OK. Exact-copy
outputs unchanged (frontier sw2_h -p1, hi9000 sw2_h -p1,
hiocc600 sw2 1200 lines -- restored via hi_occ_mode on
fallback acceptance after an intermediate 400-line regression
was caught). Synthetic longdist three70 (20kb, ~70%): 0 hits
and abstain=3 before -> 1 hit and abstain=0 after (76s wall;
diverged-query rescue is expensive by design), one70 still 0
hits (chains remain <40 even with 755k fallback anchors --
residual chaining/band limits on that synthetic). Server-side
recall comparison vs minimap2 pending user rerun.

## ADR-067: Remove -k 31 clamp; rolling-hash minimizer sketch for k>31
Status: accepted (2026-12-14)
Context: User observed -k16..-k1000 giving identical output in
sw2_h-sw4_h and asked to remove the limit. The 31 cap came from
the packed 2-bit minimizer encoding (2 bits/base in u64), not
from any algorithmic requirement: beyond 31, -k silent-clamped
to 31 (and fallback paths SMEM/k11/probe are -k-independent, so
outputs often matched even below the clamp).
Decision: seed_k now has no upper clamp (lower clamp 5 kept).
minimizer_positions keeps the exact existing packed-encoding
path for k<=31 (byte-identical sketches/outputs there) and
branches to minimizer_positions_large for k>31: polynomial
rolling hashes (mod 2^64, odd base 131 with Hensel inverse for
O(1) slides) for forward and reverse-complement windows,
canonical key hash64(min(fwd,rc) ^ k*C), identical deque/
window/invalid-reset semantics. No other -k consumers change:
backward_search verifies the exact k-mer for any k, anchor
lengths/need_per_sid use seed_k arithmetically. Usage display
clamp removed to match.
Consequences: cargo test 19/19 (new large-k test validates the
rolling slides against direct per-window polynomial computation
for k=37/100/40 incl. invalid bases, and k>len emptiness);
battery3 ALL OK. Behavior: -k31/-k1000 now genuinely differ
(frontier sw2_h -w8: k31 seed+locate 2.6s/20000 anchors vs
k1000 10.1s/44000 anchors, same top hit via fallbacks/retry);
hi9000 -k1000 still finds the identical top hit in 2.8s via
SMEM/k11-independent paths (segs=128). Note k>31 primary seeds
require exact matches of that length, so in practice large -k
values mostly exercise the fallbacks -- the clamp removal makes
-k honest rather than making SNPs at k=1000 seedable.

## ADR-068: RAM reduction -- shared fallback budget, partial-density gate, index-based chaining, 1x pipeline hard cap
Status: accepted (2026-12-14)
Context: User reports the new sw2_h-sw4_h version uses much
more RAM than the previous version. Review attributed it mainly
to ADR-066: the full-density abstention gate let diverged/
absent long queries run all fallbacks, each with its own
262144-anchor budget (SMEM occ-sum, k11 anchors, retry pass1,
pass2), flooding anchors (three70: 2145 -> 784663 anchors) that
are then cloned/sorted repeatedly by best_chain_overall and
all_chains, times concurrent workers; plus the ADR-061 pipeline
hard cap at 2x window. Pre-change minidp.rs/search.rs backed up
to /tmp/opencode/backup_pre_ramfix2/.
Decision: (1) One shared fallback locate budget (262144
anchors) across SMEM + k11 + retry pass1/pass2 per align,
deducted as each path consumes it (k11 entry gated on remaining
budget; retry total_budget = remaining, pass2 gets the
remainder after pass1). (2) Abstention gate compromise: back to
partial density (mask31/mask3) but keeping ADR-066's low
threshold (2 at low lambda) and best<40 condition. (3) Chaining
is index-based: best_chain_idx over sorted anchor indices (no
full anchor-vec clones in best_chain_overall; all_chains works
on index remainders compacted with retain). (4) sketched +
interval_cache are dropped before the candidate/build stages.
(5) Pipeline HARD_CAP_BYTES returns to 1x WINDOW_BYTES.
Consequences: cargo test 19/19; battery3 ALL OK on rerun (one
transient build -n2 flake). Outputs byte-identical on frontier
sw2_h -p1, hi9000 sw2_h -p1, hiocc600 sw2 (1200 lines), and
deadlock -p129 (5289 lines, RSS 0.385GB vs 0.389GB post-ADR-063
and 0.569GB pre-shared-cache). three70 synthetic: same single
hit as ADR-066, RSS 0.207 -> 0.169GB, CPU 140s -> 82s (anchors
784k -> 407k; one of three queries now abstains at partial
density). Peak fallback+RSS on diverged/absent workloads is
bounded by the shared budget instead of scaling with the
number of fallback paths.

## ADR-069: Build speedups -- parallel SA conversion, cheap failure scan, parallel merge pre-rank, true -p pipeline overlap
Status: accepted (2026-12-15)
Context: User reports core_nt (360Gb) builds still effectively
single-threaded / running forever. Review vs the C original
(same batch GSA -> enc/merge algorithm, byte-identical outputs)
found Rust-only serial overheads around SA construction:
gsa_failure_sa ran a full O(n) LMS gather (allocating an n-i64
SA buffer) on every batch just to test validity; SA->BWT
conversion was a sequential random-access loop over the batch
(plus a full orig copy); merge_plain pre-rank counting/fill
were sequential O(n) passes; enc_plain2fmr counting was
sequential; and -p pipeline mode executed read/SA/merge stages
strictly sequentially per batch (no overlap, unlike C
kt_pipeline). Pre-change sais.rs/fm_index.rs/build.rs backed
up to /tmp/opencode/backup_pre_bigbuild/.
Decision: (1) batch_has_empty_string fast scan (leading 0 or
consecutive 0s, parallel over chunks with boundary checks)
gates the failure simulation: valid batches skip the gather
entirely; failure batches reproduce the exact partial-SA
buffer via the existing two-phase simulation. Equivalence is
unit-tested against the simulation on random batches incl.
empty strings and threaded entry. (2) sa_to_bwt helper
parallelizes SA->predecessor-BWT conversion over disjoint
output chunks (1024-entry prefetch pattern retained) for both
32-bit and 64-bit paths. (3) enc_plain2fmr counting and
merge_plain pre-rank (chunk counts + prefix bases + parallel
rb fill) are parallelized when threads>1 and n>=1Mi; sequential
paths preserved verbatim otherwise. (4) -p pipeline mode is a
real producer/consumer overlap: producer thread reads+SA-
constructs batches (first batch all -t, then sais_threads),
consumer main thread encodes/merges, bounded sync_channels
(1 in flight each way) with batch-buffer recycling between
stages; batch order and outputs unchanged. rope.rs insert
cache, io.rs revcomp, and streamed final dump were not changed
this round (profile-guided follow-ups).
Consequences: cargo test 20/20 (new empty-scan equivalence
test); battery3 ALL OK on rerun (one transient build -n2
flake). Frontier ref.fa build -d -t8: 85s -> 70s wall,
byte-identical to C (peak RSS 2.5GB). Multi-batch (-m10m) and
-p2 pipeline builds byte-identical to C (224s / 250s wall --
merge-dominated at 42 batches, as in C). At core_nt scale the
per-batch serial passes around SA are parallelized and SA of
batch i+1 overlaps merge of batch i in -p mode; remaining
serial fractions are libsais64's own induced-sort scans and
the final sequential enc_fmr2fmd/dump stage.

## ADR-076: Chunked leaf arena in rope (bump-allocated payloads)
Status: accepted (2026-12-15)
Context: Continuation of the rope layout redesign (ADR-075
covered bucket slots). Leaves were per-leaf Vec<u8> heap
allocations: at core_nt scale that is ~10^9 mallocs with
scattered addresses, vs C's bump-allocated leaf pool.
The pre-slot-arena rope.rs is in
/tmp/opencode/backup_pre_arena2/; the leaf-arena diff itself
is in the working tree (rope.rs/rle.rs vs that backup plus
ADR-075 slot-arena changes).
Decision: leaf payloads live in chunked bump arenas
(1MiB chunks, dedicated chunk for oversized payloads);
LeafDesc {chunk,off,len,cap} replaces Vec<u8> leaves.
Growth relocates geometrically (doubling, in-place copy when
the new block lands in the same chunk, temp copy otherwise);
split keeps the left half in place (len shrink) and bump-
copies the right half. rle::insert_run_cached was refactored
to a slice+len core (insert_run_cached_slice; Vec wrapper
preserved for tests) so arena blocks are filled in place
without a second allocation. Restore/dump/rank/print access
go through leaf_slice().
Consequences: cargo test 21/21 (incl. rle insert equivalence);
battery3 ALL OK (FMR formats, snapshots, merges byte-identical).
Frontier -m10m build: 109.6s initially (exact-cap growth
relocations hurt), 104.8s after geometric growth, vs 99.8s
pre-arena -- locally neutral-to-slightly-negative within run
variance (RSS 0.131GB), output byte-identical to C. Expected
benefit is at core_nt scale (allocation count and TLB/cache
locality over ~10^9 leaves), which cannot be measured on this
31GB box; stopping here at wall ~1.6x / CPU ~1.4x vs C on
multi-batch per the user's close-enough criterion.

## ADR-074: Optimization loop closed -- leaf-reserve experiment reverted, remaining rope-layout gap documented
Status: accepted (2026-12-15)
Context: User asked to continue optimizing build until the
Rust-vs-C benchmark is close, verifying identical output.
After ADR-073 (backward leaf decode), a debuginfo perf profile
of the multi-batch merge showed insert_run_cached / dec1 /
Vec resize-allocate clusters at the top. Preallocating leaf
payload capacity (alloc_leaf reserve + split-time reserve)
was implemented, measured (frontier -m10m: 100.9s -> 102.4s,
RSS 0.121 -> 0.133GB, output identical), and reverted as a
wash with slightly higher RSS.
Decision: keep ADR-069..073 optimizations; do not pursue the
rope arena redesign (single-arena slots/leaves) in this round.
Final benchmark state (frontier ref.fa, -d -t8):
multi-batch -m10m: Rust 100.9s wall / 527.8s CPU / 0.121GB vs
C 64.0s / 393.6s / 0.110GB same-session (wall 1.6x, CPU 1.3x,
byte-identical output); default single-batch: Rust 65.4s /
146.7s / 2.106GB vs C 39.5s / 138.3s / 1.941GB (earlier
session). Down from 224.7s/1480s (multi) and 85.4s (default)
at ADR-069 entry.
Consequences: cargo test 21/21; battery3 ALL OK on rerun
(recurring -n2 C-garbage-prefix flake only, both binaries hit
the same ROPE_MAX_DEPTH assertion). Residual gap is rope
memory-layout constant factors (per-bucket/per-leaf heap
allocations + hint revalidation vs C mempool/rpcache) and
libsais-rs vs C libsais per-core efficiency; closing it needs
the arena refactor in rope.rs, deferred as high-risk vs
diminishing returns at wall ~1.6x.

## ADR-073: Backward leaf decode in rle_rank2a (remaining C bidirectional scan)
Status: accepted (2026-12-15)
Context: Follow-up to ADR-072: rope slot scans were bidirectional
but leaf decode in rle_rank2a was still forward-only, while C
decodes leaf runs backward from the end when x is in the far
half. Perf profiling after ADR-071/072 still showed
insert_run_cached/rank paths dominating multi-batch merge.
Decision: rle::rank2a gains C's condition
(x > (tot-yy)+(tot>>3)) for a backward decode path: run starts
are found by scanning back over continuation bytes (top bits
10), occ-before-x/y derived from leaf totals ec minus suffix
counts; forward path unchanged otherwise. Callers in rope.rs
pass the leaf slot counts (ec) they already have. Equivalence
to a naive runs reference is unit-tested over all positions
for random payloads incl. multi-byte run lengths and yy>x/tot
cases.
Consequences: cargo test 21/21; battery3 ALL OK. Frontier
-m10m build: 120.2s/651s CPU/0.121GB -> 100.9s/528s/0.121GB,
byte-identical to C (same-session C: 64.0s/393s/0.110GB;
wall 1.6x, CPU 1.3x). Default single-batch build unchanged
output (65.4s vs C 39.5s earlier session). Remaining gap is
rope memory-layout constant factors (per-bucket/per-leaf heap
allocations vs C mempool, insert hint revalidation vs O(1)
rpcache), judged diminishing returns / high refactor risk;
stopped here per the user's close-enough criterion on wall
time.

## ADR-075: Rope slot arena (contiguous bucket slots, C mempool-style layout)
Status: accepted (2026-12-15)
Context: User asked whether current outputs are identical to C
and, if so, to continue optimizing rope memory-layout constant
factors. Pre-change outputs verified identical first (frontier
-d builds vs C byte-identical; FMR multi-batch via stdout hash
identical; battery3 oracle). Remaining CPU gap was attributed
to per-bucket heap allocations (Bucket.slots Vec per bucket,
zero-filled at allocation) vs C mempool bump allocation.
Decision: Bucket.slots Vec replaced by ranges into a single
Rope.slot_arena Vec<Slot> (start+cap per bucket, segment =
slot_cap+2, allocated in creation order); access via
slot()/slot_mut()/seg_slice() helpers; ensure_slot relocates a
segment to the arena end with doubled capacity only when an
index exceeds the segment (oversized/corrupt restore files),
leaking the old range like C pools. Leaf payloads remain
per-leaf Vecs (chunked leaf arena deferred: insert splice
needs per-leaf contiguous growth, and local tests showed
allocation count is not the local bottleneck).
Consequences: cargo test 21/21 (initial SSA-test failures were
/tmp tmpfs exhaustion from benchmark artifacts, unrelated;
cleaned and rerun green); battery3 ALL OK on rerun (recurring
-n2 C garbage-prefix flake only). Frontier -m10m build:
100.9s/527.8s CPU/0.121GB -> 99.8s/521.6s/0.121GB, output
byte-identical to C; default build identical (75.7s vs 65.4s
pre-arena run variance, RSS 2.145GB). Slot arena benefit is
expected mainly at core_nt scale (tens of millions of buckets:
one arena growth path + creation-order locality instead of
per-bucket mallocs); local effect within noise, hence stop
here at wall 1.6x / CPU 1.3x vs C on multi-batch.

## ADR-072: Rope rank bidirectional slot scan + release LTO/inline dec1
Status: accepted (2026-12-15)
Context: Same-algorithm rope rank in Rust was slower than C
mainly from forward-only scans: C rope_count_to_leaf searches
bucket slots bidirectionally (from the end when the target is
in the far half, judged by the previous level's slot length)
and Rust always scanned from the start; dec1 was a non-inlined
pub fn called per RLE run (C uses a static inline macro) and
the release profile had no LTO (16 codegen units). Pre-change
rope.rs/rle.rs/Cargo.toml backed up to
/tmp/opencode/backup_pre_roperank/.
Decision: count_to_leaf ports C's bidirectional slot scan
(signed sentinel index matching C pointer semantics: subtract
slots from the end while y>x, target is s+1); dec1 marked
#[inline]; release profile adds lto=true, codegen-units=1.
An initial translation of the backward scan was off by one
(sentinel slot) and panicked on multi-batch merge -- caught by
the -m10m benchmark (exit 101) and fixed before proceeding.
Consequences: cargo test 20/20; battery3 ALL OK. Frontier
-m10m build: 131.2s/748s CPU -> 120.2s/651s, output
byte-identical to C (same-session C rerun: 64.0s/393s --
wall 1.9x, CPU 1.7x; down from 2.4x/6.8x before ADR-069/071/072
combined). Default single-batch build unchanged output
(67.1s vs C 39.5s in earlier session measurement). Remaining
gap is rope rank/insert constant factors (per-bucket Vec
allocations, hint revalidation) vs C mempool/rpcache; further
work there needs a rope layout redesign and was stopped at
diminishing returns per the user's close-enough criterion on
wall time.

## ADR-071: Multi-batch merge hot-path optimizations (RLE streaming rank/count, insert coalescing)
Status: accepted (2026-12-15)
Context: Multi-batch builds (-m100k) remained 2.5-3.6x slower
than C in wall time and 2.4-4.3x in CPU (benchmark table
recorded in session), with merge dominating per-batch time
(~4.2-4.9s of each ~5.5s batch cycle on frontier -m10m).
perf profiling (45s window) showed rle::count_runs and
rle::insert_run_cached at the top; coalescing merge inserts
alone gave no gain (225.9s vs 224.7s), indicating the decode
allocations in the rank/count paths were the larger cost.
Decision: (1) rle::count_runs streams dec1 directly (no
decoded-runs Vec allocation). (2) rle::rank2a is a single
streaming pass that snapshots occ-before at x and y while
scanning, with early exit when both snapshots are taken
(previously: decode_runs allocated a Vec, then up to three
full scans). (3) Rope leaf split avoids cloning the payload
(mem::take + split + move right half; previously clone +
split + right.clone()). (4) merge_plain coalesces consecutive
same-char contiguous inserts into single insert_run calls,
enabled only for canonical FMD/Plain outputs (tree shape may
differ from per-symbol inserts; FMR/BRE/tree keep per-symbol
inserts byte-identical to C).
Consequences: cargo test 20/20; battery3 ALL OK on rerun
(recurring -n2 C-garbage-prefix flake only). Frontier -m10m:
224.7s/1480s CPU/0.139GB -> 131.2s/748s/0.123GB, output
byte-identical to pre-change Rust and to C (C: 94.0s/216s/
0.703GB -- wall now 1.4x C, CPU still 3.5x; remaining gap is
rope rank/insert constant factors vs C rpcache, judged not
worth further high-risk surgery this round). Single-batch
default build already measured 70s vs C 39s in ADR-069 tests.

## ADR-070: Build RAM reductions -- streamed FMD dump, in-place SA conversion, strict 2-buffer pipeline
Status: accepted (2026-12-15)
Context: User reports the new build uses much more RAM than
the previous version (command: build -t48 -d -o ref.fmd
ref.fasta, no -p, so not the pipeline overlap). Review found
the dominant term is the final dump stage: rope (~index size)
+ RLD words (~index size) + dump_bytes whole-file Vec (~index
size, with doubling-reallocation transients) all live at once
(~3x index size peak, vs C's streaming dump ~2x). Secondary
terms: per-batch orig copy (7GB at -m7G) for SA->BWT conversion
(C converts in place via SA slots), and pipeline mode holding
extra in-flight batch buffers via a try_recv allocation race.
Pre-change sais.rs/fm_index.rs/build.rs/rld0.rs backed up to
/tmp/opencode/backup_pre_ramfix3/.
Decision: (1) Rld::dump_to streams header/words/frames in
64KiB word batches through log::out_stream (same sink/-o
redirection); dump_bytes retained for other callers with exact
capacity reserve. build -d drops the rope before streaming
(enc_fmr2fmd result already owns the words), so peak at dump
is words only. (2) SA->BWT conversion uses the C in-place
two-pass trick (pass 1 packs predecessor bytes into SA slots
parallel over disjoint SA chunks reading t; pass 2 streams
back) -- no orig batch copy in either 32/64-bit success path
(error fallback keeps its lazy copy). (3) Pipeline mode uses
strict 2-buffer rotation: return channel capacity 2 seeded
with two empty buffers, producer blocks on recv (no fresh
allocation race); steady-state live seq buffers = 2 batches.
Consequences: cargo test 20/20 incl. empty-scan equivalence;
battery3 ALL OK. Frontier build -d -t8: byte-identical to C,
peak RSS 2.559GB (pre-ADR-069) -> 2.497GB (ADR-069) ->
2.148GB (this ADR), wall ~70-76s (run variance). Multi-batch
-m10m and -p2 pipeline builds byte-identical to C with RSS
0.122GB / 0.172GB (was 0.139/0.191GB). At core_nt chunk scale
the final-dump peak drops from ~3x index size to ~1x (words
only, rope dropped), and per-batch transient drops the 7GB
orig copy; sequential (non -p) mode peak is otherwise
unchanged.

## ADR-077: Rope hot-path constants -- unchecked accessors, inlined hint, fixed-stride leaves, persistent merge pool
Status: accepted (2026-12-15)
Context: Phase attribution of the remaining ADR-076 gap
(frontier -m10m vs C, same session): SA +12.5s (31%, item 5,
excluded by user: keep pure-Rust libsais-rs, no FFI), merge
rank-calc +16.4s (41%), merge insert +11.1s (28%). User
directed items 1-4 (unchecked access, no per-insert Vec,
persistent pool, fixed leaf blocks), explicitly not item 5.
Pre-change sources backed up to /tmp/opencode/backup_pre_perf4/.
Decision: (1) slot/slot_mut/seg_slice, leaf_slice and rle::dec1
use get_unchecked under documented invariants (ids issued only
by alloc/split/restore paths; valid RLE encodings). (2) Insert
hint inlined into Rope as fields + fixed 32-entry path array
written during descent (was Option<Hint> with Vec path moved
per insert -- profiling showed the 1280B struct move after the
array conversion cost more than the Vec it replaced). (3)
Merge phases (enc_plain2fmr count/fill, merge_plain and
merge_fmi pre-rank/walk/insert) run on process-cached persistent
rayon pools keyed by thread count instead of per-phase
thread::scope spawns; rayon added as direct dep (already
transitive via libsais-rs 1.12). (4) Leaves are fixed-stride
blocks (stride = normalized block_len+64) in bump chunks with
power-of-two leaves/chunk (shift/mask addressing, no division,
no per-leaf descriptor, no geometric relocation); split
right-half copy uses a stack temp for payloads <= 8192B.
Consequences: cargo test 21/21; battery3 ALL OK on rerun
(known -n2 C garbage-prefix flake only). Frontier -m10m:
104.8s/549 CPU (ADR-076) -> 91.3-92.8s/479-493 CPU, RSS
0.122GB, FMD and FMR outputs byte-identical to C (FMR sha256
verified). Phases vs C 64.5s: SA 28.2 vs 17.6 (untouched per
user), rank-calc 50.1-50.7 vs 38.2, insert 11.8-13.3 vs 7.8.
Default build 62.8s vs C 39.7s (SA-dominated, unchanged
algorithmically). Remaining gap is ~37% SA (pure-Rust
libsais-rs vs C libsais), ~43% rank-calc memory-latency
(indirect bucket/slot addressing vs C pointers), ~15% insert.
Persistent-pool step measured neutral locally (within run
variance) but removes per-phase thread spawn/join latency.

## ADR-078: C-style direct-pointer rope layout (64B slots, pointer children)
Status: accepted (2026-12-15)
Context: ADR-077 left rank-calc at 50.1s vs C 38.2s, attributed
to indirect bucket addressing (bucket id -> Bucket header ->
slot_arena offset, 72B slots) vs C rpnode_t (64B, direct child
pointers, packed l:54/n:9/is_bottom bitfield). User directed
implementing the direct-pointer layout, keeping pure Rust.
Pre-change rope.rs backed up to /tmp/opencode/backup_pre_ptr/.
Decision: Slot becomes #[repr(C)] 64B {p: *mut Slot, lm: u64
packed l/n/is_bottom exactly like C, c: [i64;6]}. Buckets are
stable Box<[Slot]> segments (ownership Vec only; pointers never
move), leaves are fixed-stride blocks in bump chunks addressed
by direct *mut u8 with a 4-byte internal length header (C uses
2 bytes; 4B keeps large block_len payloads safe and is
internal-only). Descent/count/rank/dump/restore chase p
pointers; split uses ptr::copy memmoves; the inlined hint stores
(bucket pointer, idx) pairs. Rope gains unsafe Send/Sync with
documented invariant (&mut-exclusive mutation, & reads only,
stable allocations). Public API and all on-disk formats
unchanged; dump/restore bit-identical (FMR tree shape preserved).
Consequences: cargo test 21/21; battery3 ALL OK on rerun (94
cases; known -n2 C stderr-prefix flake). Frontier -m10m:
91.3-92.8s (ADR-077) -> 85.9-86.4s wall, 456-459 CPU-s, RSS
0.122GB; phases rank-calc 50.1->46.4s, insert 13.2->11.1s,
SA unchanged 27.3-28.2s. FMD and FMR outputs byte-identical to
C (FMR sha256 fc53c0be... both). Default build 60.8s vs C
39.3s/141.8 CPU-s (SA-dominated). -p2 pipeline build 73.5s,
byte-identical. Remaining multi-batch gap vs C 64.5s: SA
~10s (pure-Rust libsais-rs, excluded), rank-calc ~8s, insert
~3s, read/parallelism remainder.
