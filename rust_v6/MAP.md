# MAP — ropebwt3 fork → pure Rust port

Goal: standalone Rust binary byte-identical to C ropebwt3 @ dfbee23
(Rinoahu fork of lh3/ropebwt3; version `3.10-r285-dirty`). Decisions in
DECISIONS.md (ADR-001..010), terms in GLOSSARY.md, evidence in research/.

## Fork delta (vs upstream lh3/ropebwt3 HEAD b408339)
Only commit dfbee23 differs: `bwa-sw.c` local-mode multi-hit peaks +
SSA allocation/dedup, `search.c` write_paf one-line-per-reference.
Everything else is upstream r285.

## Units (all done; proof = differential replay, rust/app-cases/)
- [x] `sais` — generalized SA via libsais-rs (verified vs C libsais
  300 GSA + 200 single cases) with prefix-doubling fallback; exact
  libsais_gsa failure-path SA simulation (serial + OpenMP blocks).
- [x] `ketopt` — argv permutation parser, byte-identical semantics.
- [x] `misc/log` — verbose=3, realtime/cputime/peakrss, [M::] lines,
  parse_num, stdout freopen sink, assert/segv emulation.
- [x] `io` — gz-transparent FASTX/LINE readers (kseq semantics), nt6
  (identity on codes 1..5), revcomp, .sid reader.
- [x] `rle` — 43+3 leaf codec, byte-splice insert with run cache,
  split/rank (unit-tested vs reference logical insert).
- [x] `rope` — B+-tree insert/split/rank/iter/dump-restore (FMR bytes),
  ROPE_MAX_DEPTH assert emulation.
- [x] `mrope` — 6 ropes, rank2a, mr_insert_multi (RB2/RLO/RCLO, serial
  replay of the threaded algorithm incl. its log line), dump/restore.
- [x] `rld0` — FMD encoder (canonical bytes) + locate/rank port, BRE fallback.
- [x] `bre` — BRE writer/reader.
- [x] `fm_index` — conversions, merge (plain+fmi), extend, SMEM TG/ORI
  (incl. len>INT32_MAX asserts), retrieve (empty-seq segfault emulation),
  load_all sidecars, get_r.
- [x] `ssa` — generation, dump/restore, point/multi locate (heap emulation).
- [x] `khashl` — open-addressing emulation for candset tie-breaks.
- [x] `dawg` — query BWT-light + DAWG (node ids), linear DAWG.
- [x] `bwa_sw` — DP core, backtrack/CIGAR/CS, fork peak/dedup/post-loop
  pos logic, ks_heapsort bug ported literally, hapdiv anno.
- [x] `search` — main_search CLI, deterministic-order batches (-t threads),
  mem/sw/hapdiv writers incl. fork write_paf, --all-e2e, --gap/--cov/--gap-seq.
- [x] `build` — batches, sais path, RB2 path, pipeline semantics (-p),
  -i/-S/-o (incl. freopen-failure and fclose(NULL) crash emulation),
  output formats PLAIN/FMD/FMR/BRE/TREE.
- [x] `main` — dispatch, usage texts, exit-code masking, merge/get/suffix/
  fa2line/fa2kmer/plain2fmd/kount/stat/ssa/version.
- [x] `lift` — fallback-free binary in rust/app (no unit-crate bridge was
  used, per ADR-003); replay evidence in rust/app-cases/ (smoke 39,
  battery2 ~90, battery3 ~110, battery4 fuzzer 314 cases, all passing;
  plus 5.4Mb-scale build/mem/sw byte-identical).

## Known divergences (ADR-010)
- C non-termination: empty strings split across multiple build batches
  make C's rope iterator loop forever at output; Rust terminates.
- Corrupt/truncated index files: C reads unchecked (garbage/crash
  depending on heap state); Rust zero-pads reads or errors cleanly.
- Pipeline (-p) progress-log interleave order is scheduling-dependent
  in C; Rust logs sequentially per batch (same lines, normalized
  timestamps; replay compares sorted for multi-batch pipeline cases).
- Empty-string GSA failure with a reused non-zero SA malloc chunk:
  C output depends on heap contents; Rust reproduces the fresh-zero
  buffer + LMS-gather writes (matches all observed C runs).

## Out of scope
- rb3tools.js, tex/ paper sources.
- Windows timing paths (misc.c WIN32 branch) — Linux getrusage.
- Terabase-scale tuning (ADR-004): build is ~3.4x slower than C at
  10M symbols (2.0s vs 0.6s), mem/sw comparable.
