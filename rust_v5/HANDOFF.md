# HANDOFF — ropebwt3 Rust port

State: pure-Rust binary complete at `rust/app` (build:
`cargo build --release --manifest-path rust/app/Cargo.toml` → binary
`ropebwt3`, version string `3.10-r285-dirty`).

Proof (all passing at handoff):
- Differential replay vs C original (exit code incl. signals, stdout,
  output files byte-compared, stderr with timestamps normalized):
  rust/app-cases/{smoke,battery2,battery3,battery4}.py — 39 + ~90 +
  ~110 + 314 cases.
- 5.4 Mb corpus: build FMD/FMR, ssa, mem, sw, sw -p7 byte-identical.
  Optimized (fast-anything loop): build 0.88s vs C 0.59s (SA-bound),
  ssa 0.24s vs C 0.97s (~4x faster), mem 0.06s vs C 0.05s, sw 0.64s
  vs C 0.58s (medians at M; see benchmarks/report.txt).
- `cargo test` (SA tie-break, GSA failure, RLE insert vs reference),
  `cargo clippy --release` clean, `cargo fmt` applied. Search `-M` uses memmap2 with RAM-gated
  prefault (ADR-014). Memory (ADR-015): no blk_index, direct-to-words
  load, -C-sized rank cache, bounded sub-batches — at 200M symbols
  sw RSS 175MB vs C 195MB, mem 132MB vs C 131MB. Repetitive-DB search
  streams results through a bounded ordered pipeline (ADR-016):
  5000-query repetitive sw RSS 57MB vs C 624MB; outputs identical.

Read next: DECISIONS.md (ADR-001..027), MAP.md (units + divergences),
GLOSSARY.md (fork quirks), research/* (format layouts, libsais GSA
semantics, khashl/ksort). Skill to load if continuing:
rust-anything (whole-app) — note ADR-003: no bridge/front-door was used;
the app was rewritten directly and lifted in place.

Open follow-ups (optional): SA-IS threading/tuning for build (libsais-rs
omp is current), reshape pass. mmap FMD load: done (ADR-014).
Do not change recorded behavior without re-running rust/app-cases/.
`sw2` (minidp+ksw2, ADR-017/018) is the minimap2-style DP (SSE kernel,
parity with minimap2 on long reads); legacy BWA-SW DP lives in
bwa_sw_legacy.rs and still backs `sw` (renamed, not removed).
