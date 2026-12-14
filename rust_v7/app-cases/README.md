# Differential replay corpus (ADR-008 oracle)

These scripts run both binaries (C original at repo root `../ropebwt3`,
Rust at `../rust/app/target/debug/ropebwt3`) on identical inputs in
separate temp dirs and byte-compare: exit code (incl. signals), stdout,
all files written, and stderr with only the numeric `[M::func::t*cpu]`
and trailer `Real time/CPU/Peak RSS` fields normalized.

- `difftest.py` — harness (`compare(name,args,files,stdin[,sort_err])`).
- `smoke.py` — usages, all build formats, RB2/RLO/RCLO, empty-input edges.
- `battery2.py` — mem/sw/hapdiv/suffix/get/stat/kount/ssa on an
  original-built index (FMD+FMR, SSA+len.gz sidecars), fork `sw -p` modes.
- `battery3.py` — build variants (-m batches, -l/-n shapes, pipeline -p,
  -i append/convert, -S snapshots incl. crash paths, gz/FASTQ, merge,
  BRE-as-index, --dbg-* outputs, missing-file crashes).
- `battery4.py` — 60-seed randomized fuzzer (refs with empties/duplicates,
  random query/command parameters). Excludes `-m` batching combined with
  empty refs: the C original hangs in its rope iterator there (see
  rust/MAP.md "known divergences").

Run: `cargo build --manifest-path ../rust/app/Cargo.toml` then
`python3 battery2.py` etc. (adjust binary paths in difftest.py).
