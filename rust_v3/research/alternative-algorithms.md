# Alternative algorithms — assessment (2026-12-10)

Question: which algorithms in the Rust port can be replaced by faster
alternatives, researched against papers/code, under the constraint that
outputs must stay byte-identical to C ropebwt3 (dfbee23)?

## Measured SA-construction landscape (10.8M-symbol batch, this machine)
| constructor | time | notes |
|---|---|---|
| C libsais OpenMP (in original) | ~0.33s | phase inside C build; ST ~0.58s |
| libsais-rs omp (current Rust) | 0.55s | flat vs threads (2T/4T/8T ≈ same) |
| divsufsort-rs | 0.99s | pure-Rust divsufsort port |
| caps-sa | 1.32–1.43s | parallel sample sort (paper: scalable) |
| sais-rs (nightly-only) | 2.13s | RUSTC_BOOTSTRAP needed to build |
| own SA-IS (u32) | 3.5s | correct (exhaustive+random tests), cache-hostile final induced sort |
| C libsais published ST/MT | 98–149 / 100–315 MB/s | github.com/IlyaGrebnov/libsais Benchmarks.md |

SA-IS transformed suffixes are all distinct (unique separators), so any
correct SA engine gives the identical SA/BWT — engine choice is purely
speed. Only FFI to C libsais (libsais-sys) is proven at C speed today;
pure-Rust options are all slower. grlBWT (CPM 2022, Diaz-Dominguez &
Navarro: SA-IS + grammar/run compression, 3.7x vs compressed baseline,
linear expected) and bigbwt/r-pfbwt (prefix-free parsing; r-pfbwt 2x
faster and 2.3x less memory than bigbwt at 264GB, PMC11328891) win only
on highly repetitive collections and are C++-only (no Rust crates);
they also cannot reproduce FMR rope shape (canonical formats only).

## Per-component verdicts
- build SA: replaceable only via FFI (parity) or a tuned u8 SA-IS
  (research-grade effort). PFP/grlBWT viable for FMD-only output on
  repetitive data; regresses on random data.
- FM rank: block index + occ cache already near C; mmap load (memmap2,
  docs.rs: Sync+Send) removes load gap. FMR search is 4x slower than
  FMD search in Rust (0.19s vs 0.05s mem) — flatten FMR->FMD at load
  for search commands is the biggest remaining mem/sw win.
- SMEM (mem): Gagie TG is O(m); MONI/r-index matching statistics are
  O(m) on repetitive data but probabilistic and a different index —
  output-set risk, not viable under byte-identical constraint.
- SW DAWG DP: fork peak/dedup semantics lock the algorithm; bit-parallel
  alternatives change hits/ties. Micro-opts only.
- SSA generation: O(n) perm walks already optimal-order; interleaving
  hides latency. No better asymptotic alternative.
- Rope insert/merge: FMR byte shape is history-defined; bulk-load would
  change bytes. Canonical formats already bypass rope via direct FMD.
- kount/hapdiv: output order/semantics locked; micro-opts only.

## Pure-Rust-only re-audit (no FFI) — measured SA engines, 10.8M symbols
| engine | time | verdict |
|---|---|---|
| libsais-rs omp (current) | 0.55s | fastest pure-Rust available; flat vs threads |
| divsufsort-rs | 0.99s | slower |
| caps-sa / sufr (CaPS-SA ports) | 1.3–1.5s | slower |
| sais-rs (nightly feature) | 2.13s | slower + unstable feature |
| small-bwt (small-space BWT) | 7.0s | O(n log n loglog n), educational |
| sa-is crate | panics on this input | not viable |
| own SA-IS (u32) | 3.5s | correct; needs u8/in-place tuning project |
| C libsais omp (reference only, FFI — excluded) | 0.33s | not usable under pure-Rust constraint |

Remaining pure-Rust wins identified: (1) flatten FMR->FMD at load for
search (Rust mem on FMR 0.19s vs FMD 0.05s; C nearly equal) — possible,
identical outputs; (2) chunked parallel SA + plain BWT merge for
canonical-format builds — estimated ~0.65–0.75s total, still not below
C's 0.57s, high complexity; (3) tuned u8 SA-IS — potentially ~0.4s SA
phase, research-grade effort. SMEM/SW-DP/rope-shape replacements remain
output-locked (see above).

Sources: libsais Benchmarks.md (github.com/IlyaGrebnov/libsais);
Diaz-Dominguez & Navarro CPM 2022 (grlBWT, drops.dagstuhl.de
10.4230/LIPIcs.CPM.2022.29); Oliva et al. 2023 r-pfbwt (PMC11328891);
Boucher et al. 2019 PFP (10.1186/s13015-019-0148-5); Kuhnle et al. 2020
bigbwt (PMC7185338); MONI (PMC8892979); Gagie 2024 long MEMs
(PMC11348826); Li 2014 ropebwt2 (10.1093/bioinformatics/btu403);
Li 2024 ropebwt3 (10.1093/bioinformatics/btae717); pSAIS (10.1007/
s11227-018-2395-5); caps-sa (PMC11056320); memmap2 docs (docs.rs).
