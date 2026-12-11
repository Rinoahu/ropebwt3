# Glossary — C terms → Rust names

Alphabet everywhere: 6 symbols `0=$, 1=A, 2=C, 3=G, 4=T, 5=N`
(`RB3_ASIZE=6`). Complement of 1..4 is `5-c`; 0 and 5 fixed.

| C term | Meaning | Rust |
|---|---|---|
| `rb3_fmi_t` | FM-index facade (FMD xor FMR + acc[7] + optional ssa/sid) | `Fmi` enum/dispatch in `fm_index.rs` |
| `rld_t` (FMD) | delta-encoded RLE BWT, `RLD\3` | `Rld`/`RldEnc` in `rld0.rs` |
| `mrope_t` (FMR) | six rope B+-trees partitioned by BWT bucket, `RB\2` | `MRope` in `mrope.rs` |
| `rope_t`/`rpnode_t` | one B+-tree; bucket = array of nodes, slot0 metadata | `Rope`/`Bucket`/`Node` in `rope.rs` |
| RLE leaf block | `u16` payload len + "43+3" runs | `Leaf` runs in `rle.rs` (payload encoded on dump) |
| `acc[7]` | cumulative symbol counts, acc[6]=total | `acc: [i64;7]` |
| `rb3_sai_t` | bidirectional interval {x[0],x[1],size,info} | `Sai` |
| SMEM (TG) | Gagie SMEM via `smem1_TG` jumps | `smem_tg` in `fm_index.rs` |
| SMEM (ORI) | original Li SMEM | `smem_ori` |
| `rb3_ssa_t` | sampled SA (`SSA\1`): r2i[m], ssa[n_ssa] packed `(dist<<ms)\|sid` | `Ssa` in `ssa.rs` |
| `rb3_sid_t` | `.len.gz` sidecar: names+lengths per reference seq | `Sid` in `io.rs` |
| DAWG | query DAWG over query-BWT SA intervals (`dawg.c`) | `Dawg` in `dawg.rs` |
| `rb3_bwtl_t` | lightweight packed 2-bit BWT of the query | `Bwtl` |
| `sw_cell_t` | DP cell in flat `n_node*n_best` matrix | `SwCell` in `bwa_sw.rs` |
| candset | khashl set of cells keyed by (lo,hi) | `CandSet` (khashl emulation) |
| `ketopt` | getopt_long clone with permutation | `ketopt.rs` (argv mutated identically) |
| `kstring_t` | growable byte string | `Vec<u8>` (`KString` alias helpers) |
| `rb3_seqio_t` | FASTX/LINE reader over gz-transparent stream | `SeqIo` in `io.rs` |
| `mr_insert_multi` | ropebwt2 column insertion (build -2/-s/-r) | `mr_insert_multi` in `mrope.rs` |
| `rb3_build_sais` | batch GSA→BWT via libsais (ret ignored!) | `build_sais` in `sais.rs` |
| fork peak | local-mode DAWG-cell peak with max_anc/max_desc | literal port in `bwa_sw.rs::sw_backtrack` |

## Fork quirks (dfbee23) that must survive
- Peak predicate: `!flt && H_from==H && H>=min_sc && (e2e_drop<0 || H0-H<=e2e_drop) && max_anc<=H && max_desc<=H`; sort packed `(H<<32\|pos)` descending.
- Forward anc pass i asc (pc bounds-checked, assignment), backward desc pass i desc but j asc (no pc check) — asymmetry intentional.
- Dedup: overlap of `[qoff[0], +qlen)` > 0.5*min(qlen) AND (shared sid>>1 among truncated pos lists | interval overlap when no SSA); ssa-but-empty pos ⇒ never dup.
- `write_paf`: one full PAF line per distinct `sid>>1` (first wins), no ap/aq tag; no-sid branch always strand `+`.
- Two-stage pos truncation (in-loop budget + post-loop rest budget; E2E exhausted hits still get 1 pos; default limit `lim=max(1000, acc[1]/2)`).
