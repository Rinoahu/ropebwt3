# Research: binary formats, khashl, ksort (primary sources: local C files)

Formats (all multi-byte fields little-endian on x86-64; Rust writes LE explicitly):
- FMR `RB\2`+so + 6×(i32 max_nodes, i32 block_len, recursive bucket dump:
  u8 is_bottom, i16 n, leaves = i64 c[6] + u16 payload_len + 43+3 RLE payload).
  rope.c:265-330, mrope.c:152-177, rle.h:35-75.
- FMD `RLD\3` + u32 (asize<<16|sbits) + u64 0 + u64 n_bytes + u64 n_frames +
  6×u64 marginals + u64 data words (8-word small blocks; header word(s) carry
  PREVIOUS block counts in u16/u32/u64 by delta thresholds 0x4000/0x40000000;
  MSB-first delta-coded runs, 3-bit symbols; terminal empty block) +
  frames [word_index, 6 cumulative]. rld0.c:107-243.
- SSA `SSA\1` + u32 ss,ms + u64 m,n_ssa + r2i[m] + ssa[n_ssa]. ssa.c:198-241.
- BRE `BRE\1` + 4×u8 + u64le asize,l_aux + aux + LE (sym,run) records split
  at 2^(8*b_per_run)-1 + (0,0) sentinel + 3×u64le footer. bre.c.
- Plain BWT text: "$ACGTN" expanded + '\n' (mr_print_bwt).

khashl-km (r26): open addressing, linear probe, h2b = hash*2654435769 >> (32-bits),
75% load (cap/2+cap/4), resize with cuckoo-kick rehash, kh_foreach = bucket
index ascending. Hashes: kh_hash_uint64 = splitmix64 finalizer truncated to
u32; kh_hash_uint32 = murmur finalizer. Only sw_candset (set of cells keyed
(lo,hi), hash = h(lo)+h(hi)) has observable bucket-index tie-breaks; sw_deg
map iteration is order-irrelevant; rank cache is output-transparent.
Rust emulates khashl for candset (ADR-007).

ksort: heapup/heapdown/heapsort/ksmall macro templates (ksort.h). Observable:
sw heap (reverse_lt a>b → descending sort, min-heap maintenance), ssa_multi
heap (lt = interval width), peaks heapsort (unique keys → any descending
sort identical), ks_ksmall for max_min_sc threshold value (quickselect
returns the kk-th element value; array mutation unobservable afterwards).
