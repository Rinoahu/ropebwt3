# Research: libsais GSA semantics (primary source: libsais.h + binary oracle)

- `libsais_gsa(T,SA,n,fs,freq)`: generalized SA of 0-separated strings,
  T[n-1] must be 0 (libsais.h:87-95). ropebwt3 calls it (and _omp) via
  sais-ss.c with fs=10000, freq=NULL, return value IGNORED.
- Verified empirically (312 random collections, original binary): SA
  order = suffixes truncated at their separator (inclusive), byte order
  0<1<..5, ties broken by position ascending. E.g. AAA/AA/A SA =
  [3,6,8, 2,5,7, 1,4,0].
- `libsais_gsa` returns -1 if any string is empty (leading 0 with n>1,
  or consecutive 0s); SA is left partially written. ropebwt3 ignores the
  return and converts SA[i] to BWT bytes: with a fresh zeroed malloc the
  result is an all-`T[n-1]` (=0) BWT. Rust replicates the zero-SA result.
  n=1,T=[0] succeeds.
- Rust replacement (sais.rs): transform separators to unique ranks
  sep_j = j (0-based, increasing with string index), symbols 1..5 to
  m..m+4; ordinary SA of the transformed integer string then yields the
  GSA order: equal suffixes are decided by the unique separator, which
  orders exactly as position-ascending. Proof sketch in sais.rs comments.
- Single-string `libsais()` (dawg.c bwtl): standard SA, end-of-string
  sentinel smallest; Rust appends rank-0 sentinel and drops its position.
- Traps: OpenMP vs serial libsais give identical SA (only speed);
  32/64-bit dispatch in sais-ss.c is by len+10000 >= INT32_MAX and does
  not affect results; fs=10000 workspace only affects capacity.
