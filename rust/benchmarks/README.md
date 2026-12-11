# Benchmarks — C original vs Rust rewrite

Method: datasets S=6×300kb, M=6×900kb, L=12×1.5Mb random genomes
(both strands indexed, 3.6Mb/10.8Mb/36Mb symbols); queries = 200×1kb
substrings with 2% mutations. Timing: median wall time via
`/usr/bin/time -v` (build S×5, M/L×3 runs; mem×5, sw/ssa×3), peak RSS
from the same wrapper. `mem`/`sw` use `-t4` and an original-built FMD
index (cross-compatibility); correctness = byte-identical outputs.

Headline (full tables in report.txt, raw data in results.json):
build 1.44–1.66× slower (SA-bound: libsais-rs omp 0.55s vs C OpenMP
0.33s at 10.8M symbols), ssa 0.21–0.25× (4–4.8× faster, perm-based
interleaved walks; RSS higher from the u32 perm array), mem
1.20–1.60× slower, sw 1.10–1.21× slower; peak RSS comparable or
lower except ssa.

Reproduce: `python3 bench_final.py && python3 render_bench.py`
(adjust binary paths at the top of bench_final.py).
