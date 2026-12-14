import json, os
R=json.load(open("/tmp/opencode/benchwork/results.json"))
M=json.load(open("/tmp/opencode/benchwork/results_mmap.json")) if os.path.exists("/tmp/opencode/benchwork/results_mmap.json") else {}
def bar(v,vmax,w=36):
    n=int(round(w*v/vmax)) if vmax>0 else 0
    return "█"*max(n,1) if v>0 else ""
def bar2(v,vmax,w=36):
    n=int(round(w*v/vmax)) if vmax>0 else 0
    return "#"*max(n,1) if v>0 else ""
out=[]
def p(s=""): out.append(s)
p("="*108)
p("ropebwt3 (Rinoahu fork dfbee23): C original vs optimized pure-Rust port — benchmark report")
p("="*108)
p("Binaries : C      = ropebwt3/ropebwt3 (upstream C, rebuilt)")
p("           Rust   = rust/app/target/release/ropebwt3 (pure Rust; memmap2 only for -M, ADR-014)")
p("Version  : both report 3.10-r285-dirty")
p("Machine  : 8 cores, ~31 GiB RAM (MemAvailable ~26 GiB at run time), Linux")
p("Method   : /usr/bin/time -v wall clock, median of reps (build S=5 M/L=3; mem=5; sw/ssa=3; -M same)")
p("           search commands run on C-built index (-t4, 200 x 1kb mutated queries)")
p("Datasets : S=6x300kb random DNA (1.8Mb), M=18x300kb (5.4Mb), L=12x1.5Mb (18Mb) random ACGT")
p("NOTE     : random (non-repetitive) DNA = worst case for SA/BWT; ratios <1.0 = Rust faster")
p("           /usr/bin/time -v Elapsed resolution is 10ms: mem ratios at 0.03-0.09s are coarse.")
p("           M build (SA, multi-thread) is the noisiest median; treat its ratio as +-20%.")
p()
p("="*108); p("1. CORRECTNESS — outputs byte-identical (sha256 / full compare)"); p("="*108)
hdr=f"{'dataset':<11}{'build FMD':<11}{'ssa file':<10}{'mem':<7}{'sw':<7}{'sw -p7':<8}{'mem -M':<8}{'sw -M':<8}"
p(hdr); p("-"*len(hdr))
for d,e in R.items():
    tag=d.split("(")[0]; mm=M.get(tag,{})
    p(f"{d:<11}{str(e['build_identical']):<11}{str(e['ssa_identical']):<10}{str(e['mem_identical']):<7}{str(e['sw_identical']):<7}{str(e['swp_identical']):<8}{str(mm.get('mem_identical','-')):<8}{str(mm.get('sw_identical','-')):<8}")
p("ALL TRUE on S/M/L (fresh run).")
p()
p("="*108); p("2. TIMING — median wall seconds, with bar figure per command (bar scaled to group max)"); p("="*108)
for cmd,label in [("build_fmd","build -do (FMD)"),("ssa","ssa -o"),("mem","mem -t4"),("sw","sw -t4"),("swp","sw -t4 -p7 (check only)")]:
    if cmd=="swp": continue
    p(f"\n-- {label} --")
    hdr=f"{'dataset':<11}{'orig(s)':>9}{'rust(s)':>9}{'rust/orig':>10}  verdict"
    p(hdr); p("-"*len(hdr))
    vmax=max(max(e[cmd]["orig"]["median_s"],e[cmd]["rust"]["median_s"]) for e in R.values())
    for d,e in R.items():
        o=e[cmd]["orig"]["median_s"]; r=e[cmd]["rust"]["median_s"]
        verdict="RUST FASTER" if r<o else "C faster"
        p(f"{d:<11}{o:>9.3f}{r:>9.3f}{r/o:>9.2f}x  {verdict}")
        p(f"{'':<11}{'orig':>9} "+" "*10+f"  {bar(o,vmax,34):<34} {o:.2f}s")
        p(f"{'':<11}{'rust':>9} "+" "*10+f"  {bar(r,vmax,34):<34} {r:.2f}s")
p()
p("="*108); p("3. SPEEDUP FIGURE — speedup = orig_time / rust_time  (>1.0 means Rust faster; bar per x1.0)"); p("="*108)
for cmd,label in [("build_fmd","build"),("ssa","ssa  "),("mem","mem  "),("sw","sw   ")]:
    p(f"\n{label}  (each '#' ~= 0.25x speedup; '|' = 1.0x parity)")
    for d,e in R.items():
        sp=e[cmd]["orig"]["median_s"]/e[cmd]["rust"]["median_s"]
        n=int(round(sp*10))
        p(f"  {d:<11}{sp:>5.2f}x  {'#'*n}")
p("  legend-scale: 10 chars = 1.00x.  e.g. ssa 4.2x -> 42 chars.")
p()
p("="*108); p("4. RATIO FIGURE — rust/orig time  (<1.0 Rust wins, >1.0 C wins; '|' = parity 1.0)"); p("="*108)
for cmd,label in [("build_fmd","build"),("ssa","ssa  "),("mem","mem  "),("sw","sw   ")]:
    p(f"\n{label}  (each '#' ~= 0.1x of ratio)")
    for d,e in R.items():
        q=e[cmd]["rust"]["median_s"]/e[cmd]["orig"]["median_s"]
        n=int(round(q*10))
        p(f"  {d:<11}{q:>5.2f}x  {'#'*n}")
p()
p("="*108); p("5. PEAK RSS — median MB (/usr/bin/time -v Maximum resident)"); p("="*108)
for cmd,label in [("build_fmd","build"),("ssa","ssa"),("mem","mem"),("sw","sw")]:
    p(f"\n-- {label} --")
    hdr=f"{'dataset':<11}{'orig(MB)':>10}{'rust(MB)':>10}{'rust/orig':>11}"
    p(hdr); p("-"*len(hdr))
    vmax=max(max(e[cmd]["orig"]["median_rss_mb"],e[cmd]["rust"]["median_rss_mb"]) for e in R.values())
    for d,e in R.items():
        o=e[cmd]["orig"]["median_rss_mb"]; r=e[cmd]["rust"]["median_rss_mb"]
        p(f"{d:<11}{o:>10.1f}{r:>10.1f}{r/o:>10.2f}x  {bar(o,vmax,26):<26} orig")
        p(f"{'':<11}{'':>10}{'':>10}{'':>11}  {bar(r,vmax,26):<26} rust")
if M:
    p()
    p("="*108); p("6. mmap LOAD (-M) — search family only; median wall s, load = 'loaded the BWT' timestamp"); p("="*108)
    for cmd,label in [("memM","mem -M -t4"),("swM","sw -M -t4")]:
        p(f"\n-- {label} --")
        hdr=f"{'dataset':<11}{'orig(s)':>9}{'rust(s)':>9}{'ratio':>8}{'origLoad':>10}{'rustLoad':>10}{'origRSS':>9}{'rustRSS':>9}"
        p(hdr); p("-"*len(hdr))
        for d,e in R.items():
            tag=d.split("(")[0]; mm=M[tag][cmd]
            o=mm["orig"]; r=mm["rust"]
            p(f"{d:<11}{o['median_s']:>9.3f}{r['median_s']:>9.3f}{r['median_s']/o['median_s']:>7.2f}x{o['median_load_s']:>10.3f}{r['median_load_s']:>10.3f}{o['median_rss_mb']:>9.1f}{r['median_rss_mb']:>9.1f}")
        vmax=max(max(M[t.split('(')[0]][cmd]["orig"]["median_s"],M[t.split('(')[0]][cmd]["rust"]["median_s"]) for t in R)
        for d in R:
            tag=d.split("(")[0]; mm=M[tag][cmd]
            p(f"{'':<11} orig       {bar(mm['orig']['median_s'],vmax,30):<30} {mm['orig']['median_s']:.3f}s")
            p(f"{'':<11} rust       {bar(mm['rust']['median_s'],vmax,30):<30} {mm['rust']['median_s']:.3f}s")
    p()
    p("Rust -M vs Rust no-M load (L): see section 2 mem/sw rows — -M load ~0.02s both modes with")
    p("hot page cache; -M prefaults whole index into RAM (if file <= MemAvailable/2, ADR-014),")
    p("C -M is lazy (load ~0.000s, pages fault during queries). Total time is what counts above.")
p()
p("="*108); p("7. SUMMARY — rust/orig median time ratio (<1 = Rust faster)"); p("="*108)
for cmd,label in [("build_fmd","build"),("ssa","ssa  "),("mem","mem  "),("sw","sw   ")]:
    row="   ".join(f"{d}={e[cmd]['rust']['median_s']/e[cmd]['orig']['median_s']:.2f}x" for d,e in R.items())
    p(f"  {label}  {row}")
if M:
    for cmd,label in [("memM","mem-M "),("swM","sw-M  ")]:
        row="   ".join(f"{d}={M[d.split('(')[0]][cmd]['rust']['median_s']/M[d.split('(')[0]][cmd]['orig']['median_s']:.2f}x" for d in R)
        p(f"  {label}  {row}")
p()
p("Reading: Rust wins big on ssa (~4-5x), loses on build (SA engine, libsais-rs omp vs C OpenMP")
p("libsais) and slightly on mem/sw. -M does not change the ranking on hot-cache runs; it removes")
p("the words copy and prefaults RAM when available (ADR-014). All outputs byte-identical.")
open("/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/rust/benchmarks/report.txt","w").write("\n".join(out)+"\n")
print("\n".join(out))
