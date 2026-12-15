import json

R = json.load(open("/tmp/opencode/benchwork/results.json"))

def bar(v, vmax, width=34):
    n = int(round(width * v / vmax)) if vmax > 0 else 0
    return "█" * max(n, 1) if v > 0 else ""

print("="*100)
print("CORRECTNESS (byte-identical outputs, orig-built index used for search commands)")
print("="*100)
hdr = f"{'dataset':<10} {'build FMD':<11} {'ssa':<7} {'mem':<7} {'sw':<7} {'sw -p7':<8}"
print(hdr); print("-"*len(hdr))
for d, e in R.items():
    print(f"{d:<10} {str(e['build_identical']):<11} {str(e['ssa_identical']):<7} {str(e['mem_identical']):<7} {str(e['sw_identical']):<7} {str(e['swp_identical']):<8}")

print()
print("="*100)
print("TIMING — median wall seconds (build: S=5 runs, M/L=3; mem/ssa: 5/3; sw: 3)")
print("="*100)
for cmd in ["build_fmd", "ssa", "mem", "sw"]:
    print(f"\n-- {cmd} --")
    hdr = f"{'dataset':<10} {'orig(s)':>9} {'rust(s)':>9} {'rust/orig':>10}  orig bar / rust bar (scaled to max in group)"
    print(hdr); print("-"*len(hdr))
    vmax = max(max(e[cmd]["orig"]["median_s"], e[cmd]["rust"]["median_s"]) for e in R.values())
    for d, e in R.items():
        o = e[cmd]["orig"]["median_s"]; r = e[cmd]["rust"]["median_s"]
        print(f"{d:<10} {o:>9.3f} {r:>9.3f} {r/o:>9.2f}x  {bar(o,vmax,30)} {o:.2f}s")
        print(f"{'':<10} {'':>9} {'':>9} {'':>10}  {bar(r,vmax,30)} {r:.2f}s")

print()
print("="*100)
print("PEAK RSS — median MB (/usr/bin/time -v Maximum resident set size)")
print("="*100)
for cmd in ["build_fmd", "mem", "sw", "ssa"]:
    print(f"\n-- {cmd} --")
    hdr = f"{'dataset':<10} {'orig(MB)':>10} {'rust(MB)':>10} {'rust/orig':>10}"
    print(hdr); print("-"*len(hdr))
    vmax = max(max(e[cmd]["orig"]["median_rss_mb"], e[cmd]["rust"]["median_rss_mb"]) for e in R.values())
    for d, e in R.items():
        o = e[cmd]["orig"]["median_rss_mb"]; r = e[cmd]["rust"]["median_rss_mb"]
        print(f"{d:<10} {o:>10.1f} {r:>10.1f} {r/o:>9.2f}x  {bar(o,vmax,26)} orig")
        print(f"{'':<10} {'':>10} {'':>10} {'':>10}  {bar(r,vmax,26)} rust")

print()
print("="*100)
print("SCALING — build FMD time vs input size (median s, log-ish bar per dataset)")
print("="*100)
for who in ["orig", "rust"]:
    print(f"{who}:")
    vmax = max(e["build_fmd"][who]["median_s"] for e in R.values())
    for d, e in R.items():
        v = e["build_fmd"][who]["median_s"]
        print(f"  {d:<10} {bar(v, vmax, 44)} {v:.2f}s")
print()
print("SUMMARY RATIOS (rust/orig, <1 = rust faster)")
for cmd in ["build_fmd", "ssa", "mem", "sw"]:
    row = "  ".join(f"{d}={e[cmd]['rust']['median_s']/e[cmd]['orig']['median_s']:.2f}x" for d, e in R.items())
    print(f"  {cmd:<10} {row}")
