import hashlib, json, os, random, re, statistics, subprocess, sys, time

ORIG = "/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/ropebwt3"
RUST = "/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/rust/app/target/release/ropebwt3"
WORK = "/tmp/opencode/benchwork"
os.makedirs(WORK, exist_ok=True)

def gen_dataset(name, n_genomes, genome_len, seed):
    path = f"{WORK}/{name}.fa"
    if os.path.exists(path):
        return path
    rng = random.Random(seed)
    refs = []
    with open(path, "w") as f:
        for i in range(n_genomes):
            s = "".join(rng.choice("ACGT") for _ in range(genome_len))
            refs.append((f"g{i}", s))
            f.write(f">{f'g{i}'}\n{s}\n")
    # queries: 200 mutated 1kb substrings
    qpath = f"{WORK}/{name}.q.fa"
    with open(qpath, "w") as f:
        for qi in range(200):
            g = rng.choice(refs)[1]
            a = rng.randint(0, len(g) - 2000)
            q = list(g[a:a+1000])
            for _ in range(20):
                q[rng.randrange(len(q))] = rng.choice("ACGT")
            f.write(f">q{qi}\n{''.join(q)}\n")
    return path

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1<<20), b""):
            h.update(chunk)
    return h.hexdigest()

def run_timed(binary, args, stdout_path):
    """Run under /usr/bin/time -v; return (wall_s, maxrss_mb). stdout redirected to file (or DEVNULL)."""
    out = open(stdout_path, "wb") if stdout_path else subprocess.DEVNULL
    try:
        r = subprocess.run(["/usr/bin/time", "-v", binary] + args,
                           stdout=out, stderr=subprocess.PIPE, text=True, timeout=1800)
    finally:
        if stdout_path: out.close()
    err = r.stderr
    m = re.search(r"Elapsed \(wall clock\) time.*?: (?:(\d+):)?([\d.]+)", err)
    wall = float(m.group(2)) + (60*float(m.group(1)) if m.group(1) else 0)
    m2 = re.search(r"Maximum resident set size \(kbytes\): (\d+)", err)
    rss_mb = int(m2.group(1))/1024.0 if m2 else float("nan")
    return r.returncode, wall, rss_mb

def bench(label, binary, args, reps, stdout_path):
    walls, rss = [], []
    for _ in range(reps):
        rc, w, r = run_timed(binary, args, stdout_path)
        assert rc == 0, (label, binary, args, rc)
        walls.append(w); rss.append(r)
    return {"median_s": statistics.median(walls), "min_s": min(walls),
            "median_rss_mb": statistics.median(rss), "runs_s": walls}

results = {}
datasets = {
    "S(1.8Mb)": gen_dataset("S", 6, 300_000, 101),
    "M(5.4Mb)": "/tmp/opencode/big.fa",
    "L(18Mb)": gen_dataset("L", 12, 1_500_000, 202),
}
# ensure M queries exist (bigq from earlier session; regenerate if missing semantics differ, still fine both sides same file)
idx_paths = {}
for dname, fasta in datasets.items():
    tag = dname.split("(")[0]
    print(f"== dataset {dname} {fasta} ==", flush=True)
    entry = {"fasta_bytes": os.path.getsize(fasta)}
    # build FMD: correctness hash first
    for who, binary in [("orig", ORIG), ("rust", RUST)]:
        out = f"{WORK}/{tag}.{who}.fmd"
        rc, w, r = run_timed(binary, ["build", "-do", out, fasta], None)
        assert rc == 0
        entry[f"build_fmd_{who}_check"] = (w, r)
        entry[f"hash_{who}"] = sha256(out)
    entry["build_identical"] = entry["hash_orig"] == entry["hash_rust"]
    print("build identical:", entry["build_identical"], flush=True)
    idx_paths[tag] = f"{WORK}/{tag}.orig.fmd"
    # ssa sidecar on orig-built index (same file for both: cross-compat)
    for who, binary in [("orig", ORIG), ("rust", RUST)]:
        out = f"{WORK}/{tag}.{who}.ssa"
        rc, w, r = run_timed(binary, ["ssa", "-o", out, idx_paths[tag]], None)
        assert rc == 0
        entry.setdefault(f"ssa_hash_{who}", sha256(out))
    entry["ssa_identical"] = entry["ssa_hash_orig"] == entry["ssa_hash_rust"]
    # copy ssa next to index basename expected: idx.fmd.ssa pattern is <index path>.ssa -> orig index path + ".ssa"
    import shutil
    shutil.copyfile(f"{WORK}/{tag}.orig.ssa", idx_paths[tag] + ".ssa")
    # benchmarks (medians)
    breps = 5 if tag == "S" else 3
    entry["build_fmd"] = {
        "orig": bench("build", ORIG, ["build", "-do", f"{WORK}/{tag}.bench.fmd", fasta], breps, None),
        "rust": bench("build", RUST, ["build", "-do", f"{WORK}/{tag}.bench.fmd", fasta], breps, None),
    }
    entry["build_fmd"]["identical"] = entry["build_identical"]
    qfa = f"{WORK}/{tag}.q.fa" if tag != "M" else "/tmp/opencode/bigq.fa"
    # mem correctness + timing
    for who, binary in [("orig", ORIG), ("rust", RUST)]:
        run_timed(binary, ["mem", "-t4", idx_paths[tag], qfa], f"{WORK}/{tag}.mem.{who}.out")
    entry["mem_identical"] = open(f"{WORK}/{tag}.mem.orig.out","rb").read() == open(f"{WORK}/{tag}.mem.rust.out","rb").read()
    for who, binary in [("orig", ORIG), ("rust", RUST)]:
        run_timed(binary, ["sw", "-t4", idx_paths[tag], qfa], f"{WORK}/{tag}.sw.{who}.out")
    entry["sw_identical"] = open(f"{WORK}/{tag}.sw.orig.out","rb").read() == open(f"{WORK}/{tag}.sw.rust.out","rb").read()
    for who, binary in [("orig", ORIG), ("rust", RUST)]:
        run_timed(binary, ["sw", "-t4", "-p7", idx_paths[tag], qfa], f"{WORK}/{tag}.swp.{who}.out")
    entry["swp_identical"] = open(f"{WORK}/{tag}.swp.orig.out","rb").read() == open(f"{WORK}/{tag}.swp.rust.out","rb").read()
    entry["mem"] = {"orig": bench("mem", ORIG, ["mem","-t4",idx_paths[tag],qfa], 5, f"{WORK}/{tag}.mem.o"),
                    "rust": bench("mem", RUST, ["mem","-t4",idx_paths[tag],qfa], 5, f"{WORK}/{tag}.mem.r")}
    entry["sw"] = {"orig": bench("sw", ORIG, ["sw","-t4",idx_paths[tag],qfa], 3, f"{WORK}/{tag}.sw.o"),
                   "rust": bench("sw", RUST, ["sw","-t4",idx_paths[tag],qfa], 3, f"{WORK}/{tag}.sw.r")}
    entry["ssa"] = {"orig": bench("ssa", ORIG, ["ssa","-o",f"{WORK}/{tag}.bench.ssa",idx_paths[tag]], 3, None),
                    "rust": bench("ssa", RUST, ["ssa","-o",f"{WORK}/{tag}.bench.ssa",idx_paths[tag]], 3, None)}
    for k in ["mem","sw"]:
        a=open(f"{WORK}/{tag}.{k}.orig.out","rb").read(); b=open(f"{WORK}/{tag}.{k}.rust.out","rb").read()
        entry[f"{k}_identical"] = a==b
    results[dname] = entry
    print(json.dumps(entry, indent=1)[:1500], flush=True)

with open(f"{WORK}/results.json","w") as f: json.dump(results, f, indent=1)
print("WROTE", f"{WORK}/results.json")
