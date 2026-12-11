import gzip, os, random, subprocess, sys
sys.path.insert(0, "/tmp/opencode")
from difftest import compare

ORIG="/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/ropebwt3"
prep="/tmp/opencode/prep4"; os.makedirs(prep, exist_ok=True)

def one(seed):
    rng = random.Random(seed)
    alpha = rng.choice(["ACGT","ACGT","ACGTN","ACG","AC"])
    nref = rng.randint(1,5)
    refs=[]
    for i in range(nref):
        r=rng.random()
        if r<0.15 and refs:
            s=rng.choice(refs)[1]  # duplicate
        elif r<0.25:
            s=rng.choice("ACGT")*rng.randint(0,60)
        else:
            s="".join(rng.choice(alpha) for _ in range(rng.choice([0,1,5,rng.randint(0,300),rng.randint(300,1500)])))
        refs.append((f"r{i}",s))
    fa="".join(f">{n}\n{s}\n" for n,s in refs).encode()
    files0={"refs.fa":fa}
    ok=True
    def C(name,args,files=None,stdin=None,sort_err=False):
        nonlocal ok
        f=dict(files0)
        if files: f.update(files)
        ok = compare(f"s{seed}-{name}",args,f,stdin,sort_err=sort_err) and ok
    bopts=[]
    if rng.random()<0.3: bopts.append(rng.choice([["-2"],["-s"],["-r"],[]]))
    if rng.random()<0.4 and all(len(s)>0 for _,s in refs): bopts.append([f"-m{rng.choice([10,50,200,1000])}"])  # -m with empty refs hangs C iterator (degenerate rope)
    if rng.random()<0.25: bopts.append([f"-l{rng.choice([32,64,512])}",f"-n{rng.choice([4,16,64])}"])
    if rng.random()<0.2: bopts.append([rng.choice(["-F","-R"])])
    flat=[x for g in bopts for x in g]
    fmt=rng.choice([[],["-d"],["-b"],["-e"]])
    C("build", ["build"]+flat+fmt+["refs.fa"])
    # build orig index for search tests (only if refs non-empty total)
    tot=sum(len(s) for _,s in refs)
    if tot==0 or all(len(s)==0 for _,s in refs):
        return ok
    for suf,args in [("i.fmd",["build","-do",f"{prep}/i.fmd",f"{prep}/refs.fa"])]:
        open(f"{prep}/refs.fa","wb").write(fa)
        r=subprocess.run([ORIG]+args,capture_output=True)
        if r.returncode!=0: return ok
    subprocess.run([ORIG,"ssa","-o",f"{prep}/i.fmd.ssa",f"{prep}/i.fmd"],capture_output=True)
    idx={n:open(f"{prep}/{n}","rb").read() for n in ["i.fmd","i.fmd.ssa"]}
    lengz=gzip.compress("".join(f"{n}\t{len(s)}\n" for n,s in refs).encode(),mtime=0)
    idx["i.fmd.len.gz"]=lengz
    # queries: substrings/mutants/random from refs
    queries=[]
    for qi in range(rng.randint(1,4)):
        if refs and rng.random()<0.7:
            s=rng.choice(refs)[1]
            if len(s)>=10:
                a=rng.randint(0,len(s)-5); b=min(len(s),a+rng.randint(5,300))
                q=list(s[a:b])
                if q and rng.random()<0.5:
                    for _ in range(rng.randint(1,5)):
                        if q: q[rng.randrange(len(q))]=rng.choice("ACGTN")
                queries.append((f"q{qi}","".join(q)))
                continue
        queries.append((f"q{qi}","".join(rng.choice(alpha) for _ in range(rng.randint(0,200)))))
    qfa="".join(f">{n}\n{s}\n" for n,s in queries).encode()
    # empty query records dropped by fasta writer above produce ">\n" style; fine
    base=dict(idx); base["q.fa"]=qfa
    def CQ(name,args,stdin=None):
        nonlocal ok
        ok = compare(f"s{seed}-{name}",args,dict(base),stdin) and ok
    CQ("mem", ["mem","-l"+str(rng.choice([3,5,10,19])),"i.fmd","q.fa"])
    if rng.random()<0.4: CQ("mem-old", ["mem","--old-mem","-l5","i.fmd","q.fa"])
    if rng.random()<0.4: CQ("mem-gap", ["mem","--gap=4","-l5","i.fmd","q.fa"])
    if rng.random()<0.4: CQ("sw", ["sw","i.fmd","q.fa"])
    if rng.random()<0.3: CQ("sw-p", ["sw","-p3","i.fmd","q.fa"])
    if rng.random()<0.3: CQ("sw-e", ["sw","-e","i.fmd","q.fa"])
    if rng.random()<0.3: CQ("sw-all", ["sw","--all-e2e","i.fmd","q.fa"])
    if rng.random()<0.3: CQ("suffix", ["suffix","i.fmd","q.fa"])
    if rng.random()<0.3: CQ("hapdiv", ["hapdiv","-a31","-w7","i.fmd","q.fa"])
    if rng.random()<0.3: CQ("kount", ["kount","-k"+str(rng.choice([3,5,10])),"-m1","i.fmd"])
    if rng.random()<0.3: CQ("get", ["get","i.fmd","0","1","2"])
    if rng.random()<0.3: CQ("stat", ["stat","i.fmd"])
    return ok

ok=True
for seed in range(60):
    print('SEED',seed,flush=True)
    ok = one(seed) and ok
print("ALL OK" if ok else "FAILURES PRESENT")
