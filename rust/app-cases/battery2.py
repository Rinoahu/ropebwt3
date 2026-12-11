import gzip, os, random, subprocess, sys
sys.path.insert(0, "/tmp/opencode")
from difftest import compare

ORIG="/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/ropebwt3"
random.seed(11)
def randseq(n, alpha="ACGT"):
    return "".join(random.choice(alpha) for _ in range(n))
def revcomp(s):
    m=str.maketrans("ACGTNacgtn","TGCANtgcan")
    return s.translate(m)[::-1]

refs = []
# structured refs: duplicates and near-duplicates (fork multi-hit relevant)
base = randseq(3000)
refs.append(("refA", base))
refs.append(("refB", base[:2000] + randseq(50) + base[2050:]))
refs.append(("refC", randseq(2500)))
refs.append(("refD", revcomp(base[500:2500])))
refs.append(("refE", "ACGT"*300))
refs.append(("refF", randseq(1800, "ACGTN")))
fa = "".join(f">{n}\n{s}\n" for n,s in refs).encode()
lengz = gzip.compress("".join(f"{n}\t{len(s)}\n" for n,s in refs).encode(), mtime=0)

prep="/tmp/opencode/prep2"; os.makedirs(prep, exist_ok=True)
open(f"{prep}/refs.fa","wb").write(fa)
subprocess.run([ORIG,"build","-do",f"{prep}/idx.fmd",f"{prep}/refs.fa"],check=True,capture_output=True)
subprocess.run([ORIG,"build","-bo",f"{prep}/idx.fmr",f"{prep}/refs.fa"],check=True,capture_output=True)
subprocess.run([ORIG,"ssa","-o",f"{prep}/idx.fmd.ssa","-s8",f"{prep}/idx.fmd"],check=True,capture_output=True)
# ssa for fmr-named index too (sidecar is <fn>.ssa based on index path used)
open(f"{prep}/idx.fmr.ssa","wb").write(open(f"{prep}/idx.fmd.ssa","rb").read())
open(f"{prep}/idx.fmd.len.gz","wb").write(lengz)
open(f"{prep}/idx.fmr.len.gz","wb").write(lengz)
idx = {n: open(f"{prep}/{n}","rb").read() for n in os.listdir(prep) if n!="refs.fa"}
print("prep files:", {k:len(v) for k,v in idx.items()})

queries = []
q1 = base[100:400]
queries.append(("qExact", q1))
queries.append(("qMut", q1[:100] + ("A" if q1[100]!="A" else "C") + q1[101:200] + "TTT" + q1[200:300]))
queries.append(("qShort", randseq(25)))
queries.append(("qNs", "ACGTNacgtn" + randseq(100, "ACGTN")))
queries.append(("qRev", revcomp(q1)))
queries.append(("qRandom", randseq(500)))
queries.append(("qLong", base + randseq(200)))
qfa = "".join(f">{n}\n{s}\n" for n,s in queries).encode()
qlines = ("\n".join(s for _,s in queries)+"\n").encode()

ok = True
def C(name, args, files=None, stdin=None):
    global ok
    f = dict(idx)
    if files: f.update(files)
    ok = compare(name, args, f, stdin) and ok

Q = {"q.fa": qfa}
for mode, idxname in [("fmd","idx.fmd"), ("fmr","idx.fmr")]:
    C(f"mem-{mode}", ["mem", idxname, "q.fa"], Q)
    C(f"mem-{mode}-l5", ["mem","-l5", idxname, "q.fa"], Q)
    C(f"mem-{mode}-l11c2", ["mem","-l11","-c2", idxname, "q.fa"], Q)
    C(f"mem-{mode}-old", ["mem","--old-mem","-l5", idxname, "q.fa"], Q)
    C(f"mem-{mode}-gap", ["mem","--gap=5","-l10", idxname, "q.fa"], Q)
    C(f"mem-{mode}-gapseq", ["mem","--gap=5","--gap-seq","-l10", idxname, "q.fa"], Q)
    C(f"mem-{mode}-cov", ["mem","--cov","-l10", idxname, "q.fa"], Q)
    C(f"mem-{mode}-stdin", ["mem","-L","-l10", idxname, "-"], None, qlines)
    C(f"mem-{mode}-p3", ["mem","-l10","-p3", idxname, "q.fa"], Q)
    C(f"mem-{mode}-t1", ["mem","-t1","-l10", idxname, "q.fa"], Q)
    C(f"mem-{mode}-t3", ["mem","-t3","-l10", idxname, "q.fa"], Q)
    C(f"sw-{mode}", ["sw", idxname, "q.fa"], Q)
    C(f"sw-{mode}-p5", ["sw","-p5", idxname, "q.fa"], Q)
    C(f"sw-{mode}-p1", ["sw","-p1", idxname, "q.fa"], Q)
    C(f"sw-{mode}-e", ["sw","-e", idxname, "q.fa"], Q)
    C(f"sw-{mode}-all", ["sw","--all-e2e", idxname, "q.fa"], Q)
    C(f"sw-{mode}-g", ["sw","-g10", idxname, "q.fa"], Q)
    C(f"sw-{mode}-b-all", ["sw","-b","--all-e2e", idxname, "q.fa"], Q)
    C(f"sw-{mode}-u", ["sw","-u","-m200", idxname, "q.fa"], Q)
    C(f"sw-{mode}-seq", ["sw","--seq", idxname, "q.fa"], Q)
    C(f"sw-{mode}-scores", ["sw","-A2","-B4","-O3","-E1","-m20", idxname, "q.fa"], Q)
    C(f"sw-{mode}-N5", ["sw","-N5", idxname, "q.fa"], Q)
    C(f"sw-{mode}-k3", ["sw","-k3", idxname, "q.fa"], Q)
    C(f"sw-{mode}-j30", ["sw","-j30", idxname, "q.fa"], Q)
    C(f"sw-{mode}-y0e", ["sw","-e","-y0", idxname, "q.fa"], Q)
    C(f"sw-{mode}-no-ssa", ["sw","--no-ssa", idxname, "q.fa"], Q)
    C(f"sw-{mode}-t1", ["sw","-t1", idxname, "q.fa"], Q)
    C(f"hapdiv-{mode}", ["hapdiv","-a51","-w25", idxname, "q.fa"], Q)
    C(f"suffix-{mode}", ["suffix", idxname, "q.fa"], Q)
    C(f"suffix-{mode}-L", ["suffix","-L", idxname, "-"], None, qlines)
    C(f"get-{mode}", ["get", idxname, "0","1","2","7","11","100","99999","-3"], None, None)
    C(f"stat-{mode}", ["stat", idxname], None, None)
    C(f"kount-{mode}", ["kount","-k10","-m1", idxname], None, None)
C("kount-multi", ["kount","-k10","-m1","idx.fmd","idx.fmr"], None, None)
C("ssa-gen8", ["ssa","-s8","idx.fmd"], None, None)
C("ssa-gen4", ["ssa","-s4","-o","out.ssa","idx.fmd"], None, None)
C("ssa-gen0", ["ssa","-s0","idx.fmd"], None, None)
C("ssa-gen-fmr", ["ssa","-s6","idx.fmr"], None, None)
C("mem-qmissing", ["mem","idx.fmd","nope.fa"], None, None)
C("mem-badidx", ["mem","nope.fmd","q.fa"], Q, None)
C("sw-badopt", ["sw","-Z","idx.fmd","q.fa"], Q, None)
C("search-d", ["search","-d","idx.fmd","q.fa"], Q, None)
C("search-def", ["search","idx.fmd","q.fa"], Q, None)
print("ALL OK" if ok else "FAILURES PRESENT")
