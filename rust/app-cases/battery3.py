import gzip, os, random, subprocess, sys
sys.path.insert(0, "/tmp/opencode")
from difftest import compare

ORIG="/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/ropebwt3"
random.seed(23)
def randseq(n, alpha="ACGT"):
    return "".join(random.choice(alpha) for _ in range(n))

refs1 = [(f"s{i}", randseq(random.randint(50,1500))) for i in range(6)]
refs2 = [(f"t{i}", randseq(random.randint(50,800))) for i in range(3)]
fa1 = "".join(f">{n} some comment\n{s}\n" for n,s in refs1).encode()
fa2 = "".join(f">{n}\n{s}\n" for n,s in refs2).encode()

prep="/tmp/opencode/prep3"; os.makedirs(prep, exist_ok=True)
open(f"{prep}/a.fa","wb").write(fa1)
open(f"{prep}/b.fa","wb").write(fa2)
for nm,args in [("a.fmr",["build","-bo",f"{prep}/a.fmr",f"{prep}/a.fa"]),
                ("a.fmd",["build","-do",f"{prep}/a.fmd",f"{prep}/a.fa"]),
                ("b.fmr",["build","-bo",f"{prep}/b.fmr",f"{prep}/b.fa"]),
                ("b.fmd",["build","-do",f"{prep}/b.fmd",f"{prep}/b.fa"]),
                ("a.bre",["build","-eo",f"{prep}/a.bre",f"{prep}/a.fa"])]:
    subprocess.run([ORIG]+args,check=True,capture_output=True)
idx = {n: open(f"{prep}/{n}","rb").read() for n in ["a.fmr","a.fmd","b.fmr","b.fmd","a.bre"]}
idx["a.fa"]=fa1; idx["b.fa"]=fa2

ok=True
def C(name,args,files=None,stdin=None,extra=None,sort_err=False):
    global ok
    f=dict(idx)
    if files: f.update(files)
    if extra: f.update(extra)
    ok = compare(name,args,f,stdin,sort_err=sort_err) and ok

# build variants
for opts in [[], ["-m100"], ["-m1000"], ["-m100","-t1"], ["-l32"], ["-l33"], ["-n2"], ["-n3"], ["-n10","-l64"],
             ["-2"], ["-2","-m300"], ["-s","-m300"], ["-r","-m300"], ["-p2"], ["-p2","-m200"], ["-p1","-t2","-m200"],
             ["-F"], ["-R"], ["-F","-R"]]:
    C(f"build-vars-{opts}", ["build"]+opts+["a.fa"], sort_err=("-p" in str(opts) and "-m200" in opts))
    C(f"build-vars-fmd-{opts}", ["build","-d"]+opts+["a.fa"], sort_err=("-p" in str(opts) and "-m200" in opts))
C("build-multi", ["build","a.fa","b.fa"])
C("build-multi-missing-mid", ["build","a.fa","missing.fa","b.fa"])
C("build-i-fmr-append", ["build","-i","a.fmr","b.fa"])
C("build-i-fmr-append-fmd", ["build","-d","-i","a.fmr","b.fa"])
C("build-i-fmd-append", ["build","-i","a.fmd","b.fa"])
C("build-i-convert-fmd2fmr", ["build","-b","-i","a.fmd"])
C("build-i-convert-fmr2fmd", ["build","-d","-i","a.fmr"])
C("build-i-convert-bre", ["build","-e","-i","a.fmr"])
C("build-i-ln", ["build","-b","-i","a.fmd","-l64","-n16"])
C("build-i-missing", ["build","-i","nope.fmr","b.fa"])
C("build-snap", ["build","-S","snap.fmr","a.fa","b.fa"])
C("build-snap-badpath", ["build","-S","nodir/snap.fmr","a.fa"])
C("build-o-out", ["build","-do","out.fmd","a.fa"])
C("build-o-dash", ["build","-do","-","a.fa"])
C("build-o-badpath", ["build","-o","nodir/x.fmd","a.fa"])
C("build-o-then-usage", ["build","-o","out.txt"])
C("build-gz", ["build","-do","g.fmd","in.fa.gz"], {"in.fa.gz": gzip.compress(fa1, mtime=0)})
fq = b"@r1 comment\nACGTACGTACGT\n+\nIIIIIIIIIIII\n@r2\nTTTTGGGGCCCC\n+\nIIIIIIIIIIII\n"
C("build-fastq", ["build","-do","fq.fmd","in.fq"], {"in.fq": fq})
C("build-fastq-truncqual", ["build","-do","fq.fmd","in.fq"], {"in.fq": b"@r1\nACGTAC\n+\nIII\n"})
multiline_fa = b">x\nACGT\nACGT\n>y\nTTTT\nGGGG\n"
C("build-multiline", ["build","-do","m.fmd","in.fa"], {"in.fa": multiline_fa})
C("build-emptyfa", ["build","x.fa"], {"x.fa": b">empty\n>q\nACGT\n"})
C("build-emptyfa-R", ["build","-R","x.fa"], {"x.fa": b">empty\n>q\nACGT\n"})
C("build-emptyfa-rb2", ["build","-2","x.fa"], {"x.fa": b">empty\n>q\nACGT\n"})
lines = ("\n".join(s for _,s in refs1)+"\n").encode()
C("build-lines", ["build","-L","a.txt"], {"a.txt": lines})
C("build-lines-gz", ["build","-L","-do","lg.fmd","a.txt.gz"], {"a.txt.gz": gzip.compress(lines, mtime=0)})
# merge command
C("merge-fmr", ["merge","a.fmr","b.fmr"])
C("merge-fmd-base", ["merge","a.fmd","b.fmr"])
C("merge-fmd-other", ["merge","a.fmr","b.fmd"])
C("merge-3way", ["merge","a.fmr","b.fmr","b.fmr"])
C("merge-missing-other", ["merge","a.fmr","nope.fmr","b.fmr"])
C("merge-o", ["merge","-o","merged.fmr","a.fmr","b.fmr"])
C("merge-S", ["merge","-S","snap2.fmr","a.fmr","b.fmr"])
C("merge-bad-base", ["merge","nope.fmr","b.fmr"])
# index from BRE
C("stat-bre", ["stat","a.bre"])
C("mem-bre", ["mem","-l10","a.bre","b.fa"])
C("get-bre", ["get","a.bre","0","3"])
# search extras
C("mem-M", ["mem","-M","-l10","a.fmd","b.fa"])
C("mem-Ksmall", ["mem","-K100","-l10","a.fmd","b.fa"])
C("mem-Ksmall-t2", ["mem","-K100","-t2","-l10","a.fmd","b.fa"])
C("sw-dbg-dawg", ["sw","--dbg-dawg","-t1","a.fmd","b.fa"])
C("sw-dbg-sw", ["sw","--dbg-sw","-t1","a.fmd","b.fa"])
C("sw-dbg-bt", ["sw","--dbg-bt","-t1","a.fmd","b.fa"])
C("search-dbg-qname", ["search","--dbg-qname","-t1","a.fmd","b.fa"])
C("hapdiv-short", ["hapdiv","a.fmd","b.fa"])
C("suffix-missing-file", ["suffix","a.fmd","nope.fa"])
C("fa2line-missing", ["fa2line","nope.fa"])
C("fa2kmer-missing", ["fa2kmer","nope.fa"])
C("fa2kmer-edges", ["fa2kmer","-k4","-w4","x.fa"], {"x.fa": b">s\nACGTACGTAC\n>t\nAC\n"})
C("fa2line-lower", ["fa2line","x.fa"], {"x.fa": b">s\nacgtnuXYZ\n"})
C("kount-depths", ["kount","-k5","-m2","a.fmd"])
C("kount-missing", ["kount","nope.fmd"])
C("plain2fmd-missing", ["plain2fmd","nope.txt"])
C("plain2fmd-multi", ["plain2fmd","p1.txt","p2.txt"], {"p1.txt": b"ACGT\n$A\n", "p2.txt": b"TT$N\n"})
C("ssa-from-bre", ["ssa","a.bre"])
C("empty-query-mem", ["mem","a.fmd","q.fa"], {"q.fa": b">empty\n>q1\nACGTACGTACGTACGTACGTACGTACGT\n"})
C("empty-query-sw", ["sw","a.fmd","q.fa"], {"q.fa": b">empty\n>q1\nACGTACGTACGTACGTACGTACGTACGT\n"})
C("empty-line-query", ["mem","-L","a.fmd","-"], None, b"\nACGTACGTACGTACGTACGTACGT\n")
print("ALL OK" if ok else "FAILURES PRESENT")
