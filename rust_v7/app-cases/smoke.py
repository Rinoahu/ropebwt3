import sys
sys.path.insert(0, "/tmp/opencode")
from difftest import compare

FA = b">seq1 description\nAGG\nAGC\n>seq2\nTTTTACGTACGT\n"
LINES = b"AGG\nAGC\nTTTTACGTACGT\nACGTNacgtnXYZ\n"
cases = [
    ("noargs", [], None, None),
    ("version", ["version"], None, None),
    ("unknown", ["frobnicate"], None, None),
    ("build-usage", ["build"], None, None),
    ("merge-usage", ["merge"], None, None),
    ("get-usage", ["get"], None, None),
    ("stat-usage", ["stat"], None, None),
    ("suffix-usage", ["suffix"], None, None),
    ("fa2line-usage", ["fa2line"], None, None),
    ("fa2kmer-usage", ["fa2kmer"], None, None),
    ("plain2fmd-usage", ["plain2fmd"], None, None),
    ("kount-usage", ["kount"], None, None),
    ("ssa-usage", ["ssa"], None, None),
    ("search-usage", ["search"], None, None),
    ("mem-usage", ["mem"], None, None),
    ("sw-usage", ["sw"], None, None),
    ("hapdiv-usage", ["hapdiv"], None, None),
    ("build-plain-stdin", ["build","-LR","-"], None, LINES),
    ("build-fmd-stdin", ["build","-LR","-do","idx.fmd","-"], None, LINES),
    ("build-fmr-stdin", ["build","-LR","-bo","idx.fmr","-"], None, LINES),
    ("build-bre", ["build","-LR","-eo","idx.bre","-"], None, LINES),
    ("build-tree", ["build","-LR","-To","idx.tree","-"], None, LINES),
    ("build-fa", ["build","-do","idx.fmd","in.fa"], {"in.fa": FA}, None),
    ("build-fa-both", ["build","in.fa"], {"in.fa": FA}, None),
    ("build-norev", ["build","-R","in.fa"], {"in.fa": FA}, None),
    ("build-nofor", ["build","-F","in.fa"], {"in.fa": FA}, None),
    ("build-rb2", ["build","-2","in.fa"], {"in.fa": FA}, None),
    ("build-rlo", ["build","-s","in.fa"], {"in.fa": FA}, None),
    ("build-rclo", ["build","-r","in.fa"], {"in.fa": FA}, None),
    ("build-rb2-fmd", ["build","-2do","idx.fmd","in.fa"], {"in.fa": FA}, None),
    ("build-empty-lines", ["build","-LR","-"], None, b"\nA\n\nAC\n"),
    ("build-empty-only", ["build","-LR","-"], None, b"\n\n"),
    ("build-nothing", ["build","-"], None, b""),
    ("build-missing", ["build","nope.fa"], None, None),
    ("fa2line", ["fa2line","in.fa"], {"in.fa": FA}, None),
    ("fa2line-R", ["fa2line","-R","in.fa"], {"in.fa": FA}, None),
    ("fa2kmer", ["fa2kmer","-k5","-w3","in.fa"], {"in.fa": FA}, None),
    ("fa2kmer-badopt", ["fa2kmer","-Z","in.fa"], {"in.fa": FA}, None),
    ("plain2fmd-stdin", ["plain2fmd","-"], None, b"ACGT$ACGT\nNN$A\n"),
]
ok = True
for name, args, files, stdin in cases:
    ok = compare(name, args, files, stdin) and ok
print("ALL OK" if ok else "FAILURES PRESENT")
