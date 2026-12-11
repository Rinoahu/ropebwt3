import os, re, shutil, subprocess, sys, tempfile
ORIG="/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/ropebwt3"
RUST="/home/xh/tmp/nanopore/oc_bwt3_rin/ropebwt3/rust/app/target/debug/ropebwt3"

def norm_err(b: bytes) -> bytes:
    b = re.sub(rb"\[M::([A-Za-z_0-9]+)::[0-9.eE+-]+\*[0-9.eE+-]+\]", rb"[M::\1::T*C]", b)
    b = re.sub(rb"Real time: [0-9.]+ sec; CPU: [0-9.]+ sec; Peak RSS: [0-9.]+ GB", b"Real time: T sec; CPU: C sec; Peak RSS: R GB", b)
    return b

def run_one(binary, args, files, stdin_data, cwd):
    for name, data in (files or {}).items():
        p = os.path.join(cwd, name)
        os.makedirs(os.path.dirname(p), exist_ok=True) if os.path.dirname(name) else None
        with open(p, "wb") as f: f.write(data)
    try:
        r = subprocess.run(["./ropebwt3"]+args, executable=binary, input=stdin_data,
                           capture_output=True, cwd=cwd, timeout=15)
    except subprocess.TimeoutExpired:
        return ("TIMEOUT", b"", b"", {})
    snap = {}
    for root, dirs, fs in os.walk(cwd):
        for fn in fs:
            rel = os.path.relpath(os.path.join(root, fn), cwd)
            snap[rel] = open(os.path.join(root, fn), "rb").read()
    return r.returncode, r.stdout, norm_err(r.stderr), snap

def compare(name, args, files=None, stdin_data=None, skip_files=(), sort_err=False):
    results = []
    for binary in (ORIG, RUST):
        cwd = tempfile.mkdtemp(prefix="rb3diff_", dir="/tmp/opencode")
        try:
            results.append(run_one(binary, args, files, stdin_data, cwd))
        finally:
            pass
    (c1, o1, e1, s1), (c2, o2, e2, s2) = results
    problems = []
    if c1 != c2: problems.append(f"exit {c1} vs {c2}")
    if name == "noargs":
        # Rust top-level usage intentionally adds sw2/sw3/sw4 lines (ADR-025);
        # require every C line unchanged and the new lines present.
        if not set(o1.splitlines()) <= set(o2.splitlines()):
            problems.append(f"noargs: C usage lines missing in rust: orig={o1[:400]!r} rust={o2[:400]!r}")
        for cmd in (b"sw2", b"sw3", b"sw4"):
            if cmd not in o2:
                problems.append(f"noargs: rust usage missing {cmd}")
    elif o1 != o2: problems.append(f"stdout orig={o1[:400]!r} rust={o2[:400]!r}")
    if sort_err:
        e1 = b"\n".join(sorted(e1.splitlines()))
        e2 = b"\n".join(sorted(e2.splitlines()))
    if e1 != e2:
        # show first differing line
        l1, l2 = e1.splitlines(), e2.splitlines()
        diff = next((f"orig={a!r} rust={b!r}" for a, b in zip(l1, l2) if a != b), f"nlines {len(l1)} vs {len(l2)} extra1={l1[len(l2):][:2]} extra2={l2[len(l1):][:2]}")
        problems.append(f"stderr {diff}")
    for k in sorted(set(s1) | set(s2)):
        if k in skip_files: continue
        if k in (files or {}): 
            # input files may be overwritten by -o etc; still compare if changed... compare anyway unless identical inputs
            pass
        if s1.get(k) != s2.get(k):
            problems.append(f"file {k}: orig={None if k not in s1 else len(s1[k])}B rust={None if k not in s2 else len(s2[k])}B" + ("" if s1.get(k) is None or s2.get(k) is None else f" firstdiff@{next((i for i in range(min(len(s1[k]),len(s2[k]))) if s1[k][i]!=s2[k][i]), 'len') }"))
    if problems:
        print(f"FAIL {name}: args={args}")
        for p in problems: print("   ", p)
        return False
    print(f"ok   {name}")
    return True

def main(cases):
    ok = True
    for name, args, files, stdin_data in cases:
        ok = compare(name, args, files, stdin_data) and ok
    print("ALL OK" if ok else "FAILURES")
    return 0 if ok else 1
