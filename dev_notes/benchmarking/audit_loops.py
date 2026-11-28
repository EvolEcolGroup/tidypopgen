"""Audit the placement of the small inner loops of a shared library.

Disassembles the whole library once and lists every loop (a backward jump)
of at most --max bytes whose closing branch (with the flag-setting
instruction fused to it) straddles a 64-byte line ("x64": no macro-fusion
on recent Intel cores) or crosses / ends on a 32-byte boundary ("jcc32":
the JCC-erratum penalty of Skylake-family cores). Loops whose start is at a
multiple of 64 are marked "aligned" (deterministic placement with GCC's
align-loops); the others are placed by chance.
    python3 audit_loops.py <lib.so> [--max 256] [--all]
"""
import re
import subprocess
import sys

so = sys.argv[1]
max_len = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 256
show_all = "--all" in sys.argv
dis = subprocess.run(["objdump", "-d", "-C", "--insn-width=16", so],
                     capture_output=True, text=True).stdout
fusible = re.compile(r"^(cmp|test|sub|add|dec|inc|and)")
func = None
prev = None
for d in dis.splitlines():
    h = re.match(r"^[0-9a-f]+ <(.*)>:$", d)
    if h:
        func, prev = h.group(1), None
        continue
    f = d.split("\t")
    if len(f) < 3 or not re.match(r"^ *[0-9a-f]+:$", f[0]):
        continue
    addr = int(f[0].strip()[:-1], 16)
    nb = len(f[1].split())
    ins = f[2].strip()
    j = re.match(r"^j\w+ +([0-9a-f]+) <", ins)
    if j and int(j.group(1), 16) < addr:
        to = int(j.group(1), 16)
        length = addr + nb - to
        if length <= max_len:
            first = prev[0] if prev and fusible.match(prev[1]) else addr
            last = addr + nb - 1
            flags = []
            if first // 64 != last // 64:
                flags.append("x64")
            if first // 32 != last // 32 or (last + 1) % 32 == 0:
                flags.append("jcc32")
            if flags or show_all:
                name = re.sub(r"\(.*", "", func)[:90]
                al = "aligned" if to % 64 == 0 else f"+{to % 64}"
                print(f"{length:4d} B  {al:8s} {' '.join(flags):10s} {name}")
    prev = (addr, ins)
