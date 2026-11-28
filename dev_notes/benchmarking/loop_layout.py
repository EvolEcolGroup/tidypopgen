"""Inner loops of the pairwise row kernels of a build.

For each pw_row_popcnt / pw_row_generic instantiation, prints the offset of
each loop in its 64-byte line, its length, and flags for the closing branch
(with the flag-setting instruction fused to it): "x64" if the pair straddles
a 64-byte line (no macro-fusion on recent Intel cores), "jcc32" if it
crosses or ends on a 32-byte boundary (the JCC-erratum penalty of
Skylake-family cores).
    python3 loop_layout.py <tidypopgen.so> [<symbol regex>]
The optional regex selects other functions (default: the row kernels), e.g.
"pw_row_king_avx2".
"""
import re
import subprocess
import sys

so = sys.argv[1]
pattern = sys.argv[2] if len(sys.argv) > 2 else r"pw_row_(?:popcnt|generic)<\w+>"
syms = subprocess.run(["nm", "-C", so], capture_output=True, text=True).stdout
fusible = re.compile(r"^(cmp|test|sub|add|dec|inc|and)")
for line in syms.splitlines():
    m = re.match(r"([0-9a-f]+) \w (?:void )?(" + pattern + ")", line)
    if not m:
        continue
    start = int(m.group(1), 16)
    dis = subprocess.run(["objdump", "-d", f"--start-address={start}",
                          f"--stop-address={start + 0x500}", so],
                         capture_output=True, text=True).stdout
    prev = None  # (address, mnemonic) of the previous instruction
    for d in dis.splitlines():
        f = d.split("\t")
        if len(f) < 3 or not re.match(r"^ *[0-9a-f]+:$", f[0]):
            continue
        addr = int(f[0].strip()[:-1], 16)
        nb = len(f[1].split())
        ins = f[2].strip()
        if ins.startswith("ret"):
            break
        j = re.match(r"^j\w+ +([0-9a-f]+) <", ins)
        if j and int(j.group(1), 16) < addr:
            to = int(j.group(1), 16)
            first = prev[0] if prev and fusible.match(prev[1]) else addr
            last = addr + nb - 1
            flags = ""
            if first // 64 != last // 64:
                flags += " x64"
            if first // 32 != last // 32 or (last + 1) % 32 == 0:
                flags += " jcc32"
            print(f"{m.group(2):28s} loop at +{to % 64:2d}, {addr + nb - to:3d} bytes,"
                  f" branch pair at +{first % 64}..+{last % 64}{flags}")
        prev = (addr, ins)
