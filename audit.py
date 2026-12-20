#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Inspect compiled device functions, never source strings."""
import re
import subprocess
import sys


def run(*cmd):
    return subprocess.check_output(cmd, text=True)


def require(ok, why):
    if not ok:
        raise SystemExit("FAIL: "+why)


def main(binary, log, arch, variant="stripe"):
    report = open(log, encoding="utf8").read()
    require(not re.search("warning|error", report, re.I), "compiler diagnostics")
    tags = re.findall(r"Compiling entry function '([^']+)' for 'sm_(\w+)'", report)
    require(tags and all(a == arch for _, a in tags), "architecture")
    listing = run("cuobjdump", "--dump-sass", binary)
    require(not re.search(r"\b(?:LDL|STL|U?POPC)\b|\.FTZ\b", listing), "local transfer, population count or FTZ")
    parts = re.split(r"Function\s*:\s*(\S+)\s*\n", listing)
    bodies = dict(zip(parts[1::2], parts[2::2]))
    require(set(bodies) == {k for k, _ in tags}, "missing entry")
    om = im = 0
    for k, _ in tags:
        piece = report.split("Function properties for "+k, 1)[1].split("Compiling entry function", 1)[0]
        counts = re.search(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", piece)
        require(counts and counts.groups() == ("0","0","0"), "stack or spill "+k)
        regs = re.search(r"Used (\d+) registers", piece)
        require(regs, "registers "+k)
        body = bodies[k]
        ops = re.findall(r"^\s*/\*[0-9a-fA-F]+\*/\s+([^/\n]*?);", body, re.M)
        require(ops, "cannot count instructions")
        dots = [op for op in ops if "OMMA." in op]
        ints = [op for op in ops if "IMMA." in op]
        om += len(dots)
        im += len(ints)
        if dots:
            require(arch in ("120a","121a"), "unsupported scaled math")
            require(all("OMMA.SF.16864.F32.E2M1.E2M1.UE4M3.4X" in op for op in dots), "wrong MMA")
            require("LDG" in body and "0x38383838" not in body, "inspect scales")
            require("stripe16" in k and len(dots)==1, "unexpected tensor path")
        print(k, "registers="+regs[1], "sass="+str(len(ops)), "OMMA="+str(len(dots)),
              "IMMA="+str(len(ints)), "static_per_OMMA=%.3f" % (len(ops)/len(dots) if dots else 0))
    if variant=="duo":
        require(om==3 and im==0 and len(tags)==7, "expected one scaled dot per joint policy")
    elif variant=="stripe":
        require(om == 2 and len(tags)==9, "expected one scaled dot per mode")
    else:
        require(variant=="router" and om==im==0 and len(tags)==2,"expected compact ALU route")
    deps = re.findall(r"NEEDED.*?\[(.*?)\]",run("readelf","-d",binary))
    require("libc.so.6" in deps and all(d in ("libc.so.6","libm.so.6","ld-linux-x86-64.so.2",
            "ld-linux-aarch64.so.1") for d in deps), "dependencies: "+str(deps))
    print("NEEDED", *deps)
    print(f"sm_{arch} functions={len(tags)} static_OMMA={om} static_IMMA={im} stack=0 spills=0 "
          "LDL_STL=0 POPC=0 FTZ=0 warnings=0 audit=PASS")


if __name__ == "__main__":
    main(*sys.argv[1:])
