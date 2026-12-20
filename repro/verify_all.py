#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Fail-loud CPU replay of the rotated d=5 stripe decoder package.

Steps (all must pass, otherwise the exit status is nonzero and no PASS line
is printed):
  1. strict SHA256SUMS check of the whole source bundle;
  2. toolchain check: a C++20 compiler (CXX, default g++), readelf,
     Python >= 3.10 and, with --lean, Lean 4.37.0 + leanchecker;
  3. ./run.sh cpu     exhaustive CPU oracle, sanitizer replays, bank.csv;
  4. ./run.sh paired  joint selector spectra vs shipped evidence;
  5. ./run.sh sky     (or ./run.sh certify with --lean) regenerating
     decoder.dat, ridge.dat and shelf.dat, then comparing their digests
     (and the generated Emitted.lean digest) with the pinned values.

No GPU is required. Expect tens of minutes and several GiB of RAM: the
sanitized offline transforms are memory heavy.
"""
import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

EXPECTED = {
    "bank.csv": "ae3e1e483db53abd1bcd0db58101636285c322cdc12b43ae65f35a5f1074f7ca",
    "decoder.dat": "fead9ff7fda49072d67b61108d1e8c081242f6015344ee3c9efe5e39552c7b97",
    "ridge.dat": "0954ca19feba7a3175ebb1cf5bad0b41366793d6433e43bdd3d6c9e5b8e26aa1",
    "shelf.dat": "a226791826e320c32d07beeef69af655f53849bef6c027b5f0734afe00864a53",
    "Emitted.lean": "1c883cdd1590c9473397cedc293bb29ac40b37979c0d67f7fdde43bb1304e775",
}

CPP20_PROBE = r"""
#include <bit>
#include <cstdint>
#include <cstdio>
int main() {
  constexpr std::uint32_t w = 0xF0F0u;
  static_assert(std::popcount(w) == 8);
  unsigned __int128 v = 1;
  v <<= 100;
  std::printf("%d\n", (int)(v >> 100));
  return 0;
}
"""


class Fail(Exception):
    pass


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_sums():
    sums = ROOT / "SHA256SUMS"
    if not sums.is_file():
        raise Fail("SHA256SUMS missing")
    n = 0
    for line in sums.read_text().splitlines():
        digest, sep, name = line.partition("  ")
        if not sep or len(digest) != 64 or not name:
            raise Fail(f"malformed SHA256SUMS line: {line!r}")
        target = ROOT / name
        if not target.is_file():
            raise Fail(f"listed file missing: {name}")
        if sha256(target) != digest:
            raise Fail(f"checksum mismatch: {name}")
        n += 1
    if n == 0:
        raise Fail("SHA256SUMS lists no files")
    print(f"sha256sums=PASS files={n}")


def check_toolchain(lean):
    if sys.version_info < (3, 10):
        raise Fail("Python >= 3.10 required")
    cxx = os.environ.get("CXX", "g++")
    exe = shutil.which(cxx)
    if exe is None:
        raise Fail(f"C++20 compiler not found: CXX={cxx}")
    for tool in ("bash", "readelf", "cmp", "sha256sum"):
        if shutil.which(tool) is None:
            raise Fail(f"required tool not found: {tool}")
    with tempfile.TemporaryDirectory() as d:
        src = Path(d) / "probe.cpp"
        src.write_text(CPP20_PROBE)
        r = subprocess.run([exe, "-std=c++20", "-Werror", str(src), "-o", str(Path(d) / "probe")],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise Fail(f"{cxx} cannot compile C++20 with __int128:\n{r.stderr}")
        r = subprocess.run([str(Path(d) / "probe")], capture_output=True, text=True)
        if r.returncode != 0 or r.stdout.strip() != "1":
            raise Fail("C++20 probe executable misbehaved")
    print(f"cxx20=PASS compiler={exe}")
    if lean:
        for tool in ("lean", "leanchecker"):
            if shutil.which(tool) is None:
                raise Fail(f"--lean requested but {tool} not found")
        v = subprocess.run(["lean", "--version"], capture_output=True, text=True).stdout
        if "version 4.37.0," not in v:
            raise Fail(f"Lean 4.37.0 required, found: {v.strip()}")
        print("lean=4.37.0")


def run_mode(mode, out):
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OUT=str(out), LC_ALL="C", PYTHONDONTWRITEBYTECODE="1")
    log = out / f"{mode}.stdout"
    print(f"running ./run.sh {mode} (log: {log})", flush=True)
    with open(log, "w") as f:
        r = subprocess.run(["bash", str(ROOT / "run.sh"), mode], cwd=ROOT, env=env,
                           stdout=f, stderr=subprocess.STDOUT)
    text = log.read_text()
    if r.returncode != 0:
        raise Fail(f"./run.sh {mode} exited {r.returncode}; tail:\n{text[-2000:]}")
    return text


def require(text, markers, mode):
    missing = [m for m in markers if m not in text]
    if missing:
        raise Fail(f"./run.sh {mode}: missing markers {missing}")


def digest_of(path, name):
    if not path.is_file():
        raise Fail(f"expected output missing: {path}")
    got = sha256(path)
    if got != EXPECTED[name]:
        raise Fail(f"{name} digest {got} != pinned {EXPECTED[name]}")
    print(f"{name} sha256={got} PASS")


def images_dir(out):
    dirs = sorted(out.glob("images.*"))
    if len(dirs) != 1:
        raise Fail(f"expected one images.* directory in {out}, found {len(dirs)}")
    return dirs[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lean", action="store_true",
                    help="also replay all 19 Lean modules and the generated Emitted.lean with leanchecker --fresh")
    ap.add_argument("--out", help="output directory (default: fresh temporary directory)")
    args = ap.parse_args()
    out = Path(args.out).resolve() if args.out else Path(tempfile.mkdtemp(prefix="d5stripe-verify."))
    try:
        check_sums()
        check_toolchain(args.lean)

        text = run_mode("cpu", out / "cpu")
        require(text, ["errors=0", "stripe_cpu=PASS", "sanitizer=PASS", "policy_sanitizer=PASS",
                       "five_sanitizer=PASS", "pair_sanitizer=PASS", "likelihood_sanitizer=PASS",
                       "clock_sanitizer=PASS", "cylinder_sanitizer=PASS"], "cpu")
        digest_of(out / "cpu" / "bank.csv", "bank.csv")

        text = run_mode("paired", out / "paired")
        require(text, ["paired_transform_sanitizer=PASS", "paired_replay=PASS"], "paired")

        mode = "certify" if args.lean else "sky"
        text = run_mode(mode, out / mode)
        markers = ["ridge_sanitizer=PASS", "sky_sanitizer=PASS", "response_sanitizer=PASS",
                   "envelope_replay=PASS"]
        if args.lean:
            markers += ["fresh_Stripe=PASS", "fresh_Quiet=PASS", "fresh_Odds=PASS", "fresh_Switch=PASS",
                        "fresh_Bound=PASS", "fresh_Emitted=PASS"]
        require(text, markers, mode)
        imgs = images_dir(out / mode)
        for name in ("decoder.dat", "ridge.dat", "shelf.dat"):
            digest_of(imgs / name, name)
        if args.lean:
            digest_of(out / mode / "Emitted.lean", "Emitted.lean")
    except Fail as e:
        print(f"VERIFY_ALL=FAIL: {e}", file=sys.stderr)
        print(f"outputs kept in {out}", file=sys.stderr)
        return 1
    print(f"outputs in {out}")
    print("VERIFY_ALL=PASS" + (" (with Lean)" if args.lean else " (CPU; rerun with --lean for proofs)"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
