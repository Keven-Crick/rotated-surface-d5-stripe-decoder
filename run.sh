#!/usr/bin/env bash
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
mode=${1:-verify}
arch=${ARCH:-121a}
case $arch in 120a|121a) ;; *) exit 64;; esac
out=${OUT:-$(mktemp -d)}
mkdir -p -- "$out"
out=$(cd "$out" && pwd)
echo "output=$out"
cpu(){
  cc=(${CXX:-g++} -std=c++20 -Wall -Wextra -Werror -fno-exceptions -fno-rtti -static-libgcc)
  "${cc[@]}" -O3 oracle.cpp -o "$out/cpu" -lm
  readelf -d "$out/cpu" | awk '/NEEDED/ {print; n++; if ($NF !~ /^\[(libc\.so\.6|libm\.so\.6|ld-linux-aarch64\.so\.1|ld-linux-x86-64\.so\.2)\]$/) exit 2} END {if (!n) exit 3}'
  "$out/cpu"|tee "$out/cpu.log"
  "${cc[@]}" -O1 -g -fsanitize=address,undefined -no-pie -fno-omit-frame-pointer \
     -fno-sanitize-recover=all oracle.cpp -lm -o "$out/san"
  ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 "$out/san" > "$out/san.log"
  cmp "$out/cpu.log" "$out/san.log"
  echo sanitizer=PASS
  "${cc[@]}" -O3 policy.cpp -o "$out/policy"
  "$out/policy" | tee "$out/policy.log"
  "${cc[@]}" -O1 -g -no-pie -fno-omit-frame-pointer -fsanitize=address,undefined \
    -fno-sanitize-recover=all policy.cpp -o "$out/policy-san"
  "$out/policy-san" > "$out/policy-san.log"
  cmp "$out/policy.log" "$out/policy-san.log"
  echo policy_sanitizer=PASS
  "${cc[@]}" -O3 quiet.cpp -o "$out/quiet"
  "$out/quiet" | tee "$out/quiet.log"
  "${cc[@]}" -O1 -g -no-pie -fno-omit-frame-pointer -fsanitize=address,undefined \
    -fno-sanitize-recover=all quiet.cpp -o "$out/quiet-san"
  "$out/quiet-san" > "$out/quiet-san.log"
  cmp "$out/quiet.log" "$out/quiet-san.log"
  echo five_sanitizer=PASS
  python3 -B threshold.py | tee "$out/threshold.log"
  for r in 3 4 5; do
    python3 -B timed/frontier.py --rounds "$r" | tee "$out/frontier$r.log"
  done
  for unit in pair likelihood clock cylinder; do
    "${cc[@]}" -O3 "timed/$unit.cpp" -o "$out/$unit"
    readelf -d "$out/$unit" | awk '/NEEDED/ {print; n++; if ($NF !~ /^\[(libc\.so\.6|libm\.so\.6|ld-linux-aarch64\.so\.1|ld-linux-x86-64\.so\.2)\]$/) exit 2} END {if (!n) exit 3}'
    "${cc[@]}" -O2 -fsanitize=address,undefined -fno-sanitize-recover=all \
      -fno-omit-frame-pointer -no-pie "timed/$unit.cpp" -o "$out/$unit-san"
    args=()
    name="$unit.log"
    if [[ $unit == likelihood ]]; then name=bank.csv; fi
    if [[ $unit == clock ]]; then args=("$out/bank.csv"); fi
    "$out/$unit" "${args[@]}" > "$out/$name"
    ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 "$out/$unit-san" "${args[@]}" > "$out/$unit-san.log"
    cmp "$out/$name" "$out/$unit-san.log"
    if [[ $unit == likelihood ]]; then sha256sum "$out/$name"; else cat "$out/$name"; fi
    echo "${unit}_sanitizer=PASS"
  done
}
proof(){
  cp Stripe.lean Quiet.lean Odds.lean Switch.lean Bound.lean Radius.lean Bridge.lean Storage.lean Writeback.lean ExactTree.lean Paired.lean Envelope.lean Tiers.lean Hybrid.lean ExportHybrid.lean Packed.lean Regret.lean Compare.lean Third.lean "$out"
  ( cd "$out"; export LEAN_PATH="$PWD"
    ver=$(lean --version);echo "$ver";[[ "$ver" == *'version 4.37.0,'* ]]
    lean -DwarningAsError=true -o Stripe.olean Stripe.lean
    leanchecker --fresh -v Stripe
    echo fresh_Stripe=PASS
    lean -DwarningAsError=true -o Quiet.olean Quiet.lean
    leanchecker --fresh -v Quiet
    echo fresh_Quiet=PASS
    lean -DwarningAsError=true -o Odds.olean Odds.lean
    leanchecker --fresh -v Odds
    echo fresh_Odds=PASS
    lean -DwarningAsError=true -o Switch.olean Switch.lean
    leanchecker --fresh -v Switch
    echo fresh_Switch=PASS
    lean -j1 -DwarningAsError=true -o Bound.olean Bound.lean
    leanchecker --fresh -v Bound
    echo fresh_Bound=PASS
    for unit in Radius Bridge Storage Writeback ExactTree Paired Envelope Tiers Hybrid ExportHybrid Packed Regret Compare Third; do
      lean -j1 -DwarningAsError=true -o "$unit.olean" "$unit.lean"
      leanchecker --fresh -v "$unit"
    done
  )
}
build(){
  nvcc --version
  if ! nvcc -O3 -std=c++20 -gencode "arch=compute_$arch,code=sm_$arch" --ftz=false \
    -cudart static -Xptxas=-v,-warn-spills -Xcompiler=-static-libstdc++,-static-libgcc \
    bench.cu -o "$out/stripe$arch" >"$out/ptxas.log" 2>&1; then
    cat "$out/ptxas.log" >&2; exit 1
  fi
  python3 audit.py "$out/stripe$arch" "$out/ptxas.log" "$arch"
}
route_build(){
  nvcc --version
  if ! nvcc -O3 -std=c++20 -gencode "arch=compute_$arch,code=sm_$arch" --ftz=false \
    -cudart static -Xptxas=-v,-warn-spills -Xcompiler=-static-libstdc++,-static-libgcc \
    timed/router.cu -o "$out/route$arch" >"$out/route.log" 2>&1;then
    cat "$out/route.log" >&2;exit 1
  fi
  python3 audit.py "$out/route$arch" "$out/route.log" "$arch" router
}
classical(){
  cc=(${CXX:-g++} -std=c++17 -O3 -march=native -Wall -Wextra -Werror -fno-exceptions -fno-rtti)
  "${cc[@]}" -DPATCH_MAIN -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer classical/patch.cc -o "$out/patch-san"
  "$out/patch-san"
  "${cc[@]}" -fPIC -shared -Wl,--as-needed classical/patch.cc -o "$out/patch.so"
  ldd "$out/patch.so"
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -B classical/compare.py "$out/patch.so" --batch 65536 --sweeps 20 --pressure-mib 96 > "$out/comparison.json"
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -B timed/curves.py --shots 1000000 --chunk 65536 --seed 251735 > "$out/five.json"
  echo "see $out/comparison.json and $out/five.json"
  frontier
}
frontier(){
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  cc=(${CXX:-g++} -std=c++20 -O3 -march=native -Wall -Wextra -Werror -fno-exceptions -fno-rtti -static-libgcc)
  "${cc[@]}" timed/likelihood.cpp -o "$out/likelihood"
  "$out/likelihood" > "$out/bank.csv"
  python3 -B timed/gain.py "$out/bank.csv" "$out/tie.csv"
  "${cc[@]}" -DFILTER_MAIN -O1 -no-pie -fsanitize=address,undefined \
       -fno-sanitize-recover=all timed/router.cpp -o "$out/san-gather"
  "$out/san-gather"
  "${cc[@]}" -shared -fPIC timed/router.cpp -o "$out/route.so"
  readelf -d "$out/route.so" | grep NEEDED
  python3 -B timed/batch.py "$out/route.so" "$out/tie.csv" "$out/metrics.json"
  python3 -B timed/batch.py "$out/route.so" "$out/tie.csv" "$out/batch_all.json" --strict
  python3 -B timed/batch.py "$out/route.so" "$out/tie.csv" "$out/batch_merged.json" --strict --weighted
  python3 -B timed/appeal.py "$out/route.so" |tee "$out/appeal.log"
  python3 -B timed/batch.py "$out/route.so" "$out/tie.csv" "$out/bm-merged.json" --strict --bridge --weighted
  python3 -B timed/batch.py "$out/route.so" "$out/tie.csv" "$out/bm-unit.json" --strict --bridge
  python3 -B timed/shunt.py "$out/route.so" "$out/tie.csv" "$out/routed.json"
  python3 -B timed/merged.py "$out/bank.csv" "$out/merged.json"
  echo "see $out/metrics.json, $out/routed.json and $out/merged.json"
}
paired_cc(){
  cc=(${CXX:-g++} -std=c++20 -Wall -Wextra -Werror -fno-exceptions -fno-rtti -static-libgcc)
  "${cc[@]}" -O3 -march=native paired.cpp -lm -o "$out/paired"
  readelf -d "$out/paired" | awk '/NEEDED/ {print; n++; if ($NF !~ /^\[(libc\.so\.6|libm\.so\.6|ld-linux-aarch64\.so\.1|ld-linux-x86-64\.so\.2)\]$/) exit 2} END {if (!n) exit 3}'
}
paired(){
  paired_cc
  "$out/paired" transform |tee "$out/paired-walsh.log"
  "${cc[@]}" -O2 -march=native -no-pie -fsanitize=address,undefined -fno-omit-frame-pointer \
      -fno-sanitize-recover=all paired.cpp -lm -o "$out/paired-san"
  ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 "$out/paired-san" transform > "$out/paired-san.log"
  cmp "$out/paired-walsh.log" "$out/paired-san.log"
  echo paired_transform_sanitizer=PASS
  "$out/paired" spectrum > "$out/paired-gain.log"
  "$out/paired" ties > "$out/paired-ties.log"
  python3 -B paired.py "$out" "$out/paired-rates.csv" |tee "$out/paired-check.log"
  cmp "$out/paired-rates.csv" evidence/paired-rates.csv
  cmp "$out/paired-check.log" evidence/paired-check.log
  echo paired_replay=PASS
}
duo_build(){
  nvcc --version
  if ! nvcc -O3 -std=c++20 -gencode "arch=compute_$arch,code=sm_$arch" --ftz=false \
    -cudart static -Xptxas=-v,-warn-spills -Xcompiler=-static-libstdc++,-static-libgcc \
    duo.cu -o "$out/duo$arch" >"$out/duo$arch.ptxas" 2>&1; then
    cat "$out/duo$arch.ptxas" >&2; exit 1
  fi
  python3 -B audit.py "$out/duo$arch" "$out/duo$arch.ptxas" "$arch" duo
}
sky(){
  paired_cc
  base=$(mktemp -d "$out/images.XXXXXXXX")
  "$out/paired" emit "$base/decoder.dat"
  for prog in ridge sky response;do
    case $prog in
      ridge) args=("$base/decoder.dat" "$base/ridge.dat");;
      sky) args=("$base/decoder.dat" "$base/ridge.dat" "$base/shelf.dat");;
      response) args=("$base/ridge.dat" "$base/shelf.dat");;
    esac
    "${cc[@]}" -O3 -march=native "$prog.cpp" -lm -o "$out/$prog"
    readelf -d "$out/$prog" | awk '/NEEDED/ {print; n++; if ($NF !~ /^\[(libc\.so\.6|libm\.so\.6|ld-linux-aarch64\.so\.1|ld-linux-x86-64\.so\.2)\]$/) exit 2} END {if (!n) exit 3}'
    "$out/$prog" "${args[@]}" |tee "$out/$prog.log"
    "${cc[@]}" -O2 -march=native -no-pie -fsanitize=address,undefined -fno-omit-frame-pointer \
        -fno-sanitize-recover=all "$prog.cpp" -lm -o "$out/$prog-san"
    if [[ $prog == ridge ]];then args=("$base/decoder.dat");fi
    if [[ $prog == sky ]];then args[2]="$base/second.dat";fi
    ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 "$out/$prog-san" "${args[@]}" > "$out/$prog-san.log"
    cmp "$out/$prog.log" "$out/$prog-san.log"
    echo "${prog}_sanitizer=PASS"
  done
  cmp "$base/shelf.dat" "$base/second.dat"
  sha256sum "$base"/{decoder,ridge,shelf}.dat
  python3 -B sky.py "$out" |tee "$out/checks.log"
  cmp "$out/optimum.csv" evidence/optimum.csv
  echo envelope_replay=PASS
}
certify(){
  proof
  sky
  python3 -B emit.py "$base/decoder.dat" "$base/ridge.dat" "$base/shelf.dat" > "$out/Emitted.lean"
  (cd "$out"; export LEAN_PATH="$PWD"
    lean --run ExportHybrid.lean "$base/decoder.dat"
    sha256sum Emitted.lean
    lean -j1 -DwarningAsError=true -o Emitted.olean Emitted.lean
    leanchecker --fresh -v Emitted
    echo fresh_Emitted=PASS
  )
}
case $mode in
  refit)
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 -uB classical/refit.py | tee "$out/refit.log";;
  correlated)
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 -uB classical/correlated.py "${BP:-100}" | tee "$out/correlated.log";;
  certify) certify;;
  sky) sky;;
  duo_build) duo_build;;
  duo_live)
    duo_build
    paired_cc
    base=$(mktemp -d "$out/img.XXXXXXXX")
    "$out/paired" emit "$base/decoder.dat"
    "${cc[@]}" -O3 -march=native ridge.cpp -lm -o "$out/ridge"
    "$out/ridge" "$base/decoder.dat" "$base/ridge.dat"
    sha256sum "$base/decoder.dat" "$base/ridge.dat"
    "$out/duo$arch" "$base/decoder.dat" "$base/ridge.dat" |tee "$out/duo.log"
    python3 -B duo.py "$out/duo.log" > "$out/duo.csv";;
  paired) paired;;
  verify) proof; cpu;;
  cpu) cpu;;
  lean) proof;;
  build) build;;
  route_build) route_build;;
  route_live)
    route_build
    ${CXX:-g++} -std=c++20 -Wall -Wextra -Werror -fno-exceptions -fno-rtti -static-libgcc \
       -O3 timed/likelihood.cpp -o "$out/likelihood"
    "$out/likelihood" > "$out/bank.csv"
    "$out/route$arch" "$out/bank.csv" | tee "$out/route_gpu.log";;
  live) build; "$out/stripe$arch"|tee "$out/gpu.log";;
  classical) classical;;
  frontier) frontier;;
  *) echo 'Use verify|paired|sky|certify|correlated|refit|duo_build|duo_live|cpu|lean|build|live|classical|frontier|route_build|route_live' >&2; exit 64;;
esac
