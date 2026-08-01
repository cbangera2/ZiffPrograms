# Handoff: Apple Silicon Metal validation

## Objective

Validate and profile the Mac Metal backend for the `r^2=18`, `z=60` extended-
range bond-growth model. The immediate goal is a trustworthy GPU comparison
against CPU v2. This handoff does not authorize a new threshold claim or a
change to the published reference value.

## Current repository state

- CPU correctness reference: `perconebond.cpp`, implementation `cpu-v2-20260731`.
- GPU prototype: `metal/PercolationMetal.metal` and
  `metal/metal_perconebond.mm`.
- The Metal execution path binds its compute pipeline before dispatch,
  reuses batch buffers, and uses an index-only partial Fisher-Yates permutation
  in the kernel. The visited table uses a per-trial occupancy bitmap without
  atomics. The default M1 Pro tuning is 128 threads per threadgroup and a batch
  size of 4096.
- Mac build instructions: `metal/README.md` and `metal/Makefile`.
- Reproduction evidence: `experiments/README.md`.
- Draft PR: https://github.com/cbangera2/ZiffPrograms/pull/1
- The working-tree edit to `papers/ziff_2021_percolation_pandemic.pdf` is
  unrelated and must not be staged into follow-up work.

## Non-negotiable scientific constraints

1. Keep CPU v2 as the correctness oracle.
2. Preserve the 60-neighbor `r^2=18` generation order and infinite-lattice
   signed-coordinate semantics.
3. Use one uniform for the entire cumulative-binomial-tail inversion at each
   processed site. A fresh draw in that loop is a different process.
4. Treat `max_cluster` as right-censoring. Never interpret a capped size as an
   exact tail observation.
5. The Metal RNG is intentionally a separate counter-based stream. Do not
   describe it as bit-for-bit FourTap-compatible until a compact exact FourTap
   implementation is independently verified.
6. Compare cap rates, size-bin distributions, and survival curves before
   reporting throughput or physics.

## First Mac session

From the repository root:

```sh
xcode-select --install  # only if xcrun or clang++ is missing
make -f metal/Makefile
metal/build-metal/metal_perconebond --help
```

Run a small bounded test first:

```sh
metal/build-metal/metal_perconebond \
  --runs 10000 --batch-size 4096 --prob 0.023011935 \
  --r2 18 --max-cluster 2048 --seed 301 \
  --outfile /tmp/metal-r18-10k.txt
```

Then run CPU v2 with the same physical parameters:

```sh
build/perconebond \
  --runs 10000 --threads 1 --prob 0.023011935 \
  --r2 18 --max-cluster 2048 --seed 301 \
  --print-every 0 --outfile /tmp/cpu-r18-10k.txt
```

The Metal output intentionally uses the same `# size_bin count` section so it
can be inspected by the existing Python parser. Do not pool CPU and GPU runs
until their marginal distributions agree.

On the Apple M1 Pro validation host, the final 1,000,000-trial `r2=18`,
`max_cluster=2048` configuration measured 218,037 trials/s inside the Metal
host timer and 209,205 trials/s including process startup (median of two runs;
194.1 MiB batch footprint; 4.46 s GPU command-buffer time). The same workload
measured 36,310 trials/s with CPU v2 single-threaded, 136,612 trials/s with four
CPU workers, and 212,766 trials/s with eight CPU workers. Including process
startup, Metal was 5.76x faster than one CPU worker and 1.53x faster than four;
eight CPU workers remained 1.02x faster than Metal. These are hardware
measurements; repeat them when power state or thermal conditions differ.

## Scaling sequence

Use fixed physical parameters and vary one axis at a time:

```sh
for n in 10000 100000 1000000; do
  metal/build-metal/metal_perconebond \
    --runs "$n" --batch-size 4096 --prob 0.023011935 \
    --r2 18 --max-cluster 2048 --seed 301 \
    --outfile "/tmp/metal-r18-${n}.txt"
done
```

For a larger tail, lower the batch size to bound memory:

```sh
metal/build-metal/metal_perconebond \
  --runs 100000 --batch-size 128 --prob 0.023011935 \
  --r2 18 --max-cluster 16384 --seed 301 \
  --outfile /tmp/metal-r18-cap16384.txt
```

Record Mac model, macOS version, Xcode/Metal compiler version, GPU device
name, `max_cluster`, batch size, total runs, cap rate, host time, GPU time,
and peak memory. Use `time` for end-to-end timing; the program also reports
command-buffer GPU time when Metal provides it.

## Acceptance gates

### Gate 1: build and bounded execution

- `make -f metal/Makefile` succeeds.
- The smoke run exits successfully with zero invalid trials.
- The output reports `z=60`, `backend=metal`, and a real Apple GPU device.

### Gate 2: statistical agreement

- CPU and Metal cap fractions agree within predeclared binomial uncertainty.
- Size-bin survival curves agree below the cap.
- Differences are reproduced across at least three independent seeds.
- No run uses a hash table or frontier capacity that overflows silently.

### Gate 3: performance

- Report end-to-end trials/second and GPU command-buffer trials/second.
- Compare against CPU v2 on the same Mac, with identical run counts and caps.
- Report memory footprint; do not trade correctness for an oversized batch.

### Gate 4: scientific use

Do not use Metal data for a new `p_c`, exponent, or discovery claim until the
RNG/backend comparison and multi-cap analysis are complete. The next rigorous
step after this prototype is an independent threshold observable (for example,
Newman–Ziff/Q or wrapping data), not simply a larger GPU run.

## Likely next engineering tasks

1. Add a host-side histogram comparison tool that computes confidence intervals
   for CPU-vs-Metal size bins and cap rates.
2. Add a cross-backend regression fixture for coordinate-overflow and extreme-
   cap behavior.
3. Move static neighbor/tail inputs to private GPU resources after validating
   shared-buffer results.
4. Profile occupancy and memory bandwidth before changing the one-thread/one-
   trial mapping.
5. Only then evaluate a compact exact-FourTap stream or a separate validated
   counter-based RNG study.

## Apple references

- [Metal compute buffers](https://developer.apple.com/documentation/metal/buffers)
- [`MTLStorageMode.shared`](https://developer.apple.com/documentation/metal/mtlstoragemode/shared)
- [`dispatchThreads(_:threadsPerThreadgroup:)`](https://developer.apple.com/documentation/metal/mtlcomputecommandencoder/dispatchthreads%28_%3Athreadsperthreadgroup%3A%29)
- [`setThreadgroupMemoryLength`](https://developer.apple.com/documentation/metal/mtlcomputecommandencoder/setthreadgroupmemorylength%28_%3Aindex%3A%29)
