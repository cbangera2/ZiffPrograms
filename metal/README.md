# Metal batched percolation prototype

This directory contains a Mac-only prototype for the corrected `perconebond`
model. It is intentionally separate from the portable CPU build: Linux CI and
the CPU reference do not need an Apple SDK or Metal compiler.

The design assigns one GPU thread to one independent bounded cluster trial.
Each trial owns a fixed-capacity frontier and open-addressed visited table in
device memory. The kernel preserves the CPU model's neighborhood generation,
one-uniform cumulative-binomial draw, partial Fisher–Yates neighbor selection,
infinite-lattice coordinates, and explicit cap classification.

The GPU RNG is a per-trial counter-based SplitMix-style stream. It is not
Ziff's FourTap stream and is not expected to match a CPU trial bit-for-bit.
Compare distributions, cap rates, size-bin survival curves, and scaling before
using the backend for scientific production.

## Build on Apple Silicon

From the repository root on macOS:

```sh
make -f metal/Makefile
```

This produces:

```text
metal/build-metal/metal_perconebond
metal/build-metal/percolation.metallib
```

The host uses shared buffers so results are directly readable after the
command buffer completes. This is a validation-oriented choice; a later
performance pass can move static inputs and intermediate storage to private
resources after the observable output is trusted.

## Smoke test

```sh
metal/build-metal/metal_perconebond \
  --runs 10000 \
  --batch-size 512 \
  --prob 0.023011935 \
  --r2 18 \
  --max-cluster 2048 \
  --seed 301 \
  --outfile /tmp/metal-r18.txt
```

The program prints the Metal device, buffer footprint, exact/capped/invalid
counts, timing, and logarithmic size bins. Increase `--max-cluster` only with a
smaller `--batch-size`: memory scales approximately as

```text
batch_size * max_cluster * 8 bytes          frontier
batch_size * hash_capacity * 8 bytes        visited keys
batch_size * hash_capacity * 1 byte         visited occupancy
```

where `hash_capacity` is the next power of two at least `2*max_cluster`.

## CPU comparison

Run the same bounded workload through CPU v2:

```sh
build/perconebond \
  --runs 10000 --threads 1 --prob 0.023011935 \
  --r2 18 --max-cluster 2048 --seed 301 \
  --print-every 0 --outfile /tmp/cpu-r18.txt
```

Check these first:

1. `z=60`, probability, cap, and model metadata agree.
2. Neither backend reports invalid trials.
3. Exact/capped fractions are close within independent Monte Carlo error.
4. The logarithmic size histograms and survival curves agree over bins below
   the cap.
5. Only after those checks, compare wall-clock throughput and memory.

The random streams differ, so identical seeds do not imply identical trial
histograms. A distribution mismatch is a stop condition, not evidence of new
physics.
