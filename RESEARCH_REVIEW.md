# Second review of the performance and percolation plan

**Review date:** 2026-07-31
**Reviewed baseline:** `24ad20a`
**Inputs:** `RESEARCH_FINDINGS.md`, three independent subagent reports, local source inspection, compiler diagnostics, and the curated paper archive in `papers/`

## Review conclusion

The first-pass plan is directionally sound, but it needs one important
discipline: do not call the GPU or a new percolation observable the main result
until the original model is made explicit and the implementation hazards are
measured. The three independent reviews converged on the same ordering:

```text
queue/boundary/statistical correctness -> typed CPU reference
-> independent-trial CPU parallelism -> measured layout changes
-> batched GPU prototype -> new physics experiments
```

The most defensible first deliverable is therefore a reproducible calibration
and benchmark harness, not a speculative Metal rewrite.

## 1. Independent-review agreement

| Question | Repository audit | Apple Silicon audit | Percolation audit | Review decision |
| --- | --- | --- | --- | --- |
| Is the current queue safe? | No: off-by-one allocation and no full check | Same | Same; overflow can bias cluster tails | Treat as a P0 correctness defect |
| Is the C++ growth implementation equivalent to the C version? | No: seed is not marked in C++ | Same risk | Same; it can resample the root | Add a cross-language fixture before optimization |
| Is raw-coordinate array access safe? | No boundary policy is enforced | Same | Strong warning about aliasing/out-of-range access | Choose infinite-lattice, torus, or finite-box semantics explicitly |
| Is `MAX` an ordinary size bin? | No; it censors the tail | Same | Same; the notebook's last bin is dominated by caps | Mark cap events separately and refit only after this change |
| Is the full-lattice path a GPU candidate? | Only after redesign | Plausible for dense tiled labeling | Not a scientific shortcut | Prototype only after CPU reference and periodic metadata are tested |
| Is sparse growth a good direct GPU candidate? | No | Low/speculative | Only with batched fixed-capacity trials | Keep CPU-first; consider Metal later |
| Is the known `r^2=18,z=60` case new? | No, it matches Ziff's program | Not applicable | No; it is a calibration target | Treat reproduction as validation, not discovery |
| What is the most credible near-term speedup? | Reused compact state and parallel runs | Native arm64 CPU + worker-local state | Needed to obtain independent batches | Implement CPU trial parallelism before GPU work |

This convergence increases confidence in the engineering findings. It does not
replace execution on an Apple Silicon machine; the current environment is
x86_64 Linux, so all Apple performance statements remain hypotheses until
measured on the target hardware.

## 2. Corrections and additions after review

The review adds four items to the first draft:

1. **Use a direct-Bernoulli calibration.** The current growth code samples a
   binomial count and a uniform subset of directions. That is intended to be
   equivalent to independently testing each bond, but a small direct reference
   should verify the equivalence before optimizing the sampler.
2. **Use wrapping observables as an independent threshold check.** The
   `z=60` threshold is already documented in the extended-neighborhood
   literature. A tail exponent alone is too correlated and too sensitive to
   censoring to be the only calibration observable.
3. **Include the expected 2D correction exponent in the fit design.** The
   archived notebook's four-bin linear regression cannot resolve a leading
   correction term and is especially vulnerable because its final bin is a
   hard cap.
4. **Distinguish width-4 strip behavior from square-torus universality.** The
   `multidperc.cpp` default geometry is extremely elongated. It can be a useful
   strip experiment, but it cannot directly be compared with square-torus
   constants without a width/aspect-ratio sweep.

These changes are reflected in `RESEARCH_FINDINGS.md` and the experiment matrix
below.

The first v1 optimized sampler and its benchmark are now explicitly
invalidated. It redrew the site-level uniform while walking the cumulative
binomial tail, so the apparent zero-cap growth and very large v1 speedups were
not measurements of the intended model. The v2 sampler reuses one uniform per
site, has a regression test, and restores the expected roughly 30% cap rate near
the published `r^2=18,z=60` critical point.

## 3. Go/no-go gates

### Gate 0 — build and memory safety

**Go when:** the three programs build with direct includes and warnings treated
as errors for new code; a sanitizer run on small dimensions reports no invalid
access; queue overflow and boundary events are explicit counters.

**No-go conditions:** any out-of-bounds write, unchecked ring overwrite, or
negative/raw coordinate used as a dense-array index.

### Gate 1 — model equivalence

**Go when:** direct Bernoulli-neighbor sampling and conditional binomial-subset
sampling agree on the degree distribution and cluster observables in small
finite cases; C and C++ agree after seed and coordinate semantics are aligned.

**No-go conditions:** seed treatment differs, `z` is inferred only from a
comment, or the model cannot say whether it is infinite-lattice, toroidal, or
finite-box growth.

### Gate 2 — known threshold calibration

**Go when:** the corrected implementation reproduces the established `z=60`
critical region within declared finite-size/statistical uncertainty, and a
simple exact/known lattice provides an additional control.

**No-go conditions:** the estimate changes materially with queue capacity,
coordinate origin, cap, RNG, or fit window.

### Gate 3 — CPU performance

**Go when:** the optimized path is faster on the same hardware and produces
statistically consistent batches with lower or equal memory use.

**No-go conditions:** speed is reported without output suppression, run count,
hardware/compiler flags, or cap/overflow accounting; or a faster kernel changes
the observable distribution outside the error budget.

### Gate 4 — GPU prototype

**Go when:** the CPU model is stable and the GPU design has a bounded frontier,
per-trial overflow classification, independent RNG counters, and no per-trial
readback.

**No-go conditions:** a direct port retains a global hash set or assumes the
current irregular queue will map efficiently to Metal; or GPU/CPU differences
are attributed to physics before RNG and finite-size controls are complete.

## 4. High-risk claims to keep out of a paper draft

The following are reasonable hypotheses but not established results:

- “Apple Silicon makes this GPU-friendly.” The current sparse growth algorithm
  is not GPU-friendly without batching and a new memory model.
- “A changed tail slope is a new exponent.” The current tail contains a large
  cap population and cumulative-bin covariance.
- “The Union Jack result is a universal torus result.” The default lattice is a
  width-4, very long strip and needs aspect-ratio controls.
- “The four-tap generator proves random independence.” It is a historically
  tested generator and a useful reference stream; independent modern streams
  are still needed as a control.
- “A different threshold means a different universality class.” Geometry,
  coordination, anisotropy, connection thresholds, and finite-size corrections
  can all shift estimates without changing the leading class.

## 5. Revised implementation order

1. Preserve the original sources and paper PDFs in the current research commit.
2. Add a minimal portable build/test harness.
3. Repair and test queue capacity, initialization, seed marking, coordinate
   encoding, and explicit truncation.
4. Add CLI parameters and structured result files.
5. Add a slow direct-Bernoulli reference and a corrected binomial-subset path.
6. Add worker-local CPU parallelism with reproducible trial-indexed streams.
7. Benchmark native arm64 CPU versions on the target Mac.
8. Reproduce `r^2=18,z=60` and a small known lattice before scanning new shapes.
9. Add shape/disorder/anisotropy experiments and fit finite-size corrections.
10. Prototype Metal for batched growth or dense connected components only if
    CPU profiling shows a sufficient regular workload.

## 6. Review checklist for the eventual code change

- [x] `CustomQueue` has a tested capacity invariant and reports overflow.
- [x] Long-range growth has one declared coordinate/boundary policy.
- [ ] Seed visitation is identical in C, C++, and the reference implementation.
- [x] `MAX` is represented as right-censoring, not an exact size in the
      optimized C++ path; the legacy C path remains unaudited.
- [x] `ncsqrtot` and all diagnostics are initialized and updated in
      `multidperc.cpp`.
- [x] Output includes seed, stream, probability, `z`, `R2`, dimensions, caps,
      exact/capped/boundary/overflow counts, and version.
- [ ] Direct-bond and binomial-subset samplers agree on a test fixture.
- [x] Binomial-tail inversion reuses one site-level uniform and has a regression
      test; the direct-Bernoulli cross-check remains open.
- [x] Four-tap compatibility is tested by known output words.
- [x] Thread-local state is used; no global RNG/hash/queue is shared.
- [x] Fixed-width types are used where the state is intentionally 32-bit.
- [x] Sanitizers and a deterministic small test run are part of the build.
- [x] Benchmarks report hardware, compiler, flags, input, warm-up, and output
      suppression.
- [ ] GPU work is bounded, batched, and compared against CPU distributions.

## 7. Final review judgment

The project is worth improving, but the first meaningful contribution is likely
to be a clean, reproducible implementation of a known extended-range model and
its finite-size observables. That work can then support a genuinely new study
of correction amplitudes, anisotropic/disordered neighborhoods, or direct versus
indirect reachability. The performance work and the science reinforce one
another only if every optimization remains attached to a reference observable.

## 8. Implementation follow-through

The first safe implementation slice has now been applied:

- `CustomQueue` is a reusable vector-backed FIFO with no mask/size mismatch or
  silent overwrite.
- `FourTapGen.h` directly includes its dependencies and uses 32-bit state with
  an opt-in sample print; the historical stream positions used by the two
  programs are preserved explicitly.
- `multidperc.cpp` uses 32-bit lattice labels, a stable online cluster-count
  variance update, reuses one queue, supports compile-time small dimensions for
  smoke tests, and uses robust horizontal modulo before periodic indexing.
- `perconebond.cpp` uses signed packed `(x,y)` coordinates, a generation-tagged
  open-addressing visited set, explicit seed insertion, right-censored cap
  accounting, full-precision default `p`, CLI parameters, and worker-local
  independent FourTap streams via `--threads`.
- `perconebondNP22longF.c` remains a legacy comparison, but its run-stamp array
  is now explicitly 32-bit, halving the historical LP64 allocation while its
  raw-coordinate and fixed-queue semantics remain clearly marked as unaudited.
- `CMakeLists.txt`, `Makefile`, and `tests/test_core.cpp` provide a portable
  build/test entry point. The legacy dense C program remains available as an
  opt-in comparison target.

Verified in the current x86_64 Linux environment:

```text
make all test                         PASS
make sanitizer                        PASS (LeakSanitizer disabled by environment)
small multidperc sanitizer run       PASS
small perconebond sanitizer run      PASS
v2 benchmark baseline (1,000 trials)  3.324031 s median, 300.840 trials/s
v2 optimized (1,000 trials, 1 worker) 2.372232 s median, 421.544 trials/s, 1.401x
v2 optimized (1,000 trials, 2 workers) 1.242771 s median, 804.654 trials/s, 2.675x
v2 optimized (1,000 trials, 4 workers) 0.615860 s median, 1,623.747 trials/s, 5.397x
v2 optimized (1,000 trials, 8 workers) 0.418236 s median, 2,390.993 trials/s, 7.948x
v2 optimized (1,000 trials, 9 workers) 0.442847 s median, 2,258.115 trials/s, 7.506x
v2 8-worker scaling from one worker 5.672x
```

The benchmark is recorded in
[`benchmarks/results-linux-x86_64-v2.md`](benchmarks/results-linux-x86_64-v2.md).
This is a short corrected-v2 smoke run on the nine-CPU x86_64 VM, not an Apple
Silicon result. The single-thread row is the closest code-path comparison;
multi-thread rows include independent worker parallelism. The old
`results-linux-x86_64*.json/md` files remain as an audit trail but are marked
invalidated and must not be used for current claims.

The threshold scan is also not yet precise enough to improve the literature:
the `65,536`-cap high-tail estimate is `0.023011571994` with a bootstrap
interval spanning roughly `2.3e-6`, and the two-cap/window comparison shifts
the center by several `10^-6`. More runs alone are not sufficient; the next
gate is a matched multi-cap study plus an independent RNG or Newman–Ziff/Q
estimator.
