# ZiffPrograms performance and percolation research findings

**Repository:** `cbangera2/ZiffPrograms`
**Baseline reviewed:** `24ad20a7b8ce940b6a5ae6f1d0d86a51a886669a` (`24ad20a`)
**Research pass:** 2026-07-31
**Scope:** repository audit, Ziff literature review, Apple Silicon CPU/GPU feasibility, and candidate experiments

## Executive summary

The repository contains scientifically interesting prototypes, but the first
priority is correctness and reproducibility. The initial audit found no tests,
benchmarks, build files, or command-line parameters; the current implementation
slice now supplies those for the corrected C++ path while preserving the legacy
programs for comparison. Several high-severity issues can change the measured
distribution or invoke undefined behavior:

1. `CustomQueue` allocates 65,535 entries but masks indices with `65,535`, so
   index 65,535 can be written one past the vector.
2. The long-range growth queues can overwrite pending entries: `MAX=131072`
   pushes are allowed, while the circular storage has only 32,768 slots.
3. The C++ growth program does not mark its seed as visited, unlike the C
   version, so the seed can be processed a second time.
4. The single-cluster implementations use raw flattened coordinates as array
   indices/keys without enforcing a boundary policy. A sufficiently large
   excursion can alias a different row or leave the array.
5. The cap `MAX=131072` is treated as an ordinary histogram bin. The notebook's
   embedded data put 1,971,666 of 6,684,672 runs in that final bin (29.495%),
   so its four-bin tail regression is not evidence for an uncensored critical
   tail.
6. `ncsqrtot` is not initialized in `multidperc.cpp`, and `count2`/`ntrials`
   are never populated in the growth programs.
7. The repository calls `multidperc.cpp` bond percolation even though it samples
   occupied sites, and the long-range comments mention `z=8` while the code
   constructs 60 neighbors.

These are not cosmetic issues. Any speedup should be validated against a small,
slow reference and should report truncation, boundary events, and independent
random streams. The safest high-value path is:

```text
reference correctness -> typed/checked CPU core -> independent-run parallelism
-> reproducible benchmark suite -> batched GPU prototype -> scientific scan
```

The most plausible near-term scientific opportunity is a controlled study of
extended-range and distorted neighborhoods: reproduce the known `r^2=18`,
`z=60` case, then measure how neighborhood shape, anisotropy, geometric
disorder, and direct-vs-indirect connectivity alter finite-size corrections.
That program follows Robert Ziff's published work while leaving room for a
genuinely new result.

The first optimized sampler (`cpu-v1`) is not a valid scientific baseline. It
redrew a fresh uniform variate on each cumulative-binomial-tail comparison,
which changes the intended one-site binomial draw into a different growth
process. `cpu-v2-20260731` restores the historical one-uniform inversion,
adds a unit test, and invalidates the v1 performance and threshold outputs.

## 1. Repository and algorithm inventory

| File | Role | Current model | Main risk |
| --- | --- | --- | --- |
| `multidperc.cpp` | Full-lattice cluster labeling | Site occupancy on a periodic width-4, height-2^20 Union Jack-like lattice; parity selects 8- or 4-neighbor connectivity | Uninitialized variance accumulator; large `long` arrays; unsafe queue; hard-coded run count |
| `perconebond.cpp` | Single-cluster growth | Long-range bond growth with all integer offsets satisfying `x^2+y^2<=18` | Hash-table clearing, missing seed mark, raw-coordinate boundary behavior, capped tail |
| `perconebondNP22longF.c` | C growth implementation | Same growth law with dense generation-stamped visitation array | About 2 GiB of `long` stamps at default dimensions; raw coordinate indexing |
| `CustomQueue.h` | BFS queue | Fixed ring buffer indexed by a bit mask | Off-by-one allocation and no full-queue check |
| `FourTapGen.h` | RNG | Ziff's four-tap XOR shift-register generator | Missing direct includes; platform-dependent `long`; global mutable state; constructor side effects |
| `robin_hood.h` | Hash set dependency | Vendored robin-hood flat hash table | `visit.clear()` touches table metadata proportional to reserved capacity |
| `analysis_notebook_final.ipynb` | Histogram analysis | Hard-coded output and four-bin regression | Censored final bin, NaNs, no reproducible input/fit manifest |

There is no Makefile, CMake project, package manifest, test directory,
benchmark harness, command-line parser, or CI workflow. The initial compile
audit found that `multidperc.cpp` fails under a normal g++ invocation because
`uint32_t` and `uint64_t` are used without directly including `<cstdint>`.
`perconebond.cpp` and `perconebondNP22longF.c` compile with warnings, but their
warnings include unused diagnostics that are currently printed as `NaN` or are
not connected to the measurement path.

### `multidperc.cpp` work model

At the defaults, the program has `N=WIDTH*HEIGHT=4,194,304` sites. Each run:

1. draws an occupancy value for every site;
2. writes every site into `lat`;
3. scans every site;
4. runs a queue-based flood fill for each occupied component;
5. tracks horizontal winding using `lat2`; and
6. updates cluster and wrapping histograms.

This is Θ(`runs*N`) even when the occupied fraction is small. At
`RUNSMAX=100,000,000`, the fill loop alone represents roughly
`4.19e14` site iterations. On LP64 systems, each `long` is typically eight
bytes, so the two global lattice arrays occupy about 64 MiB before queues and
other state.

The parity-dependent neighbor rule is consistent with the triangular/Union
Jack style of test represented in Ziff's finite matching-lattice work, but the
program's description should explicitly call it site percolation unless a
future version changes the sampling to bonds.

### `perconebond*.cpp/.c` work model

The growth programs construct the 60 integer offsets in the radius-squared-18
disk and sample an open-neighbor count from a cumulative binomial table. The
code then uses a partial Fisher–Yates shuffle to select distinct offsets. This
is a Leath-style single-cluster method, not a full-lattice connected-components
calculation.

The corrected C++ path samples one uniform variate per processed site and
reuses it for the cumulative tail. A fresh draw inside that comparison loop is
not equivalent; it suppresses growth and produces a different process. The
v2 report labels the model as infinite-lattice growth, records exact versus
capped runs, and uses independent worker-local streams.

At the current `PROB=0.0230119`, the expected number of open neighbors is
`60p≈1.380714`. Robert Ziff's 2021 paper gives the more precise critical value
for the corresponding `r^2=18, z=60` case as approximately
`p_c=0.023011935`. The code should accept the probability as a parameter and
record its full precision in output metadata.

The initial C++ version reserved a ten-million-entry hash table even though
the per-run cap is 131,072 pushes. The corrected C++ path uses a
generation-tagged open-addressing table sized to the requested cap, so it can
reuse worker-local storage without clearing a ten-million-entry table. The C
version's generation-stamped array avoids clearing the whole visitation map,
but its default `16384^2` `long` array is about 2 GiB and its raw coordinates
are not safely bounded. New measurements should use the corrected C++ path.

## 2. Correctness blockers to fix before optimization

### 2.1 Queue contract

`CustomQueue` uses `index & size` as a ring index. That is valid only when
`size=2^k-1` and the backing allocation has `size+1` slots. The current
constructor allocates `size` slots, so `S=65535` admits the invalid index 65535.
The long-range macros do allocate `S+1`, but they do not detect a full queue.

The replacement should make the contract explicit:

- store `capacity` and `mask=capacity-1` separately;
- require a power-of-two capacity;
- allocate exactly `capacity` entries;
- maintain `head`, `tail`, and a full condition, or grow a vector safely;
- count and report overflow rather than silently overwriting work;
- include a unit test that pushes/pops through wraparound and attempts one
  more than capacity.

For scientific runs, a queue overflow must be a hard error or a separately
reported censored trial. It cannot be treated as a valid cluster.

### 2.2 Seed and boundary semantics

The initial C++ long-range program pushed the seed without inserting it into
`visit`; the corrected C++ path now inserts the seed explicitly. The legacy C
version stamps the seed, but the two legacy implementations still need a
cross-language fixture before they can be treated as equivalent.

The model also needs a declared coordinate policy:

- **Infinite-lattice growth:** use signed `(x,y)` coordinates or a sparse key;
  do not index a finite array without a proven bound.
- **Periodic torus:** canonicalize coordinates before lookup and carry winding
  or displacement metadata separately.
- **Finite box:** reject or count out-of-box neighbors; report boundary-hit
  events and avoid fitting runs that hit the boundary unless the model calls
  for absorbing boundaries.

`xmax` currently records a quantity but does not enforce a policy. The code
  should not silently rely on a rare-event assumption that clusters stay inside
  the allocated box.

### 2.3 Truncation and statistical output

`MAX=131072` is a censoring threshold. A run that reaches the cap must be
recorded as `size >= MAX`, not interpreted as an ordinary exact-size/log bin.
The corrected C++ output records the cap separately and the analysis fits only
below the selected cap. The output includes at least:

```text
exact_runs, capped_runs, queue_overflow_runs, boundary_hit_runs,
max_observed_size, seed, probability, neighbor_count, code_version
```

The notebook should exclude capped runs from an exact cluster-size regression,
or use a censored-data method that is documented explicitly. It should not
regress four points when the final point is mostly a cap artifact.

### 2.4 Randomness and reproducibility

The four-tap generator is important historical code, so it should remain as a
reference backend. It should also become a normal header-only component:

- include `<cstdint>` and `<cstdio>` directly;
- use `std::uint32_t` for the 32-bit state and `std::uint64_t` for counters;
- remove constructor-time printing and make warm-up explicit;
- expose a deterministic seed/stream API;
- preserve a compatibility mode whose first outputs are tested against the
  archived reference;
- use independent stream derivation for parallel workers.

Parallelism must not be implemented by copying one mutable RNG state into
threads. A run should be identified by `(base_seed, stream_id, run_id)` and
produce the same stream regardless of worker scheduling. Counter-based RNGs
are attractive for new backends; they do not replace the four-tap reference,
because bit-for-bit streams are then intentionally different.

## 3. Literature findings and direct implications

The full set of public preprints is indexed in [`papers/README.md`](papers/README.md).
The following chain is the most relevant to this codebase.

| Literature result | Implication for this repository |
| --- | --- |
| Newman–Ziff's microcanonical method can obtain observables across `p` in one linear-work run using random site/bond order and union-find. | For `multidperc`, add a reference Newman–Ziff implementation for square/Union Jack lattices before investing in repeated fixed-`p` full scans. It may dominate repeated fill-and-BFS when many probabilities are needed. |
| Ziff's four-tap paper documents the exact taps and `M=16383` generator family. | Preserve the current stream as a compatibility/reference path; optimize around it or add a separately validated RNG rather than silently changing historical output. |
| Lorenz–Ziff use single-cluster growth, cutoff accounting, and block memory for extended neighborhoods. | The `perconebond` family is conceptually aligned with the growth literature, but cap events, boundary semantics, and memory layout must be made explicit. |
| Ziff's 2021 extended-neighborhood study uses `r^2=18, z=60, p_c≈0.023011935` and analyzes the critical tail with `τ−2=5/91`, `σ=36/91`, and a correction exponent. | Reproduce this exact case with the corrected code and a non-censored range before exploring new neighborhoods. |
| Finite matching-lattice work gives exact periodic cluster/wrapping relations for special 2D lattices. | Use the Union Jack/triangular case as a regression oracle for wrapping probabilities and cluster counts, including aspect-ratio dependence. |
| Cluster-number studies distinguish non-universal bulk density from universal finite-size/scaling structure. | Report raw density and universal combinations separately; do not call a raw cluster-density shift a new universal law. |
| Recent Ziff-coauthored work studies distorted square/triangular and simple-cubic/body-centered-cubic lattices, connection thresholds, anisotropy, and random compact diamond neighborhoods. | Implement neighborhood generation as a data/configuration layer. Then one engine can test shape, disorder, and anisotropy without rewriting the growth kernel. |
| Five-dimensional extended-range work provides a higher-dimensional validation target. | Treat 5D as a later stress test for coordinate representation and neighbor generation, not as the first GPU target. |

### Relevant known critical case

For the disk of integer offsets with `r^2<=18`, there are 60 nonzero
neighbors. The literature value is approximately:

```text
z = 60
p_c = 0.023011935 (approximately; retain the paper's stated precision)
R0 = (z-1) p_c ≈ 1.3577
```

The intended 2D critical cluster-tail comparison is of the form

\[
P_{\ge s} \sim A s^{\tau-2}
\left[1+B(p-p_c)s^\sigma+C s^{-\Omega}+\cdots\right],
\]

with `τ−2=5/91` and `σ=36/91` for ordinary 2D percolation. A fit should
estimate the threshold and correction terms jointly or use a pre-registered
window; fitting a few final histogram bins after censoring is not sufficient.

## 4. Apple Silicon CPU plan

### Phase A — portable reference and safety

1. Add a small build system with `-Wall -Wextra -Wpedantic`, a sanitizer
   target, and a release target.
2. Split simulation kernels from output/CLI code.
3. Add typed dimensions and checked arithmetic for flattened indices.
4. Add deterministic small-lattice tests for occupancy, cluster count, winding,
   seed handling, queue wraparound, and histogram conservation.
5. Add a reference mode that uses the original four-tap sequence.

### Phase B — data layout and single-run speed

1. Replace `long` state with fixed-width types. Occupancy can be one byte or a
   bitset; labels/visited generations fit in 32 bits for the present grids.
2. Use contiguous row-major arrays and precomputed neighbor offsets.
3. Reuse per-worker queues, histograms, and visitation storage.
4. Replace floating `log2` calls for integer bins with `bit_width`/leading-zero
   operations, with an explicit zero-size case.
5. Split parity-specific kernels in `multidperc` so the inner loop does not
   recompute the neighbor rule.
6. Replace the large hash reservation with one of:
   - a compact generation-stamped sparse map sized to the expected growth;
   - a coordinate vector plus an open-addressing table sized near `MAX`;
   - a dense tile map if a finite periodic box is the declared model.

### Phase C — independent-run parallelism

Each worker should own:

```text
RNG stream, queue/frontier, visited map, histogram, diagnostic counters
```

Workers only merge fixed-size counters at the end. This avoids locks in the
hot loop and maps naturally to Apple Silicon's performance/efficiency cores.
Benchmark 1, 2, 4, 8, and device-appropriate worker counts rather than assuming
that “more threads” is always faster.

### CPU acceptance criteria

The optimized CPU path is acceptable only if:

- small deterministic fixtures match the reference exactly where the same RNG
  stream is promised;
- every trial is classified as exact, capped, boundary-hit, or overflow;
- no sanitizer report occurs on the tested dimensions;
- speed is reported with compiler, architecture, dimensions, probability,
  number of runs, and seed metadata;
- parallel and serial aggregate results agree within predeclared statistical
  error when streams differ.

## 5. Apple Silicon GPU feasibility

### What maps well

- many independent growth trials;
- generating a fixed neighbor table for one or many neighborhood shapes;
- per-trial random-number generation with independent counters;
- fixed-size histogram accumulation followed by a reduction;
- parameter sweeps over distortion, connection threshold, or probability.

### What maps poorly

- one irregular BFS with a dynamically changing global frontier;
- large pointer-rich or hash-based data structures;
- shared mutable RNG state;
- a direct translation of the current robin-hood hash set;
- unbounded clusters with divergent run lengths.

### Recommended Metal design

Start with a **batched single-cluster kernel**:

1. One threadgroup handles one cluster trial, or a small batch of trials.
2. Store the neighbor offsets in constant/device memory.
3. Keep a fixed-capacity frontier in threadgroup memory where it fits; use an
   atomic append index and an explicit overflow flag.
4. Use a generation-stamped or compact per-trial visited structure. For an
   infinite lattice, use bounded tiles or a sparse coordinate scheme rather
   than raw array indexing.
5. Emit per-threadgroup histograms and diagnostic counters.
6. Reduce histograms in a second kernel.

Only after that works should a tiled connected-components kernel be attempted
for `multidperc`: local union-find inside tiles, boundary equivalence merging,
periodic displacement/winding metadata, path compression, and final label
histograms.

Apple's primary documentation to consult during implementation is the [Metal
compute-pass API](https://developer.apple.com/documentation/metal/compute-passes),
[threadgroup memory API](https://developer.apple.com/documentation/metal/mtlcomputecommandencoder/setthreadgroupmemorylength(_:index:)),
[thread execution width](https://developer.apple.com/documentation/metal/mtlcomputepipelinestate/threadexecutionwidth),
[Apple-GPU storage-mode guidance](https://developer.apple.com/documentation/metal/choosing-a-resource-storage-mode-for-apple-gpus),
and [Metal's C++ interface](https://developer.apple.com/metal/cpp/).

The GPU result should be compared to the CPU reference using observable
distributions, not only a handful of aggregate means. A GPU RNG such as Philox
is a new stream; it must not be presented as a bit-for-bit replacement for
Ziff's four-tap stream.

## 6. Candidate scientific experiments

These are hypotheses and validation programs, not claims of discovery.

### Experiment A — exact reproduction of the extended-range benchmark

Reimplement `r^2=18` with `z=60`, the full-precision `p_c`, explicit
infinite-lattice or torus semantics, matched caps (or no cap), and independent
streams. Fit only in a range below the smallest cap used in a comparison.
Compare:

- `P_{>=s}` and its scaled form;
- fitted `p_c`, `τ`, and correction amplitudes;
- cap and boundary rates;
- serial four-tap vs serial independent modern RNG;
- C and C++ implementations.

This is the mandatory scientific gate before any new claim.

### Experiment B — direct versus indirect reachability

Ziff's pandemic study motivates asking how many sites within a prescribed
geometric range are ultimately reached through direct or multi-step paths.
For each cluster, record:

- direct neighbors of the seed;
- sites reachable only through paths of length ≥2;
- Euclidean radius and graph distance;
- fraction of the geometric neighborhood reached;
- cluster mass and boundary contact.

Compare this with a branching-process approximation at low `p`, then measure
where loops and geometric overlap invalidate that approximation.

### Experiment C — shape and disorder at matched coordination

Compare compact disks, squares, diamonds, anisotropic ellipses, random compact
diamonds, and distorted lattices while matching one control variable at a time:

- mean coordination `z`;
- area/density;
- second moment of neighbor distance;
- anisotropy tensor;
- connection-threshold rule.

Measure threshold and finite-size corrections separately. A shift in `p_c`
caused by changed mean degree is not, by itself, a new universality class.

### Experiment D — Union Jack finite-size oracle

For `multidperc`, use the periodic Union Jack/triangular matching-lattice case
to test wrapping probabilities and cluster-number combinations at known special
points. Sweep aspect ratios and widths, and verify the finite-size relation
before optimizing the full height.

### Experiment E — RNG as a scientific control

Run the same physical model with:

1. the historical four-tap stream;
2. a reproducible counter-based stream;
3. a third independent generator.

Compare threshold estimates, tail exponents, wrapping probabilities, and
autocorrelation diagnostics. This can identify whether a seemingly new effect
is an RNG artifact.

### Experiment F — higher-dimensional extension

After 2D/3D results are stable, use the 5D paper as a validation target. Keep
neighbor generation and coordinate storage generic, but do not infer 5D scaling
from 2D correction exponents.

## 7. Experiment matrix and reporting standard

| Axis | Minimum levels | Report |
| --- | --- | --- |
| System size | at least 4 sizes with a factor near 2 | finite-size fit, correction term, raw sizes |
| Probability | below, near, and above the best threshold estimate | full precision and method for locating threshold |
| RNG | four-tap plus two independent streams | seeds/stream IDs and cross-stream differences |
| Backend | reference CPU, optimized CPU, optional Metal | compiler, target, device, kernel version |
| Trials | independent batches, not one undifferentiated count | batch means, standard error, confidence interval |
| Censoring | multiple caps or no cap in the fit window | exact/capped/boundary/overflow counts |
| Neighborhood | shape and distortion controls | `z`, distance moments, anisotropy, connection rule |

Performance numbers should include runs/s, growth sites/s or processed sites/s,
peak memory, and energy if available. Scientific numbers should include the
finite-size range and the correction model. “Faster” and “different” are not
enough without these denominators.

## 8. Recommended implementation order

1. Add the research/paper manifest and a minimal build/test harness.
2. Fix includes, queue allocation/fullness, initialization, seed marking, and
   coordinate policy.
3. Add CLI parameters and machine-readable output with run metadata.
4. Build a reference small-lattice test suite and regenerate the notebook from
   recorded output rather than embedded ad hoc arrays.
5. Implement fixed-width, reused-storage CPU kernels and parallel independent
   runs.
6. Reproduce the known `r^2=18, z=60` critical case and compare with the
   literature.
7. Add the neighborhood/disorder abstraction and execute Experiments B–E.
8. Prototype Metal only for batched independent trials, then compare energy,
   throughput, and statistical agreement.

## 9. v2 reproduction result

The corrected v2 scan used the five-point grid
`0.023001935, 0.023006935, 0.023011935, 0.023016935, 0.023021935`.
For each cap there were four independent batches of 100,000 trials per point
and nine worker threads, for 2,000,000 trials per cap. The `65,536` cap had
29.5–30.6% capped trials; the `16,384` cap had 32.0–32.6% capped trials.

Using the `65,536` data and the `2^9`–`2^15` tail gives
`p_c=0.023011571994`, with a batch-bootstrap 95% interval of
`[0.023009992585, 0.023012879139]`. A combined 40-batch fit restricted below
the lower cap (`2^8`–`2^13`) gives `p_c=0.023007356497` and
`[0.023001527831, 0.023010099500]`. The several-`10^-6` cap/window shift is
larger than the statistical precision needed to claim another published digit.

These are validation results, not a new threshold or exponent. The raw runs
and generated reports are in [`experiments/README.md`](experiments/README.md).

## References

The paper PDFs and stable public links are listed in [`papers/README.md`](papers/README.md).
The most central sources are:

- [Ziff, “Four-tap shift-register-sequence random-number generators,” arXiv:cond-mat/9710104](https://arxiv.org/abs/cond-mat/9710104)
- [Newman and Ziff, “Efficient Monte Carlo algorithm and high-precision results for percolation,” arXiv:cond-mat/0005264](https://arxiv.org/abs/cond-mat/0005264)
- [Newman and Ziff, “A fast Monte Carlo algorithm for site or bond percolation,” arXiv:cond-mat/0101295](https://arxiv.org/abs/cond-mat/0101295)
- [Lorenz and Ziff, “Precise determination of the bond percolation thresholds…,” arXiv:cond-mat/9710044](https://arxiv.org/abs/cond-mat/9710044)
- [Ziff, “Percolation and the pandemic,” arXiv:2101.00550](https://arxiv.org/abs/2101.00550)
- [Mertens and Ziff, “Percolation in finite matching lattices,” arXiv:1603.07289](https://arxiv.org/abs/1603.07289)
- [Xun, Hao, and Ziff, “Universal behavior of site and bond percolation thresholds…,” arXiv:2111.10975](https://arxiv.org/abs/2111.10975)
- [do Amaral, Soares, and Ziff, “Percolation of random compact diamond-shaped systems…,” arXiv:2508.01320](https://arxiv.org/abs/2508.01320)
- [Bhowmik, Mitra, Ziff, and Sensharma, “Site and bond percolation in linearly distorted triangular and square lattices,” arXiv:2602.04818](https://arxiv.org/abs/2602.04818)
