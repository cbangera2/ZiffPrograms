# Reproducible performance benchmark

`benchmark.py` compiles two executables in a temporary directory:

1. the historical `perconebond.cpp` from revision `24ad20a`;
2. the current corrected v2 `perconebond.cpp`.

It runs the same growth workload repeatedly and reports median, minimum,
maximum, standard deviation, throughput, single-thread speedup, and optimized
thread scaling. The historical source is patched only to stop at `--runs` and
to disable its periodic report branch; its algorithm is otherwise unchanged.

Run from the repository root:

```sh
python3 benchmarks/benchmark.py \
  --threads 1,2,4,8,9 \
  --json-output benchmarks/results-linux-x86_64-v2.json \
  --markdown-output benchmarks/results-linux-x86_64-v2.md
```

The default optimized workload is 1,000 trials with three measured
repetitions and optimized thread counts of 1, 2, 4, and 8. The corrected v2
kernel can reach the cap for a substantial fraction of trials near `p_c`, so
the default is intentionally a short smoke run. The historical
program defaults to 1,000 trials because its 10-million-entry hash-table
reservation is cleared on every trial; a literal 1,000,000-trial historical
run is not a practical five-minute benchmark. Results compare normalized
trials/second. Use `--baseline-runs` to request a different historical sample
size, including `--baseline-runs 1000000` when deliberately measuring the
unoptimized scaling failure.

For a quick smoke run:

```sh
python3 benchmarks/benchmark.py \
  --runs 10000 --baseline-runs 100 --repeats 2 --warmups 0 --threads 1,2
```

The benchmark is wall-clock throughput, including process startup. Use the
single-thread row for the closest estimate of the code-path improvement and
report multi-thread rows separately as scaling. The historical implementation
has known correctness and accounting defects; therefore these numbers are not
a claim that both implementations produce equivalent scientific samples.

The current corrected-v2 Linux smoke result is recorded in
[`results-linux-x86_64-v2.md`](results-linux-x86_64-v2.md). The older generic
result files are retained as an audit trail but are explicitly marked
invalidated because they benchmarked the v1 sampler.

GPU benchmarking is intentionally not included in this VM-specific harness:
the current Linux VM exposes no GPU device, driver, or compute runtime. Run the
same harness on a GPU-enabled host only after adding a separate, validated GPU
implementation.

For a longer max-parallelism pass on this VM, use all available CPUs explicitly:

```sh
python3 benchmarks/benchmark.py \
  --skip-baseline --runs 250000000 --repeats 1 --warmups 0 --threads 9
```

The recorded 9-worker long-run results are in
[`results-linux-x86_64-threads9.md`](results-linux-x86_64-threads9.md).
