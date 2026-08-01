# ZiffPrograms

Programs for Professor Robert Ziff regarding percolation research.

## Research notes

- [Performance and percolation research findings](RESEARCH_FINDINGS.md)
- [Second review and implementation gates](RESEARCH_REVIEW.md)
- [Curated Ziff paper archive](papers/README.md)

The paper archive contains public arXiv preprints selected for the algorithms
and models represented here. See its integrity and redistribution note before
publishing a public mirror.

## Build and test

```sh
make all
make test
make sanitizer
```

For reproducible wall-clock comparisons against the pre-optimization version,
see [`benchmarks/README.md`](benchmarks/README.md). The benchmark reports the
historical baseline, single-thread code-path speedup, and optimized thread
scaling separately. The recorded Linux VM results are in
[`benchmarks/results-linux-x86_64.md`](benchmarks/results-linux-x86_64.md) and
the long 9-worker pass is in
[`benchmarks/results-linux-x86_64-threads9.md`](benchmarks/results-linux-x86_64-threads9.md).

The optimized growth program supports independent CPU workers and explicit
experiment parameters, for example:

```sh
build/perconebond --runs 1000000 --threads 4 --prob 0.023011935 \
  --r2 18 --max-cluster 131072 --print-every 0 --outfile results.txt
```

`perconebond` now uses an explicitly bounded infinite-lattice coordinate model;
large clusters are reported as capped rather than silently folded into an exact
tail bin. The original dense C program is retained as a legacy comparison and
is not built by default because its historical default allocation is very large.
