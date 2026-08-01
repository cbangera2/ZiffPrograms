# Max-parallelism benchmark: Linux VM, 9 workers

> INVALIDATED: all measurements below used the cpu-v1 sampler. The sampler
> bug was corrected before the v2 measurements; do not use these rates for
> scientific or current performance claims. See
> [`results-linux-x86_64-v2.md`](results-linux-x86_64-v2.md).

This is the long-run supplement to
[`results-linux-x86_64.md`](results-linux-x86_64.md). It uses the 9 logical
CPUs available in the VM and the optimized `perconebond` implementation.

Workload: `p=0.0230119`, `r2=18`, `max_cluster=131072`, seed `301`.

| pass | trials | wall time (s) | trials/s | exact | capped | invalid |
|---|---:|---:|---:|---:|---:|---:|
| 100M replicate 1 | 100,000,000 | 42.613376864 | 2,346,680.956995 | 100,000,000 | 0 | 0 |
| 100M replicate 2 | 100,000,000 | 28.027529979 | 3,567,920.543656 | 100,000,000 | 0 | 0 |
| 100M replicate 3 | 100,000,000 | 27.163004957 | 3,681,477.809922 | 100,000,000 | 0 | 0 |
| 250M long pass | 250,000,000 | 69.942084904 | 3,574,385.870011 | 250,000,000 | 0 | 0 |

The primary long-pass result is **3,574,385.870011 trials/s**. Relative to the
historical baseline median of 93.249329175 trials/s, that is
**38,331.491514× normalized throughput**. This is an end-to-end throughput
comparison, not a claim that the two implementations are scientifically
equivalent; the historical implementation has documented correctness and
scaling defects.

The four completed passes range from 2,346,680.956995 to 3,681,477.809922
trials/s, with a median of 3,571,153.206834 trials/s. That spread shows the VM
is noisy enough that more than roughly 2–3 meaningful hardware-performance
figures would be misleading. All 550,000,000 completed trials were exact and
uncapped.

A 1-billion-trial, 9-worker attempt was stopped after exceeding the five-minute
target and produced no partial report; it is not used in the numbers above.
