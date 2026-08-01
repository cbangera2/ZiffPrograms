# Extended-range v2 evidence

These files are reproducibility fixtures for the `r2=18`, `z=60` bond-growth
case discussed in Ziff's extended-neighborhood work. They are diagnostics, not
a claim of a new threshold or an extra published digit.

The v2 kernel uses the historical one-uniform cumulative-binomial inversion,
explicit seed visitation, signed infinite-lattice coordinates, worker-local
FourTap streams, and separate exact/capped counters. The v1 results generated
before the sampler correction were discarded because that implementation drew
a fresh uniform during each tail comparison and therefore sampled a different
process.

## Fixtures

| file | workload | fit window | result |
| --- | --- | --- | --- |
| `extended-range-r18-v2-b4.json` | 20 batches; 100,000 trials per batch; cap 65,536 | `2^9`–`2^15` | `p_c=0.023011571994`, bootstrap 95% `[0.023009992585, 0.023012879139]` |
| `extended-range-r18-v2-cap16384-b4.json` | 20 batches; 100,000 trials per batch; cap 16,384 | `2^8`–`2^13` | `p_c=0.023005175052`, bootstrap 95% `[0.022985556680, 0.023008583983]` |
| `extended-range-r18-v2-combined.json` | both independent cap sets; 40 batches total | `2^8`–`2^13` | `p_c=0.023007356497`, bootstrap 95% `[0.023001527831, 0.023010099500]` |

Each fixture uses the p grid
`0.023001935,0.023006935,0.023011935,0.023016935,0.023021935` and nine
workers. The `65,536` run has approximately 29.5–30.6% capped trials; the
`16,384` run has approximately 32.0–32.6%. The combined fit stays below the
lower cap, but its center still moves by several `10^-6` relative to the
published reference. That cap/window sensitivity is the current limiting
systematic.

Re-run the analysis with:

```sh
python3 analysis/extended_range_precision.py analyze \
  --input experiments/extended-range-r18-v2-b4.json \
  --min-bin 9 --max-bin 15 --bootstrap 1000 \
  --output-json /tmp/r18-v2-analysis.json
```

The raw JSON includes seeds, worker count, kernel version, timing, cap counts,
growth-site counts, and logarithmic size bins. Before using the numbers for a
precision claim, add more independent batches, a second RNG backend, and an
independent threshold observable such as Newman–Ziff/Q or wrapping data.
