# Extended-range precision experiment

This tool estimates the critical probability for the archived extended-range
case instead of feeding the literature value directly into the simulator.
It runs independent process batches at several probabilities around the
reference `r2=18`, `z=60` target, reconstructs `P_{>=s}` from the kernel's
logarithmic size bins, and fits the leading scaling form using the reference
2-D exponents:

```text
tau - 2 = 5/91
sigma   = 36/91
Omega   = 72/91
```

The joint fit uses

```text
Y(p,s) = s^(tau-2) P_{>=s}
       = A + D (p - p_ref) s^sigma + E s^sigma + C s^(-Omega)
```

so the estimated threshold is `p_c = p_ref - E/D`. Independent batches are
resampled for a bootstrap interval, and neighboring size windows are reported
to expose fit-window sensitivity.

The current kernel is `cpu-v2-20260731`. A prior v1 sampler accidentally drew
a new uniform variate for each cumulative-tail comparison; those first
performance and precision numbers are invalid and are not part of the current
results. The v2 implementation reuses the one site-level variate required by
the historical binomial inversion and has a regression test for that rule.

Run the kernel first with `make all`, then:

```sh
python3 analysis/extended_range_precision.py run \
  --runs 1000000 --batches 4 --threads 1 \
  --max-cluster 65536 \
  --output experiments/extended-range-r18-v2.json

python3 analysis/extended_range_precision.py analyze \
  --input experiments/extended-range-r18-v2.json \
  --min-bin 8 --max-bin 15 \
  --output-json experiments/extended-range-r18-v2-analysis.json \
  --output-markdown experiments/extended-range-r18-v2-analysis.md
```

Use `--threads 1` for the first validation because every process is then a
single independently seeded reference stream. Parallel worker streams can be
tested afterward as a separate backend comparison. Increase `--batches` before
interpreting bootstrap intervals; four batches are only a smoke-level check.
For a cap study, repeat the same p grid with `--max-cluster 16384` and keep
the fit below `2^14`, then compare with a `65536` run fitted below `2^16`.

The checked-in v2 smoke data use five probabilities from `0.023001935` to
`0.023021935`, four independent batches of 100,000 trials per probability,
and nine Linux workers. They are stored under `experiments/`; the raw cap
counts and fit windows are part of the evidence.

This is a reproduction diagnostic. It does not automatically establish a new
digit: cap rates, finite-size corrections, RNG agreement, and fit-window
stability must all pass before comparing precision with a published value.
