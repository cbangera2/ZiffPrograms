#!/usr/bin/env python3
"""Run and analyze the r^2=18, z=60 extended-range growth experiment.

The C++ kernel samples one Leath-style cluster at a fixed p. This tool turns
its logarithmic cluster-size bins into survival estimates P_{>=s}, fits the
leading scaling form across a small p grid, and uses independent process
batches for uncertainty estimates.

The fit is deliberately a validation instrument, not an automatic discovery
claim. It uses the 2-D reference exponents from the archived Ziff study:

    tau - 2 = 5/91, sigma = 36/91, Omega = 72/91.

Run the `run` subcommand first, then analyze its JSON with `analyze`.
NumPy is the only non-standard Python dependency.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, MutableMapping, Sequence, Tuple

import numpy as np


TAU_MINUS_2 = 5.0 / 91.0
SIGMA = 36.0 / 91.0
OMEGA = 72.0 / 91.0
REFERENCE_PC = 0.023011935
MAX_SEED = 2147483646


def parse_probabilities(value: str) -> List[float]:
    probabilities = []
    for token in value.split(","):
        probability = float(token.strip())
        if not 0.0 < probability < 1.0:
            raise argparse.ArgumentTypeError("probabilities must be in (0, 1)")
        if probability not in probabilities:
            probabilities.append(probability)
    if len(probabilities) < 4:
        raise argparse.ArgumentTypeError(
            "at least four probabilities are required for the joint p_c fit"
        )
    return probabilities


def derive_seed(base_seed: int, probability_index: int, batch_index: int) -> int:
    # Deterministic, non-overlapping process-level seeds. The exact stream is
    # recorded in the JSON so the experiment can be replayed byte-for-byte at
    # the report level, while the batch grouping remains independent.
    value = (
        base_seed
        + (probability_index + 1) * 104729
        + (batch_index + 1) * 1009
    ) % MAX_SEED
    return value if value != 0 else 1


def parse_scalar(key: str, value: str):
    integer_keys = {
        "runs",
        "seed",
        "threads",
        "r2",
        "z",
        "max_cluster",
        "exact_runs",
        "capped_runs",
        "invalid_coordinate_runs",
        "interrupted_sites",
        "growth_sites",
        "max_abs_x",
        "max_abs_y",
    }
    if key in integer_keys:
        return int(value)
    if key == "probability":
        return float(value)
    return value


def parse_kernel_report(text: str) -> Dict[str, object]:
    metadata: Dict[str, object] = {}
    size_bins: Dict[str, int] = {}
    section = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("# size_bin"):
            section = "size_bin"
            continue
        if line.startswith("# open_neighbor_count"):
            section = "open_neighbor_count"
            continue
        if line.startswith("#"):
            section = None
            continue
        parts = line.split()
        if section == "size_bin" and len(parts) == 2:
            size_bins[parts[0]] = int(parts[1])
            continue
        if section == "open_neighbor_count":
            continue
        if len(parts) == 2:
            metadata[parts[0]] = parse_scalar(parts[0], parts[1])

    required = {
        "probability",
        "runs",
        "exact_runs",
        "capped_runs",
        "invalid_coordinate_runs",
        "size_bins",
    }
    metadata["size_bins"] = size_bins
    missing = required - set(metadata)
    if missing:
        raise ValueError(f"kernel report is missing fields: {sorted(missing)}")
    if int(metadata["runs"]) <= 0:
        raise ValueError("kernel report has no runs")
    return metadata


def workload_args(
    runs: int,
    probability: float,
    seed: int,
    r2: int,
    max_cluster: int,
    threads: int,
) -> List[str]:
    return [
        "--runs",
        str(runs),
        "--prob",
        format(probability, ".17g"),
        "--seed",
        str(seed),
        "--r2",
        str(r2),
        "--max-cluster",
        str(max_cluster),
        "--threads",
        str(threads),
        "--print-every",
        "0",
        "--outfile",
        "",
    ]


def run_experiment(args: argparse.Namespace) -> Dict[str, object]:
    binary = Path(args.binary).resolve()
    if not binary.exists():
        raise FileNotFoundError(f"kernel binary does not exist: {binary}")

    batches: List[Dict[str, object]] = []
    for probability_index, probability in enumerate(args.probabilities):
        for batch_index in range(args.batches):
            seed = derive_seed(args.seed, probability_index, batch_index)
            command = [
                str(binary),
                *workload_args(
                    args.runs,
                    probability,
                    seed,
                    args.r2,
                    args.max_cluster,
                    args.threads,
                ),
            ]
            started = time.perf_counter()
            completed = subprocess.run(
                command,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=True,
                timeout=args.timeout,
            )
            elapsed = time.perf_counter() - started
            report = parse_kernel_report(completed.stdout)
            report["requested_probability"] = probability
            report["probability_index"] = probability_index
            report["batch_index"] = batch_index
            report["elapsed_sec"] = elapsed
            report["trials_per_sec"] = int(report["runs"]) / elapsed
            batches.append(report)
            print(
                f"p={probability:.12g} batch={batch_index + 1}/{args.batches} "
                f"runs={report['runs']} elapsed={elapsed:.3f}s "
                f"capped={report['capped_runs']}",
                file=sys.stderr,
                flush=True,
            )

    kernel_versions = sorted({
        str(report.get("implementation_version", "unknown"))
        for report in batches
    })
    return {
        "schema_version": 1,
        "experiment": {
            "model": "r2=18 extended-range Leath growth",
            "r2": args.r2,
            "probabilities": args.probabilities,
            "runs_per_batch": args.runs,
            "batches_per_probability": args.batches,
            "threads": args.threads,
            "base_seed": args.seed,
            "max_cluster": args.max_cluster,
            "binary": str(binary),
            "kernel_version": kernel_versions[0]
            if len(kernel_versions) == 1
            else ",".join(kernel_versions),
            "kernel_versions": kernel_versions,
            "exponents": {
                "tau_minus_2": TAU_MINUS_2,
                "sigma": SIGMA,
                "omega": OMEGA,
            },
        },
        "batches": batches,
    }


def grouped_batches(
    batches: Sequence[Mapping[str, object]],
) -> Dict[float, List[Mapping[str, object]]]:
    groups: MutableMapping[float, List[Mapping[str, object]]] = defaultdict(list)
    for batch in batches:
        probability = float(batch.get("requested_probability", batch["probability"]))
        groups[probability].append(batch)
    return dict(sorted(groups.items()))


def pooled_size_bins(batches: Iterable[Mapping[str, object]]) -> Tuple[Dict[int, int], int, int, int]:
    counts: MutableMapping[int, int] = defaultdict(int)
    runs = exact = capped = 0
    for batch in batches:
        runs += int(batch["runs"])
        exact += int(batch["exact_runs"])
        capped += int(batch["capped_runs"])
        for key, value in dict(batch["size_bins"]).items():
            counts[int(key)] += int(value)
    return dict(counts), runs, exact, capped


def make_points(
    batches: Sequence[Mapping[str, object]], min_bin: int, max_bin: int
) -> Tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    List[Dict[str, object]],
    np.ndarray,
]:
    rows: List[Tuple[float, float, float, float]] = []
    diagnostics: List[Dict[str, object]] = []
    for probability, group in grouped_batches(batches).items():
        counts, runs, exact, capped = pooled_size_bins(group)
        max_count_bin = max(max(counts, default=0), max_bin) + 1
        histogram = np.zeros(max_count_bin + 1, dtype=np.float64)
        for index, count in counts.items():
            if index >= histogram.size:
                histogram = np.pad(histogram, (0, index - histogram.size + 1))
            histogram[index] += count
        survival = np.cumsum(histogram[::-1])[::-1]
        diagnostics.append(
            {
                "probability": probability,
                "runs": runs,
                "exact_runs": exact,
                "capped_runs": capped,
                "capped_rate": capped / runs if runs else math.nan,
                "batch_count": len(group),
            }
        )
        for bin_index in range(min_bin, max_bin + 1):
            if bin_index >= survival.size:
                continue
            p_ge = survival[bin_index] / runs
            if not 0.0 < p_ge <= 1.0:
                continue
            size = float(2 ** bin_index)
            rows.append(
                (
                    probability,
                    size ** SIGMA,
                    size ** (-OMEGA),
                    size ** TAU_MINUS_2 * p_ge,
                )
            )
    if len(rows) < 8:
        raise ValueError("not enough non-empty tail points for a fit")
    data = np.asarray(rows, dtype=np.float64)
    return data[:, 0], data[:, 1], data[:, 2], diagnostics, data[:, 3]


def fit_pc(
    batches: Sequence[Mapping[str, object]], min_bin: int, max_bin: int
) -> Dict[str, object]:
    probabilities, x, correction, diagnostics, y = make_points(
        batches, min_bin, max_bin
    )
    reference_probability = float(np.mean(probabilities))
    centered_probability = probabilities - reference_probability
    # Y = A + D (p - p_ref) s^sigma + E s^sigma + C s^-Omega.
    design = np.column_stack(
        [np.ones_like(x), centered_probability * x, x, correction]
    )
    coefficients, residuals, rank, singular_values = np.linalg.lstsq(
        design, y, rcond=None
    )
    if rank < design.shape[1] or abs(coefficients[1]) < 1.0e-18:
        raise ValueError("scaling fit is rank-deficient or has zero p slope")
    estimate = reference_probability - coefficients[2] / coefficients[1]
    fitted = design @ coefficients
    residual = y - fitted
    dof = max(1, len(y) - design.shape[1])
    return {
        "p_c": float(estimate),
        "p_reference": reference_probability,
        "min_bin": min_bin,
        "max_bin": max_bin,
        "min_size": 2 ** min_bin,
        "max_size": 2 ** max_bin,
        "point_count": int(len(y)),
        "rank": int(rank),
        "residual_rms": float(np.sqrt(np.sum(residual * residual) / dof)),
        "coefficients": [float(value) for value in coefficients],
        "singular_values": [float(value) for value in singular_values],
        "diagnostics": diagnostics,
    }


def bootstrap_pc(
    batches: Sequence[Mapping[str, object]],
    min_bin: int,
    max_bin: int,
    replicates: int,
    seed: int,
) -> Dict[str, object]:
    groups = grouped_batches(batches)
    if any(len(group) < 2 for group in groups.values()):
        return {
            "replicates_requested": replicates,
            "replicates_completed": 0,
            "warning": "at least two batches per probability are required",
        }
    rng = np.random.default_rng(seed)
    estimates: List[float] = []
    group_values = list(groups.values())
    for _ in range(replicates):
        resampled: List[Mapping[str, object]] = []
        for group in group_values:
            indices = rng.integers(0, len(group), size=len(group))
            resampled.extend(group[int(index)] for index in indices)
        try:
            estimates.append(float(fit_pc(resampled, min_bin, max_bin)["p_c"]))
        except ValueError:
            continue
    if not estimates:
        return {
            "replicates_requested": replicates,
            "replicates_completed": 0,
            "warning": "all bootstrap fits failed",
        }
    values = np.asarray(estimates, dtype=np.float64)
    return {
        "replicates_requested": replicates,
        "replicates_completed": len(values),
        "seed": seed,
        "mean": float(np.mean(values)),
        "std": float(np.std(values, ddof=1)) if len(values) > 1 else 0.0,
        "ci95_low": float(np.quantile(values, 0.025)),
        "ci95_high": float(np.quantile(values, 0.975)),
    }


def analyze_experiment(args: argparse.Namespace) -> Dict[str, object]:
    source = json.loads(Path(args.input).read_text(encoding="utf-8"))
    batches = source["batches"]
    primary = fit_pc(batches, args.min_bin, args.max_bin)
    bootstrap = bootstrap_pc(
        batches,
        args.min_bin,
        args.max_bin,
        args.bootstrap,
        args.bootstrap_seed,
    )
    windows: List[Dict[str, object]] = []
    for low, high in [
        (args.min_bin, args.max_bin),
        (args.min_bin + 1, args.max_bin),
        (args.min_bin, args.max_bin - 1),
        (args.min_bin + 1, args.max_bin - 1),
    ]:
        if high - low + 1 < 4:
            continue
        try:
            windows.append(fit_pc(batches, low, high))
        except ValueError as error:
            windows.append({"min_bin": low, "max_bin": high, "error": str(error)})

    grouped = grouped_batches(batches)
    cap_rates = [
        int(batch["capped_runs"]) / int(batch["runs"])
        for batch in batches
        if int(batch["runs"]) > 0
    ]
    return {
        "schema_version": 1,
        "input": str(Path(args.input).resolve()),
        "reference_pc": args.reference_pc,
        "reference_difference": primary["p_c"] - args.reference_pc,
        "fit": primary,
        "bootstrap": bootstrap,
        "window_sensitivity": windows,
        "batch_summary": {
            "probabilities": sorted(grouped),
            "total_batches": len(batches),
            "max_batch_capped_rate": max(cap_rates, default=math.nan),
            "all_batches_have_zero_caps": all(rate == 0.0 for rate in cap_rates),
        },
        "exponents": {
            "tau_minus_2": TAU_MINUS_2,
            "sigma": SIGMA,
            "omega": OMEGA,
        },
    }


def markdown_report(result: Mapping[str, object]) -> str:
    fit = result["fit"]
    bootstrap = result["bootstrap"]
    summary = result["batch_summary"]
    lines = [
        "# Extended-range critical-point estimate",
        "",
        "This report is generated by `analysis/extended_range_precision.py`.",
        "It is a reproduction/diagnostic result, not a claim of a new published",
        "digit. The fit uses fixed 2-D reference exponents and tests whether the",
        "estimated threshold is stable across p and size windows.",
        "",
        f"- Input: `{result['input']}`",
        f"- Reference p_c: `{result['reference_pc']:.12g}`",
        f"- Fit window: `2^{fit['min_bin']}` through `2^{fit['max_bin']}`",
        f"- Tail points: `{fit['point_count']}`",
        f"- Total batches: `{summary['total_batches']}`",
        f"- All batches zero-capped: `{summary['all_batches_have_zero_caps']}`",
        "",
        "## Estimate",
        "",
        f"- **p_c = `{fit['p_c']:.12f}`**",
        f"- Difference from reference: `{result['reference_difference']:+.3e}`",
        f"- Residual RMS: `{fit['residual_rms']:.3e}`",
    ]
    if int(bootstrap.get("replicates_completed", 0)):
        lines.extend(
            [
                f"- Batch-bootstrap 95% interval: `[{bootstrap['ci95_low']:.12f}, "
                f"{bootstrap['ci95_high']:.12f}]`",
                f"- Bootstrap standard deviation: `{bootstrap['std']:.3e}`",
            ]
        )
    else:
        lines.append(f"- Bootstrap: `{bootstrap.get('warning', 'unavailable')}`")
    lines.extend(["", "## Fit-window sensitivity", ""])
    lines.append("| min bin | max bin | p_c | residual RMS |")
    lines.append("|---:|---:|---:|---:|")
    for window in result["window_sensitivity"]:
        if "error" in window:
            lines.append(
                f"| {window['min_bin']} | {window['max_bin']} | error | "
                f"{window['error']} |"
            )
        else:
            lines.append(
                f"| {window['min_bin']} | {window['max_bin']} | "
                f"{window['p_c']:.12f} | {window['residual_rms']:.3e} |"
            )
    lines.extend(
        [
            "",
            "## Interpretation guardrails",
            "",
            "The current kernel reports logarithmic size bins and uses a finite",
            "cluster cap. Zero observed cap events is necessary but does not prove",
            "that a tail fit is free of finite-size bias. Reproduction should be",
            "run with multiple caps and independent RNG backends before claiming",
            "more precision than the reference literature.",
            "",
        ]
    )
    return "\n".join(lines)


def add_run_parser(subparsers) -> None:
    parser = subparsers.add_parser("run", help="run independent p-grid batches")
    parser.add_argument("--binary", default="build/perconebond")
    parser.add_argument(
        "--probabilities",
        type=parse_probabilities,
        default=parse_probabilities(
            "0.023009935,0.023010935,0.023011935,0.023012935,0.023013935"
        ),
    )
    parser.add_argument("--runs", type=int, default=1_000_000)
    parser.add_argument("--batches", type=int, default=4)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=301)
    parser.add_argument("--r2", type=int, default=18)
    parser.add_argument("--max-cluster", type=int, default=131072)
    parser.add_argument("--timeout", type=float, default=300.0)
    parser.add_argument("--output", type=Path, required=True)
    parser.set_defaults(handler=run_experiment)


def add_analyze_parser(subparsers) -> None:
    parser = subparsers.add_parser("analyze", help="fit p_c and bootstrap batches")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-markdown", type=Path)
    # Start in the asymptotic tail rather than letting small clusters dominate
    # the fit. Users can lower this explicitly for a sensitivity study.
    parser.add_argument("--min-bin", type=int, default=8)
    parser.add_argument("--max-bin", type=int, default=14)
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--bootstrap-seed", type=int, default=20260731)
    parser.add_argument("--reference-pc", type=float, default=REFERENCE_PC)
    parser.set_defaults(handler=analyze_experiment)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    add_run_parser(subparsers)
    add_analyze_parser(subparsers)
    args = parser.parse_args()

    if args.command == "run":
        if args.runs <= 0 or args.batches <= 0 or args.threads <= 0:
            parser.error("runs, batches, and threads must be positive")
        result = run_experiment(args)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        return 0

    if args.min_bin < 0 or args.max_bin <= args.min_bin:
        parser.error("max-bin must be greater than min-bin >= 0")
    if args.bootstrap < 0:
        parser.error("bootstrap count cannot be negative")
    result = analyze_experiment(args)
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    if args.output_markdown:
        args.output_markdown.parent.mkdir(parents=True, exist_ok=True)
        args.output_markdown.write_text(markdown_report(result), encoding="utf-8")
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
