#!/usr/bin/env python3
"""Reproducible wall-clock benchmark for the percolation growth kernel.

The historical executable is rebuilt from the pre-optimization revision and
patched only to stop after the requested number of trials. The optimized
executable is rebuilt from the working tree. Both are run with identical model
parameters. This is a throughput benchmark, not a correctness comparison:
the historical implementation has known queue, coordinate, seed, and
accounting defects documented in RESEARCH_FINDINGS.md.
"""

from __future__ import annotations

import argparse
import datetime as _datetime
import json
import os
import platform
import shlex
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, Iterable, List, Sequence


REPO = Path(__file__).resolve().parents[1]
BASELINE_REVISION = "24ad20a7b8ce940b6a5ae6f1d0d86a51a886669a"
DEFAULT_PROBABILITY = "0.0230119"
DEFAULT_R2 = 18
DEFAULT_MAX_CLUSTER = 131072
DEFAULT_SEED = 301


def git_file(revision: str, relative_path: str) -> bytes:
    return subprocess.check_output(
        ["git", "show", f"{revision}:{relative_path}"], cwd=REPO
    )


def replace_define(source: str, name: str, value: str) -> str:
    lines = source.splitlines()
    prefix = f"#define {name}"
    for index, line in enumerate(lines):
        if line.lstrip().startswith(prefix):
            lines[index] = f"#define {name} {value}"
            return "\n".join(lines) + "\n"
    raise RuntimeError(f"could not find {prefix} in historical source")


def power_of_two_above(value: int) -> int:
    result = 1
    while result <= value:
        result <<= 1
    return result


def compiler_version(compiler: Sequence[str]) -> str:
    try:
        completed = subprocess.run(
            [*compiler, "--version"],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"
    return completed.stdout.splitlines()[0] if completed.stdout else "unknown"


def compile_binary(
    compiler: Sequence[str], source: Path, output: Path, threaded: bool
) -> None:
    command = [
        *compiler,
        "-std=c++11",
        "-O3",
        "-Wall",
        "-Wextra",
        "-Wpedantic",
    ]
    if threaded:
        command.append("-pthread")
    command.extend([str(source), "-o", str(output)])
    completed = subprocess.run(
        command,
        cwd=source.parent,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if completed.returncode != 0:
        sys.stderr.write(completed.stderr)
        raise RuntimeError("benchmark compilation failed")


def timed_run(command: Sequence[str], cwd: Path, timeout: float) -> float:
    started = time.perf_counter()
    subprocess.run(
        list(command),
        cwd=cwd,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
        timeout=timeout,
    )
    return time.perf_counter() - started


def collect_samples(
    command: Sequence[str],
    cwd: Path,
    warmups: int,
    repeats: int,
    timeout: float,
) -> List[float]:
    for _ in range(warmups):
        timed_run(command, cwd, timeout)
    return [timed_run(command, cwd, timeout) for _ in range(repeats)]


def summary(samples: Iterable[float], runs: int) -> Dict[str, object]:
    values = list(samples)
    median = statistics.median(values)
    return {
        "samples_sec": values,
        "median_sec": median,
        "min_sec": min(values),
        "max_sec": max(values),
        "stdev_sec": statistics.stdev(values) if len(values) > 1 else 0.0,
        "trials_per_sec": runs / median,
    }


def available_cpu_count() -> int:
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def thread_counts(value: str) -> List[int]:
    result: List[int] = []
    for token in value.split(","):
        count = int(token.strip())
        if count <= 0:
            raise argparse.ArgumentTypeError("thread counts must be positive")
        if count not in result:
            result.append(count)
    if not result:
        raise argparse.ArgumentTypeError("at least one thread count is required")
    return result


def workload_args(
    runs: int, threads: int, probability: str, r2: int, max_cluster: int, seed: int
) -> List[str]:
    return [
        "--runs",
        str(runs),
        "--threads",
        str(threads),
        "--prob",
        probability,
        "--r2",
        str(r2),
        "--max-cluster",
        str(max_cluster),
        "--seed",
        str(seed),
        "--print-every",
        "0",
        "--outfile",
        "",
    ]


def create_historical_source(directory: Path, runs: int) -> Path:
    source = git_file(BASELINE_REVISION, "perconebond.cpp").decode("utf-8")
    source = replace_define(source, "RUNSMAX", str(runs))
    # The old program treats PRINTFREQ as a bit mask. A power of two greater
    # than the run count prevents its periodic report/file-write branch.
    source = replace_define(source, "PRINTFREQ", str(power_of_two_above(runs)))
    source_path = directory / "perconebond_baseline.cpp"
    source_path.write_text(source, encoding="utf-8")
    (directory / "robin_hood.h").write_bytes(
        git_file(BASELINE_REVISION, "robin_hood.h")
    )
    return source_path


def build_commands(
    directory: Path,
    compiler: Sequence[str],
    baseline_runs: int,
    include_baseline: bool,
) -> Dict[str, Path]:
    binaries: Dict[str, Path] = {}
    if include_baseline:
        baseline_source = create_historical_source(directory, baseline_runs)
        baseline_binary = directory / "perconebond_baseline"
        compile_binary(compiler, baseline_source, baseline_binary, threaded=False)
        binaries["baseline"] = baseline_binary
    optimized_binary = directory / "perconebond_optimized"
    compile_binary(
        compiler, REPO / "perconebond.cpp", optimized_binary, threaded=True
    )
    binaries["optimized"] = optimized_binary
    return binaries


def render_markdown(results: Dict[str, object]) -> str:
    metadata = results["metadata"]
    benchmark = results["benchmark"]
    baseline = results.get("baseline")
    optimized = results["optimized"]
    lines = [
        "# Percolation kernel benchmark",
        "",
        "This file is generated by `benchmarks/benchmark.py`.",
        "",
        f"- Date (UTC): `{metadata['timestamp_utc']}`",
        f"- Host: `{metadata['platform']}`",
        f"- Architecture: `{metadata['machine']}`",
        f"- CPU affinity: `{metadata['available_cpus']}` logical CPUs",
        f"- Compiler: `{metadata['compiler_version']}`",
        f"- Optimized trials per sample: `{benchmark['optimized_runs']:,}`",
        f"- Historical trials per sample: `{benchmark['baseline_runs']:,}`",
        f"- Warmups/repeats: `{benchmark['warmups']}/{benchmark['repeats']}`",
        f"- Workload: `p={benchmark['probability']}`, `r2={benchmark['r2']}`, "
        f"`max_cluster={benchmark['max_cluster']}`, `seed={benchmark['seed']}`",
        "",
        "## Wall-clock results",
        "",
        "| implementation | threads | trials/sample | median (s) | min (s) | max (s) | stdev (s) | trials/s | speedup vs baseline |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]

    baseline_rate = None
    if baseline is not None:
        baseline_rate = float(baseline["trials_per_sec"])
        lines.append(
            "| historical baseline | 1 | "
            f"{benchmark['baseline_runs']:,} | {baseline['median_sec']:.6f} | "
            f"{baseline['min_sec']:.6f} | "
            f"{baseline['max_sec']:.6f} | {baseline['stdev_sec']:.6f} | "
            f"{baseline['trials_per_sec']:,.0f} | 1.000x |"
        )

    for key in sorted(optimized, key=lambda item: int(item)):
        result = optimized[key]
        speedup = (
            float(result["trials_per_sec"]) / baseline_rate
            if baseline_rate is not None
            else None
        )
        speedup_text = f"{speedup:.3f}x" if speedup is not None else "n/a"
        lines.append(
            f"| optimized | {key} | {benchmark['optimized_runs']:,} | "
            f"{result['median_sec']:.6f} | "
            f"{result['min_sec']:.6f} | {result['max_sec']:.6f} | "
            f"{result['stdev_sec']:.6f} | {result['trials_per_sec']:,.0f} | "
            f"{speedup_text} |"
        )

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The single-thread comparison is the closest wall-clock estimate of "
            "the code-path speedup. The multi-thread rows include parallelism "
            "and should be reported separately as scaling results.",
            "",
            "This is not a scientific equivalence test: the historical code has "
            "documented correctness and accounting defects, while the optimized "
            "code uses explicit coordinates, a bounded generation set, seed "
            "marking, and explicit cap accounting. Re-run on the target Apple "
            "Silicon machine before making hardware-specific claims.",
            "",
            "The VM has no exposed GPU device or compute runtime, so no GPU result "
            "is included here.",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--runs",
        type=int,
        default=1_000,
        help="optimized trials per sample (default: 1000; v2 smoke workload)",
    )
    parser.add_argument(
        "--baseline-runs",
        type=int,
        default=1_000,
        help="historical trials per sample (default: 1000; see README)",
    )
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--warmups", type=int, default=0)
    parser.add_argument("--threads", type=thread_counts, default=[1, 2, 4, 8])
    parser.add_argument("--probability", default=DEFAULT_PROBABILITY)
    parser.add_argument("--r2", type=int, default=DEFAULT_R2)
    parser.add_argument("--max-cluster", type=int, default=DEFAULT_MAX_CLUSTER)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--timeout", type=float, default=300.0)
    parser.add_argument("--compiler", default=os.environ.get("CXX", "c++"))
    parser.add_argument("--skip-baseline", action="store_true")
    parser.add_argument("--json-output", type=Path)
    parser.add_argument("--markdown-output", type=Path)
    args = parser.parse_args()

    if (
        args.runs <= 0
        or args.baseline_runs <= 0
        or args.repeats <= 0
        or args.warmups < 0
    ):
        parser.error(
            "runs, baseline-runs, and repeats must be positive; "
            "warmups cannot be negative"
        )
    if args.r2 < 0 or args.max_cluster <= 0 or args.seed <= 0:
        parser.error("r2 must be non-negative; max-cluster and seed must be positive")

    compiler = shlex.split(args.compiler)
    if not compiler or shutil.which(compiler[0]) is None:
        parser.error(f"compiler not found: {args.compiler}")

    benchmark = {
        "optimized_runs": args.runs,
        "baseline_runs": args.baseline_runs,
        "repeats": args.repeats,
        "warmups": args.warmups,
        "probability": args.probability,
        "r2": args.r2,
        "max_cluster": args.max_cluster,
        "seed": args.seed,
        "threads": args.threads,
        "baseline_revision": None if args.skip_baseline else BASELINE_REVISION,
    }
    results: Dict[str, object] = {
        "metadata": {
            "timestamp_utc": _datetime.datetime.now(
                _datetime.timezone.utc
            ).isoformat(),
            "platform": platform.platform(aliased=True),
            "machine": platform.machine(),
            "processor": platform.processor(),
            "python": platform.python_version(),
            "available_cpus": available_cpu_count(),
            "compiler": compiler,
            "compiler_version": compiler_version(compiler),
        },
        "benchmark": benchmark,
        "optimized": {},
    }

    with tempfile.TemporaryDirectory(prefix="ziff-benchmark-") as temporary:
        temporary_path = Path(temporary)
        binaries = build_commands(
            temporary_path,
            compiler,
            args.baseline_runs,
            not args.skip_baseline,
        )
        if not args.skip_baseline:
            baseline_command = [
                str(binaries["baseline"]),
                *workload_args(
                    args.baseline_runs,
                    1,
                    DEFAULT_PROBABILITY,
                    args.r2,
                    args.max_cluster,
                    args.seed,
                ),
            ]
            results["baseline"] = summary(
                collect_samples(
                    baseline_command,
                    temporary_path,
                    args.warmups,
                    args.repeats,
                    args.timeout,
                ),
                args.baseline_runs,
            )

        optimized_results: Dict[str, object] = {}
        for count in args.threads:
            command = [
                str(binaries["optimized"]),
                *workload_args(
                    args.runs,
                    count,
                    args.probability,
                    args.r2,
                    args.max_cluster,
                    args.seed,
                ),
            ]
            optimized_results[str(count)] = summary(
                collect_samples(
                    command,
                    temporary_path,
                    args.warmups,
                    args.repeats,
                    args.timeout,
                ),
                args.runs,
            )
        results["optimized"] = optimized_results

    baseline_result = results.get("baseline")
    if baseline_result is not None:
        baseline_rate = float(baseline_result["trials_per_sec"])
        results["speedups"] = {
            f"optimized_{count}_vs_baseline": float(result["trials_per_sec"])
            / baseline_rate
            for count, result in optimized_results.items()
        }
    one_thread = optimized_results.get("1")
    if one_thread is not None:
        one_thread_rate = float(one_thread["trials_per_sec"])
        results["thread_scaling"] = {
            count: float(result["trials_per_sec"]) / one_thread_rate
            for count, result in optimized_results.items()
        }

    encoded = json.dumps(results, indent=2, sort_keys=True) + "\n"
    sys.stdout.write(encoded)
    if args.json_output:
        args.json_output.parent.mkdir(parents=True, exist_ok=True)
        args.json_output.write_text(encoded, encoding="utf-8")
    if args.markdown_output:
        args.markdown_output.parent.mkdir(parents=True, exist_ok=True)
        args.markdown_output.write_text(render_markdown(results), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
