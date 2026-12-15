"""Measure reading native bundles with many runs in fresh Linux processes.

For every number of runs and kind of generic metadata keys, IdentificationDataManyRunsBenchmark writes one bundle,
then each operation (inspect(), score-only and metadata matchStream(), loadRun() of the last run and load()) runs in
its own process: one warmup, then the measured repetitions, whose medians are reported.
"""

import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import time

OPERATIONS = ["inspect", "stream-scores", "stream-metadata", "load-run", "load"]


def positive(value):
    result = int(value)
    if result < 1:
        raise argparse.ArgumentTypeError("Expected a positive integer")
    return result


def keys(value):
    if value != "own" and (not value.isdigit()):
        raise argparse.ArgumentTypeError("Expected a number of keys or 'own'")
    return value


parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("binary", type=Path, help="IdentificationDataManyRunsBenchmark")
parser.add_argument("output", type=Path, help="new directory for the bundles and measurements")
parser.add_argument("--runs", nargs="+", type=positive, default=[1000, 10000])
parser.add_argument("--matches-per-run", type=positive, default=100)
parser.add_argument("--keys", nargs="+", type=keys, default=["0", "10", "1000", "own"],
                    help="distinct generic metadata keys in the bundle, or 'own' (every run has its own keys)")
parser.add_argument("--operations", nargs="+", choices=OPERATIONS, default=OPERATIONS)
parser.add_argument("--repetitions", type=positive, default=3)
args = parser.parse_args()
binary = args.binary.resolve()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=False)
env = os.environ.copy()
env["OMP_NUM_THREADS"] = "1"
records = []
(out / "method.json").write_text(json.dumps({
    "runs": args.runs, "matches_per_run": args.matches_per_run, "keys": args.keys, "operations": args.operations,
    "warmups": 1, "repetitions": args.repetitions, "OMP_NUM_THREADS": "1", "cache": "warm; caches not dropped",
}, indent=2) + "\n")


def measure(label, command):
    print(label, flush=True)
    start = time.monotonic()
    log_path = out / (label + ".log")
    with log_path.open("w") as log:
        child = subprocess.Popen([str(binary)] + [str(x) for x in command], env=env,
                                 stdout=log, stderr=subprocess.STDOUT, text=True)
        _, status, usage = os.wait4(child.pid, 0)
    code = os.waitstatus_to_exitcode(status)
    output = log_path.read_text()
    phases, counts, digest = {}, {}, None
    for line in output.splitlines():
        fields = line.split("\t")
        if fields[0] == "TIME":
            phases[fields[1]] = float(fields[2])
        elif fields[0] == "COUNT":
            counts[fields[1]] = int(fields[2])
        elif fields[0] == "DIGEST":
            digest = fields[1:]
    record = {"label": label, "args": [str(x) for x in command], "code": code,
              "elapsed": time.monotonic() - start, "rss_kib": usage.ru_maxrss,
              "user_cpu_s": usage.ru_utime, "system_cpu_s": usage.ru_stime,
              "phases": phases, "counts": counts, "digest": digest}
    records.append(record)
    (out / "measurements.json").write_text(json.dumps(records, indent=2) + "\n")
    if code:
        raise RuntimeError(label + " failed:\n" + output[-3000:])
    return record


summary = []
for runs in args.runs:
    for key in args.keys:
        case = f"{runs}-runs-{key}-keys"
        bundle = out / (case + ".idparquet")
        written = measure(case + "-write", ["write", bundle, runs, args.matches_per_run, key])
        results = {}
        for repetition in range(args.repetitions + 1):
            for operation in args.operations:
                record = measure(f"{case}-{operation}-{repetition}", [operation, bundle])
                # The stream and the loaded dataset reproduce the written rows and primary scores.
                if record["digest"] is not None and record["digest"] != written["digest"]:
                    raise RuntimeError(f"Digest mismatch {record['label']}: {record['digest']} versus {written['digest']}")
                if operation == "inspect" and record["counts"]["rows"] != runs * args.matches_per_run:
                    raise RuntimeError("inspect() row count differs")
                if operation == "load-run" and record["counts"]["rows"] != args.matches_per_run:
                    raise RuntimeError("loadRun() row count differs")
                if repetition:
                    results.setdefault(operation, []).append(record)

        def median(operation, phase):
            if operation not in results:
                return None
            return statistics.median(r["phases"][phase] for r in results[operation])

        def rss(operation):
            if operation not in results:
                return None
            return statistics.median(r["rss_kib"] for r in results[operation]) / 1024

        row = {
            "runs": runs, "keys": key, "matches": runs * args.matches_per_run,
            "metadata_values": written["counts"]["metadata_values"],
            "manifest_mib": written["counts"]["manifest_bytes"] / 2**20,
            "bundle_mib": written["counts"]["bundle_bytes"] / 2**20,
            "write_s": written["phases"]["write"],
            "inspect_s": median("inspect", "inspect"),
            "scores_open_s": median("stream-scores", "open"),
            "scores_first_s": median("stream-scores", "first_batch"),
            "scores_end_s": median("stream-scores", "end"),
            "metadata_open_s": median("stream-metadata", "open"),
            "metadata_first_s": median("stream-metadata", "first_batch"),
            "metadata_end_s": median("stream-metadata", "end"),
            "stream_descriptor_mib": (results["stream-metadata"][0]["counts"]["stream_descriptor_bytes"] / 2**20
                                      if "stream-metadata" in results else None),
            "load_run_s": median("load-run", "load_run"),
            "load_s": median("load", "load"),
            "rss_mib": {operation: rss(operation) for operation in args.operations},
        }
        summary.append(row)
        (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def cell(value, digits=3):
    return "-" if value is None else f"{value:.{digits}f}"


lines = ["| runs | keys | manifest MiB | inspect s | scores: first / end s | metadata: first / end s "
         "| stream descriptors MiB | loadRun s | load s |",
         "|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
for row in summary:
    lines.append(f"| {row['runs']:,} | {row['keys']} | {cell(row['manifest_mib'], 1)} | {cell(row['inspect_s'])} "
                 f"| {cell(row['scores_first_s'])} / {cell(row['scores_end_s'])} "
                 f"| {cell(row['metadata_first_s'])} / {cell(row['metadata_end_s'])} "
                 f"| {cell(row['stream_descriptor_mib'], 2)} | {cell(row['load_run_s'])} | {cell(row['load_s'], 2)} |")
(out / "summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
print("Many-run benchmark completed", flush=True)
