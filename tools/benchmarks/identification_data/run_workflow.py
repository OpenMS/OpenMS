"""Measure a multirun identification workflow step by step in fresh Linux processes.

For every RUNS:MATCHES case, IdentificationDataWorkflowBenchmark generates one bundle per run, then runs the workflow
(load and merge as IDMerger does, Arrow extraction, rescoring patch, FDR, filters, inference, store, idXML export) in
one process per repetition. The step times, the peak RSS of each step and the RSS after it are reported as medians.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import time


def case(value):
    try:
        runs, matches = (int(part) for part in value.split(":"))
        if runs < 1 or matches < 2 or matches % 2:
            raise ValueError
        return runs, matches
    except ValueError as error:
        raise argparse.ArgumentTypeError("Expected RUNS:MATCHES_PER_RUN with an even number of matches") from error


def positive(value):
    result = int(value)
    if result < 1:
        raise argparse.ArgumentTypeError("Expected a positive integer")
    return result


parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("binary", type=Path, help="IdentificationDataWorkflowBenchmark")
parser.add_argument("output", type=Path, help="new directory for the inputs and measurements")
parser.add_argument("--cases", nargs="+", type=case, default=[(10, 100000), (100, 10000)])
parser.add_argument("--repetitions", type=positive, default=3)
args = parser.parse_args()
binary = args.binary.resolve()
out = args.output.resolve()
out.mkdir(parents=True, exist_ok=False)
env = os.environ.copy()
env["OMP_NUM_THREADS"] = "1"
(out / "method.json").write_text(json.dumps({
    "cases": args.cases, "repetitions": args.repetitions, "OMP_NUM_THREADS": "1",
    "cache": "warm; caches not dropped",
}, indent=2) + "\n")
records = []


def run(label, command):
    print(label, flush=True)
    start = time.monotonic()
    log_path = out / (label + ".log")
    with log_path.open("w") as log:
        child = subprocess.Popen([str(binary)] + [str(x) for x in command], env=env,
                                 stdout=log, stderr=subprocess.STDOUT, text=True)
        _, status, usage = os.wait4(child.pid, 0)
    code = os.waitstatus_to_exitcode(status)
    output = log_path.read_text()
    steps, info = [], {}
    for line in output.splitlines():
        fields = line.split("\t")
        if fields[0] == "STEP":
            steps.append({"step": fields[1], "seconds": float(fields[2]), "rss_before_kib": int(fields[3]),
                          "peak_kib": int(fields[4]), "rss_after_kib": int(fields[5]), "rows": int(fields[6])})
        elif fields[0] == "INFO":
            info[fields[1]] = fields[2]
    record = {"label": label, "args": [str(x) for x in command], "code": code,
              "elapsed": time.monotonic() - start, "rss_kib": usage.ru_maxrss,
              "user_cpu_s": usage.ru_utime, "system_cpu_s": usage.ru_stime, "steps": steps, "info": info}
    records.append(record)
    (out / "measurements.json").write_text(json.dumps(records, indent=2) + "\n")
    if code:
        raise RuntimeError(label + " failed:\n" + output[-3000:])
    return record


lines = []
for runs, matches in args.cases:
    name = f"{runs}x{matches}"
    inputs = out / (name + "-inputs")
    run(name + "-generate", ["generate", inputs, runs, matches])
    repetitions = []
    for repetition in range(args.repetitions):
        result = out / f"{name}-output-{repetition}"
        repetitions.append(run(f"{name}-run-{repetition}", ["run", inputs, result]))
        # The steps are deterministic: every repetition keeps the same rows.
        if [s["rows"] for s in repetitions[-1]["steps"]] != [s["rows"] for s in repetitions[0]["steps"]]:
            raise RuntimeError("Row counts differ between repetitions")
        if repetition + 1 < args.repetitions:
            shutil.rmtree(result)
    lines += [f"{runs:,} runs x {matches:,} matches ({runs * matches:,} PSMs), medians of {args.repetitions}:", "",
              "| step | s | peak RSS MiB | RSS after MiB | rows |", "|---|---:|---:|---:|---:|"]
    for index, step in enumerate(repetitions[0]["steps"]):
        values = [r["steps"][index] for r in repetitions]
        lines.append(f"| {step['step']} | {statistics.median(v['seconds'] for v in values):.3f} "
                     f"| {statistics.median(v['peak_kib'] for v in values) / 1024:.0f} "
                     f"| {statistics.median(v['rss_after_kib'] for v in values) / 1024:.0f} | {step['rows']:,} |")
    for key in ["load_s", "merge_s", "first_merge_s", "last_merge_s"]:
        if key in repetitions[0]["info"]:
            lines.append(f"- {key}: {statistics.median(float(r['info'][key]) for r in repetitions):.3f}")
    for key in ["baseline_rss_kib", "idparquet_bytes", "idxml_bytes", "legacy_losses"]:
        lines.append(f"- {key}: {repetitions[0]['info'][key]}")
    lines.append("")
(out / "summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
print("Workflow benchmark completed", flush=True)
